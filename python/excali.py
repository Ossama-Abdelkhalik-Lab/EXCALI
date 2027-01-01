# Copyright (C) 2026-2027 Matthew Staber, Ossama Abdelkhalik, Laila Yahya, David Tuck Forbes, Aimar Negrete
# SPDX-License-Identifier: GPL-3.0-or-later
"""Python interface to ExCALI through its C library (include/excali.h).

ctypes and NumPy only. Arrays of 3-vectors are (n, 3) C-contiguous float64,
the same bytes as the Fortran (3, n) arrays, so batches are passed without a
copy; integer arrays are C int (int32 on every supported platform). ctypes
releases the GIL during each call.

    import excali
    v1, v2, status = excali.solve(r1, r2, tof, mu=398600.4418)
    v1, v2, status, half = excali.batch(r1s, r2s, tofs, mu=398600.4418)
    v1, v2, jac, status = excali.solve_jacobian(r1, r2, tof, mu=398600.4418)

jac is d(v1, v2)/d(r1, r2, tof), shape (6, 7) (batch_jacobian: (n, 6, 7)).

The library is found from the EXCALI_LIBRARY environment variable, or as
libexcali_c.{dylib,so,dll} in the given build directory or ../build.
"""
import ctypes
import os
import struct
import sys

import numpy as np

STATUS = {0: "solved", 1: "coalesced roots at minimum time",
          5: "time below multi-revolution minimum", -1: "invalid input",
          -2: "degenerate geometry or missing antipodal plane", -3: "nonunique collinear geometry",
          -4: "numerical failure"}

_lib = None
_solve_record = None

# solve() passes one pointer to a reused excali_record (include/excali.h):
# looking up array addresses and converting arguments in ctypes costs about
# 100 times the solve. _pool holds the records not in use; list pop and append
# are atomic, so each call (in any thread, or re-entered) has its own.
_pool = []
# r1, r2 (each the 24 bytes of 3 doubles), tof, mu; direction, nrev, branch, use_plane
_HEAD = struct.Struct("24s24s2d4i")
_VEC = struct.Struct("3d")      # one 3-vector; plane_normal follows the head
_RECORD_SIZE = _HEAD.size + _VEC.size + 6 * 8   # then v1, v2
_F8 = np.dtype(np.float64)
_byte = ctypes.c_char


def _record():
    buf = (ctypes.c_double * (_RECORD_SIZE // 8))()
    return buf, ctypes.byref(buf), np.frombuffer(buf, offset=_RECORD_SIZE - 6 * 8)


def load(path=None):
    """Load the C library (once). path: the library file or its directory."""
    global _lib, _solve_record
    if _lib is not None and path is None:
        return _lib
    name = {"darwin": "libexcali_c.dylib", "win32": "excali_c.dll"}.get(sys.platform, "libexcali_c.so")
    cands = []
    if path:
        cands.append(path if os.path.isfile(path) else os.path.join(path, name))
    if os.environ.get("EXCALI_LIBRARY"):
        cands.append(os.environ["EXCALI_LIBRARY"])
    cands.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "build", name))
    for c in cands:
        if os.path.isfile(c):
            lib = ctypes.CDLL(os.path.abspath(c))
            break
    else:
        raise OSError(f"ExCALI C library not found; tried {cands}. Build it (cmake) or set EXCALI_LIBRARY.")
    # Raw addresses (c_void_p): ndpointer's per-argument checks cost
    # microseconds per call; the wrappers below validate shapes and dtypes.
    vp, ip = ctypes.c_void_p, ctypes.POINTER(ctypes.c_int)
    c_d, c_i = ctypes.c_double, ctypes.c_int
    lib.excali_solve.argtypes = [vp, vp, c_d, c_d, c_i, c_i, c_i, vp, vp, ip]
    lib.excali_solve_plane.argtypes = [vp, vp, c_d, c_d, c_i, c_i, c_i, vp, vp, vp, ip]
    lib.excali_batch.argtypes = [c_i] + [vp] * 10
    lib.excali_batch_mu.argtypes = [c_i, vp, vp, vp, c_d] + [vp] * 7
    lib.excali_c_data_address.argtypes = [vp]
    lib.excali_c_data_address.restype = ctypes.c_ssize_t
    lib.excali_solve_jacobian.argtypes = [vp, vp, c_d, c_d, c_i, c_i, c_i, vp, vp, vp, vp, ip]
    lib.excali_batch_jacobian.argtypes = [c_i, vp, vp, vp, c_d] + [vp] * 8
    for f in ("excali_solve", "excali_solve_plane", "excali_batch", "excali_batch_mu",
              "excali_solve_jacobian", "excali_batch_jacobian"):
        getattr(lib, f).restype = None
    # No argtypes: the one argument is a byref made by _record, and the
    # default restype is int; declaring them adds to every call.
    _solve_record = lib.excali_solve_record
    _lib = lib
    return lib


def _vec(x, name):
    a = x if (type(x) is np.ndarray and x.dtype == np.float64 and x.flags.c_contiguous) \
        else np.ascontiguousarray(x, dtype=np.float64)
    if a.shape != (3,):
        raise ValueError(f"{name} must have shape (3,), got {a.shape}")
    return a


def _bytes3(x, name):
    """The bytes of the 3 doubles of x, with _vec's conversions and errors."""
    if (type(x) is list or type(x) is tuple) and len(x) == 3:
        a, b, c = x
        if type(a) is float and type(b) is float and type(c) is float:
            return _VEC.pack(a, b, c)
    return _vec(x, name).tobytes()


def _wrap(i):
    """i reduced to a C int, as ctypes does for a c_int argument."""
    return (i + 0x80000000 & 0xFFFFFFFF) - 0x80000000


def solve(r1, r2, tof, mu=1.0, direction=1, nrev=0, branch=-1, plane_normal=None):
    """One transfer. Returns (v1, v2, status); velocities are NaN unless
    status is 0 or 1."""
    if _lib is None:
        load()
    # A float64 (3,) array, the usual input, is read here; the rest, and the
    # conversions that would do nothing, cost a call each.
    if type(r1) is np.ndarray and r1.dtype is _F8 and r1.shape == (3,):
        a = r1.tobytes()
    else:
        a = _bytes3(r1, "r1")
    if type(r2) is np.ndarray and r2.dtype is _F8 and r2.shape == (3,):
        b = r2.tobytes()
    else:
        b = _bytes3(r2, "r2")
    if type(tof) is not float:
        tof = float(tof)
    if type(mu) is not float:
        mu = float(mu)
    if type(direction) is not int:
        direction = int(direction)
    if type(nrev) is not int:
        nrev = int(nrev)
    if type(branch) is not int:
        branch = int(branch)
    plane = None if plane_normal is None else _bytes3(plane_normal, "plane_normal")
    try:
        rec = _pool.pop()
    except IndexError:
        rec = _record()
    buf, ref, out = rec
    try:
        _HEAD.pack_into(buf, 0, a, b, tof, mu, direction, nrev, branch, plane is not None)
    except struct.error:    # an integer outside the C int range
        _HEAD.pack_into(buf, 0, a, b, tof, mu, _wrap(direction), _wrap(nrev), _wrap(branch), plane is not None)
    if plane is not None:
        struct.pack_into("24s", buf, _HEAD.size, plane)
    status = _solve_record(ref)
    v = out.copy()
    _pool.append(rec)
    return v[:3], v[3:], status


def _rows(x, n, name):
    """(n,3) float64 C-contiguous: the input itself when it already is one."""
    a = np.asarray(x)
    if a.dtype != np.float64 or not a.flags.c_contiguous:
        a = np.ascontiguousarray(a, dtype=np.float64)
    if a.shape != (n, 3):
        raise ValueError(f"{name} must have shape ({n}, 3), got {a.shape}")
    return a


def _ints(x, n, name):
    a = np.asarray(x)
    if a.ndim == 0:
        return np.full(n, int(a), dtype=np.intc)
    if a.dtype != np.intc or not a.flags.c_contiguous:
        a = np.ascontiguousarray(a, dtype=np.intc)
    if a.shape != (n,):
        raise ValueError(f"{name} must be a scalar or have shape ({n},), got {a.shape}")
    return a


def _address(a):
    """a.ctypes.data, three times quicker for a writeable array."""
    try:
        return ctypes.addressof(_byte.from_buffer(a))
    except (TypeError, ValueError):   # read-only
        return a.ctypes.data


def batch(r1, r2, tof, mu=1.0, direction=1, nrev=0, branch=-1, out=None):
    """n transfers sharing one mu. r1, r2: (n,3); tof: (n,); direction, nrev,
    branch: scalars or (n,). Float64 C-contiguous inputs and int32 index
    arrays are passed without a copy. out: optional (v1, v2, status, half)
    arrays to fill. Returns (v1 (n,3), v2 (n,3), status (n,), half (n,))."""
    lib = load()
    t = np.asarray(tof)
    if t.dtype != np.float64 or not t.flags.c_contiguous:
        t = np.ascontiguousarray(t, dtype=np.float64)
    if t.ndim != 1:
        raise ValueError("tof must be one-dimensional")
    n = t.shape[0]
    a, b = _rows(r1, n, "r1"), _rows(r2, n, "r2")
    d, m, br = _ints(direction, n, "direction"), _ints(nrev, n, "nrev"), _ints(branch, n, "branch")
    if out is None:
        out = (np.empty((n, 3)), np.empty((n, 3)), np.empty(n, dtype=np.intc), np.empty(n, dtype=np.intc))
    v1, v2, st, hf = out
    if (v1.shape != (n, 3) or v2.shape != (n, 3) or st.shape != (n,) or hf.shape != (n,)
            or v1.dtype != np.float64 or v2.dtype != np.float64 or st.dtype != np.intc or hf.dtype != np.intc
            or not all(x.flags.c_contiguous and x.flags.writeable for x in out)):
        raise ValueError("out must be (v1 (n,3) float64, v2 (n,3) float64, status (n,) int32, half (n,) int32), "
                         "C-contiguous and writeable")
    if n == 0:
        return out
    ptr = [_address(x) for x in (a, b, t, d, m, br, v1, v2, st, hf)]
    if float(mu) == 1.0:
        lib.excali_batch(n, *ptr)
    else:
        lib.excali_batch_mu(n, *ptr[:3], float(mu), *ptr[3:])
    return out


def solve_jacobian(r1, r2, tof, mu=1.0, direction=1, nrev=0, branch=-1, plane_normal=None):
    """solve() with the derivatives of the velocities, mu held fixed. Returns
    (v1, v2, jac, status): jac[i, j] = d(out i)/d(in j), out = (v1, v2), in =
    (r1, r2, tof). jac is NaN unless status is 0 (at status 1, a minimum
    time, the derivatives are infinite)."""
    lib = load()
    a, b = _vec(r1, "r1"), _vec(r2, "r2")
    plane = None if plane_normal is None else _vec(plane_normal, "plane_normal")
    v1, v2, jac, status = np.empty(3), np.empty(3), np.empty((7, 6)), ctypes.c_int()
    lib.excali_solve_jacobian(a.ctypes.data, b.ctypes.data, float(tof), float(mu), int(direction), int(nrev),
                              int(branch), None if plane is None else plane.ctypes.data, v1.ctypes.data,
                              v2.ctypes.data, jac.ctypes.data, ctypes.byref(status))
    return v1, v2, jac.T, status.value   # the C array is jac[in][out]: a view, not a copy


def batch_jacobian(r1, r2, tof, mu=1.0, direction=1, nrev=0, branch=-1, out=None):
    """batch() with derivatives: returns (v1, v2, jac (n,6,7), status, half),
    jac[k] as solve_jacobian's. jac is a transposed view of a C-contiguous
    (n,7,6) array; out: optional (v1, v2, jac, status, half) to fill, jac such
    a view (as returned here)."""
    lib = load()
    t = np.asarray(tof)
    if t.dtype != np.float64 or not t.flags.c_contiguous:
        t = np.ascontiguousarray(t, dtype=np.float64)
    if t.ndim != 1:
        raise ValueError("tof must be one-dimensional")
    n = t.shape[0]
    a, b = _rows(r1, n, "r1"), _rows(r2, n, "r2")
    d, m, br = _ints(direction, n, "direction"), _ints(nrev, n, "nrev"), _ints(branch, n, "branch")
    if out is None:
        out = (np.empty((n, 3)), np.empty((n, 3)), np.empty((n, 7, 6)).transpose(0, 2, 1),
               np.empty(n, dtype=np.intc), np.empty(n, dtype=np.intc))
    v1, v2, jac, st, hf = out
    raw = jac.transpose(0, 2, 1) if jac.ndim == 3 else jac
    if (v1.shape != (n, 3) or v2.shape != (n, 3) or jac.shape != (n, 6, 7) or st.shape != (n,) or hf.shape != (n,)
            or v1.dtype != np.float64 or v2.dtype != np.float64 or jac.dtype != np.float64
            or st.dtype != np.intc or hf.dtype != np.intc
            or not all(x.flags.c_contiguous and x.flags.writeable for x in (v1, v2, raw, st, hf))):
        raise ValueError("out must be (v1 (n,3), v2 (n,3), jac (n,6,7) viewing a C-contiguous (n,7,6), "
                         "status (n,) int32, half (n,) int32), float64 and writeable")
    if n == 0:
        return out
    ptr = [_address(x) for x in (a, b, t, d, m, br, v1, v2, raw, st, hf)]
    lib.excali_batch_jacobian(n, *ptr[:3], float(mu), *ptr[3:])
    return out


def data_address(a):
    """The address the Fortran library receives for array a (a no-copy check)."""
    return load().excali_c_data_address(a.ctypes.data)
