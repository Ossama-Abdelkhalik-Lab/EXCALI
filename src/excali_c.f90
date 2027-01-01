! Copyright (C) 2026-2027 Matthew Staber, Ossama Abdelkhalik, Laila Yahya, David Tuck Forbes, Aimar Negrete
! SPDX-License-Identifier: GPL-3.0-or-later
! C interface to ExCALI (bind(C)). Arrays of 3-vectors are column-major
! (3,n): the same bytes as a C array double[n][3] or a C-contiguous NumPy
! array of shape (n,3), so no copy is made in either direction. Integer
! arguments are C int. Every routine writes all outputs; check status first
! (see README for the codes). include/excali.h declares these routines.
module excali_c
   use iso_c_binding, only: c_int, c_double, c_intptr_t, c_loc, c_ptr, c_associated, c_f_pointer
   use ieee_arithmetic, only: ieee_value, ieee_quiet_nan
   use excali_solver, only: excali_solve, excali_batch, excali_solve_jacobian, excali_batch_jacobian
   implicit none
   private
   ! Integer arrays are passed straight to excali_batch, so C int must be the
   ! default integer kind (true for gfortran); this fails to compile otherwise.
   integer,parameter::int_kind_check(merge(1,-1,c_int==kind(0)))=0
   public :: excali_solve_c, excali_solve_plane_c, excali_batch_c, excali_batch_mu_c, excali_c_data_address
   public :: excali_record, excali_solve_record_c, excali_solve_jacobian_c, excali_batch_jacobian_c

   ! One case's arguments and results in one block (excali_record in excali.h),
   ! so that a caller with costly argument passing (python/excali.py) passes
   ! one pointer.
   type,bind(C)::excali_record
      real(c_double)::r1(3),r2(3),tof,mu
      integer(c_int)::direction,nrev,branch,use_plane
      real(c_double)::plane_normal(3),v1(3),v2(3)
   end type

contains

   ! One dimensional case: positions in any distance unit, tof in the time
   ! unit and mu in distance**3/time**2 (the Fortran excali_solve).
   subroutine excali_solve_c(r1,r2,tof,mu,direction,nrev,branch,v1,v2,status) bind(C,name='excali_solve')
      real(c_double),intent(in)::r1(3),r2(3)
      real(c_double),value,intent(in)::tof,mu
      integer(c_int),value,intent(in)::direction,nrev,branch
      real(c_double),intent(out)::v1(3),v2(3)
      integer(c_int),intent(out)::status
      integer::s
      call excali_solve(r1,r2,tof,mu,int(direction),int(nrev),int(branch),v1,v2,s)
      status=int(s,c_int)
   end subroutine

   ! As excali_solve, with the transfer-plane normal for exactly antipodal
   ! endpoints (perpendicular to both position vectors).
   subroutine excali_solve_plane_c(r1,r2,tof,mu,direction,nrev,branch,plane_normal,v1,v2,status) &
         bind(C,name='excali_solve_plane')
      real(c_double),intent(in)::r1(3),r2(3),plane_normal(3)
      real(c_double),value,intent(in)::tof,mu
      integer(c_int),value,intent(in)::direction,nrev,branch
      real(c_double),intent(out)::v1(3),v2(3)
      integer(c_int),intent(out)::status
      integer::s
      call excali_solve(r1,r2,tof,mu,int(direction),int(nrev),int(branch),v1,v2,s,plane_normal)
      status=int(s,c_int)
   end subroutine

   ! As excali_solve (use_plane = 0) or excali_solve_plane, on one record;
   ! returns the status.
   integer(c_int) function excali_solve_record_c(rec) bind(C,name='excali_solve_record')
      type(excali_record),intent(inout)::rec
      integer::s
      if(rec%use_plane==0)then
         call excali_solve(rec%r1,rec%r2,rec%tof,rec%mu,int(rec%direction),int(rec%nrev),int(rec%branch),rec%v1,rec%v2,s)
      else
         call excali_solve(rec%r1,rec%r2,rec%tof,rec%mu,int(rec%direction),int(rec%nrev),int(rec%branch),rec%v1,rec%v2,s, &
            rec%plane_normal)
      endif
      excali_solve_record_c=int(s,c_int)
   end function

   ! n normalized cases (mu = 1, any distance unit consistent with tof):
   ! the Fortran excali_batch. half(i) is the geometry flag (-1/0/1).
   subroutine excali_batch_c(n,r1,r2,tof,direction,nrev,branch,v1,v2,status,half) bind(C,name='excali_batch')
      integer(c_int),value,intent(in)::n
      real(c_double),intent(in)::r1(3,*),r2(3,*),tof(*)
      integer(c_int),intent(in)::direction(*),nrev(*),branch(*)
      real(c_double),intent(out)::v1(3,*),v2(3,*)
      integer(c_int),intent(out)::status(*),half(*)
      if(n<=0)return
      ! Assumed-size actuals to explicit-shape dummies: sequence association,
      ! never a copy.
      call excali_batch(int(n),r1,r2,tof,direction,v1,v2,status,half,nrev,branch)
   end subroutine

   ! n cases with one gravitational parameter mu: excali_batch multiplies the
   ! times and the solved velocities by sqrt(mu), block by block in its threads.
   ! Results agree with per-case excali_solve to rounding (statuses identical).
   subroutine excali_batch_mu_c(n,r1,r2,tof,mu,direction,nrev,branch,v1,v2,status,half) bind(C,name='excali_batch_mu')
      integer(c_int),value,intent(in)::n
      real(c_double),value,intent(in)::mu
      real(c_double),intent(in)::r1(3,*),r2(3,*),tof(*)
      integer(c_int),intent(in)::direction(*),nrev(*),branch(*)
      real(c_double),intent(out)::v1(3,*),v2(3,*)
      integer(c_int),intent(out)::status(*),half(*)
      if(n<=0)return
      if(.not.(mu>0.and.mu<huge(mu)))then
         ! Invalid mu: every case is invalid input, outputs NaN.
         v1(:,1:n)=ieee_value(1._c_double,ieee_quiet_nan);v2(:,1:n)=v1(:,1:n)
         status(1:n)=-1;half(1:n)=0
         return
      endif
      call excali_batch(int(n),r1,r2,tof,direction,v1,v2,status,half,nrev,branch,sqrt(mu))
   end subroutine

   ! excali_solve with jac, the derivatives of (v1, v2) with respect to (r1, r2, tof):
   ! C double jac[7][6], jac[j][i] = d(out i)/d(in j), the same bytes as Fortran's (6,7).
   ! plane_normal may be NULL.
   subroutine excali_solve_jacobian_c(r1,r2,tof,mu,direction,nrev,branch,plane_normal,v1,v2,jac,status) &
         bind(C,name='excali_solve_jacobian')
      real(c_double),intent(in)::r1(3),r2(3)
      real(c_double),value,intent(in)::tof,mu
      integer(c_int),value,intent(in)::direction,nrev,branch
      type(c_ptr),value,intent(in)::plane_normal
      real(c_double),intent(out)::v1(3),v2(3),jac(6,7)
      integer(c_int),intent(out)::status
      real(c_double),pointer::p(:)
      integer::s
      if(c_associated(plane_normal))then
         call c_f_pointer(plane_normal,p,[3])
         call excali_solve_jacobian(r1,r2,tof,mu,int(direction),int(nrev),int(branch),v1,v2,jac,s,p)
      else
         call excali_solve_jacobian(r1,r2,tof,mu,int(direction),int(nrev),int(branch),v1,v2,jac,s)
      endif
      status=int(s,c_int)
   end subroutine

   ! excali_batch_mu with jac: double jac[n][7][6], case i's as above.
   subroutine excali_batch_jacobian_c(n,r1,r2,tof,mu,direction,nrev,branch,v1,v2,jac,status,half) &
         bind(C,name='excali_batch_jacobian')
      integer(c_int),value,intent(in)::n
      real(c_double),value,intent(in)::mu
      real(c_double),intent(in)::r1(3,*),r2(3,*),tof(*)
      integer(c_int),intent(in)::direction(*),nrev(*),branch(*)
      real(c_double),intent(out)::v1(3,*),v2(3,*),jac(6,7,*)
      integer(c_int),intent(out)::status(*),half(*)
      if(n<=0)return
      if(.not.(mu>0.and.mu<huge(mu)))then
         v1(:,1:n)=ieee_value(1._c_double,ieee_quiet_nan);v2(:,1:n)=v1(:,1:n)
         jac(:,:,1:n)=ieee_value(1._c_double,ieee_quiet_nan)
         status(1:n)=-1;half(1:n)=0
         return
      endif
      call excali_batch_jacobian(int(n),r1,r2,tof,direction,v1,v2,jac,status,half,nrev,branch,sqrt(mu))
   end subroutine

   ! Diagnostic: the address Fortran sees for x (used by the tests to check
   ! that arrays are passed without a copy).
   integer(c_intptr_t) function excali_c_data_address(x) bind(C,name='excali_c_data_address')
      real(c_double),intent(in),target::x(*)
      excali_c_data_address=transfer(c_loc(x(1)),excali_c_data_address)
   end function

end module excali_c
