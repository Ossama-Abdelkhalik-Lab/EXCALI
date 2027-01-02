! Copyright (C) 2026-2027 Matthew Staber, Ossama Abdelkhalik, Laila Yahya, David Tuck Forbes, Aimar Negrete
! SPDX-License-Identifier: GPL-3.0-or-later
! ExCALI (Exact Cauchy-Analytic Lambert Integration): Lambert's problem for every conic and
! revolution count, from the zero-height limit of ExCALI v1's thin-rectangle ratio.
! docs/METHOD.md derives the equations.
!
! The method is the same for one case (section 2) and for a block of cases (section 6).
! Units R = r1+r2: b = +-sqrt2*A/R (A**2 = r1*r2*(1+cos theta), + short way),
! k2 = 1-|b| = chord**2/(R*(R+sqrt2*A)), y = 1-b*cos(v), and
!   T = sqrt(y)*(y*F+b/sqrt2) = tof/R**1.5,  F = (v+m*pi-sin v cos v)/(sqrt2*sin(v)**3).
! 1. Geometry, free of cancellation (k2, A, r1 x r2).
! 2. The kind of case: low side (v < pi/2, the parabola, every hyperbola: unknown
!    C = cos v or cosh w), high side, multiple revolutions.
! 3. Starter from the tables (excali_starters.inc), within max_offset of the root.
! 4. The rectangle of half-width L = rect_width*(distance to the next
!    singularity) about the starter, at zero height, encloses the root:
!      root = c + Q[((x-c)f)']/Q[f'],  f = 1/(T-t),
!    with the corrected two-point rule at its ends (T, T', T''),
!      Q[g'] = g(1)-g(-1) - (g'(1)+g'(-1)) + (g''(1)-g''(-1))/3  (units of L),
!    truncation below 1e-17 of that distance. T is never evaluated at the
!    root, where f is infinite.
! 5. Velocities, each component in its form without cancellation.
!
! Contents:
!   1. One case: the interface          excali_solve, excali_solve_jacobian, excali_one
!   2. One case: the method             solve_case
!   3. Near a minimum time              near_minimum: a first rectangle finds the minimum
!   4. Transfers that end almost        nearly_closed: closed-form starters, where a wider
!      where they started               rectangle goes first
!   5. Batches: interface and threads   excali_batch, excali_batch_jacobian
!   6. Batches: the method              solve_block: section 2 as vectorized loops
!   7. Velocity derivatives             case_jacobian, from the root
!   8. Shared formulas, helpers         small formulas of sections 2 to 6
module excali_solver
   use iso_fortran_env, only: real32, real64, int64
   use ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
   use iso_c_binding, only: c_double
   !$ use omp_lib
   implicit none
   private
   public :: excali_one, excali_solve, excali_batch, excali_solve_jacobian, excali_batch_jacobian
   integer,parameter :: dp=real64
   real(dp),parameter :: pi=acos(-1.0_dp),sqrt2=sqrt(2.0_dp),rsqrt2=1/sqrt2
   ! The bit-pattern helpers assume IEEE-754 binary64; on any other real
   ! format they use the standard intrinsics.
   logical,parameter  :: ieee64=radix(1._dp)==2.and.digits(1._dp)==53.and. &
      maxexponent(1._dp)==1024.and.minexponent(1._dp)==-1021.and.bit_size(0_int64)==64
   integer,parameter  :: nb=64          ! excali_batch chunk size
   integer :: j_
   ! Reciprocal factorials 1/j!, so the Taylor series multiply by constants.
   real(dp),parameter :: rf(16)=[(1/gamma(j_+1._dp),j_=1,16)]
   ! Every table and fitted polynomial, written by tools/gen_starters.py.
   include 'excali_starters.inc'
   real(dp),parameter :: cpi=1.30480303522730101_dp   ! (pi/sqrt2)**(1/3)
   ! solve_block, solve_case: the rectangle's half-width and the largest accepted
   ! root distance from its centre, over the distance to the next singularity.
   real(dp),parameter :: rect_width=.5_dp**9,max_offset=2e-3_dp
   ! solve_block, solve_case: s4 = 1-(t_min/t)**(1/3), t_min from st_min, below
   ! this is infeasible (status 5): t is 0.003% or more below the table's t_min,
   ! whose own error is at most 2.5e-6 in s4 (7.5e-6 in time).
   real(dp),parameter :: s4_none=-1e-5_dp
   ! 2**52 and its bit pattern: 2**52+i holds an integer 0 <= i < 2**52 in its low bits.
   real(dp),parameter :: two52=4503599627370496._dp
   integer(int64),parameter :: bits52=4841369599423283200_int64
   interface
      pure real(c_double) function cbrt_c(x) bind(c,name='cbrt')
         import::c_double
         real(c_double),value,intent(in)::x
      end function
      pure real(c_double) function log1p_c(x) bind(c,name='log1p')
         import::c_double
         real(c_double),value,intent(in)::x
      end function
   end interface

contains

   ! ========================================================================================
   ! 1. ONE CASE: THE INTERFACE
   ! ========================================================================================

   subroutine excali_solve(r1,r2,tof,mu,direction,nrev,branch,v1,v2,status,plane_normal)
      real(dp),intent(in)::r1(3),r2(3),tof,mu
      integer,intent(in)::direction,nrev,branch
      real(dp),intent(out)::v1(3),v2(3)
      integer,intent(out)::status
      real(dp),optional,intent(in)::plane_normal(3)
      real(dp)::a1(3),a2(3),tt,vscale,u
      integer::half
      call normalize(r1,r2,tof,mu,a1,a2,tt,vscale,u)
      if(.not.vscale>0)then
         v1=ieee_value(0._dp,ieee_quiet_nan);v2=v1;status=-1
         return
      endif
      call excali_one(a1,a2,tt,direction,v1,v2,status,half,nrev,branch,plane_normal)
      if(status==0.or.status==1)then
         v1=v1*vscale;v2=v2*vscale
      endif
   end subroutine

   ! excali_solve with jac(6,7), the derivatives of (v1, v2) with respect to (r1, r2, tof) in
   ! the caller's units, mu held fixed; v1, v2 and status are excali_solve's bit for bit.
   ! NaN unless status is 0: at status 1 (a minimum time) the derivatives are infinite. At
   ! exactly 180 degrees they are those with the plane normal held fixed.
   subroutine excali_solve_jacobian(r1,r2,tof,mu,direction,nrev,branch,v1,v2,jac,status,plane_normal)
      real(dp),intent(in)::r1(3),r2(3),tof,mu
      integer,intent(in)::direction,nrev,branch
      real(dp),intent(out)::v1(3),v2(3),jac(6,7)
      integer,intent(out)::status
      real(dp),optional,intent(in)::plane_normal(3)
      real(dp)::a1(3),a2(3),tt,vscale,u,root(3)
      integer::half
      jac=ieee_value(0._dp,ieee_quiet_nan)
      call normalize(r1,r2,tof,mu,a1,a2,tt,vscale,u)
      if(.not.vscale>0)then
         v1=ieee_value(0._dp,ieee_quiet_nan);v2=v1;status=-1
         return
      endif
      call excali_one(a1,a2,tt,direction,v1,v2,status,half,nrev,branch,plane_normal,root)
      if(status==0)then
         call case_jacobian(a1,a2,tt,direction,nrev,root,v1,v2,status,jac,plane_normal)
         jac(:,1:6)=jac(:,1:6)*(vscale*u);jac(:,7)=jac(:,7)*((vscale*u)*vscale)
      endif
      if(status==0.or.status==1)then
         v1=v1*vscale;v2=v2*vscale
      endif
   end subroutine

   ! One case. Agrees with excali_batch to rounding, statuses and half flags included.
   subroutine excali_one(r1,r2,tof,direction,v1,v2,status,half,nrev,branch,plane_normal,root)
   real(dp),intent(in)          :: r1(3),r2(3),tof
   integer,intent(in)           :: direction
   real(dp),intent(out)         :: v1(3),v2(3)
   integer,intent(out)          :: status,half
   integer,optional,intent(in)  :: nrev,branch
   real(dp),optional,intent(in) :: plane_normal(3)
   real(dp),optional,intent(out) :: root(3)      ! for case_jacobian, where status is 0
   integer :: m,br
   m=0;br=-1
   if(present(nrev))m=nrev
   if(present(branch))br=branch
   if(abs(br)==1)then
      call solve_case(r1,r2,tof,direction,v1,v2,status,half,m,br,root=root)
      if(status>=0)return
   endif
   call special_case(r1,r2,tof,direction,v1,v2,status,half,m,br,plane_normal,root)
   end subroutine excali_one

   ! The normalized problem: positions a = r*u, time tt, velocities times vscale afterwards.
   ! vscale = 0: invalid input.
   pure subroutine normalize(r1,r2,tof,mu,a1,a2,tt,vscale,u)
      real(dp),intent(in)::r1(3),r2(3),tof,mu
      real(dp),intent(out)::a1(3),a2(3),tt,vscale,u
      ! Squared radii, mu and tof inside these bounds cannot overflow or
      ! underflow below; NaN and infinities fail the tests.
      real(dp),parameter::big=1e100_dp,small=1e-100_dp
      real(dp)::q1,q2,sc
      q1=r1(1)*r1(1)+r1(2)*r1(2)+r1(3)*r1(3);q2=r2(1)*r2(1)+r2(2)*r2(2)+r2(3)*r2(3)
      if(q1<big**2.and.q2<big**2.and.max(q1,q2)>small**2.and.mu>small.and.mu<big.and.tof>small.and.tof<big)then
         ! Usual magnitudes: the length unit is the power of two at or below
         ! the larger radius, so the positions scale exactly.
         u=pow2m(shifta(-kexp(max(q1,q2)),1))
         vscale=sqrt(mu*u);tt=tof*vscale*u
         a1=r1*u;a2=r2*u
      else
         a1=0;a2=0;tt=0;u=0;vscale=0
         if(.not.all(ieee_is_finite(r1)).or..not.all(ieee_is_finite(r2)))return
         if(.not.ieee_is_finite(mu).or..not.ieee_is_finite(tof).or.mu<=0.or.tof<=0)return
         sc=max(norm2(r1),norm2(r2));if(sc<=0.or..not.ieee_is_finite(sc))return
         vscale=sqrt(mu/sc);tt=tof*vscale/sc
         if(.not.(vscale>tiny(sc).and.vscale<huge(sc)).or..not.(tt>tiny(sc).and.tt<huge(sc)))then
            ! Extreme units: scale through logarithms.
            tt=exp(log(tof)+.5_dp*log(mu)-1.5_dp*log(sc))
            vscale=exp(.5_dp*(log(mu)-log(sc)))
         endif
         if(.not.ieee_is_finite(tt).or..not.ieee_is_finite(vscale).or.tt<=0.or.vscale<=0)then
            vscale=0;return
         endif
         a1=r1/sc;a2=r2/sc;u=1/sc
      endif
   end subroutine

   ! What solve_case leaves: invalid input, lengths far from 1, and endpoints on one line
   ! with the focus. Lengths are scaled by a power of four, so positions and velocities scale
   ! exactly. At 180 degrees A = b = 0 and the plane comes from plane_normal: as r1 x r2 it
   ! gets 1e-17 of its scale, which changes no digit of b and cancels in the velocities.
   subroutine special_case(r1,r2,tof,direction,v1,v2,status,half,m,br,plane_normal,root)
   real(dp),intent(in)          :: r1(3),r2(3),tof
   integer,intent(in)           :: direction,m,br
   real(dp),intent(out)         :: v1(3),v2(3)
   integer,intent(out)          :: status,half
   real(dp),optional,intent(in) :: plane_normal(3)
   real(dp),optional,intent(out) :: root(3)
   real(dp) :: a1(3),a2(3),e1(3),e2(3),c(3),t,cn
   integer :: k
   v1=ieee_value(0._dp,ieee_quiet_nan);v2=v1;half=0;status=-1
   if(abs(direction)/=1.or.m<0.or.abs(br)/=1.or..not.(tof>0).or..not.ieee_is_finite(tof))return
   if(.not.(all(ieee_is_finite(r1)).and.all(ieee_is_finite(r2)).and.any(r1/=0).and.any(r2/=0)))return
   k=exponent(max(maxval(abs(r1)),maxval(abs(r2))))/2
   a1=scale(r1,-2*k);a2=scale(r2,-2*k);t=scale(tof,-3*k)
   if(.not.(any(a1/=0).and.any(a2/=0).and.t>0.and.ieee_is_finite(t)))return
   e1=a1/norm2(a1);e2=a2/norm2(a2);c=cross(e1,e2)
   if(norm2(c)<32*epsilon(t))then
      half=-1;status=-2
      if(.not.present(plane_normal))return
      if(norm2(e1+e2)>32*epsilon(t))then
         status=-3;return
      endif
      if(.not.all(ieee_is_finite(plane_normal)))return
      cn=norm2(plane_normal)
      if(cn<=0.or..not.ieee_is_finite(cn))return
      c=plane_normal/cn
      if(max(abs(dot_product(c,e1)),abs(dot_product(c,e2)))>64*epsilon(t))return
      c=1e-17_dp*c
   endif
   call solve_case(a1,a2,t,direction,v1,v2,status,half,m,br,norm2(a1)*norm2(a2)*c,root)
   if(status>=0)then
      v1=scale(v1,-k);v2=scale(v2,-k)
   else
      status=-4                                     ! v1, v2 are set again: solve_case leaves them undefined
      v1=ieee_value(0._dp,ieee_quiet_nan);v2=v1
   endif
   end subroutine special_case

   ! ========================================================================================
   ! 2. ONE CASE: THE METHOD
   ! ========================================================================================

   ! solve_block's formulas for one case, straight-line (solve_block documents them).
   ! st: 0 solved; 1 t = t_min; 5 below the minimum time; -9 left to special_case.
   ! Not inlined: inside excali_one, gfortran 13 and 14 keep more of its values on the stack
   ! (multiple revolutions 5-7% slower on ARM).
   pure subroutine solve_case(r1,r2,tof,dir,v1,v2,st,hf,nr,br,plane,root)
   !GCC$ ATTRIBUTES noinline :: solve_case
   real(dp),intent(in)::r1(3),r2(3),tof
   integer,intent(in)::dir,nr,br
   real(dp),intent(out)::v1(3),v2(3)
   integer,intent(out)::st,hf
   real(dp),intent(in),optional::plane(3)                       ! r1 x r2 (any length) at 180 degrees
   real(dp),intent(out),optional::root(3)                       ! for case_jacobian; solved cases only
   real(dp)::n1,n2,nn,rr,d,p,q,r,z,w,y,e1(3),e2(3),dx(3),c(3),cc,a2,b2,as,b,ab,k2,t,th,ds,dr
   real(dp)::a,cf,yc,f,f1,f2,f3,g,g1,g2,g3,y0,y1,y2,q1,q2,iq,is,e,cs,s22,yy,sh,ch,sn,cn,x,mc,sgn,rb,sig,s4,cm,vs,mu,pole,span,i1,i2,x1,x2,hl,d1,ys,xs,w0
   real(dp)::rt(5),tj(0:3)                                      ! the rare routines' results: variables passed to them would stay in memory
   real(dp)::ef(2),ed(2),es(2),fk(2),fk1(2),fk2(2),yk(2),gk(2),gk1(2),gk2(2)
   real(real32)::wk(4),wt(4),r4(4),m1
   integer::j,k,h,ii,fin,fo
   logical::fg,up,low
   st=-9;hf=0
   if(abs(dir)/=1.or.nr<0)return
   n1=sqrt(r1(1)*r1(1)+r1(2)*r1(2)+r1(3)*r1(3));n2=sqrt(r2(1)*r2(1)+r2(2)*r2(2)+r2(3)*r2(3))
   d=r1(1)*r2(1)+r1(2)*r2(2)+r1(3)*r2(3);dx=r2-r1
   e1=r2-(d/(n1*n1))*r1
   c(1)=r1(2)*e1(3)-r1(3)*e1(2);c(2)=r1(3)*e1(1)-r1(1)*e1(3);c(3)=r1(1)*e1(2)-r1(2)*e1(1)
   if(present(plane))c=plane
   cc=c(1)*c(1)+c(2)*c(2)+c(3)*c(3);nn=n1*n2;rr=n1+n2
   if(cc<.003_dp*(nn*nn).and..not.present(plane))then           ! within 3 degrees of 0 or 180
    c=small_cross(r1,r2,d/(n1*n1));cc=c(1)*c(1)+c(2)*c(2)+c(3)*c(3)
   endif
   if(d>=0)then
    a2=nn+d;b2=cc/a2
   else
    b2=nn-d;a2=cc/b2
   endif
   r=sqrt(a2);p=sqrt2*r;ds=dir;as=ds*r;b=ds*p/rr;ab=p/rr
   k2=(dx(1)*dx(1)+dx(2)*dx(2)+dx(3)*dx(3))/(rr*(rr+p))
   t=tof/(rr*sqrt(rr))
   if(.not.(rr>1e-50_dp.and.rr<1e50_dp.and.t>1e-30_dp.and.t<1e30_dp.and.(cc>6e-29_dp*nn**2.or.present(plane))))return
   dr=(dx(1)*(r1(1)+r2(1))+dx(2)*(r1(2)+r2(2))+dx(3)*(r1(3)+r2(3)))/rr
   th=pi/(2*sqrt2)+b*rsqrt2;fg=.false.
   low=nr==0.and.t<th
   if(low)then
    ! Low side: C by the closed form times a table.
    h=merge(1,2,b>0);q=sqrt(b*b+8*t*t);y0=merge(k2,2-k2,b>0)
    if(b>0)then
     cf=2/(b+q);yc=1-b*cf
    else
     cf=(q-b)/(4*t*t);yc=1
    endif
    w=k2*(st_nlow-1);z=sqrt(t/th)*((st_nlow-1)/st_ex)
    k=min(max(int(w)-1,0),st_nlow-4);j=min(max(int(z)-1,0),st_nlow-4)
    call cubic_weights(real(w-k,real32),wk);call cubic_weights(real(z-j,real32),wt)
    do ii=1,4
     r4(ii)=wk(1)*st_low(j+ii,k+1,h)+wk(2)*st_low(j+ii,k+2,h)+wk(3)*st_low(j+ii,k+3,h)+wk(4)*st_low(j+ii,k+4,h)
    enddo
    g=(wt(1)*r4(1)+wt(2)*r4(2))+(wt(3)*r4(3)+wt(4)*r4(4))
    cs=cf*(1+g*yc);w=1-cs
    y=merge(y0+b*w,1-b*cs,cs<=1.6_dp)                          ! y0+b*w: no cancellation at small chords
    if(b>0.and.yc<.01_dp)then                                  ! near y = 0: y without cancellation, and C from it
     y=8*(t/(b+q))**2*(1-b*cf*g);w=(y-y0)/b;cs=1-w
    endif
    rb=min(1+cs,y/ab);hl=rect_width*rb;a=b*rsqrt2;w0=w
    ! The later choices between formulas test the starter, so they do not wait for the root.
    ys=y;xs=cs;up=b>0.and.2*y<y0;fg=up.or.(b>0.and.abs(cs-1)<.05_dp)
    if(cs<=1.6_dp)then
     do k=1,2
      w=w0+(2*k-3)*hl
      p=w/(st_ga-w);z=p*p;q=z*z;r=q*q
     f=(((st_f0(0)+p*st_f0(1))+z*(st_f0(2)+p*st_f0(3)))+q*((st_f0(4)+p*st_f0(5))+z*(st_f0(6)+p*st_f0(7)))) &
       +r*(((st_f0(8)+p*st_f0(9))+z*(st_f0(10)+p*st_f0(11)))+q*((st_f0(12)+p*st_f0(13))+z*(st_f0(14)+p*st_f0(15))))
     f=st_f00+p*f
     f1=(((st_f1(0)+p*st_f1(1))+z*(st_f1(2)+p*st_f1(3)))+q*((st_f1(4)+p*st_f1(5))+z*(st_f1(6)+p*st_f1(7)))) &
       +r*(((st_f1(8)+p*st_f1(9))+z*(st_f1(10)+p*st_f1(11)))+q*((st_f1(12)+p*st_f1(13))+z*st_f1(14)))
     f2=(((st_f2(0)+p*st_f2(1))+z*(st_f2(2)+p*st_f2(3)))+q*((st_f2(4)+p*st_f2(5))+z*(st_f2(6)+p*st_f2(7))))+r*((st_f2(8)+p*st_f2(9))+z*(st_f2(10)+p*st_f2(11)))
      fk(k)=f;fk1(k)=f1;fk2(k)=f2;yk(k)=y+b*((2*k-3)*hl);gk(k)=yk(k)*f+a
     enddo
     do k=1,2
      gk1(k)=b*fk(k)+yk(k)*fk1(k);gk2(k)=2*b*fk1(k)+yk(k)*fk2(k)
     enddo
    else
     do k=1,2
      x=cs-(2*k-3)*hl;r=(x-1)*(x+1);sh=sqrt(r);is=1/sh;w=log(x+sh);yk(k)=y+b*((2*k-3)*hl);z=is*is
      ! y*F+a = H/(sqrt2*sh**3) and its derivatives without cancellation, with H = sh*(C-b)-w*y,
      ! dH/dC = 2*sh+b*w and d2H/dC2 = (2*C+b)/sh. (b*F+y*dF/dC would lose figures as C grows.)
      p=z*is*rsqrt2;f=sh*(x-b)-w*yk(k);f1=2*sh+b*w
      gk(k)=f*p;gk1(k)=(3*x*z*f-f1)*p;gk2(k)=((2*x+b)*is-3*z*(2*x*f1+f-5*x*x*z*f))*p
     enddo
    endif
    do k=1,2                                                   ! f = 1/(T-t) and its scaled derivatives at both ends
     q=sqrt(yk(k));iq=1/q;q1=.5_dp*b*iq;q2=-q1*q1*iq
     g1=gk1(k);g2=gk2(k)
     gk1(k)=hl*g1;gk2(k)=hl*hl*g2
     is=1/(q*gk(k)-t);d1=hl*(q1*gk(k)+q*g1)*is
     ef(k)=is;ed(k)=-d1*is;es(k)=(2*d1*d1-hl*hl*(q2*gk(k)+2*q1*g1+q*g2)*is)*is
    enddo
    z=rectangle_root(ef(1),ef(2),ed(1),ed(2),es(1),es(2))
    if(.not.abs(z)*rect_width<=max_offset)return
    x=cs-z*hl;w=w0+z*hl
    if(cs<=1.6_dp)then
     x=1-w;s22=w*(2-w);yy=y0+b*w
    else
     s22=-(x-1)*(x+1);yy=1-b*x
    endif
    if(up)then                                                 ! near y = 0: sqrt(y) = t/(y*F+a)
     p=.5_dp*(gk(2)+gk(1));q=.5_dp*(gk(2)-gk(1));f1=.5_dp*(gk1(2)-gk1(1));g1=.5_dp*(gk1(2)+gk1(1))-q
     f2=.5_dp*(gk2(2)+gk2(1));g2=.5_dp*(gk2(2)-gk2(1));e=z*z
     f3=(f2-f1)*.125_dp;f2=.5_dp*f1-2*f3;g3=(g2-3*g1)*.125_dp;g2=.5_dp*g1-2*g3
     p=t/(((p-f2-f3)+e*(f2+e*f3))+z*((q-g2-g3)+e*(g2+e*g3)));yy=p*p
    endif
    cs=x
   else
    w=max(sqrt(sqrt(k2))-st_qk0,0._dp)                         ! short way: no change below st_qk0
    fin=2                                                      ! 2: a starter for the rectangle below; else a status
    if(k2<=st_qk0**4.and.(nr>0.or.b<0))then
     call nearly_closed(t,b,k2,nr,br,fo,rt);fin=fo;yy=rt(1);cs=rt(2);s22=rt(3);x=rt(4);rb=rt(5)
     if(fin==2)then
      mc=(nr+merge(0,1,b>0))*pi;y0=k2;sgn=sign(1._dp,b);b=abs(b)
      if(x>pi/2)then                                            ! measure from the other pole
       x=pi-x;mc=mc+sgn*pi;y0=2-y0;sgn=-sgn;b=-b
      endif
     endif
    elseif(nr==0)then
     ! High side: x = pi-v by a table.
     h=merge(1,2,b>0);rb=cbrt_one(th/t);z=rb*((st_nhigh-1)/st_ex);w=w*((st_nhigh-1)/(1-st_qk0))
     k=min(max(int(w)-1,0),st_nhigh-4);j=min(max(int(z)-1,0),st_nhigh-4)
     call cubic_weights(real(w-k,real32),wk);call cubic_weights(real(z-j,real32),wt)
     do ii=1,4
      r4(ii)=wk(1)*st_high(j+ii,k+1,h)+wk(2)*st_high(j+ii,k+2,h)+wk(3)*st_high(j+ii,k+3,h)+wk(4)*st_high(j+ii,k+4,h)
     enddo
     x=rb*((wt(1)*r4(1)+wt(2)*r4(2))+(wt(3)*r4(3)+wt(4)*r4(4)))
     mc=pi;sgn=-1;rb=x;y0=merge(2-k2,k2,b>0);b=-b
    else
     ! Multiple revolutions: t_min and v* from st_min, then the pole distance.
     if(abs(br)/=1)return
     mu=1._dp/nr;p=nr/t;r=cbrt_one(p);z=r*r*r;r=r*(z+2*p)/(2*z+p);m1=real(mu,real32)
     w=w/(1-st_qk0);z=w*(st_nmin-1);k=min(max(int(z)-1,0),st_nmin-4);call cubic_weights(real(z-k,real32),wk);h=merge(1,2,b>0)
     do ii=1,4
      r4(ii)=st_min(k+ii,1,1,h)+m1*(st_min(k+ii,2,1,h)+m1*(st_min(k+ii,3,1,h)+m1*(st_min(k+ii,4,1,h)+m1*st_min(k+ii,5,1,h))))
     enddo
     cm=(real(wk(1),dp)*r4(1)+real(wk(2),dp)*r4(2))+(real(wk(3),dp)*r4(3)+real(wk(4),dp)*r4(4))
     do ii=1,4
      r4(ii)=st_min(k+ii,1,2,h)+m1*(st_min(k+ii,2,2,h)+m1*(st_min(k+ii,3,2,h)+m1*(st_min(k+ii,4,2,h)+m1*st_min(k+ii,5,2,h))))
     enddo
     vs=(wk(1)*r4(1)+wk(2)*r4(2))+(wk(3)*r4(3)+wk(4)*r4(4))
     r=cm*r;s4=1-r
     if(.not.s4>st_qs0**4*1.0001_dp)then
      ! Close to the minimum time, or clearly below it (near-collinear: the exact test decides).
      fin=5
      if(.not.(s4<s4_none.and.cc>1e-26_dp*nn**2))then
       call near_minimum(t,b,k2,nr,br,vs,rect_width,fo,rt,tj);fin=fo;yy=rt(1);cs=rt(2);s22=rt(3)
      endif
     else
     sig=sqrt(s4);z=(sqrt(sig)-st_qs0)*((st_nsig-1)/(1-st_qs0));w=w*(st_nk-1)
     k=min(max(int(w)-1,0),st_nk-4);j=min(max(int(z)-1,0),st_nsig-4);h=merge(1,3,b>0)+merge(1,0,br>0)
     call cubic_weights(real(w-k,real32),wk);call cubic_weights(real(z-j,real32),wt)
     do ii=1,4                                       ! written out: gfortran vectorizes this form only
      r4(ii)=wk(1)*(st_mrev(j+ii,1,k+1,h)+m1*(st_mrev(j+ii,2,k+1,h)+m1*(st_mrev(j+ii,3,k+1,h)+m1*(st_mrev(j+ii,4,k+1,h)+m1*st_mrev(j+ii,5,k+1,h))))) &
       +wk(2)*(st_mrev(j+ii,1,k+2,h)+m1*(st_mrev(j+ii,2,k+2,h)+m1*(st_mrev(j+ii,3,k+2,h)+m1*(st_mrev(j+ii,4,k+2,h)+m1*st_mrev(j+ii,5,k+2,h))))) &
       +wk(3)*(st_mrev(j+ii,1,k+3,h)+m1*(st_mrev(j+ii,2,k+3,h)+m1*(st_mrev(j+ii,3,k+3,h)+m1*(st_mrev(j+ii,4,k+3,h)+m1*st_mrev(j+ii,5,k+3,h))))) &
       +wk(4)*(st_mrev(j+ii,1,k+4,h)+m1*(st_mrev(j+ii,2,k+4,h)+m1*(st_mrev(j+ii,3,k+4,h)+m1*(st_mrev(j+ii,4,k+4,h)+m1*st_mrev(j+ii,5,k+4,h)))))
     enddo
     if(br>0)then
      mc=(nr+1)*pi;span=pi-vs;pole=1+mu
     else
      mc=nr*pi;span=vs;pole=1
     endif
     q=br*b;y0=merge(2-k2,k2,q>0)
     x=((wt(1)*r4(1)+wt(2)*r4(2))+(wt(3)*r4(3)+wt(4)*r4(4)))*r*span/((1+sig)*(1-sig+sig*sig*span*cm/(2*cpi*cbrt_one(pole)*sqrt(y0))))
     rb=min(x,span-x);sgn=-br;b=-q
     if(x>pi/2)then                                            ! measure from the other pole
      x=pi-x;rb=min(rb,x);mc=mc-br*pi;y0=2-y0;sgn=br;b=q
     endif
     endif
    endif
    if(fin/=2)then
     if(fin==5)then
      st=5;if(cc<1e-8_dp*nn**2)hf=1
      v1=ieee_value(0._dp,ieee_quiet_nan);v2=v1
     endif
     if(fin/=0.and.fin/=1)return
     ys=yy;xs=cs
    else
    fin=0;hl=rect_width*rb
    do ii=1,2                                                  ! the second only for a starter outside max_offset
    p=x/2;z=p*p;q=z*z;r=q*q
    sh=p+p*z*(((-rf(3)+z*rf(5))+q*(-rf(7)+z*rf(9)))+r*((-rf(11)+z*rf(13))-q*rf(15)))
    ch=1+z*(((-rf(2)+z*rf(4))+q*(-rf(6)+z*rf(8)))+r*((-rf(10)+z*rf(12))+q*(-rf(14)+z*rf(16))))
    sn=2*sh*ch;cn=(ch-sh)*(ch+sh)
    y=y0+2*b*sh*sh;ys=y;xs=sgn*cn
    call small_angle(hl,p,r)
   !GCC$ vector
    do k=1,2
     j=2*k-3;d1=j*r;ch=sn+(cn*d1-sn*p);w=cn*p+sn*d1;a=cn-w     ! sin, y's change, cos at the end
     yk(k)=y+b*w;q=sqrt(yk(k));is=1/ch;iq=1/q
     f=(mc+sgn*((x+j*hl)-ch*a))/(sqrt2*(ch*ch*ch))
     f1=(sgn*sqrt2-3*a*f)*is;f2=(3*ch*f-4*a*f1)*is
     y1=b*ch;y2=b*a;q1=.5_dp*y1*iq;q2=(.5_dp*y2-q1*q1)*iq
     g=yk(k)*f+sgn*b*rsqrt2;g1=y1*f+yk(k)*f1;g2=y2*f+2*y1*f1+yk(k)*f2
     e=1/(q*g-t);d1=hl*(q1*g+q*g1)*e
     ef(k)=e;ed(k)=-d1*e;es(k)=(2*d1*d1-hl*hl*(q2*g+2*q1*g1+q*g2)*e)*e
    enddo
    z=rectangle_root(ef(1),ef(2),ed(1),ed(2),es(1),es(2))
    if(abs(z)*rect_width<=max_offset)exit
    if(ii==2.or..not.abs(z)*rect_width<.05_dp)return
    x=x+z*hl
    enddo
    call small_angle(z*hl,p,q)
    w=cn*p+sn*q;cs=sgn*(cn-w);yy=y+b*w;w=sn+(cn*q-sn*p);s22=w*w
    endif
   endif
   st=0;if(.not.low)st=fin
   if(cc<1e-8_dp*nn**2)hf=1
   ! Velocities.
   if(present(root))root=[cs,yy,s22]
   z=1/sqrt(rr*yy);y=z/as;w=rr*yy
   i1=abs(dr+rr*ys)-.5_dp*abs(dr);i2=abs(dr-rr*ys)-.5_dp*abs(dr)
   if((fg.and.a2>.18_dp*nn).or.(a2>1.5_dp*nn.and.i1>0.and.i2>0))then
    q=w*y;dx=y*dx                                              ! Lagrange f,g
    v1=(q/n1)*r1+dx;v2=dx-(q/n2)*r2
    return
   endif
   p=sqrt2*cs;q=as/n1;r=as/n2;x1=q-p;x2=r-p
   if(as*xs>0)then                                             ! radial terms without cancellation
    i1=1/nn;w=2*s22-i1*b2;g=i1*a2*dr
    if(abs(q+sqrt2*xs)>.5_dp)x1=(w+g/n1)/(q+p)
    if(abs(r+sqrt2*xs)>.5_dp)x2=(w-g/n2)/(r+p)
   endif
   x1=z*(x1/n1);x2=-z*(x2/n2)
   if(cc>.25_dp*(nn*nn))then
    e2=(d/(n2*n2))*r2-r1
    v1=x1*r1+y*e1;v2=x2*r2+y*e2
   else
    p=y/(n1*n1);q=y/(n2*n2)
    v1(1)=x1*r1(1)+p*(c(2)*r1(3)-c(3)*r1(2));v1(2)=x1*r1(2)+p*(c(3)*r1(1)-c(1)*r1(3));v1(3)=x1*r1(3)+p*(c(1)*r1(2)-c(2)*r1(1))
    v2(1)=x2*r2(1)+q*(c(2)*r2(3)-c(3)*r2(2));v2(2)=x2*r2(2)+q*(c(3)*r2(1)-c(1)*r2(3));v2(3)=x2*r2(3)+q*(c(1)*r2(2)-c(2)*r2(1))
   endif
   end subroutine

   ! The same for single solves, with a plain conversion: 1 to 3% faster there.
   elemental real(dp) function cbrt_one(p) result(y)
   real(dp),intent(in)::p
   real(dp)::z
   if(ieee64)then
    y=transfer(int(real(transfer(p,0_int64),dp)/3,int64)+3071306045661749710_int64,p)
    z=y*y*y;y=y*(z+2*p)/(2*z+p)
   else
    y=cbrt_c(p)
   endif
   end function

   ! ========================================================================================
   ! 3. NEAR A MINIMUM TIME (one case)
   ! ========================================================================================

   ! Multiple revolutions near the minimum time (sigma < st_qs0**2), and just below it.
   ! x is measured from the nearer pole as in solve_case; vs is the table's minimum.
   ! 1. A rectangle on f = 1/T' about vs gives the minimum xs, T(xs) decides feasibility.
   ! 2. A rectangle on f = 1/(T-t) about the root of T's cubic at xs gives the root. There
   !    T-t = (T-T(xs))-(t-T(xs)), the first difference by increments free of cancellation.
   ! The distance to the next singularity is x for the minimum and |2 (x-xs)|, the other
   ! branch's root, for the root. st: 0; 1 (t = T(xs) within 32 ulps, the root is xs);
   ! 5 (t below the minimum); 2 (nearly closed transfer whose root is farther than 0.02 x from
   ! the minimum: x and tj, T and its derivatives there); -9 (a root outside the rectangle).
   ! rt: y, cos v and sin(v)**2 at the root, then x. width: the first rectangle's half-width / x.
   pure subroutine near_minimum(t,b,k2,m,br,vs,width,st,rt,tj)
   real(dp),value::t,b,k2,vs,width
   integer,value::m,br
   integer,intent(out)::st
   real(dp),intent(out)::rt(5),tj(0:3)
   real(dp)::x,mc,y0,bb,a,s,sh,ch,sn,cn,y,p,q,r,z,h,hl,w,d,d1,e,tb(0:3),fj(0:2),ef(2),ed(2),es(2),tm,sa,ca,ya,fa,qa,sb,yb,fb,qb,dy,ds,dn,df,sp,cp,h1,h2
   integer::k,ii
   st=-9;rt=1
   if(vs<=pi/2)then
    s=1;x=vs;mc=m*pi;y0=merge(k2,2-k2,b>0)
   else
    s=-1;x=pi-vs;mc=(m+1)*pi;y0=merge(2-k2,k2,b>0)
   endif
   bb=s*b;a=b*rsqrt2
   p=x/2;z=p*p;q=z*z;r=q*q
   sh=p+p*z*(((-rf(3)+z*rf(5))+q*(-rf(7)+z*rf(9)))+r*((-rf(11)+z*rf(13))-q*rf(15)))
   ch=1+z*(((-rf(2)+z*rf(4))+q*(-rf(6)+z*rf(8)))+r*((-rf(10)+z*rf(12))+q*(-rf(14)+z*rf(16))))
   sn=2*sh*ch;cn=(ch-sh)*(ch+sh);y=y0+2*bb*sh*sh;hl=width*x
   call small_angle(hl,p,r)
   do k=1,2
    ii=2*k-3;w=cn*p+sn*(ii*r)
    call pole_jet(mc,s,bb,x+ii*hl,sn+(cn*(ii*r)-sn*p),cn-w,y+bb*w,fj,tb)
    e=1/tb(1);d1=hl*tb(2)*e
    ef(k)=e;ed(k)=-d1*e;es(k)=(2*d1*d1-hl*hl*tb(3)*e)*e
   enddo
   z=rectangle_root(ef(1),ef(2),ed(1),ed(2),es(1),es(2))
   if(.not.abs(z)*rect_width<=max_offset)return                 ! the root lies inside the rectangle
   r=z*hl;call small_angle(r,p,q)
   w=cn*p+sn*q;sa=sn+(cn*q-sn*p);ca=cn-w;ya=y+bb*w;x=x+r;rt(4)=x
   call pole_jet(mc,s,bb,x,sa,ca,ya,fj,tj)
   ! T(xs) to the last digits, since t-T(xs) loses what they lose: sin and cos scaled so that
   ! their squares add up to 1 (h1, h2 have 24 bits, so every step of the excess q is exact),
   ! and one division by the cube.
   h1=real(real(sa,real32),dp);h2=real(real(ca,real32),dp);p=h1*h1;q=h2*h2
   q=((max(p,q)-1)+min(p,q))+((sa-h1)*(sa+h1)+(ca-h2)*(ca+h2))
   fa=(mc+s*(x-sa*ca))*rsqrt2/(sa*sa*sa);fa=fa+fa*(1.5_dp*q);qa=sqrt(ya)
   tm=qa*(ya*fa+a);tj(0)=tm;p=tm/t
   if(p>1+32*epsilon(p))then
    st=5;return
   elseif(p>=1-32*epsilon(p))then
    st=1;rt(1:3)=[ya,s*ca,sa*sa];return
   endif
   q=cbrt_c(p);d=s*br*sqrt(6*tm/tj(2)*((t-tm)/(t*(1+q+q*q))));if(k2<=st_qk0**4.and.abs(d)>.02_dp*x)then
    st=2;return
   endif
   d=d*(1-tj(3)*d/(6*tj(2)))
   hl=rect_width*min(2*abs(d),x+min(d,0._dp))
   do k=1,3
    h=d+(2*k-3)*hl;if(k==3)h=d+z*hl                            ! the two ends, then the root
    p=h/2;q=p*p;sp=p-p*q*(1._dp/6-q*(1._dp/120-q*(1._dp/5040-q*(1._dp/362880))));w=q*(.5_dp-q*(1._dp/24-q*(1._dp/720-q*(1._dp/40320))))
    r=sa+(ca*sp-sa*w);cp=ca-(ca*w+sa*sp)                        ! sin, cos at xs+h/2
    dy=2*bb*r*sp;ds=2*cp*sp;sb=sa+ds;yb=ya+dy;cn=ca-2*r*sp
    if(k==3)exit
    q=h*h;e=2*sp*(1-w)                                          ! sin h
    dn=s*(h*q*(1._dp/6-q*(1._dp/120-q*(1._dp/5040-q*(1._dp/362880-q*(1._dp/39916800)))))+2*e*r*r)
    p=1/(sb*sb*sb);df=rsqrt2*dn*p-fa*ds*(sa*sa+sa*sb+sb*sb)*p
    fb=fa+df;qb=sqrt(yb)
    e=1/((dy/(qa+qb)*(yb*fb+a)+qa*(dy*fb+ya*df))-(t-tm))
    call pole_jet(mc,s,bb,x+h,sb,cn,yb,fj,tb)
    d1=hl*tb(1)*e;ef(k)=e;ed(k)=-d1*e;es(k)=(2*d1*d1-hl*hl*tb(2)*e)*e
    if(k==2)then
     z=rectangle_root(ef(1),ef(2),ed(1),ed(2),es(1),es(2))
     if(.not.abs(z)*rect_width<=max_offset)return
    endif
   enddo
   st=0;rt(1:3)=[yb,s*cn,sb*sb]
   end subroutine

   ! F and its first two derivatives, T and its first three, at the distance x (sine sx, cosine
   ! cx) from a pole: mc its numerator constant, s*bb = b, y = y(pole)+2*bb*sin(x/2)**2.
   pure subroutine pole_jet(mc,s,bb,x,sx,cx,y,f,tt)
   real(dp),intent(in)::mc,s,bb,x,sx,cx,y
   real(dp),intent(out)::f(0:2),tt(0:3)
   real(dp)::is,f3,y1,y2,q,iq,q1,q2,q3,g,g1,g2,g3
   is=1/sx
   f(0)=(mc+s*(x-sx*cx))*rsqrt2*(is*is*is)
   f(1)=(s*sqrt2-3*cx*f(0))*is;f(2)=(3*sx*f(0)-4*cx*f(1))*is;f3=(3*cx*f(0)+7*sx*f(1)-5*cx*f(2))*is
   y1=bb*sx;y2=bb*cx;q=sqrt(y);iq=1/q;q1=.5_dp*y1*iq;q2=(.5_dp*y2-q1*q1)*iq;q3=-(.5_dp*y1+3*q1*q2)*iq
   g=y*f(0)+s*bb*rsqrt2;g1=y1*f(0)+y*f(1);g2=y2*f(0)+2*y1*f(1)+y*f(2);g3=-y1*f(0)+3*(y2*f(1)+y1*f(2))+y*f3
   tt=[q*g,q1*g+q*g1,(q2*g+2*q1*g1)+q*g2,(q3*g+3*q2*g1)+(3*q1*g2+q*g3)]
   end subroutine

   ! ========================================================================================
   ! 4. TRANSFERS THAT END ALMOST WHERE THEY STARTED (one case)
   !
   ! Transfers that end almost where they started (k2 <= st_qk0**4: a chord under 1.4% of R).
   ! x is measured from the pole whose y = k2 (v = 0 short way, pi long way), where n = m or
   ! m+1 half turns have passed; s = +1 short way, -1 long way:
   !   y = k2+2*bb*sin(x/2)**2, T = sqrt(y)*(y*(n*pi+s*(x-sin x cos x))/(sqrt2*sin(x)**3)+s*bb/sqrt2).
   ! ========================================================================================

   ! Nearly closed: st and rt(1:3) as near_minimum's; st=2: rt(4) is a starter for the root within
   ! max_offset of it, rt(5) the distance to the next singularity. The minimum comes from a rectangle about
   ! closed_minimum, the root from a closed-form starter (within 0.1 rb) that one rectangle of
   ! half-width rb/4 brings within 3e-4 rb; the caller's rectangle of half-width rb/512 follows.
   pure subroutine nearly_closed(t,b,k2,m,br,st,rt)
   real(dp),value::t,b,k2
   integer,value::m,br
   integer,intent(out)::st
   real(dp),intent(out)::rt(5)
   real(dp)::x,rb,bb,s,mc,xs,h,e,d,z,xk,sh,tj(0:3),f(0:2),ef(2),ed(2),es(2)
   integer::k,n
   bb=abs(b);s=sign(1._dp,b);n=m+merge(0,1,b>0);mc=n*pi
   if(m>0)then
    x=closed_minimum(k2,n,s)
    call near_minimum(t,b,k2,m,br,merge(x,pi-x,b>0),1._dp/32,st,rt,tj)
    if(st/=2)return
    xs=rt(4)
    x=closed_root(t,bb,k2,n,s,br,xs,tj);d=abs(x-xs);rb=min(x,d*(2-d/max(x,xs)),pi-x)
   else
    st=2;x=long_d(t/(bb*sqrt(bb)),sqrt(2*k2/bb));rb=min(x,pi-x)
   endif
   h=.25_dp*rb
   do k=1,2
    xk=x+(2*k-3)*h;sh=sin(xk/2);call pole_jet(mc,s,bb,xk,sin(xk),cos(xk),k2+2*bb*sh*sh,f,tj)
    e=1/(tj(0)-t);d=h*tj(1)*e;ef(k)=e;ed(k)=-d*e;es(k)=(2*d*d-h*h*tj(2)*e)*e
   enddo
   z=rectangle_root(ef(1),ef(2),ed(1),ed(2),es(1),es(2));x=x+z*h;rb=min(x,pi-x)
   if(m>0)then
    d=abs(x-xs);rb=min(rb,d*(2-d/max(x,xs)))
   endif
   rt=[1._dp,0._dp,1._dp,x,rb]
   end subroutine

   ! The minimum of T where it balances the pole's terms, X**4+s*a*X**3 = 8, x = sqrt(k)*X,
   ! k = sqrt(k2), a = 8/(3*pi*n*sqrt(k)), by Ferrari's resolvent; within 0.5% (long way with
   ! three fitted terms).
   pure real(dp) function closed_minimum(k2,n,s) result(x)
   real(dp),intent(in)::k2,s
   integer,intent(in)::n
   real(dp)::a,g,w,q,z,h
   q=sqrt(sqrt(k2));a=8/(3*pi*n*q)
   w=a*a/512;g=cbrt_c(.5_dp*w+sqrt(.25_dp*w*w+(1._dp/24)**3))
   z=w/(g*g+1._dp/24+(1._dp/576)/(g*g));w=.5_dp*sqrt(2*z);h=a*w/(16*z);g=sqrt(h-.5_dp*z)
   if(s>0)then
    x=q/(w+g)
   else
    x=8*q*((g+w)*(h+z));w=a*(x/q)**3;w=w/(8+w)
    x=x*(1+x*x*(.0434_dp+w*(-.9907_dp+w*1.4157_dp)))
   endif
   end function

   ! A starter for the root from the minimum xs and tj, T and its first three derivatives there.
   pure real(dp) function closed_root(t,bb,k2,n,s,br,xs,tj) result(x0)
   real(dp),intent(in)::t,bb,k2,s,xs,tj(0:3)
   integer,intent(in)::n,br
   real(dp),parameter::near=.35_dp
   real(dp)::s0,b15,mm,am,tm,pt,ut,sg,dl,u,cu,ch,x1,x2,t2z,t3z,zs,z0,kk,e2,af,q,rr,al,be,dh,cc,mc,db,em,w,kap,el
   s0=sqrt(k2/(2*bb));b15=bb*sqrt(bb);mm=n*pi;am=mm*b15/4;tm=tj(0);z0=0;x0=0
   pt=tm/t;ut=cbrt_c(pt);sg=s*br*sqrt((1-pt)/(1+ut+ut*ut));dl=(t-tm)/abs(tm-am);u=sin(xs/2);cu=cos(xs/2);zs=asinh(u/s0)
   if(dl<merge(.003_dp,.1_dp,s>0).or.abs(sg)*sqrt(6*tm/tj(2))<near*xs)then
    ch=sqrt(1+(u/s0)**2);x1=2*s0*ch/cu;x2=2*u/cu+s0*ch*u/(cu*cu)*x1
    t2z=tj(2)*x1*x1;t3z=(tj(3)*x1*x1+3*tj(2)*x2)*x1
    kk=sqrt(6*tm/t2z);z0=zs+kk*sg*(1-t3z*kk*sg/(6*t2z))
   elseif(s>0)then
    if(sg<0)then
     e2=exp(-2*zs);af=tm/(1+18*e2);z0=zs-log(depressed_max(-(t-af)/(6*af*e2),2._dp))
     if(z0<2.5_dp)then
      q=u/s0;rr=tanh(zs);al=tm*rr**3/(1+3/q**2);be=3*al/(rr*rr*q**3)
      z0=atanh(cbrt_c(al/t));z0=atanh(cbrt_c(al/(t-be*cosh(z0))))
     endif
    else
     x0=body_x((t-am)/am,1/mm)
     if(pi-x0>=8*xs)then
      q=cu;rr=mm+xs+sin(xs)
      if(x0>1.001_dp*xs)then
       al=(t-b15*rr/(4*q**3))/(x0-xs)
      else
       al=b15*(4*q**3+3*rr*u)/(8*q**4)
      endif
      dh=1.5_dp+(t-tm)/(al*xs);x0=xs*(depressed_max(-dh*dh/3,.5_dp-2*dh**3/27)+dh/3)
     endif
    endif
   else
    cc=6*am*s0*s0;mc=min(6*cc/(xs**4*tj(2)),1._dp);dh=(t-tm)/(tj(2)*xs*xs/2)
    if(sg<0)then
     if(t>am)z0=atanh(cbrt_c(am/t))
     if(z0>0.and.z0<2.5_dp)then
      continue
     elseif(mc>=.15_dp.or.(mc>=.05_dp.and.dl<1))then
      z0=0;x0=xs*g_root(mc,dh,.false.)
     elseif(t>am)then
      z0=0;x0=cubic_pos(2*(t-am)/b15,2*cc/b15)
     else
      call body_min(1/mm,db,em);w=min(max((t-tm)/(am*em)+1,0._dp),1._dp);al=-am*em*(1+sqrt(1-w))/db
      x0=cubic_pos((t-am)/al,cc/al)
     endif
    else
     if(mc>=.1_dp)x0=xs*g_root(mc,dh,.true.)
     if(.not.(x0>0.and.x0<1.5_dp*xs))then
      kap=tm-b15*(mm-xs-sin(xs))/(4*cu**3)-cc/xs**2
      x1=body_x((t-kap-am)/am,-1/mm);x0=body_x((t-kap-am-cc/xs**2)/am,-1/mm)
      rr=cc/x1**2;el=cc/x0**2-cc/xs**2
      if(rr>el)x0=x0-(x1-x0)*el/(rr-el)
     endif
    endif
   endif
   if(z0>0)x0=2*asin(min(s0*sinh(z0),1._dp))
   end function

   ! Long-way elliptic root as d=pi-v toward tau -> -1, th=t/|b|**1.5,
   ! eta**2=2*yend/|b|, within 6.4% of min(v,d). With dl=th-pi/4 (the plateau
   ! pi/4): the pole layer (pi/4)((1+eta**2/d**2)**1.5-1)=dl when that gives
   ! d<2*eta; else the transition d**3/2+dl*d**2=3*pi*eta**2/8 (linear body,
   ! linearized layer) when that gives d<0.1; else the body limit, a
   ! polynomial fit on each half of u (bb, within 2.4e-5).
   pure real(dp) function long_d(th,eta) result(d)
      real(dp),intent(in)::th,eta
      real(dp)::dl,x,u,h,z
      integer::j
      dl=th-pi/4
      if(dl>0)then
         x=4*dl/pi
         if(x<1e-3_dp)then
            x=x*(2._dp/3-x*(1._dp/9-x*(4._dp/81)))     ! (1+x)**(2/3)-1
         else
            x=exp(log1p_c(x)*(2._dp/3))-1
         endif
         d=eta/sqrt(x)
         if(d<2*eta)return
      endif
      d=cubic_pos(2*dl,.75_dp*pi*eta*eta)
      if(d<.1_dp)return
      u=min(max((th-1._dp/3)/(pi/4-1._dp/3),0._dp),1._dp)
      if(u<=.5_dp)then
         z=4*u-1;h=bb(bb_n,1)
         do j=bb_n-1,1,-1
            h=h*z+bb(j,1)
         enddo
         d=pi-sqrt(max(h*u,0._dp))
      else
         z=4*u-3;h=bb(bb_n,2)
         do j=bb_n-1,1,-1
            h=h*z+bb(j,2)
         enddo
         d=h*(1-u)
      endif
   end function

   ! Body limit Q(x) = (1+mu*(x+sin x))/cos(x/2)**3 = 1+e, x = v (short way,
   ! mu = 1/M) or pi-v (long way, mu = -1/M, side x > x_b of the minimum), from
   ! the bt tables (gen_starters.py): x/xq or (x-x_b)/(xq-x_b) below pi/2,
   ! cos(x/2)/c0, c0 = Q**(-1/3), above; within 3e-4 of min(x-x_b, pi-x).
   pure real(dp) function body_x(e,mu) result(x)
      real(dp),intent(in)::e,mu
      real(dp),parameter::mu_s=1/pi,mu_l=1/(2*pi)
      real(dp)::qh,a,db,em,q,qn,r,wt(4),ws(4),u
      integer::i,j,h,k
      qh=2*sqrt2*(1+mu*(pi/2+1))
      if(1+e>qh)then
         q=1/cbrt_c(1+e);a=(mu+mu_l)*((bt_nm-1)/(mu_s+mu_l));u=q*cbrt_c(qh)*(bt_na-1)
         call stencil(a,u,i,j,ws,wt)
         r=0
         do k=1,4
            r=r+ws(k)*(wt(1)*bt_b(i+1,j+k)+wt(2)*bt_b(i+2,j+k)+wt(3)*bt_b(i+3,j+k)+wt(4)*bt_b(i+4,j+k))
         enddo
         x=pi-2*asin(min(q*r,1._dp));return
      endif
      if(mu>=0)then
         q=2*e/(2*mu+sqrt(4*mu*mu+1.5_dp*e));qn=2*(qh-1)/(2*mu+sqrt(4*mu*mu+1.5_dp*(qh-1)))
         a=mu/mu_s;h=1;db=0
      else
         a=-mu;call body_min(a,db,em);a=a/mu_l;h=2
         q=sqrt(max(e-em,0._dp)*(8._dp/3));qn=sqrt((qh-1-em)*(8._dp/3))
      endif
      call stencil(a*(bt_nm-1),q/qn*(bt_na-1),i,j,ws,wt)
      r=0
      do k=1,4
         r=r+ws(k)*(wt(1)*bt_a(i+1,j+k,h)+wt(2)*bt_a(i+2,j+k,h)+wt(3)*bt_a(i+3,j+k,h)+wt(4)*bt_a(i+4,j+k,h))
      enddo
      x=db+q*r
   contains
      pure subroutine stencil(a,u,i,j,ws,wt)
         real(dp),intent(in)::a,u
         integer,intent(out)::i,j
         real(dp),intent(out)::ws(4),wt(4)
         j=min(max(int(a)-1,0),bt_nm-4);call lagrange4(a-j,ws)
         i=min(max(int(u)-1,0),bt_na-4);call lagrange4(u-i,wt)
      end subroutine
   end function

   ! Long-way body minimum for a = 1/M: x_b = (8a/3)(1 + a**2 poly(a**2)) (2e-8)
   ! and em = Q(x_b) - 1 < 0, cancellation-free (stationary, so exact to 1e-16).
   pure subroutine body_min(a,db,em)
      real(dp),intent(in)::a
      real(dp),intent(out)::db,em
      real(dp)::c,a2
      a2=a*a
      db=8*a/3*(1+a2*((((bt_db(1)*a2+bt_db(2))*a2+bt_db(3))*a2+bt_db(4))*a2+bt_db(5)))
      c=cos(db/2);em=(2*sin(db/4)**2*(1+c+c*c)-a*(db+sin(db)))/c**3
   end subroutine

   ! Roots of the fold model g(x) = (x-1)**2*(a2+2c/x+c/x**2) = dh (c = mc/3,
   ! a2 = 1-mc): in w = 1/x the quartic c*w**4+(a2-3c-dh)*w**2+2(c-a2)*w+a2 = 0
   ! is depressed, and Ferrari's resolvent puts both roots on w**2-s*w+k = 0:
   ! left root 1/w+, right root w+/k.
   pure real(dp) function g_root(mc,dh,right) result(x)
      real(dp),intent(in)::mc,dh
      logical,intent(in)::right
      real(dp)::c,a2,p,q,r,bb,y,s,k,w
      c=mc/3;a2=1-mc;p=(a2-3*c-dh)/c;q=2*(c-a2)/c;r=a2/c
      bb=(p*p-4*r)/4
      y=depressed_max(bb-p*p/3,2*p**3/27-p*bb/3-q*q/8)-p/3
      s=sqrt(2*y);k=p/2+y+q/(2*s)
      w=s/2+sqrt(max(s*s/4-k,0._dp))
      x=merge(w/k,1/w,right)
   end function

   ! Positive root of d**3 + e*d**2 = f (f > 0), cancellation-free: with
   ! d = f**(1/3)*X, X**3 + chi*X**2 = 1; for chi > 0 X = 1/W, W the largest
   ! root of W**3 - chi*W - 1 = 0, else X - chi/3 the largest root of the
   ! depressed cubic.
   pure real(dp) function cubic_pos(e,f) result(d)
      real(dp),intent(in)::e,f
      real(dp)::s,chi
      s=cbrt_c(f);chi=e/s
      if(chi>0)then
         d=s/depressed_max(-chi,-1._dp)
      elseif(chi<0)then
         d=s*(depressed_max(-chi*chi/3,2*chi**3/27-1)-chi/3)
      else
         d=s
      endif
   end function

   ! Largest real root of y**3+p*y+q=0 for p<0, in the trigonometric or
   ! hyperbolic form (cancellation-free).
   pure real(dp) function depressed_max(p,q) result(y)
      real(dp),intent(in)::p,q
      real(dp)::m,c
      m=sqrt(-p/3);c=-q/(2*m**3)
      if(abs(c)<=1)then
         y=2*m*cos(acos(c)/3)
      else
         y=sign(2*m*cosh(log(abs(c)+sqrt(c*c-1))/3),c)
      endif
   end function

   ! Cubic Lagrange weights on the nodes 0,1,2,3 at p.
   pure subroutine lagrange4(p,w)
      real(dp),intent(in)::p
      real(dp),intent(out)::w(4)
      real(dp)::p0,p1,p2,p3
      p0=p;p1=p-1;p2=p-2;p3=p-3
      w(1)=-(1._dp/6)*(p1*p2)*p3;w(2)=.5_dp*(p0*p2)*p3
      w(3)=-.5_dp*(p0*p1)*p3;w(4)=(1._dp/6)*(p0*p1)*p2
   end subroutine

   ! ========================================================================================
   ! 5. BATCHES: THE INTERFACE AND THE THREADS
   ! ========================================================================================

   ! The batch path: excali_one's arguments per case, in blocks of nb
   ! (batch_block): solve_block takes most cases as vectorized loops, excali_one
   ! the rest one by one. Agrees with excali_one to rounding.
   subroutine excali_batch(n,r1,r2,tof,direction,v1,v2,status,half,nrev,branch,rtmu)
   integer,intent(in)   :: n
   real(dp),intent(in)  :: r1(3,n),r2(3,n),tof(n)
   integer,intent(in)   :: direction(n),nrev(n),branch(n)
   real(dp),intent(out) :: v1(3,n),v2(3,n)
   integer,intent(out)  :: status(n),half(n)
   real(dp),intent(in),optional :: rtmu
   call run_batch(n,r1,r2,tof,direction,v1,v2,status,half,nrev,branch,rtmu)
   end subroutine excali_batch

   ! excali_batch with jac(6,7,n) as excali_solve_jacobian's: derivatives with respect to
   ! (r1, r2, tof), mu held fixed, NaN unless status is 0. v1, v2, status and half are
   ! excali_batch's bit for bit.
   subroutine excali_batch_jacobian(n,r1,r2,tof,direction,v1,v2,jac,status,half,nrev,branch,rtmu)
   integer,intent(in)   :: n
   real(dp),intent(in)  :: r1(3,n),r2(3,n),tof(n)
   integer,intent(in)   :: direction(n),nrev(n),branch(n)
   real(dp),intent(out) :: v1(3,n),v2(3,n),jac(6,7,n)
   integer,intent(out)  :: status(n),half(n)
   real(dp),intent(in),optional :: rtmu
   call run_batch(n,r1,r2,tof,direction,v1,v2,status,half,nrev,branch,rtmu,jac)
   end subroutine excali_batch_jacobian

   subroutine run_batch(n,r1,r2,tof,direction,v1,v2,status,half,nrev,branch,rtmu,jac)
   integer,intent(in)   :: n
   real(dp),intent(in)  :: r1(3,n),r2(3,n),tof(n)
   integer,intent(in)   :: direction(n),nrev(n),branch(n)
   real(dp),intent(out) :: v1(3,n),v2(3,n)
   integer,intent(out)  :: status(n),half(n)
   ! sqrt(mu) (excali_batch_mu in excali_c.f90): each block multiplies its times
   ! by it, and its solved velocities afterwards, inside the threaded loop.
   real(dp),intent(in),optional :: rtmu
   real(dp),intent(out),optional :: jac(6,7,n)
   real(dp) :: s
   integer :: i0
   logical :: team
   !$ integer :: p,chunk
   !$ real(dp) :: gain
   if(n==1.and..not.present(rtmu).and..not.present(jac))then
      ! One case: the straight-line path (no block arrays), about 20% faster.
      call excali_one(r1(:,1),r2(:,1),tof(1),direction(1),v1(:,1),v2(:,1),status(1),half(1),nrev(1),branch(1))
      return
   endif
   s=1
   if(present(rtmu))s=rtmu
   ! Blocks run in parallel under OpenMP, dynamically scheduled (case costs
   ! differ by 10x), where that pays: a region of the whole team costs 2 to
   ! 80 us (system and thread count; region_cost measures it). p threads save
   ! all but the busiest one's cases, max(n/p, nb) of them. 15 ns a case is a
   ! low figure that matches the measured break-even sizes, region_cost's
   ! empty regions costing about half a real one (docs/HISTORY.md). A saving
   ! above 25 us always takes the team: some systems measure far too high a cost.
   if(n==1)then
      if(present(jac))then
         block
            real(dp)::root(3,1)
            call excali_one(r1(:,1),r2(:,1),tof(1)*s,direction(1),v1(:,1),v2(:,1),status(1),half(1),nrev(1),branch(1),root=root(:,1))
            call block_jacobian(1,1,[tof(1)*s],root)
         end block
      else
         call excali_one(r1(:,1),r2(:,1),tof(1)*s,direction(1),v1(:,1),v2(:,1),status(1),half(1),nrev(1),branch(1))
      endif
      call scale_back(1,1)
      return
   endif
   team=.false.
   !$ chunk=1
   !$ if(n>2*nb)then
   !$    if(omp_get_max_threads()>1.and..not.omp_in_parallel())then
   !$       p=max(1,min(omp_get_max_threads(),omp_get_num_procs()))
   !$       gain=(n-max(n/p,nb))*15e-9_dp;team=gain>25e-6_dp
   !$       if(.not.team)team=gain>region_cost(omp_get_max_threads())
   !$       chunk=max(1,min(8,n/(16*nb*p)))         ! blocks a thread takes at a time
   !$    endif
   !$ endif
   if(team)then
      !$omp parallel do schedule(dynamic,chunk)
      do i0=1,n,nb
         call batch_block(i0)
      enddo
      !$omp end parallel do
   else
      ! Its own loop: a region held to one thread still costs 200-300 ns.
      do i0=1,n,nb
         call batch_block(i0)
      enddo
   endif

   contains
   ! One block: solve_block, then excali_one on the cases it leaves.
   subroutine batch_block(i0)
      integer,intent(in)::i0
      integer::nc,j
      real(dp)::tb(nb)
      nc=min(nb,n-i0+1)
      tb(1:nc)=tof(i0:i0+nc-1)*s
      if(present(jac))then
         block
            real(dp)::root(3,nb)
            call solve_block(nc,r1(1,i0),r2(1,i0),tb,direction(i0),v1(1,i0),v2(1,i0),status(i0),half(i0),nrev(i0),branch(i0),root)
            do j=i0,i0+nc-1
               if(status(j)/=0.and.status(j)/=5) call excali_one(r1(:,j),r2(:,j),tb(j-i0+1),direction(j),v1(:,j),v2(:,j), &
                  status(j),half(j),nrev(j),branch(j),root=root(:,j-i0+1))
            enddo
            call block_jacobian(i0,nc,tb,root)
         end block
      else
         call solve_block(nc,r1(1,i0),r2(1,i0),tb,direction(i0),v1(1,i0),v2(1,i0),status(i0),half(i0),nrev(i0),branch(i0))
         do j=i0,i0+nc-1
            if(status(j)/=0.and.status(j)/=5) &
               call excali_one(r1(:,j),r2(:,j),tb(j-i0+1),direction(j),v1(:,j),v2(:,j),status(j),half(j),nrev(j),branch(j))
         enddo
      endif
      call scale_back(i0,i0+nc-1)
   end subroutine
   ! Derivatives of a solved block, before its velocities are rescaled: in the caller's
   ! units d/dr carries sqrt(mu) and d/dtof carries mu.
   subroutine block_jacobian(i0,nc,tb,root)
      integer,intent(in)::i0,nc
      real(dp),intent(in)::tb(nc),root(3,nc)
      integer::j,k
      do k=1,nc
         j=i0+k-1
         call case_jacobian(r1(:,j),r2(:,j),tb(k),direction(j),nrev(j),root(:,k),v1(:,j),v2(:,j),status(j),jac(:,:,j))
         if(s==1)cycle
         jac(:,1:6,j)=jac(:,1:6,j)*s;jac(:,7,j)=jac(:,7,j)*(s*s)
      enddo
   end subroutine
   subroutine scale_back(i0,i1)
      integer,intent(in)::i0,i1
      integer::j
      if(s==1)return
      do j=i0,i1
         if(status(j)==0.or.status(j)==1)then
            v1(:,j)=v1(:,j)*s;v2(:,j)=v2(:,j)*s
         endif
      enddo
   end subroutine
   end subroutine run_batch

   ! Seconds to enter and leave a parallel region of the full team of p
   ! threads, measured once per team size: the second smallest of 19 regions,
   ! after one that creates the threads. The first regions of new threads, and
   ! those of a loaded moment, can take 100 times as long as later ones, and
   ! the value is kept. Calls at once can only measure it twice.
   !$ real(dp) function region_cost(p) result(cost)
   !$    integer,intent(in)::p
   !$    real(dp),save::saved(64)=-1
   !$    real(dp)::t,t0,low
   !$    integer::i,j,q,done(64)
   !$    q=min(p,64)
   !$omp atomic read
   !$    cost=saved(q)
   !$    if(cost>=0)return
   !$    low=huge(low);cost=huge(cost)                    ! smallest, second
   !$    do j=1,20
   !$       t0=omp_get_wtime()
   !$omp parallel do schedule(dynamic)
   !$       do i=1,q
   !$          done(i)=i
   !$       enddo
   !$omp end parallel do
   !$       t=omp_get_wtime()-t0
   !$       if(j==1)cycle
   !$       cost=max(low,min(cost,t));low=min(low,t)
   !$    enddo
   !$omp atomic write
   !$    saved(q)=cost
   !$ end function

   ! ========================================================================================
   ! 6. BATCHES: THE METHOD, FOR A BLOCK OF CASES
   !
   ! solve_case's method as vectorized loops over blocks of nb cases.
   ! Change both together: section 8 has the formulas they share. The others (the
   ! sine and cosine series, F and its derivatives, G, 1/(T-t) at an end, the value
   ! at the root) are written in both, because sharing them made one of the two
   ! slower or changed last digits (docs/HISTORY.md, 2026-12-30).
   ! st: 0 solved; 5 clearly below the minimum time (s4 < s4_none, NaN velocities);
   ! -9 left to excali_one (k < st_qk0**2 on the high side, near the fold
   ! sigma < st_qs0**2 or just below it, collinear, extreme units, invalid
   ! input, or a root farther than max_offset from the centre, about the
   ! rectangle's half-width).
   !
   ! Vectorizing under trapping math: a merge selects only stored values, so
   ! candidates are computed in one loop and selected in the next; or a test is
   ! stored as a 0/1 factor (one comparison each) and used in the next loop.
   ! ========================================================================================

   subroutine solve_block(n,r1,r2,tof,dir,v1,v2,st,hf,nr,br,root)
   integer,intent(in)::n,dir(n),nr(n),br(n)
   real(dp),intent(in)::r1(3,n),r2(3,n),tof(n)
   real(dp),intent(out)::v1(3,n),v2(3,n)
   integer,intent(out)::st(n),hf(n)
   real(dp),intent(out),optional::root(3,n)                     ! as solve_case's, where st = 0
   real(dp),dimension(nb)::ds,ir1,ir2,cx,cy,cz,cc,pp,qq,a2,b2,as,sg,dr,rr,isr,tn,bn,k2,sd,nn,e1x,e1y,e1z,e2x,e2y,e2z,wsel,c1,c2,dxx,dyy,dzz,fgw,wz1,wz2,rn1,rn2,mbn,mbr,mcm,mvs,p2v,p1,p2,ga1,ga2,ga3,gb1,gb2,gb3
   real(dp),dimension(nb)::u1,u2,hw,u,cv,sv2,x1a,x1b,x2a,x2b,k1,kk2
   real(dp),dimension(nb)::b,a,t,x,y0,mc,sgn,rb,iy,co,s22,dd,cf,yc,tc,kc,mu,pm
   integer,dimension(nb)::il,im,ih,ia
   integer(int64)::ix,ie
   integer::nl,na,nm,nh,i,j,l,k,h,ii
   real(dp),dimension(nb,2)::ef,ed,es,ga,gb,gc
   real(dp)::n1,n2,d,dx,dy,dz,ex,ey,ez,p,q,r,z,w,y,sh,ch,sn,cn,f,f1,f2,f3,y1,y2,g,g1,g2,g3,e,is,iq,q1,q2,cs,sig,span,hl,i1,d1,c(3)
   real(real32)::m1,wa(4,nb),wb(4,nb),r4(4,nb),r5(4,nb)
   integer::ka(nb),kb(nb)
   ! 1. Geometry: r1 x r2 from r2 without its part along r1; A**2 = N+D and
   !    N-D without cancellation; k2 = 1-|b| = c**2/(R*(R+sqrt2*A)).
   do i=1,n
    ds(i)=dir(i)
    n1=sqrt(r1(1,i)*r1(1,i)+r1(2,i)*r1(2,i)+r1(3,i)*r1(3,i));n2=sqrt(r2(1,i)*r2(1,i)+r2(2,i)*r2(2,i)+r2(3,i)*r2(3,i))
    d=r1(1,i)*r2(1,i)+r1(2,i)*r2(2,i)+r1(3,i)*r2(3,i)
    dx=r2(1,i)-r1(1,i);dy=r2(2,i)-r1(2,i);dz=r2(3,i)-r1(3,i)
    p=d/(n1*n1);ex=r2(1,i)-p*r1(1,i);ey=r2(2,i)-p*r1(2,i);ez=r2(3,i)-p*r1(3,i)
    cx(i)=r1(2,i)*ez-r1(3,i)*ey;cy(i)=r1(3,i)*ex-r1(1,i)*ez;cz(i)=r1(1,i)*ey-r1(2,i)*ex
    cc(i)=cx(i)*cx(i)+cy(i)*cy(i)+cz(i)*cz(i)
    e1x(i)=ex;e1y(i)=ey;e1z(i)=ez
    q=d/(n2*n2);e2x(i)=q*r2(1,i)-r1(1,i);e2y(i)=q*r2(2,i)-r1(2,i);e2z(i)=q*r2(3,i)-r1(3,i)
    nn(i)=n1*n2;pp(i)=nn(i)+abs(d);qq(i)=cc(i)/pp(i);sg(i)=d
    rr(i)=n1+n2;dxx(i)=dx;dyy(i)=dy;dzz(i)=dz;sd(i)=dx*dx+dy*dy+dz*dz
    dr(i)=(dx*(r1(1,i)+r2(1,i))+dy*(r1(2,i)+r2(2,i))+dz*(r1(3,i)+r2(3,i)))
    ir1(i)=1/n1;ir2(i)=1/n2;rn1(i)=n1;rn2(i)=n2
   enddo
   k=0                                                         ! listed without a branch
   do i=1,n
    il(k+1)=i;k=k+merge(1,0,cc(i)<.003_dp*(nn(i)*nn(i)))
   enddo
   do l=1,k                                                    ! within 3 degrees of 0 or 180
    i=il(l);c=small_cross(r1(:,i),r2(:,i),sg(i)/(rn1(i)*rn1(i)))
    cx(i)=c(1);cy(i)=c(2);cz(i)=c(3);cc(i)=c(1)*c(1)+c(2)*c(2)+c(3)*c(3);qq(i)=cc(i)/pp(i)
   enddo
   do i=1,n
    a2(i)=merge(pp(i),qq(i),sg(i)>=0);b2(i)=merge(qq(i),pp(i),sg(i)>=0)
   enddo
   do i=1,n
    r=sqrt(a2(i));p=sqrt2*r;q=rr(i)+p;z=sqrt(rr(i))
    as(i)=ds(i)*r;bn(i)=ds(i)*p/rr(i);k2(i)=sd(i)/(rr(i)*q)
    isr(i)=z;tn(i)=tof(i)/(rr(i)*z);dr(i)=dr(i)/rr(i)
   enddo
   ! 2. Lists: low side (v < pi/2, parabola, hyperbolas), high side, multi-rev
   do i=1,n                                                   ! every test as a 0/1 factor
    z=nr(i);w=br(i);p=nn(i)*nn(i)
    x(i)=merge(1._dp,0._dp,rr(i)>1e-50_dp);y0(i)=merge(1._dp,0._dp,rr(i)<1e50_dp);mc(i)=merge(1._dp,0._dp,tn(i)>1e-30_dp)
    yc(i)=merge(1._dp,0._dp,tn(i)<1e30_dp);co(i)=merge(1._dp,0._dp,cc(i)>6e-29_dp*p);s22(i)=merge(1._dp,0._dp,ds(i)*ds(i)==1)
    cf(i)=merge(1._dp,0._dp,k2(i)>st_qk0**4);dd(i)=merge(1._dp,0._dp,tn(i)<pi/(2*sqrt2)+bn(i)*rsqrt2)
    rb(i)=merge(1._dp,0._dp,z==0);iy(i)=merge(1._dp,0._dp,w*w==1);hw(i)=merge(1._dp,0._dp,cc(i)<1e-8_dp*p)
    u(i)=1;cv(i)=0;sv2(i)=1;fgw(i)=0
   enddo
   do i=1,n
    kc(i)=merge(1._dp,0._dp,nr(i)>0)
   enddo
   do i=1,n                                                   ! 1 low, 2 high, 3 multi-rev, 0 not taken here
    u1(i)=((x(i)*y0(i))*(mc(i)*yc(i)))*(co(i)*s22(i))*(rb(i)*(dd(i)+2*((1-dd(i))*cf(i)))+3*((kc(i)*iy(i))*cf(i)));u2(i)=hw(i)
   enddo
   nl=0;na=0;nm=0
   do i=1,n
    k=int(u1(i));st(i)=-9;hf(i)=min(k,1)*int(u2(i))
    il(nl+1)=i;ia(na+1)=i;im(nm+1)=i
    nl=nl+merge(1,0,k==1);na=na+merge(1,0,k==2);nm=nm+merge(1,0,k==3)
   enddo
   ! 3. Low side: C = cos v (cosh w) by a closed form exact at y = 0 times a table
   if(nl>0)then
   do l=1,nl
    i=il(l);b(l)=bn(i);t(l)=tn(i);kc(l)=k2(i);x(l)=2-k2(i)
   enddo
   do l=1,nl
    y0(l)=merge(kc(l),x(l),b(l)>0)
   enddo
   do l=1,nl
    q=sqrt(b(l)*b(l)+8*t(l)*t(l));x(l)=q-b(l);yc(l)=b(l)+q;rb(l)=4*t(l)*t(l)
    tc(l)=sqrt(t(l)/(pi/(2*sqrt2)+b(l)*rsqrt2))*((st_nlow-1)/st_ex);kc(l)=kc(l)*(st_nlow-1)
   enddo
   do l=1,nl
    cf(l)=merge(2._dp,x(l),b(l)>0);yc(l)=merge(yc(l),rb(l),b(l)>0)
   enddo
   do l=1,nl
    cf(l)=cf(l)/yc(l);yc(l)=1-b(l)*cf(l)
   enddo
   do l=1,nl
    yc(l)=merge(yc(l),1._dp,b(l)>0)
   enddo
   call grid_cell(nl,kc,st_nlow,ka,wa);call grid_cell(nl,tc,st_nlow,kb,wb)
   do l=1,nl
    h=merge(1,2,b(l)>0)
    call cell_rows(st_low(kb(l)+1,ka(l)+1,h),wa(1,l),r4(1,l))
   enddo
   call row_sums(nl,wb,r4,tc)
   nh=0;k=0                                                ! split (branch-free): |G| moderate / w > ~1
   do l=1,nl
    z=cf(l)*(1+tc(l)*yc(l));i=il(l);p=b(l);q=t(l);r=y0(l);h=merge(1,0,z>1.6_dp)
    x1a(nh+1)=z;x1b(nh+1)=p;x2a(nh+1)=q;ih(nh+1)=i
    x(k+1)=1-z;b(k+1)=p;t(k+1)=q;y0(k+1)=r;il(k+1)=i
    nh=nh+h;k=k+1-h
   enddo
   nl=k
   do l=1,nl                                                  ! half-width: rect_width times the singularity distance
    a(l)=b(l)*rsqrt2;y=y0(l)+b(l)*x(l);rb(l)=min(2-x(l),y/abs(b(l)));hw(l)=rect_width*rb(l)
   enddo
   do k=1,2
   do l=1,nl
    hl=(2*k-3)*hw(l);w=x(l)+hl;hl=hw(l)
    p=w/(st_ga-w);z=p*p;q=z*z;r=q*q
    f=(((st_f0(0)+p*st_f0(1))+z*(st_f0(2)+p*st_f0(3)))+q*((st_f0(4)+p*st_f0(5))+z*(st_f0(6)+p*st_f0(7)))) &
      +r*(((st_f0(8)+p*st_f0(9))+z*(st_f0(10)+p*st_f0(11)))+q*((st_f0(12)+p*st_f0(13))+z*(st_f0(14)+p*st_f0(15))))
    f=st_f00+p*f
    f1=(((st_f1(0)+p*st_f1(1))+z*(st_f1(2)+p*st_f1(3)))+q*((st_f1(4)+p*st_f1(5))+z*(st_f1(6)+p*st_f1(7)))) &
      +r*(((st_f1(8)+p*st_f1(9))+z*(st_f1(10)+p*st_f1(11)))+q*((st_f1(12)+p*st_f1(13))+z*st_f1(14)))
    f2=(((st_f2(0)+p*st_f2(1))+z*(st_f2(2)+p*st_f2(3)))+q*((st_f2(4)+p*st_f2(5))+z*(st_f2(6)+p*st_f2(7))))+r*((st_f2(8)+p*st_f2(9))+z*(st_f2(10)+p*st_f2(11)))
    y1=b(l);y=y0(l)+y1*w
    q=sqrt(y);iq=1/q;q1=.5_dp*y1*iq;q2=-q1*q1*iq
    g=y*f+a(l);g1=y1*f+y*f1;g2=2*y1*f1+y*f2
    ga(l,k)=g;gb(l,k)=hl*g1;gc(l,k)=hl*hl*g2
    e=q*g-t(l);i1=1/e;d1=hl*(q1*g+q*g1)*i1                    ! f = 1/(T-t) and its scaled derivatives
    ef(l,k)=i1;ed(l,k)=-d1*i1;es(l,k)=(2*d1*d1-hl*hl*(q2*g+2*q1*g1+q*g2)*i1)*i1
   enddo
   enddo
   do l=1,nl
    z=rectangle_root(ef(l,1),ef(l,2),ed(l,1),ed(l,2),es(l,1),es(l,2))
    ! y*F+a at the root from its values at both ends (quintic Hermite)
    p=.5_dp*(ga(l,2)+ga(l,1));q=.5_dp*(ga(l,2)-ga(l,1));f1=.5_dp*(gb(l,2)-gb(l,1));g1=.5_dp*(gb(l,2)+gb(l,1))-q
    f2=.5_dp*(gc(l,2)+gc(l,1));g2=.5_dp*(gc(l,2)-gc(l,1));e=z*z
    f3=(f2-f1)*.125_dp;f2=.5_dp*f1-2*f3;g3=(g2-3*g1)*.125_dp;g2=.5_dp*g1-2*g3
    g=((p-f2-f3)+e*(f2+e*f3))+z*((q-g2-g3)+e*(g2+e*g3))
    p=t(l)/g;iy(l)=p*p                                        ! sqrt(y) = t/(y*F+a) at the root
    z=z*hw(l);dd(l)=z;w=x(l)+z;co(l)=1-w;s22(l)=w*(2-w);x(l)=y0(l)+b(l)*w
   enddo
   do l=1,nl
    iy(l)=merge(iy(l),x(l),b(l)*(2*co(l)-1)>1)
    tc(l)=max(merge(1._dp,0._dp,b(l)*(2*co(l)-1)>1),merge(1._dp,0._dp,b(l)>0)*merge(1._dp,0._dp,abs(co(l)-1)<.05_dp))
   enddo
   do l=1,nl
    i=il(l)
    st(i)=merge(0,-9,abs(dd(l))<=max_offset*rb(l))
    u(i)=iy(l);cv(i)=co(l);sv2(i)=s22(l)
    fgw(i)=tc(l)
   enddo
   ! 3H. C > 1.6: y*F+a by a logarithm
   do l=1,nh
    b(l)=x1b(l);t(l)=x2a(l);u2(l)=x1a(l);y=1-b(l)*u2(l);rb(l)=min(1+u2(l),y/abs(b(l)));hw(l)=rect_width*rb(l)
   enddo
   do k=1,2
   do l=1,nh
    cs=u2(l)-(2*k-3)*hw(l)                                   ! G = 1-C increases
    r=(cs-1)*(cs+1);sh=sqrt(r);z=cs+sh;is=1/sh
    ! log(z), z > 1: exponent and mantissa in [sqrt(1/2),sqrt(2)), atanh series
    u1(l)=z;x1a(l)=cs;a(l)=sh;yc(l)=is
   enddo
   if(ieee64)then
   do l=1,nh
    ix=transfer(u1(l),0_int64)-4604544271217802189_int64;ie=shiftr(ix,52)
    x(l)=transfer(ior(ie,bits52),z)-two52;tc(l)=transfer(ix-shiftl(ie,52)+4604544271217802189_int64,z)
   enddo
   else
   do l=1,nh
    x(l)=0;tc(l)=u1(l)
    if(tc(l)>sqrt2)then
     ii=exponent(tc(l)/sqrt2);x(l)=real(ii,dp);tc(l)=scale(tc(l),-ii)
    endif
   enddo
   endif
   do l=1,nh
    z=(tc(l)-1)/(tc(l)+1);r=z*z;q=r*r;p=q*q
    w=x(l)*0.693147180369123816490_dp+(x(l)*1.90821492927058770002e-10_dp+2*z+2*z*r*(((1._dp/3+r*(1._dp/5))+q*(1._dp/7+r*(1._dp/9)))+p*(((1._dp/11+r*(1._dp/13))+q*(1._dp/15+r*(1._dp/17)))+p*(1._dp/19+r*(1._dp/21)))))
    cs=x1a(l);sh=a(l);is=yc(l);y1=b(l);y=1-y1*cs
    ! y*F+a = H/(sqrt2*sh**3) and its derivatives without cancellation, with H = sh*(C-b)-w*y,
    ! dH/dC = 2*sh+b*w and d2H/dC2 = (2*C+b)/sh. (b*F+y*dF/dC would lose figures as C grows.)
    z=is*is;p=z*is*rsqrt2;f=sh*(cs-y1)-w*y;f1=2*sh+y1*w
    g=f*p;g1=(3*cs*z*f-f1)*p;g2=((2*cs+y1)*is-3*z*(2*cs*f1+f-5*cs*cs*z*f))*p
    hl=hw(l);q=sqrt(y);iq=1/q;q1=.5_dp*y1*iq;q2=-q1*q1*iq
    ga(l,k)=g;gb(l,k)=hl*g1;gc(l,k)=hl*hl*g2
    e=q*g-t(l);i1=1/e;d1=hl*(q1*g+q*g1)*i1                    ! f = 1/(T-t) and its scaled derivatives
    ef(l,k)=i1;ed(l,k)=-d1*i1;es(l,k)=(2*d1*d1-hl*hl*(q2*g+2*q1*g1+q*g2)*i1)*i1
   enddo
   enddo
   do l=1,nh
    z=rectangle_root(ef(l,1),ef(l,2),ed(l,1),ed(l,2),es(l,1),es(l,2))
    ! y*F+a at the root from its values at both ends (quintic Hermite)
    p=.5_dp*(ga(l,2)+ga(l,1));q=.5_dp*(ga(l,2)-ga(l,1));f1=.5_dp*(gb(l,2)-gb(l,1));g1=.5_dp*(gb(l,2)+gb(l,1))-q
    f2=.5_dp*(gc(l,2)+gc(l,1));g2=.5_dp*(gc(l,2)-gc(l,1));e=z*z
    f3=(f2-f1)*.125_dp;f2=.5_dp*f1-2*f3;g3=(g2-3*g1)*.125_dp;g2=.5_dp*g1-2*g3
    g=((p-f2-f3)+e*(f2+e*f3))+z*((q-g2-g3)+e*(g2+e*g3))
    p=t(l)/g;iy(l)=p*p
    z=z*hw(l);dd(l)=z;cs=u2(l)-z;co(l)=cs;s22(l)=-(cs-1)*(cs+1);x(l)=1-b(l)*cs
   enddo
   do l=1,nh
    iy(l)=merge(iy(l),x(l),b(l)*(2*co(l)-1)>1)
    tc(l)=merge(1._dp,0._dp,b(l)*(2*co(l)-1)>1)
   enddo
   do l=1,nh
    i=ih(l)
    st(i)=merge(0,-9,abs(dd(l))<=max_offset*rb(l))
    u(i)=iy(l);cv(i)=co(l);sv2(i)=s22(l)
    fgw(i)=tc(l)
   enddo
   endif
   ! 4. High side and multiple revolutions: x = distance of v from its pole
   !    (sgn=+1: 0, -1: pi), F = (mc+sgn*(x-sin x cos x))/(sqrt2 sin(x)**3)
   do l=1,na
    i=ia(l);kc(l)=k2(i);t(l)=tn(i);b(l)=bn(i);s22(l)=k2(i);yc(l)=2-k2(i)
   enddo
   do l=1,na
    p=pi/(2*sqrt2)+b(l)*rsqrt2
    rb(l)=cbrt_start(p/t(l));tc(l)=rb(l)*((st_nhigh-1)/st_ex);kc(l)=(sqrt(sqrt(kc(l)))-st_qk0)*((st_nhigh-1)/(1-st_qk0))
   enddo
   call grid_cell(na,kc,st_nhigh,ka,wa);call grid_cell(na,tc,st_nhigh,kb,wb)
   do l=1,na
    h=merge(1,2,b(l)>0)
    call cell_rows(st_high(kb(l)+1,ka(l)+1,h),wa(1,l),r4(1,l))
   enddo
   call row_sums(na,wb,r4,x)
   do l=1,na
    x(l)=x(l)*rb(l);rb(l)=x(l);mc(l)=pi;sgn(l)=-1;y0(l)=merge(yc(l),s22(l),b(l)>0)
   enddo
   do l=1,na
    b(l)=-b(l)
   enddo
   if(nm>0)then
   do l=1,nm
    i=im(l);kc(l)=k2(i);tc(l)=tn(i);pm(l)=nr(i);mbn(l)=bn(i);mbr(l)=br(i);k1(l)=k2(i)
   enddo
   do l=1,nm
    mu(l)=1/pm(l);p=pm(l)/tc(l)
    y=cbrt_start(p);z=y*y*y;tc(l)=y*(z+2*p)/(2*z+p)
    kc(l)=(sqrt(sqrt(kc(l)))-st_qk0)*(1/(1-st_qk0))
   enddo
   do l=1,nm
    x1b(l)=kc(l)*(st_nmin-1)
   enddo
   call grid_cell(nm,x1b,st_nmin,ka,wa)
   do l=1,nm
    h=merge(1,2,mbn(l)>0);m1=real(mu(l),real32)
    call cell_poly(st_min(ka(l)+1,1,1,h),st_nmin,m1,r4(1,l));call cell_poly(st_min(ka(l)+1,1,2,h),st_nmin,m1,r5(1,l))
   enddo
   do l=1,nm
    mcm(l)=(real(wa(1,l),dp)*r4(1,l)+real(wa(2,l),dp)*r4(2,l))+(real(wa(3,l),dp)*r4(3,l)+real(wa(4,l),dp)*r4(4,l))
   enddo
   call row_sums(nm,wa,r5,mvs)
   do l=1,nm
    tc(l)=mcm(l)*tc(l);x1a(l)=1-tc(l)
   enddo
   k=0                                                        ! keep the feasible cases off the fold
   do l=1,nm
    i=im(l);st(i)=merge(5,-9,x1a(l)<s4_none.and.cc(i)>1e-26_dp*nn(i)**2)
    j=k+1;im(j)=im(l);pm(j)=pm(l);mu(j)=mu(l);mbn(j)=mbn(l);mbr(j)=mbr(l);k1(j)=k1(l);kc(j)=kc(l);tc(j)=tc(l);x1a(j)=x1a(l);mcm(j)=mcm(l);mvs(j)=mvs(l)
    k=k+merge(1,0,x1a(l)>st_qs0**4*1.0001_dp)
   enddo
   nm=k
   do l=1,nm
    x1a(l)=sqrt(x1a(l));x1b(l)=(sqrt(x1a(l))-st_qs0)*((st_nsig-1)/(1-st_qs0));kc(l)=kc(l)*(st_nk-1)
    p=.5_dp*(1+mbr(l));p1(l)=(pm(l)+p)*pi                      ! numerator constant at the branch's pole
    p2(l)=p*pi-mbr(l)*mvs(l)                                   ! |pole-v*|
    q=mbr(l)*mbn(l);x2a(l)=2-k1(l);gb1(l)=q  ! y at the pole; T/t**.. sign of b there
    z=1+p*mu(l)                                                ! (m+1)/m or 1
    y=1+(z-1)*(1._dp/3-(z-1)*(1._dp/9-(z-1)*(.0617283950617284_dp-(z-1)*.0277_dp)))
    x2b(l)=y*(y*y*y+2*z)/(2*y*y*y+z)
   enddo
   call grid_cell(nm,kc,st_nk,ka,wa);call grid_cell(nm,x1b,st_nsig,kb,wb)
   do l=1,nm
    h=merge(1,3,mbn(l)>0)+merge(1,0,mbr(l)>0)
    k=ka(l);j=kb(l);m1=real(mu(l),real32)
    do ii=1,4                                        ! written out: gfortran vectorizes this form only
     r4(ii,l)=wa(1,l)*(st_mrev(j+ii,1,k+1,h)+m1*(st_mrev(j+ii,2,k+1,h)+m1*(st_mrev(j+ii,3,k+1,h)+m1*(st_mrev(j+ii,4,k+1,h)+m1*st_mrev(j+ii,5,k+1,h))))) &
      +wa(2,l)*(st_mrev(j+ii,1,k+2,h)+m1*(st_mrev(j+ii,2,k+2,h)+m1*(st_mrev(j+ii,3,k+2,h)+m1*(st_mrev(j+ii,4,k+2,h)+m1*st_mrev(j+ii,5,k+2,h))))) &
      +wa(3,l)*(st_mrev(j+ii,1,k+3,h)+m1*(st_mrev(j+ii,2,k+3,h)+m1*(st_mrev(j+ii,3,k+3,h)+m1*(st_mrev(j+ii,4,k+3,h)+m1*st_mrev(j+ii,5,k+3,h))))) &
      +wa(4,l)*(st_mrev(j+ii,1,k+4,h)+m1*(st_mrev(j+ii,2,k+4,h)+m1*(st_mrev(j+ii,3,k+4,h)+m1*(st_mrev(j+ii,4,k+4,h)+m1*st_mrev(j+ii,5,k+4,h)))))
    enddo
   enddo
   call row_sums(nm,wb,r4,p2v)
   do l=1,nm                                                  ! k2 itself, not 1-(1-k2)
    gb3(l)=merge(k1(l),x2a(l),gb1(l)>0);x2a(l)=merge(x2a(l),k1(l),gb1(l)>0)
   enddo
   do l=1,nm
    sig=x1a(l);span=p2(l)
    ! distance from the pole: harmonic blend of the fold (span) and the pole layer
    z=p2v(l)*tc(l)*span/((1+sig)*(1-sig+sig*sig*span*mcm(l)/(2*cpi*x2b(l)*sqrt(x2a(l)))))
    ga1(l)=z;ga2(l)=pi-z;ga3(l)=span-z
    gb2(l)=p1(l)-mbr(l)*pi                                    ! the same at the other pole
   enddo
   do l=1,nm
    j=na+l;i=im(l);ia(j)=i;t(j)=tn(i)
    x(j)=merge(ga1(l),ga2(l),ga1(l)<=pi/2);mc(j)=merge(p1(l),gb2(l),ga1(l)<=pi/2)
    y0(j)=merge(x2a(l),gb3(l),ga1(l)<=pi/2);z=merge(1._dp,-1._dp,ga1(l)<=pi/2)
    sgn(j)=-mbr(l)*z;b(j)=-gb1(l)*z
   enddo
   do l=1,nm
    rb(na+l)=merge(ga3(l),x(na+l),ga3(l)<x(na+l))
   enddo
   na=na+nm
   endif
   do l=1,na
    w=x(l);p=w/2;z=p*p;q=z*z;r=q*q
    sh=p+p*z*(((-rf(3)+z*rf(5))+q*(-rf(7)+z*rf(9)))+r*((-rf(11)+z*rf(13))-q*rf(15)))
    ch=1+z*(((-rf(2)+z*rf(4))+q*(-rf(6)+z*rf(8)))+r*((-rf(10)+z*rf(12))+q*(-rf(14)+z*rf(16))))
    sn=2*sh*ch;cn=(ch-sh)*(ch+sh)
    u1(l)=sn;u2(l)=cn;x1a(l)=y0(l)+2*b(l)*sh*sh;hw(l)=rect_width*rb(l)
   enddo
   do k=1,2
   do l=1,na
    hl=(2*k-3)*hw(l);call small_angle(hl,p,r)
    sn=u1(l)+(u2(l)*r-u1(l)*p);d=u2(l)*p+u1(l)*r;cn=u2(l)-d;w=x(l)+hl;hl=hw(l)
    y=x1a(l)+b(l)*d;q=sqrt(y);is=1/sn;iq=1/q
    f=(mc(l)+sgn(l)*(w-sn*cn))/(sqrt2*(sn*sn*sn))
    f1=(sgn(l)*sqrt2-3*cn*f)*is;f2=(3*sn*f-4*cn*f1)*is
    y1=b(l)*sn;y2=b(l)*cn;q1=.5_dp*y1*iq;q2=(.5_dp*y2-q1*q1)*iq
    g=y*f+sgn(l)*b(l)*rsqrt2;g1=y1*f+y*f1;g2=y2*f+2*y1*f1+y*f2
    e=q*g-t(l);i1=1/e;d1=hl*(q1*g+q*g1)*i1                    ! f = 1/(T-t) and its scaled derivatives
    ef(l,k)=i1;ed(l,k)=-d1*i1;es(l,k)=(2*d1*d1-hl*hl*(q2*g+2*q1*g1+q*g2)*i1)*i1
   enddo
   enddo
   do l=1,na
    z=rectangle_root(ef(l,1),ef(l,2),ed(l,1),ed(l,2),es(l,1),es(l,2))
    r=z*hw(l);dd(l)=r;call small_angle(r,p,q);sn=u1(l);cn=u2(l)
    d=cn*p+sn*q;w=sn+(cn*q-sn*p)
    co(l)=sgn(l)*(cn-d);s22(l)=w*w;iy(l)=x1a(l)+b(l)*d
   enddo
   do l=1,na
    i=ia(l)
    st(i)=merge(0,-9,abs(dd(l))<=max_offset*rb(l))
    u(i)=iy(l);cv(i)=co(l);sv2(i)=s22(l)
   enddo
   ! 5. Velocities: v1 = [(A/r1-sqrt2 C) r1/|r1| + r1xr2xr1/(A r1**2)]/sqrt(y), the radial
   !    term without cancellation when A and C share their sign; Lagrange's
   !    v1 = (r2-r1+(y/r1) r1)/(A sqrt(y)) for near-parabolic transfers and wherever
   !    its two terms do not cancel. The choices are 0/1 factors, stored first.
   do i=1,n
    p=sqrt2*cv(i);q=rr(i)*u(i)
    x1a(i)=merge(1._dp,0._dp,as(i)*cv(i)>0);k1(i)=merge(1._dp,0._dp,abs(as(i)*ir1(i)+p)>.5_dp);kk2(i)=merge(1._dp,0._dp,abs(as(i)*ir2(i)+p)>.5_dp)
    wsel(i)=merge(1._dp,0._dp,cc(i)>.25_dp*(nn(i)*nn(i)))
    c1(i)=merge(1._dp,0._dp,a2(i)>.18_dp*nn(i));c2(i)=merge(1._dp,0._dp,a2(i)>1.5_dp*nn(i))          ! theta < 60 deg
    wz1(i)=merge(1._dp,0._dp,abs(dr(i)+q)>.5_dp*abs(dr(i)));wz2(i)=merge(1._dp,0._dp,abs(dr(i)-q)>.5_dp*abs(dr(i)))
   enddo
   do i=1,n
    e=max(fgw(i)*c1(i),c2(i)*(wz1(i)*wz2(i)));g=1-e                ! 1: Lagrange, 0: radial and transverse
    p=sqrt2*cv(i);q=as(i)*ir1(i);r=as(i)*ir2(i);z=ir1(i)*ir2(i);y=z*a2(i)*dr(i);w=2*sv2(i)-z*b2(i)
    f=x1a(i)*k1(i);f1=(f*(w+ir1(i)*y)+(1-f)*(q-p))/(f*(q+p)+(1-f))
    f=x1a(i)*kk2(i);f2=(f*(w-ir2(i)*y)+(1-f)*(r-p))/(f*(r+p)+(1-f))
    q=rr(i)*u(i);z=1/sqrt(q);y=z/as(i);q=q*y
    p1(i)=(g*(z*f1)+e*q)/rn1(i);p2(i)=-(g*(z*f2)+e*q)/rn2(i)
    c1(i)=e*y;ga1(i)=g*y*(1-wsel(i))*(ir1(i)*ir1(i));gb1(i)=g*y*(1-wsel(i))*(ir2(i)*ir2(i));gb2(i)=g*y*wsel(i)
   enddo
   do i=1,n
    q=c1(i);p=ga1(i);r=gb1(i);w=gb2(i)
    v1(1,i)=p1(i)*r1(1,i)+((q*dxx(i)+w*e1x(i))+p*(cy(i)*r1(3,i)-cz(i)*r1(2,i)));v1(2,i)=p1(i)*r1(2,i)+((q*dyy(i)+w*e1y(i))+p*(cz(i)*r1(1,i)-cx(i)*r1(3,i)))
    v1(3,i)=p1(i)*r1(3,i)+((q*dzz(i)+w*e1z(i))+p*(cx(i)*r1(2,i)-cy(i)*r1(1,i)))
    v2(1,i)=p2(i)*r2(1,i)+((q*dxx(i)+w*e2x(i))+r*(cy(i)*r2(3,i)-cz(i)*r2(2,i)));v2(2,i)=p2(i)*r2(2,i)+((q*dyy(i)+w*e2y(i))+r*(cz(i)*r2(1,i)-cx(i)*r2(3,i)))
    v2(3,i)=p2(i)*r2(3,i)+((q*dzz(i)+w*e2z(i))+r*(cx(i)*r2(2,i)-cy(i)*r2(1,i)))
   enddo
   do i=1,n
    if(st(i)==5)then
     v1(:,i)=ieee_value(0._dp,ieee_quiet_nan);v2(:,i)=v1(:,i)
    endif
   enddo
   if(present(root))then
    do i=1,n
     root(1,i)=cv(i);root(2,i)=u(i);root(3,i)=sv2(i)
    enddo
   endif
   end subroutine

   ! Cubic Lagrange cells and weights at grid coordinates u (0..m-1).
   pure subroutine grid_cell(n,u,m,k,w)
   integer,intent(in)::n,m
   real(dp),intent(in)::u(nb)
   integer,intent(out)::k(nb)
   real(real32),intent(out)::w(4,nb)
   integer::l
   do l=1,n
    k(l)=min(max(int(u(l))-1,0),m-4)
   enddo
   do l=1,n
    call cubic_weights(real(u(l)-k(l),real32),w(1,l))
   enddo
   end subroutine

   ! The four row values of a bicubic lookup from the cell's first element c(1): columns n1
   ! apart, weights w. A dummy array with fixed offsets lets gfortran load whole columns.
   pure subroutine cell_rows(c,w,r)
   real(real32),intent(in)::c(3*st_nlow+4),w(4)
   real(real32),intent(out)::r(4)
   integer::i
   do i=1,4
    r(i)=w(1)*c(i)+w(2)*c(st_nlow+i)+w(3)*c(2*st_nlow+i)+w(4)*c(3*st_nlow+i)
   enddo
   end subroutine

   ! y = the four row values times their weights, in single precision.
   pure subroutine row_sums(n,w,r,y)
   integer,intent(in)::n
   real(real32),intent(in)::w(4,nb),r(4,nb)
   real(dp),intent(out)::y(nb)
   real(real32)::s(nb)
   integer::l
   do l=1,n
    s(l)=(w(1,l)*r(1,l)+w(2,l)*r(2,l))+(w(3,l)*r(3,l)+w(4,l)*r(4,l))
   enddo
   do l=1,n
    y(l)=s(l)
   enddo
   end subroutine

   ! Four polynomials of degree 4 in m, coefficients n1 apart from the first one c(1).
   pure subroutine cell_poly(c,n1,m,r)
   integer,intent(in)::n1
   real(real32),intent(in)::c(4*n1+4),m
   real(real32),intent(out)::r(4)
   integer::i
   do i=1,4
    r(i)=c(i)+m*(c(n1+i)+m*(c(2*n1+i)+m*(c(3*n1+i)+m*c(4*n1+i))))
   enddo
   end subroutine

   ! p**(1/3) for p > 0: Halley on a bit-pattern guess (a third of the bits as an integer),
   ! relative error 2e-5. The integer passes through the significand of 2**52+i, because
   ! x86 before AVX-512 has no vector instruction between 64-bit integers and reals.
   elemental real(dp) function cbrt_start(p) result(y)
   real(dp),intent(in)::p
   real(dp)::z
   if(ieee64)then
    y=(transfer(ior(shiftr(transfer(p,0_int64),12),bits52),z)-two52)*(1._dp/3)+two52
    y=transfer(shiftl(transfer(y,0_int64),12)+3071306045661749710_int64,p)
    z=y*y*y;y=y*(z+2*p)/(2*z+p)
   else
    y=cbrt_c(p)
   endif
   end function

   ! ========================================================================================
   ! 7. VELOCITY DERIVATIVES (one case; batches loop over it)
   !
   ! Derivatives of v1 and v2 with respect to r1, r2 and the time (mu = 1), from the root
   ! solve_case or solve_block hands out: root = [c, yh, s22] = [cos v (cosh w), 1-b*c, sin(v)**2].
   ! jac(1:3,:) is v1, jac(4:6,:) v2; columns r1, r2, time.
   !
   ! With y = R*yh, f = 1-y/n1, g = A*sqrt(y), gd = 1-y/n2: v1 = (r2-f*r1)/g, v2 = (gd*r2-r1)/g.
   ! The root moves with the inputs so that T(C,b) = t holds (implicit differentiation). With
   ! q = sqrt(yh), T = q*G, G = yh*F+b/sqrt2 = t/q at the root, G_C = yh*F_C-b*F:
   !   T_C = q*G_C-b*t/(2*yh),
   !   d(yh) = b/T_C*((1.5*t-H)*dR/R+H*d(ln A)-dt/R**1.5), H = q*h, h = b/sqrt2-yh*C*F_C,
   ! so dy = R*d(yh)+yh*dR has the coefficient q*yh*F_C/T_C on dR (yh+b*C = 1).
   ! G is the time, not the difference yh*F+b/sqrt2; fast hyperbolas have G_C, F_C and
   ! h = b*E-C*G_C, E = 1/sqrt2-C*F, in forms of their own: the differences above lose
   ! figures in proportion to C on long-way hyperbolas.
   ! T_C = 0 at a minimum time, where the derivatives are infinite: status 1 gives NaN, as do
   ! failed cases. jac is finite only for status 0.
   ! ========================================================================================

   ! One solved case in any length unit: the lengths are scaled by a power of four (as in
   ! special_case), so nothing below overflows. plane: the normal the solve was given.
   pure subroutine case_jacobian(r1,r2,tof,dir,m,root,v1,v2,st,jac,plane)
   real(dp),intent(in)::r1(3),r2(3),tof,root(3),v1(3),v2(3)
   integer,intent(in)::dir,m,st
   real(dp),intent(out)::jac(6,7)
   real(dp),intent(in),optional::plane(3)
   real(dp)::a1(3),a2(3),w1(3),w2(3),t,u
   integer::k
   logical::opposite
   if(st/=0)then
    jac=ieee_value(0._dp,ieee_quiet_nan);return
   endif
   k=(1-kexp(max(abs(r1(1)),abs(r1(2)),abs(r1(3)),abs(r2(1)),abs(r2(2)),abs(r2(3)))))/2
   u=pow2m(k);a1=(r1*u)*u;a2=(r2*u)*u;t=((tof*u)*u)*u
   u=pow2m(-k);w1=v1*u;w2=v2*u
   ! Exactly 180 degrees, by special_case's test: there the solve used the plane normal.
   opposite=.false.
   if(present(plane))then
    if(dot_product(a1,a2)<0)opposite=norm2(cross(a1/norm2(a1),a2/norm2(a2)))<32*epsilon(t)
   endif
   if(opposite)then
    call jacobian_opposite(a1,a2,t,dir*(plane/norm2(plane)),m,root,w1,w2,jac)
   else
    call jacobian(a1,a2,t,dir,m,root,w1,w2,jac)
   endif
   if(k/=0)then                                                ! by factors: scale is a library call an entry
    u=pow2m(k);jac(:,1:6)=((jac(:,1:6)*u)*u)*u;jac(:,7)=(((jac(:,7)*u)*u)*u)*u
   endif
   end subroutine

   ! G_C, F_C, h and E at the root; t = tof/R**1.5.
   pure subroutine root_slope(m,c,s22,yh,b,t,gc,fc,hh,e,wz)
   integer,intent(in)::m
   real(dp),intent(in)::c,s22,yh,b,t
   real(dp),intent(out)::gc,fc,hh,e,wz                          ! wz = yh*fc+b*hh
   real(dp)::f,p,w,z,h,r
   if(m>0.or.c<0)then                                          ! F from the time equation
    f=(t/sqrt(yh)-b*rsqrt2)/yh;fc=-(sqrt2-3*c*f)/s22           ! s22, not 1-c**2: exact near the pole
   elseif(c<=1.6_dp)then                                       ! through the parabola: solve_case's table
    w=1-c;p=w/(st_ga-w);z=p*p;h=z*z;r=h*h
    f=(((st_f0(0)+p*st_f0(1))+z*(st_f0(2)+p*st_f0(3)))+h*((st_f0(4)+p*st_f0(5))+z*(st_f0(6)+p*st_f0(7)))) &
     +r*(((st_f0(8)+p*st_f0(9))+z*(st_f0(10)+p*st_f0(11)))+h*((st_f0(12)+p*st_f0(13))+z*(st_f0(14)+p*st_f0(15))))
    f=st_f00+p*f
    fc=-((((st_f1(0)+p*st_f1(1))+z*(st_f1(2)+p*st_f1(3)))+h*((st_f1(4)+p*st_f1(5))+z*(st_f1(6)+p*st_f1(7)))) &
     +r*(((st_f1(8)+p*st_f1(9))+z*(st_f1(10)+p*st_f1(11)))+h*((st_f1(12)+p*st_f1(13))+z*st_f1(14))))
   else                                                        ! fast hyperbolas: no difference of large terms
    z=(c-1)*(c+1);p=sqrt(z);w=log(c+p)
    gc=((-c*c+3*b*c-2)+w*((3-2*b*c)*c-b)/p)*rsqrt2/(z*z);e=(c*w-p)*rsqrt2/(z*p)
    fc=(3*e-rsqrt2)/z;hh=b*e-c*gc;wz=yh*fc+b*hh
    return
   endif
   gc=yh*fc-b*f;hh=b*rsqrt2-yh*c*fc;e=rsqrt2-c*f;wz=yh*yh*fc+b*b*rsqrt2
   end subroutine

   pure subroutine jacobian(r1,r2,tof,dir,m,root,v1,v2,jac)
   real(dp),intent(in)::r1(3),r2(3),tof,root(3),v1(3),v2(3)
   integer,intent(in)::dir,m
   real(dp),intent(out)::jac(6,7)
   real(dp)::n1,n2,rr,ir,d,a2,b,c,yh,t,q,gc,fc,hh,e,wz,p,z,w,r,h,itc,y,ig,ia,a(3),x,e1(3),e2(3),l1(3),l2(3),y1(3),y2(3),d1(3),d2(3),yt
   integer::j
   c=root(1);yh=root(2)
   n1=sqrt(r1(1)*r1(1)+r1(2)*r1(2)+r1(3)*r1(3));n2=sqrt(r2(1)*r2(1)+r2(2)*r2(2)+r2(3)*r2(3))
   e1=r1/n1;e2=r2/n2;rr=n1+n2;ir=1/rr
   d=r1(1)*r2(1)+r1(2)*r2(2)+r1(3)*r2(3);a2=n1*n2+d
   if(d<0)then                                                 ! A**2 without cancellation
    a=cross(r1,r2)
    a2=(a(1)*a(1)+a(2)*a(2)+a(3)*a(3))/(n1*n2-d)
   endif
   x=dir*sqrt(a2);b=sqrt2*x*ir;t=tof*ir/sqrt(rr);q=sqrt(yh)
   call root_slope(m,c,root(3),yh,b,t,gc,fc,hh,e,wz)
   itc=1/(q*gc-.5_dp*b*t/yh)
   y=rr*yh;ig=1/(x*sqrt(y));ia=.5_dp/a2;h=.5_dp/y
   ! Gradients of ln A, of y and of ln g.
   l1=ia*(n2*e1+r2);l2=ia*(n1*e2+r1)
   z=-b*itc*q*hh;w=q*yh*fc*itc                                 ! dy = w*dR-R*z*d(ln A)
   if(d<0)then
    y1=w*e1-rr*z*l1;y2=w*e2-rr*z*l2
   else
    ! Below 90 degrees w and z can agree in all but a few figures (transfers that end almost
    ! where they started): y_i = (w-z)*e_i+z*(e_i-R*grad_i ln A), each part formed directly.
    w=q*wz*itc
    a=cross(r1,r2-r1)/(n1*n2)                                  ! e1 x e2
    p=dot_product(r1-r2,r1+r2)*ir                              ! n1-n2
    y1=w*e1+z*(n2*ia*(p*(e1+e2)+2*n1*cross(e1,a)))
    y2=w*e2-z*(n1*ia*(p*(e1+e2)+2*n2*cross(e2,a)))
   endif
   ! With v1 = (dx+y*r1/n1)/g and v2 = (dx-y*r2/n2)/g, dx = r2-r1, the change of y acts through
   ! dv1/dy = (r1/n1-dx/y)/(2*g) and dv2/dy = -(r2/n2+dx/y)/(2*g).
   a=(r2-r1)*(2*h);d1=.5_dp*ig*(e1-a);d2=-.5_dp*ig*(e2+a);yt=-b*itc/sqrt(rr)
   r=ig*y/(n1*n1);z=ig*y/(n2*n2);p=ig*y/n1;q=ig*y/n2
   do j=1,3
    jac(1:3,j)=d1*y1(j)-v1*l1(j)-r1*(r*e1(j))
    jac(4:6,j)=d2*y1(j)-v2*l1(j)
    jac(1:3,j+3)=d1*y2(j)-v1*l2(j)
    jac(4:6,j+3)=d2*y2(j)-v2*l2(j)+r2*(z*e2(j))
   enddo
   do j=1,3
    jac(j,j)=jac(j,j)+(p-ig);jac(j+3,j)=jac(j+3,j)-ig
    jac(j,j+3)=jac(j,j+3)+ig;jac(j+3,j+3)=jac(j+3,j+3)+(ig-q)
   enddo
   jac(1:3,7)=yt*d1;jac(4:6,7)=yt*d2
   end subroutine

   ! Exactly 180 degrees: A = b = 0, where the form above divides by A. The derivatives are
   ! those of the motion with the transfer plane held fixed, h = direction*(unit normal): with
   ! t_i = h x e_i, v_i = vr_i*e_i+vt_i*t_i, and A = sqrt(2*n1*n2)*cos(theta/2), theta about h,
   ! passes smoothly through zero, dA = -sqrt(n1*n2/2)*d(theta). At b = 0 (yh = 1, y = R):
   !   vr1 = (A/n1-sqrt2*C)/sqrt(y), vr2 = -(A/n2-sqrt2*C)/sqrt(y),
   !   vt_i = sqrt(2*n_j/n_i)*sin(theta/2)/sqrt(y), dC = (dt-T_b*db)/F_C (t = tof/R**1.5),
   !   db = sqrt2*dA/R, dy = dR-sqrt2*C*dA, F = t, T_b = E-C*t/2.
   ! An input moved out of the plane turns only e_i (and not t_i).
   pure subroutine jacobian_opposite(r1,r2,tof,h,m,root,v1,v2,jac)
   real(dp),intent(in)::r1(3),r2(3),tof,h(3),root(3),v1(3),v2(3)
   integer,intent(in)::m
   real(dp),intent(out)::jac(6,7)
   real(dp)::n(2),rr,c,s,t,gc,fc,hh,et,wz,e(3,2),u(3,2),vr(2),vt(2),dn(2),da,dt,dc,dy,dvr,dvt,sg
   integer::i,j,k,o
   c=root(1)
   n=[norm2(r1),norm2(r2)];rr=n(1)+n(2);s=sqrt(rr);t=tof/(rr*s)
   e(:,1)=r1/n(1);e(:,2)=r2/n(2)
   u(:,1)=cross(h,e(:,1));u(:,2)=cross(h,e(:,2))
   vr=[dot_product(v1,e(:,1)),dot_product(v2,e(:,2))];vt=[dot_product(v1,u(:,1)),dot_product(v2,u(:,2))]
   call root_slope(m,c,root(3),1._dp,0._dp,t,gc,fc,hh,et,wz)
   do k=1,7
    i=(k+2)/3;j=k-3*(i-1)                                      ! input i (r1, r2), component j; k = 7: time
    dn=0;da=0;dt=0
    if(k<7)then
     dn(i)=e(j,i)
     da=sqrt(.5_dp*n(1)*n(2))*(3-2*i)*u(j,i)/n(i)              ! d(theta) = -t1/n1 and t2/n2
     dt=-1.5_dp*t*dn(i)/rr
    else
     dt=1/(rr*s)
    endif
    dc=(dt-(et-.5_dp*c*t)*(sqrt2*da/rr))/fc
    dy=dn(1)+dn(2)-sqrt2*c*da
    do o=1,2
     sg=3-2*o
     dvr=sg*(da/n(o)-sqrt2*dc)/s-vr(o)*dy/(2*rr)
     dvt=vt(o)*((dn(3-o)/n(3-o)-dn(o)/n(o))-dy/rr)/2
     jac(3*o-2:3*o,k)=dvr*e(:,o)+dvt*u(:,o)
    enddo
    if(k<7)then                                                ! the turn of e_i and t_i = h x e_i
     jac(3*i-2:3*i,k)=jac(3*i-2:3*i,k)+(vr(i)*(u(:,i)*u(j,i)+h*h(j))-vt(i)*(e(:,i)*u(j,i)))/n(i)
    endif
   enddo
   end subroutine

   ! ========================================================================================
   ! 8. SHARED FORMULAS (one case and batches) AND HELPERS
   ! ========================================================================================

   ! The rectangle ratio Q[((x-c)f)']/Q[f'], the root's distance from the centre in half-widths,
   ! by the corrected two-point rule: f = 1/(T-t) (or 1/T') and its scaled first and second
   ! derivatives d and s at the lower (1) and upper (2) end.
   pure real(dp) function rectangle_root(f1,f2,d1,d2,s1,s2) result(z)
   real(dp),intent(in)::f1,f2,d1,d2,s1,s2
   z=((s2+s1)-(d2-d1))/(3*(f2-f1)-3*(d2+d1)+(s2-s1))
   end function

   ! 1-cos h and sin h for the offsets inside a rectangle.
   pure subroutine small_angle(h,vers,sn)
   real(dp),intent(in)::h
   real(dp),intent(out)::vers,sn
   real(dp)::z
   z=h*h;vers=z*(.5_dp-z*(1._dp/24));sn=h-h*z*(1._dp/6)
   end subroutine

   ! Cubic Lagrange weights at offset p from a cell's first point.
   pure subroutine cubic_weights(p,w)
   real(real32),intent(in)::p
   real(real32),intent(out)::w(4)
   w(1)=-(1._real32/6)*((p-1)*(p-2))*(p-3);w(2)=.5_real32*(p*(p-2))*(p-3);w(3)=-.5_real32*(p*(p-1))*(p-3);w(4)=(1._real32/6)*(p*(p-1))*(p-2)
   end subroutine

   ! 2**(-k) (|k|<1000) and 1-exponent(x) (x>0) from the bit pattern;
   ! gfortran implements the scale/exponent intrinsics as library calls.
   elemental real(dp) function pow2m(k) result(y)
      integer,intent(in)::k
      if(ieee64)then
         y=transfer(shiftl(int(1023-k,int64),52),y)
      else
         y=scale(1._dp,-k)
      endif
   end function

   elemental integer function kexp(x) result(k)
      real(dp),intent(in)::x
      if(ieee64.and.x>=tiny(x))then
         k=1023-int(shiftr(transfer(x,0_int64),52))
      elseif(x>0)then
         k=1-exponent(x)
      else
         k=huge(k)
      endif
   end function

   ! r1 x r2 as r1 x (r2-p*r1), p = (r1.r2)/r1**2, for nearly collinear r1 and r2: p*r1 cancels
   ! most of r2. Factors of half length make the products exact, and subtracting them one by
   ! one keeps the differences exact, with or without fused multiply-adds.
   pure function small_cross(r1,r2,p) result(c)
   real(dp),intent(in)::r1(3),r2(3),p
   real(dp)::c(3),e(3),h(3),l(3),ph,pl
   h=upper_half(r1);l=r1-h;ph=upper_half(p);pl=p-ph
   e=(((r2-ph*h)-ph*l)-pl*h)-pl*l
   c(1)=r1(2)*e(3)-r1(3)*e(2);c(2)=r1(3)*e(1)-r1(1)*e(3);c(3)=r1(1)*e(2)-r1(2)*e(1)
   end function

   ! x without the lower half of its significand. By its bits: a compiler may fuse the usual
   ! multiplication by 2**27+1, and the halves are then not exact.
   elemental real(dp) function upper_half(x) result(h)
   real(dp),intent(in)::x
   if(ieee64)then
    h=transfer(iand(transfer(x,0_int64),not(134217727_int64)),h)    ! 27 of the 53 bits cleared
   else
    h=134217729._dp*x;h=h-(h-x)
   endif
   end function

   pure function cross(u,v) result(w)
   real(dp),intent(in) :: u(3),v(3)
   real(dp) :: w(3)
   w=[u(2)*v(3)-u(3)*v(2),u(3)*v(1)-u(1)*v(3),u(1)*v(2)-u(2)*v(1)]
   end function cross

end module excali_solver
