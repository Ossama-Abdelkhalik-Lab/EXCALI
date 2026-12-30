! EXCALI (EXact Cauchy-Analytic Lambert Integration): Lambert's problem for
! every conic and revolution count from the zero-height limit of EXCALI v1's
! thin-rectangle ratio, root = c + Q[((x-c)f)']/Q[f'], f = 1/(T-t), Q[g'] the
! integral of g' over [c-L,c+L] by a corrected two-point rule. A starter puts c
! near the root and L is 1/512 of the distance to the next singularity:
!   excali_solve_block.inc     table starters, blocks of cases (batches);
!   excali_solve_case.inc      the same for one case, and every case near a
!                              minimum time, where a first rectangle finds it;
!   excali_nearly_closed.inc   closed-form starters for transfers that end almost
!                              where they started, where a wider rectangle goes first;
!   excali_jacobian.inc        derivatives of the velocities, from the root.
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
   ! Starter tables and polynomials of solve_block and solve_case (tools/gen_starters.py).
   include 'excali_starters.inc'
   ! Starters for transfers that end almost where they started (tools/gen_nearly_closed.py).
   include 'excali_nearly_closed_tables.inc'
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

   ! Body limit Q(x) = (1+mu*(x+sin x))/cos(x/2)**3 = 1+e, x = v (short way,
   ! mu = 1/M) or pi-v (long way, mu = -1/M, side x > x_b of the minimum), from
   ! the bt tables (gen_nearly_closed.py): x/xq or (x-x_b)/(xq-x_b) below pi/2,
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
   ! empty regions costing about half a real one (docs/VALIDATION.md). A saving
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
   include 'excali_solve_block.inc'
   include 'excali_solve_case.inc'
   include 'excali_nearly_closed.inc'
   include 'excali_jacobian.inc'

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

   pure function cross(u,v) result(w)
   real(dp),intent(in) :: u(3),v(3)
   real(dp) :: w(3)
   w=[u(2)*v(3)-u(3)*v(2),u(3)*v(1)-u(1)*v(3),u(1)*v(2)-u(2)*v(1)]
   end function cross

end module excali_solver
