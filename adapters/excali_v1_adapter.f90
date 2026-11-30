! Adapters only: the imported EXCALI v1 source (original/excali_v1.F90) is
! unchanged apart from its module name in the generated build copies.
! Its excali_solve takes one direction vector per problem (only the sign of
! (r1 x r2).H is used), so cases are passed as given, without rotation.
module excali_v1_adapter
   use iso_fortran_env, only: real64
   use ieee_arithmetic
   use excali_v1_serial, only: serial_solve=>excali_solve, serial_init=>init_cache
   use excali_v1_vector, only: vector_solve=>excali_solve, vector_init=>init_cache
   implicit none
   private
   integer,parameter::dp=real64
   public::excali_v1_initialize,excali_v1_one,excali_v1_batch
contains
   subroutine excali_v1_initialize()
      ! Call once, serially, before entering any parallel solve region.
      call serial_init()
      call vector_init()
   end subroutine

   ! Input checks shared by both entries: status -1 invalid, -2 collinear
   ! (half = -1), -6 not a zero-revolution request; 0 = pass to the kernel,
   ! with h = d*(r1 x r2) for the kernel's direction test.
   pure subroutine check(r1,r2,tof,d,m,b,h,status,half)
      real(dp),intent(in)::r1(3),r2(3),tof
      integer,intent(in)::d,m,b
      real(dp),intent(out)::h(3)
      integer,intent(out)::status,half
      real(dp)::a,c,hn
      status=-1;half=0;h=0
      if(.not.all(ieee_is_finite(r1)).or..not.all(ieee_is_finite(r2)))return
      if(.not.ieee_is_finite(tof).or.tof<=0.or.abs(d)/=1.or.abs(b)/=1.or.m<0)return
      a=len3(r1);c=len3(r2)
      if(a<=0.or.c<=0)return
      h=cross(r1/a,r2/c);hn=len3(h)
      if(hn<32*epsilon(hn))then
         status=-2;half=-1;return
      endif
      if(hn<1e-4_dp)half=1
      status=-6                     ! the original kernel solves zero-revolution ellipses only
      if(m/=0)return
      h=h*d;status=0
   end subroutine

   subroutine excali_v1_one(vector,r1,r2,tof,d,m,b,v1,v2,status,half)
      logical,intent(in)::vector
      real(dp),intent(in)::r1(3),r2(3),tof
      integer,intent(in)::d,m,b
      real(dp),intent(out)::v1(3),v2(3)
      integer,intent(out)::status,half
      real(dp)::h(3,1),x(3,1),y(3,1),p(3,1),q(3,1),t(1)
      v1=ieee_value(0._dp,ieee_quiet_nan);v2=v1
      call check(r1,r2,tof,d,m,b,h(:,1),status,half)
      if(status/=0)return
      ! Plain copies into (3,1) arrays: reshape goes through a generic runtime
      ! routine in gfortran, which cost 80-100 ns per single-case call.
      p(:,1)=r1;q(:,1)=r2;t(1)=tof
      if(vector)then
         call vector_solve(p,q,t,1._dp,h,x,y,1)
      else
         call serial_solve(p,q,t,1._dp,h,x,y,1)
      endif
      v1=x(:,1);v2=y(:,1);status=-4
      if(all(ieee_is_finite(v1)).and.all(ieee_is_finite(v2)))status=0
   end subroutine

   subroutine excali_v1_batch(vector,n,r1,r2,tof,d,m,b,v1,v2,status,half)
      logical,intent(in)::vector
      integer,intent(in)::n,d(n),m(n),b(n)
      real(dp),intent(in)::r1(3,n),r2(3,n),tof(n)
      real(dp),intent(out)::v1(3,n),v2(3,n)
      integer,intent(out)::status(n),half(n)
      integer::i,j,k,last,nb
      integer,parameter::chunk=256
      ! Invalid rows are replaced by a harmless case so the kernel sees only
      ! solvable inputs; their outputs are discarded.
      real(dp)::p(3,chunk),q(3,chunk),t(chunk),h(3,chunk),x(3,chunk),y(3,chunk)
      !$omp parallel do private(i,j,k,last,nb,p,q,t,h,x,y) schedule(static)
      do i=1,n,chunk
         last=min(n,i+chunk-1);nb=last-i+1
         do j=1,nb
            k=i+j-1
            call check(r1(:,k),r2(:,k),tof(k),d(k),m(k),b(k),h(:,j),status(k),half(k))
            if(status(k)==0)then
               p(:,j)=r1(:,k);q(:,j)=r2(:,k);t(j)=tof(k)
            else
               p(:,j)=[1._dp,0._dp,0._dp];q(:,j)=[0._dp,1._dp,0._dp];t(j)=2._dp;h(:,j)=[0._dp,0._dp,1._dp]
            endif
         enddo
         if(vector)then
            call vector_solve(p(:,:nb),q(:,:nb),t(:nb),1._dp,h(:,:nb),x(:,:nb),y(:,:nb),nb)
         else
            call serial_solve(p(:,:nb),q(:,:nb),t(:nb),1._dp,h(:,:nb),x(:,:nb),y(:,:nb),nb)
         endif
         do j=1,nb
            k=i+j-1;v1(:,k)=ieee_value(0._dp,ieee_quiet_nan);v2(:,k)=v1(:,k)
            if(status(k)/=0)cycle
            v1(:,k)=x(:,j);v2(:,k)=y(:,j);status(k)=-4
            if(all(ieee_is_finite(v1(:,k))).and.all(ieee_is_finite(v2(:,k))))status(k)=0
         enddo
      enddo
      !$omp end parallel do
   end subroutine

   ! |x| as sqrt(x.x): gfortran's norm2 rescales term by term (a division per
   ! element), which showed up in single-case calls; these inputs are far
   ! from overflow (finite checks first, normalized units).
   pure real(dp) function len3(x)
      real(dp),intent(in)::x(3)
      len3=sqrt(x(1)*x(1)+x(2)*x(2)+x(3)*x(3))
   end function

   pure function cross(a,b) result(c)
      real(dp),intent(in)::a(3),b(3)
      real(dp)::c(3)
      c=[a(2)*b(3)-a(3)*b(2),a(3)*b(1)-a(1)*b(3),a(1)*b(2)-a(2)*b(1)]
   end function
end module
