! excali_solve_jacobian and excali_batch_jacobian against 100-digit references
! (tests/data/jacobian_reference.txt: per case the inputs r1, r2, tof, mu, direction, nrev,
! branch, plane flag and normal; the allowed relative error; jac(6,7) column by column),
! then v1, v2 and status against the plain routines bit for bit, scaling and failed cases.
program test_excali_jacobian
   use iso_fortran_env, only: real64, int64
   use ieee_arithmetic
   use excali_solver
   implicit none
   integer,parameter::dp=real64
   integer,parameter::nmax=64
   character(1024)::fn
   character(64)::name(nmax)
   real(dp)::r1(3,nmax),r2(3,nmax),tof(nmax),mu(nmax),pn(3,nmax),gate(nmax),ref(6,7,nmax)
   integer::d(nmax),m(nmax),br(nmax),pf(nmax),n,i,bad,u
   call get_command_argument(1,fn)
   open(newunit=u,file=fn,status='old');read(u,*)n
   do i=1,n
      read(u,'(a)')name(i);read(u,*)r1(:,i),r2(:,i),tof(i),mu(i),d(i),m(i),br(i),pf(i),pn(:,i)
      read(u,*)gate(i);read(u,*)ref(:,:,i)
   enddo
   close(u);bad=0
   call single
   call batch
   call scaling
   call failures
   if(bad>0)error stop 'Jacobian test failed'
   print *,'PASS: derivatives against references, single and batch; plain results unchanged'
contains
   logical function same(a,b)
      real(dp),intent(in)::a(:),b(:)
      same=all(transfer(a,[0_int64])==transfer(b,[0_int64]))
   end function
   subroutine check(label,ok)
      character(*),intent(in)::label
      logical,intent(in)::ok
      if(ok)return
      print *,'FAILED: ',label;bad=bad+1
   end subroutine
   subroutine single
      real(dp)::v1(3),v2(3),w1(3),w2(3),jac(6,7),e
      integer::j,s,t
      do j=1,n
         if(pf(j)==1)then
            call excali_solve(r1(:,j),r2(:,j),tof(j),mu(j),d(j),m(j),br(j),w1,w2,t,pn(:,j))
            call excali_solve_jacobian(r1(:,j),r2(:,j),tof(j),mu(j),d(j),m(j),br(j),v1,v2,jac,s,pn(:,j))
         else
            call excali_solve(r1(:,j),r2(:,j),tof(j),mu(j),d(j),m(j),br(j),w1,w2,t)
            call excali_solve_jacobian(r1(:,j),r2(:,j),tof(j),mu(j),d(j),m(j),br(j),v1,v2,jac,s)
         endif
         e=norm2(jac-ref(:,:,j))/norm2(ref(:,:,j))
         print '(a26,a,i2,a,es9.2,a,es9.2,a)',name(j),' status',s,'  error',e,'  (allowed',gate(j),')'
         call check(trim(name(j))//' single',s==0.and.e<=gate(j))
         call check(trim(name(j))//' single bits',s==t.and.same(v1,w1).and.same(v2,w2))
      enddo
   end subroutine
   ! The cases that need no plane normal, repeated to fill several blocks, mu = 1.
   subroutine batch
      integer,parameter::nb=400
      real(dp)::a(3,nb),b(3,nb),t(nb),v1(3,nb),v2(3,nb),w1(3,nb),w2(3,nb),jac(6,7,nb),x(6,7),e,worst(nmax),rm
      integer::dd(nb),mm(nb),bb(nb),s(nb),h(nb),sw(nb),hw(nb),id(nb),j,k,c,one
      k=0
      do j=1,nb
         do
            k=mod(k,n)+1
            if(pf(k)==0)exit
         enddo
         id(j)=k;a(:,j)=r1(:,k);b(:,j)=r2(:,k);dd(j)=d(k);mm(j)=m(k);bb(j)=br(k)
      enddo
      ! one mu per call: the times carry each case's own
      do c=1,3
         one=merge(nb,1,c/=2)
         rm=merge(sqrt(398600.4418_dp),1._dp,c==3)
         t=tof(id)*sqrt(mu(id))/rm
         if(c==3)then
            call excali_batch(one,a,b,t,dd,w1,w2,sw,hw,mm,bb,rm)
            call excali_batch_jacobian(one,a,b,t,dd,v1,v2,jac,s,h,mm,bb,rm)
         else
            call excali_batch(one,a,b,t,dd,w1,w2,sw,hw,mm,bb)
            call excali_batch_jacobian(one,a,b,t,dd,v1,v2,jac,s,h,mm,bb)
         endif
         call check('batch bits',all(s(1:one)==sw(1:one)).and.all(h(1:one)==hw(1:one)).and. &
            same(pack(v1(:,1:one),.true.),pack(w1(:,1:one),.true.)).and.same(pack(v2(:,1:one),.true.),pack(w2(:,1:one),.true.)))
         worst=0
         do j=1,one
            k=id(j)
            ! the reference in this call's units: velocities times rm/sqrt(mu)
            x=ref(:,:,k)*(rm/sqrt(mu(k)));x(:,7)=x(:,7)*(rm/sqrt(mu(k)))
            e=norm2(jac(:,:,j)-x)/norm2(x)
            worst(k)=max(worst(k),e)
            call check(trim(name(k))//' batch',s(j)==0.and.e<=gate(k))
         enddo
         print '(a,i4,a,es9.2)','batch of',one,': largest error over allowed',maxval(worst(1:n)/gate(1:n),mask=pf(1:n)==0)
      enddo
   end subroutine
   ! Lengths scaled by 2**(2k), far from 1 too: excali_one's range in the batch.
   subroutine scaling
      integer,parameter::ks(4)=[-150,-20,35,150]
      real(dp)::a(3,1),b(3,1),t(1),v1(3,1),v2(3,1),j0(6,7,1),jk(6,7,1),x(6,7)
      integer::i,k,l,s(1),h(1)
      do i=1,n
         if(pf(i)/=0.or.mu(i)/=1.or.maxval(abs(r1(:,i)))>1e3_dp)cycle
         call excali_batch_jacobian(1,r1(:,i),r2(:,i),tof(i:i),d(i:i),v1,v2,j0,s,h,m(i:i),br(i:i))
         do l=1,4
            k=ks(l)
            a(:,1)=scale(r1(:,i),2*k);b(:,1)=scale(r2(:,i),2*k);t(1)=scale(tof(i),3*k)
            call excali_batch_jacobian(1,a,b,t,d(i:i),v1,v2,jk,s,h,m(i:i),br(i:i))
            x(:,1:6)=scale(jk(:,1:6,1),3*k);x(:,7)=scale(jk(:,7,1),4*k)
            call check(trim(name(i))//' scaled',s(1)==0.and.norm2(x-j0(:,:,1))<=2*gate(i)*norm2(j0(:,:,1)))
         enddo
      enddo
   end subroutine
   subroutine failures
      real(dp)::v1(3),v2(3),jac(6,7)
      integer::s
      call excali_solve_jacobian([1._dp,0._dp,0._dp],[-1._dp,0._dp,0._dp],3._dp,1._dp,1,0,-1,v1,v2,jac,s)
      call check('plane required',s==-2.and.all(ieee_is_nan(jac)))
      call excali_solve_jacobian([1._dp,0._dp,0._dp],[0._dp,1._dp,0._dp],-1._dp,1._dp,1,0,-1,v1,v2,jac,s)
      call check('negative time',s==-1.and.all(ieee_is_nan(jac)))
      call excali_solve_jacobian([1._dp,0._dp,0._dp],[0._dp,1._dp,0._dp],1._dp,-1._dp,1,0,-1,v1,v2,jac,s)
      call check('negative mu',s==-1.and.all(ieee_is_nan(jac)))
      call excali_solve_jacobian([1._dp,0._dp,0._dp],[0._dp,1._dp,0._dp],1._dp,1._dp,1,3,-1,v1,v2,jac,s)
      call check('below the minimum time',s==5.and.all(ieee_is_nan(jac)))
   end subroutine
end program
