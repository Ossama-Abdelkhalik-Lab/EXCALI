! The library excali must run large batches on several threads when built with
! OpenMP, with the same bits as one thread. Without OpenMP both calls are serial.
program test_excali_threads
   use iso_fortran_env, only: real64
   use excali_solver, only: excali_batch
   !$ use omp_lib
   implicit none
   integer,parameter::dp=real64,n=200000
   real(dp),allocatable::r1(:,:),r2(:,:),t(:),v1(:,:),v2(:,:),w1(:,:),w2(:,:)
   integer,allocatable::d(:),m(:),b(:),s(:),h(:),s1(:),h1(:)
   real(dp)::u(8),a(3),c(3)
   integer::i,seed(64)
   !$ integer(8)::c0,c1,rate
   !$ real(dp)::cpu0,cpu1
   allocate(r1(3,n),r2(3,n),t(n),v1(3,n),v2(3,n),w1(3,n),w2(3,n),d(n),m(n),b(n),s(n),h(n),s1(n),h1(n))
   seed=12345
   call random_seed(put=seed)
   do i=1,n
      call random_number(u)
      a=2*u(1:3)-1;c=2*u(4:6)-1
      r1(:,i)=a/norm2(a);r2(:,i)=c/norm2(c)*(0.5_dp+u(7))
      m(i)=merge(mod(i,4),0,mod(i,3)==0)
      t(i)=(0.3_dp+8*u(8))*(1+m(i))
      d(i)=merge(1,-1,mod(i,2)==0);b(i)=merge(1,-1,mod(i,5)<2)
   enddo
   !$ call omp_set_num_threads(1)
   call excali_batch(n,r1,r2,t,d,w1,w2,s1,h1,m,b)
   !$ call omp_set_num_threads(4)
   !$ if(omp_get_num_procs()>1)then
   !$    call system_clock(c0,rate);call cpu_time(cpu0)
   !$    do i=1,20
   !$       call excali_batch(n,r1,r2,t,d,v1,v2,s,h,m,b)
   !$    enddo
   !$    call cpu_time(cpu1);call system_clock(c1)
   !$    cpu1=(cpu1-cpu0)*rate/real(c1-c0,dp)
   !$    print '(a,f5.2)','processors busy: ',cpu1
   !$    if(cpu1<1.1_dp)error stop 'the library runs on one thread'
   !$ endif
   call excali_batch(n,r1,r2,t,d,v1,v2,s,h,m,b)
   if(count(s==0)<n/2)error stop 'too few solved cases'
   if(any(s/=s1).or.any(h/=h1))error stop 'statuses depend on threads'
   do i=1,n
      if(s(i)/=0)cycle
      if(any(v1(:,i)/=w1(:,i)).or.any(v2(:,i)/=w2(:,i)))error stop 'velocities depend on threads'
   enddo
   print '(a,i0,a)','PASS: ',count(s==0),' solved cases identical on one and several threads'
end program
