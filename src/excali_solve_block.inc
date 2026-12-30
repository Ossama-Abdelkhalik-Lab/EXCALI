! The main method, batches: every conic and revolution count in one coordinate frame,
! as vectorized loops over blocks of nb cases (solve_case is the same for one case).
!
! Units R = r1+r2: b = +-sqrt2*A/R (A**2 = r1*r2*(1+cos theta), + short way),
! k2 = 1-|b| = chord**2/(R*(R+sqrt2*A)), y = 1-b*cos(v), and
!   T = sqrt(y)*(y*F+b/sqrt2) = tof/R**1.5,  F = (v+m*pi-sin v cos v)/(sqrt2*sin(v)**3).
! 1. Geometry, free of cancellation (k2, A, r1 x r2).
! 2. Lists: low side (v < pi/2, the parabola, every hyperbola: unknown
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
! st: 0 solved; 5 clearly below the minimum time (s4 < s4_none, NaN velocities);
! -9 left to excali_one (k < st_qk0**2 on the high side, near the fold
! sigma < st_qs0**2 or just below it, collinear, extreme units, invalid
! input, or a root farther than max_offset from the centre, about the
! rectangle's half-width).
!
! Vectorizing under trapping math: a merge selects only stored values, so
! candidates are computed in one loop and selected in the next; or a test is
! stored as a 0/1 factor (one comparison each) and used in the next loop.
! Cubic Lagrange cells and weights at grid coordinates u (0..m-1).
pure subroutine grid_cell(n,u,m,k,w)
integer,intent(in)::n,m
real(dp),intent(in)::u(nb)
integer,intent(out)::k(nb)
real(real32),intent(out)::w(4,nb)
integer::l
real(real32)::p
do l=1,n
 k(l)=min(max(int(u(l))-1,0),m-4)
enddo
do l=1,n
 p=real(u(l)-k(l),real32)
 w(1,l)=-(1._real32/6)*((p-1)*(p-2))*(p-3);w(2,l)=.5_real32*(p*(p-2))*(p-3);w(3,l)=-.5_real32*(p*(p-1))*(p-3);w(4,l)=(1._real32/6)*(p*(p-1))*(p-2)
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
real(dp)::n1,n2,d,dx,dy,dz,ex,ey,ez,p,q,r,z,w,y,sh,ch,sn,cn,f,f1,f2,f3,y1,y2,g,g1,g2,g3,e,is,iq,q1,q2,cs,sig,span,hl,i1,d1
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
 ! the rectangle ratio, corrected two-point rule: Q[((x-c)f)']/Q[f']
 q=ed(l,2)-ed(l,1);p=es(l,2)-es(l,1)
 z=((es(l,2)+es(l,1))-q)/(3*(ef(l,2)-ef(l,1))-3*(ed(l,2)+ed(l,1))+p)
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
 ! the rectangle ratio, corrected two-point rule: Q[((x-c)f)']/Q[f']
 q=ed(l,2)-ed(l,1);p=es(l,2)-es(l,1)
 z=((es(l,2)+es(l,1))-q)/(3*(ef(l,2)-ef(l,1))-3*(ed(l,2)+ed(l,1))+p)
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
 hl=(2*k-3)*hw(l);z=hl*hl;p=z*(.5_dp-z*(1._dp/24));r=hl-hl*z*(1._dp/6)    ! 1-cos, sin of it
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
 ! the rectangle ratio, corrected two-point rule: Q[((x-c)f)']/Q[f']
 q=ed(l,2)-ed(l,1);p=es(l,2)-es(l,1)
 z=((es(l,2)+es(l,1))-q)/(3*(ef(l,2)-ef(l,1))-3*(ed(l,2)+ed(l,1))+p)
 r=z*hw(l);dd(l)=r;z=r*r
 p=z*(.5_dp-z*(1._dp/24));q=r-r*z*(1._dp/6);sn=u1(l);cn=u2(l)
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
