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
 z=rect2(ef,ed,es)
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
 z=hl*hl;p=z*(.5_dp-z*(1._dp/24));r=hl-hl*z*(1._dp/6)        ! 1-cos, sin of the half-width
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
 z=rect2(ef,ed,es)
 if(abs(z)*rect_width<=max_offset)exit
 if(ii==2.or..not.abs(z)*rect_width<.05_dp)return
 x=x+z*hl
 enddo
 r=z*hl;z=r*r;p=z*(.5_dp-z*(1._dp/24));q=r-r*z*(1._dp/6)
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
! The rectangle ratio Q[((x-c)f)']/Q[f'] over the half-width, from f and its
! scaled first and second derivatives at the two ends (corrected two-point rule).
pure real(dp) function rect2(f,d,s) result(z)
real(dp),intent(in)::f(2),d(2),s(2)
z=((s(2)+s(1))-(d(2)-d(1)))/(3*(f(2)-f(1))-3*(d(2)+d(1))+(s(2)-s(1)))
end function
! Cubic Lagrange weights at offset p from a cell's first point.
pure subroutine cubic_weights(p,w)
real(real32),intent(in)::p
real(real32),intent(out)::w(4)
w(1)=-(1._real32/6)*((p-1)*(p-2))*(p-3);w(2)=.5_real32*(p*(p-2))*(p-3);w(3)=-.5_real32*(p*(p-1))*(p-3);w(4)=(1._real32/6)*(p*(p-1))*(p-2)
end subroutine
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
z=hl*hl;p=z*(.5_dp-z*(1._dp/24));r=hl-hl*z*(1._dp/6)
do k=1,2
 ii=2*k-3;w=cn*p+sn*(ii*r)
 call pole_jet(mc,s,bb,x+ii*hl,sn+(cn*(ii*r)-sn*p),cn-w,y+bb*w,fj,tb)
 e=1/tb(1);d1=hl*tb(2)*e
 ef(k)=e;ed(k)=-d1*e;es(k)=(2*d1*d1-hl*hl*tb(3)*e)*e
enddo
z=rect2(ef,ed,es)
if(.not.abs(z)*rect_width<=max_offset)return                 ! the root lies inside the rectangle
r=z*hl;z=r*r;p=z*(.5_dp-z*(1._dp/24));q=r-r*z*(1._dp/6)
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
  z=rect2(ef,ed,es)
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
