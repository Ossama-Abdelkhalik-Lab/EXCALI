! solve_block's formulas for one case, straight-line (solve_block documents them).
! status 0: solved; -9: left to excali_one's stages.
pure subroutine solve_case(r1,r2,tof,dir,v1,v2,st,hf,nr,br)
real(dp),intent(in)::r1(3),r2(3),tof
integer,intent(in)::dir,nr,br
real(dp),intent(out)::v1(3),v2(3)
integer,intent(out)::st,hf
real(dp)::n1,n2,nn,rr,d,p,q,r,z,w,y,e1(3),e2(3),dx(3),c(3),cc,a2,b2,as,b,ab,k2,t,th,ds,dr
real(dp)::a,cf,yc,f,f1,f2,f3,f4,g,g1,g2,g3,g4,y0,y1,y2,q1,q2,q3,q4,iq,is,e,ee,t1,t2,t3,t4,cs,s22,yy,sh,ch,sn,cn,x,mc,sgn,rb,sig,s4,cm,vs,mu,pole,span,i1,i2,x1,x2
real(real32)::wk(4),wt(4),r4(4),m1
integer::j,k,h,ii
logical::fg
st=-9;hf=0
if(abs(dir)/=1.or.nr<0)return
n1=sqrt(r1(1)*r1(1)+r1(2)*r1(2)+r1(3)*r1(3));n2=sqrt(r2(1)*r2(1)+r2(2)*r2(2)+r2(3)*r2(3))
d=r1(1)*r2(1)+r1(2)*r2(2)+r1(3)*r2(3);dx=r2-r1
e1=r2-(d/(n1*n1))*r1
c(1)=r1(2)*e1(3)-r1(3)*e1(2);c(2)=r1(3)*e1(1)-r1(1)*e1(3);c(3)=r1(1)*e1(2)-r1(2)*e1(1)
cc=c(1)*c(1)+c(2)*c(2)+c(3)*c(3);nn=n1*n2;rr=n1+n2
if(d>=0)then
 a2=nn+d;b2=cc/a2
else
 b2=nn-d;a2=cc/b2
endif
r=sqrt(a2);p=sqrt2*r;ds=dir;as=ds*r;b=ds*p/rr;ab=p/rr
k2=(dx(1)*dx(1)+dx(2)*dx(2)+dx(3)*dx(3))/(rr*(rr+p))
t=tof/(rr*sqrt(rr))
if(.not.(rr>1e-50_dp.and.rr<1e50_dp.and.t>1e-30_dp.and.t<1e30_dp.and.cc>6e-29_dp*nn**2))return
dr=(dx(1)*(r1(1)+r2(1))+dx(2)*(r1(2)+r2(2))+dx(3)*(r1(3)+r2(3)))/rr
th=pi/(2*sqrt2)+b*rsqrt2;fg=.false.
if(nr==0.and.t<th)then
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
 cs=cf*(1+((wt(1)*r4(1)+wt(2)*r4(2))+(wt(3)*r4(3)+wt(4)*r4(4)))*yc)
 if(cs<=1.6_dp)then
  w=1-cs;a=b*rsqrt2;p=w/(st_ga-w);z=p*p;q=z*z;r=q*q
  f=(((st_f0(0)+p*st_f0(1))+z*(st_f0(2)+p*st_f0(3)))+q*((st_f0(4)+p*st_f0(5))+z*(st_f0(6)+p*st_f0(7)))) &
    +r*((((st_f0(8)+p*st_f0(9))+z*(st_f0(10)+p*st_f0(11)))+q*((st_f0(12)+p*st_f0(13))+z*(st_f0(14)+p*st_f0(15))))+r*((st_f0(16)+p*st_f0(17))+z*(st_f0(18)+p*st_f0(19))+q*st_f0(20)))
  f=st_f00+p*f
  f1=(((st_f1(0)+p*st_f1(1))+z*(st_f1(2)+p*st_f1(3)))+q*((st_f1(4)+p*st_f1(5))+z*(st_f1(6)+p*st_f1(7)))) &
    +r*(((st_f1(8)+p*st_f1(9))+z*(st_f1(10)+p*st_f1(11)))+q*((st_f1(12)+p*st_f1(13))+z*st_f1(14)))
  f2=(((st_f2(0)+p*st_f2(1))+z*(st_f2(2)+p*st_f2(3)))+q*((st_f2(4)+p*st_f2(5))+z*(st_f2(6)+p*st_f2(7))))+r*((st_f2(8)+p*st_f2(9))+z*(st_f2(10)+p*st_f2(11)))
  f3=(((st_f3(0)+p*st_f3(1))+z*(st_f3(2)+p*st_f3(3)))+q*((st_f3(4)+p*st_f3(5))+z*(st_f3(6)+p*st_f3(7))))+r*st_f3(8)
  y=y0+b*w;g=y*f+a
 else
  r=(cs-1)*(cs+1);sh=sqrt(r);is=1/sh;w=log(cs+sh);y=1-b*cs;z=is*is
  g=((cs-b)*z-y*w*(z*is))*rsqrt2;f=(sh*cs-w)*rsqrt2*(z*is)
  f1=-(sqrt2-3*cs*f)*z;f2=-(3*f-5*cs*f1)*z;f3=-(8*f1-7*cs*f2)*z
 endif
 y1=b;q=sqrt(y);iq=1/q
 q1=.5_dp*y1*iq;q2=-q1*q1*iq;q3=-3*q1*q2*iq
 g1=y1*f+y*f1;g2=2*y1*f1+y*f2;g3=3*y1*f2+y*f3
 e=q*g-t
 t1=q1*g+q*g1;t2=q2*g+2*q1*g1+q*g2;t3=q3*g+3*(q2*g1+q1*g2)+q*g3
 z=-e*(t1*t1-.5_dp*e*t2)/(t1*(t1*t1-e*t2)+e*e*t3*(1._dp/6))
 if(cs<=1.6_dp)then
  w=w+z;x=1-w;s22=w*(2-w)
 else
  x=cs-z;s22=-((cs-1)-z)*((cs+1)-z)
 endif
 if(.not.abs(z)*ab<=max_correction*min((1+x)*ab,y))return
 if(b*(2*x-1)>1)then
  yy=y+y1*z;fg=.true.
 else
  p=t/(g+z*(g1+z*(.5_dp*g2+z*(1._dp/6)*g3)));yy=p*p
 endif
 cs=x;if(b>0.and.abs(cs-1)<.05_dp)fg=.true.
else
 if(k2<=st_qk0**4)return
 w=sqrt(sqrt(k2))-st_qk0
 if(nr==0)then
  ! High side: x = pi-v by a table.
  h=merge(1,2,b>0);rb=cbrt_start(th/t);z=rb*((st_nhigh-1)/st_ex);w=w*((st_nhigh-1)/(1-st_qk0))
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
  mu=1._dp/nr;p=nr/t;r=cbrt_start(p);z=r*r*r;r=r*(z+2*p)/(2*z+p);m1=real(mu,real32)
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
  if(.not.s4>st_qs0**4*1.0001_dp)return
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
  x=((wt(1)*r4(1)+wt(2)*r4(2))+(wt(3)*r4(3)+wt(4)*r4(4)))*r*span/((1+sig)*(1-sig+sig*sig*span*cm/(2*cpi*cbrt_start(pole)*sqrt(y0))))
  rb=min(x,span-x);sgn=-br;b=-q
  if(x>pi/2)then                                            ! measure from the other pole
   x=pi-x;rb=min(rb,x);mc=mc-br*pi;y0=2-y0;sgn=br;b=q
  endif
 endif
 p=x/2;z=p*p;q=z*z;r=q*q
 sh=p+p*z*(((-rf(3)+z*rf(5))+q*(-rf(7)+z*rf(9)))+r*((-rf(11)+z*rf(13))-q*rf(15)))
 ch=1+z*(((-rf(2)+z*rf(4))+q*(-rf(6)+z*rf(8)))+r*((-rf(10)+z*rf(12))+q*(-rf(14)+z*rf(16))))
 sn=2*sh*ch;cn=(ch-sh)*(ch+sh)
 y=y0+2*b*sh*sh;q=sqrt(y);is=1/sn;iq=1/q
 f=(mc+sgn*(x-sn*cn))/(sqrt2*(sn*sn*sn))
 f1=(sgn*sqrt2-3*cn*f)*is;f2=(3*sn*f-4*cn*f1)*is
 f3=(3*cn*f+7*sn*f1-5*cn*f2)*is;f4=(12*sn*f2+10*cn*f1-3*sn*f-6*cn*f3)*is
 y1=b*sn;y2=b*cn
 q1=.5_dp*y1*iq;q2=(.5_dp*y2-q1*q1)*iq;q3=(-.5_dp*y1-3*q1*q2)*iq;q4=(-.5_dp*y2-4*q1*q3-3*q2*q2)*iq
 g=y*f+sgn*b*rsqrt2;g1=y1*f+y*f1;g2=y2*f+2*y1*f1+y*f2;g3=-y1*f+3*(y2*f1+y1*f2)+y*f3;g4=-y2*f-4*y1*f1+6*y2*f2+4*y1*f3+y*f4
 e=q*g-t;ee=e*e
 t1=q1*g+q*g1;t2=.5_dp*(q2*g+2*q1*g1+q*g2)*e;t3=(1._dp/6)*(q3*g+3*(q2*g1+q1*g2)+q*g3)*ee
 t4=(1._dp/24)*(q4*g+4*(q3*g1+q1*g3)+6*q2*g2+q*g4)*(ee*e)
 a=t1*t1-t2;f=t1*(a-t2)+t3
 r=-e*f/(t1*(f+t3)-t2*a-t4)
 if(.not.abs(r)<=max_correction*rb)return
 z=r*r;p=r-r*z*(1._dp/6)
 w=sn+(cn*p-.5_dp*z*sn);s22=w*w;cs=sgn*(cn-(sn*p+.5_dp*z*cn))
 yy=y+(y1*r+.5_dp*z*y2-y1*z*r*(1._dp/6))
endif
st=0;if(cc<1e-8_dp*nn**2)hf=1
! Velocities.
z=1/sqrt(rr*yy);y=z/as;w=rr*yy
i1=abs(dr+w)-.5_dp*abs(dr);i2=abs(dr-w)-.5_dp*abs(dr)
if((fg.and.a2>.18_dp*nn).or.(a2>1.5_dp*nn.and.i1>0.and.i2>0))then
 q=w*y;dx=y*dx                                              ! Lagrange f,g
 v1=(q/n1)*r1+dx;v2=dx-(q/n2)*r2
 return
endif
p=sqrt2*cs;q=as/n1;r=as/n2;x1=q-p;x2=r-p
if(as*cs>0)then                                             ! radial terms without cancellation
 i1=1/nn;w=2*s22-i1*b2;g=i1*a2*dr
 if(abs(q+p)>.5_dp)x1=(w+g/n1)/(q+p)
 if(abs(r+p)>.5_dp)x2=(w-g/n2)/(r+p)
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
! Cubic Lagrange weights at offset p from a cell's first point.
pure subroutine cubic_weights(p,w)
real(real32),intent(in)::p
real(real32),intent(out)::w(4)
w(1)=-(1._real32/6)*((p-1)*(p-2))*(p-3);w(2)=.5_real32*(p*(p-2))*(p-3);w(3)=-.5_real32*(p*(p-1))*(p-3);w(4)=(1._real32/6)*(p*(p-1))*(p-2)
end subroutine
