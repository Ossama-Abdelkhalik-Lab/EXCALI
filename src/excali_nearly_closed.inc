! Transfers that end almost where they started (k2 <= st_qk0**4: a chord under 1.4% of R).
! x is measured from the pole whose y = k2 (v = 0 short way, pi long way), where n = m or
! m+1 half turns have passed; s = +1 short way, -1 long way:
!   y = k2+2*bb*sin(x/2)**2, T = sqrt(y)*(y*(n*pi+s*(x-sin x cos x))/(sqrt2*sin(x)**3)+s*bb/sqrt2).
!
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
z=rect2(ef,ed,es);x=x+z*h;rb=min(x,pi-x)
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
