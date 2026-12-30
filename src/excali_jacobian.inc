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
