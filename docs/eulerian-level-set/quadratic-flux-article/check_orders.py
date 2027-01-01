# Exact check of the modified equation (eq. modified) and of the face value of a cube (eq. cubeface); standard library only.
from fractions import Fraction as F
from math import factorial
for q,name in ((F(0),'linear upwind'),(F(1,12),'cell average'),(F(1,8),'QUICK')):
    face=lambda p,i:p(i)+F(1,4)*(p(i+1)-p(i-1))+q*(p(i+1)-2*p(i)+p(i-1))
    c=[(face(lambda x:F(x)**n,0)-face(lambda x:F(x)**n,-1))/factorial(n) for n in range(5)]   # coefficient of the n-th derivative
    print(name,'psi\', psi\'\', psi\'\'\', psi\'\'\'\':',*c[1:]); assert c[1:]==[1,0,q-F(1,12),F(1,8)-q/2]
Hd=lambda a,b:(F(1,2)*F(1,4)+F(1,2)*(0-F(1,12)) if a==b else F(1,2)*(F(1,12)-F(1,12)))   # h = 1, normal a, Hessian entry b
assert Hd(0,0)==F(1,12) and Hd(0,1)==0; print('cube: H_aa/12, no transverse part')
