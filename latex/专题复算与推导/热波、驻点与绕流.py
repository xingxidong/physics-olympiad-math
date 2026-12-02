"""复算薄杆的两探头测量、圆柱外驻点以及圆周压力和 Blasius 积分。"""
import cmath
from math import pi, tau, sin, cos, log, isclose, sqrt

def near(name, actual, expected, tol=1e-8):
    assert abs(actual-expected) <= tol * max(abs(expected),1e-7), (name,actual,expected)
    print(f'{name}: {actual:.9g} (expected {expected:.9g})')

D = 2.0e-5
omega = .04
for gamma in (0, .03):
    q=cmath.sqrt(complex(gamma,omega)/D)
    x1,x2=.003,.024
    ratio=cmath.exp(-q*x2)/cmath.exp(-q*x1)
    alpha=-log(abs(ratio))/(x2-x1)
    beta=-cmath.phase(ratio)/(x2-x1)
    Da=omega/(2*alpha**2)
    Dp=omega/(2*beta**2)
    near(f'γ={gamma}, amplitude',Da,D if gamma==0 else 1e-5)
    near(f'γ={gamma}, delay',Dp,D if gamma==0 else 4e-5)
    near(f'γ={gamma}, geometric mean',sqrt(Da*Dp),D)
    near('reconstructed γ',D*(alpha**2-beta**2),gamma)
a,U,rho=0.7,2.3,1.1
for kappa in (-1.25,0,.6,1,1.25):
    circulation=4*pi*a*U*kappa
    if abs(kappa)<=1:
        zs=[a*complex(side*sqrt(1-kappa*kappa),kappa) for side in (-1,1)]
    else:
        zs=[1j*a*(kappa+(1 if kappa>0 else -1)*sqrt(kappa**2-1))]
    def w(z):
        return U*(1-(a/z)**2)+circulation/(2j*pi*z)
    assert all(abs(w(z))<1e-12 for z in zs)
    fx=fy=0.
    contour=0j
    N=8192
    for i in range(N):
        theta=tau*(i+.5)/N
        u_theta=-2*U*sin(theta)+circulation/(tau*a)
        p=.5*rho*(U*U-u_theta**2)
        fx-=p*a*cos(theta)*tau/N
        fy-=p*a*sin(theta)*tau/N
        z=3*a*cmath.exp(1j*theta)
        contour+=w(z)**2*1j*z*tau/N
    fore=1j*rho/2*contour
    near(f'κ={kappa}, force x',fx,0,tol=4e-7)
    near('force y',fy,-rho*U*circulation,tol=4e-7)
    near('Blasius',fore,complex(0,rho*U*circulation),tol=4e-7)
