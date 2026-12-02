#!/usr/bin/env python3
"""六册竞赛讲义续校：四道数物与四道场论的独立计算。仅用 Python 标准库。"""
import cmath
import math

PI = math.pi


def simpson(f, a, b, n=1600):
    """等间距复合 Simpson，实数和复数被积函数均可。"""
    if n <= 0 or n % 2:
        raise ValueError("分段数须为正偶数")
    h = (b - a) / n
    inside = sum((4 if i % 2 else 2) * f(a + i*h) for i in range(1, n))
    return h * (f(a) + inside + f(b)) / 3


def bisect(f, a, b):
    fa = f(a)
    if fa * f(b) >= 0:
        raise ValueError("根未由异号端点夹住")
    for _ in range(64):
        c = (a+b)/2
        fc = f(c)
        if fc == 0:
            return c
        if fa*fc < 0:
            b = c
        else:
            a, fa = c, fc
    return (a+b)/2


def compare(name, value, textbook, tolerance):
    error = abs(value-textbook)
    print(f"  {name}  实算 {value:.11g}，对照 {textbook:.11g}，绝对误差 {error:.3g}")
    if not math.isfinite(error) or error > tolerance:
        raise AssertionError(f"{name} 误差超过 {tolerance:g}")


def membrane():
    print("数物 · 贝塞尔方程的权与本征函数：单位圆，轴对称，圆缘固定")
    # 平面波绕方位平均，构造轴对称振型，未使用 Bessel 库或零点表。
    def radial(z):
        return simpson(lambda t: math.cos(z*math.cos(t)), 0, PI, 64)/PI
    k1, k2 = bisect(radial,2,3), bisect(radial,5,6)
    inner = simpson(lambda r:r*radial(k1*r)*radial(k2*r),0,1)
    compare("面积加权的交叉投影",inner,0,2e-12)
    compare("第二模节圆 r/R",bisect(lambda r:radial(k2*r),.2,.7),.4357,5e-5)
    compare("第二与第一本征频率之比",k2/k1,2.2954,5e-5)


def fresnel_disk():
    print("数物 · 圆孔轴上菲涅耳场：L=1、λ=2×10⁻⁶，入射平面波")
    # 第一 Rayleigh–Sommerfeld 积分保留 D=sqrt(L²+r²) 和倾斜因子。
    # 讲义给出二次相位近似；两者之间保留的差是近轴模型误差。
    L, wavelength = 1.0, 2e-6
    k = 2*PI/wavelength
    for n in (1, 1.5, 2):
        a = math.sqrt(n*wavelength*L)
        def ring(r):
            dist=math.hypot(L,r)
            phase=k*r*r/(dist+L)
            return L*r*cmath.exp(1j*phase)*(1-1j*k*dist)/dist**3
        u = simpson(ring,0,a)
        approx = 1-cmath.exp(1j*n*PI)
        compare(f"菲涅耳数 {n:g} 的相对复振幅",u,approx,1.1e-5)
        compare(f"菲涅耳数 {n:g} 的相对强度",abs(u)**2,abs(approx)**2,2e-5)


def shoot_ground(depth, lo, hi):
    """取 ℏ²/(2m)=1，从宽一的阱左壁传播 (ψ,ψ′) 到右壁。"""
    def remaining(e):
        k, alpha = math.sqrt(e), math.sqrt(depth-e)
        # 左壁 (1,alpha)，右壁要求 ψ′+alpha ψ=0。
        value = math.cos(k)+alpha*math.sin(k)/k
        slope = -k*math.sin(k)+alpha*math.cos(k)
        return slope+alpha*value
    return bisect(remaining,lo,hi)


def finite_quantization():
    print("数物 · 有限深方阱的相位量子条件：L=1，按图给出的左、右尾斜率匹配")
    k = 3*PI/4
    alpha = k*math.tan(3*PI/8)
    depth = k*k+alpha*alpha
    e = shoot_ground(depth,3,8)
    compare("E/V₀ 与题图能级",e/depth,math.sin(PI/8)**2,1e-12)
    compare("阱内波数",math.sqrt(e),k,1e-12)
    # 解图使用横坐标 0 至 3，指数曲线的图上斜率相应除以三。
    compare("解图中的无量纲衰减率",math.sqrt(depth-e)/3,1.896119,5e-7)


def finite_tail():
    print("数物 · 一个能精确计算尾部概率的有限阱：a=1，ℏ²/(2m)=1")
    # 单独改变阱外 V0。Hellmann–Feynman 关系给出 dE/dV0=阱外概率。
    depth = PI**2/2
    e = shoot_ground(depth,1,4)
    dv=1e-4
    derivative=(shoot_ground(depth+dv,1,4)-shoot_ground(depth-dv,1,4))/(2*dv)
    compare("E/V₀",e/depth,.5,1e-13)
    compare("由微扰斜率求阱外概率",derivative,2/(PI+4),3e-10)


def sphere():
    print("场论 · 接地球与中性孤立球：R=1，d=2，q=1，1/(4πε₀)=1")
    R,d=1.,2.
    def D(u):return math.sqrt(d*d+R*R-2*d*R*u)
    for neutral in (False,True):
        # 在实际导体球面电荷上积分，不以球内像电荷计算点电荷所受力。
        def sigma(u):
            return (float(neutral)/d-(d*d-R*R)/D(u)**3)/(4*PI*R)
        charge=2*PI*R*R*simpson(sigma,-1,1,4000)
        force=2*PI*R*R*simpson(lambda u:sigma(u)*(d-R*u)/D(u)**3,-1,1,4000)
        tag="孤立" if neutral else "接地"
        compare(tag+"球总电荷",charge,0 if neutral else -R/d,2e-11)
        compare(tag+"球产生的轴向力",force,-R*d/(d*d-R*R)**2+float(neutral)*R/d**3,4e-11)


def eccentric():
    print("场论 · 偏心圆柱电容与横向力：R=3，a=1，d=0.8，λ=ε₀=1")
    R,a,d=3.,1.,.8
    center=(R*R+d*d-a*a)/(2*d)
    v=center+math.sqrt(center**2-R**2)
    u=R*R/v
    def components(t):
        nx,ny=math.cos(t),math.sin(t);x,y=d+a*nx,a*ny
        def source(f):
            dx=x-f;factor=1/(2*PI*(dx*dx+y*y))
            return complex(dx,y)*factor
        field=source(u)-source(v)
        normal=complex(nx,ny)
        return field,normal
    def integrand(t):
        field,normal=components(t)
        return abs(field)**2*a*normal/2
    force=simpson(integrand,0,2*PI)
    K=((R+a)**2-d*d)*((R-a)**2-d*d)
    compare("Maxwell 压力积分的合力 x+iy",force,d/(2*PI*math.sqrt(K)),2e-13)
    compare("五个取样角中的最大切向场",max(abs((components(t)[0]*components(t)[1].conjugate()).imag) for t in (0,.6,1,1.7,2.4)),0,2e-13)


def cavity():
    print("场论 · 圆柱空腔中心的线偶极：a=d=ε₀=1，无限接地柱壁")
    def induced(pt):
        def strip(t):
            wall=complex(math.cos(t),math.sin(t))
            dr=pt-wall
            sigma=-math.cos(t)/PI
            return sigma*dr/(2*PI*abs(dr)**2)
        return simpson(strip,0,2*PI)
    for point in (0j,.42+.3j,-.6+.21j):
        compare(f"壁面线源直接积分，观测点 {point}",induced(point),1/(2*PI),2e-12)


def rotation():
    print("场论 · 旋转的非轴对称磁场：R=K=1，t=0")
    # 将书中的内场直接沿不以原点为心的闭路积分，与变化磁通核对。
    b=.22
    def circulation(s):
        def tangent(t):
            x,y=b*math.cos(t),s+b*math.sin(t)
            ex,ey=-(2-x*x-3*y*y)/8,-x*y/4
            return b*(-ex*math.sin(t)+ey*math.cos(t))
        return simpson(tangent,0,2*PI)
    for s in (-.45,0.,.45):
        compare(f"圆心高度 {s:g} 的逆时针环量",circulation(s),-s*PI*b*b,4e-15)
    # 由二维 ln|r-r′| 源核独立积出一处外场，与分段解相比。
    point=complex(2.2,.3)
    def layer(r):
        def az(t):
            z=r*cmath.exp(1j*t);d=point-z
            return -1j*z.imag*d*r/(2*PI*abs(d)**2)
        return simpson(az,0,2*PI,96)
    actual=simpson(layer,0,1,80)
    expected=-cmath.exp(2j*cmath.phase(point))/(8*abs(point)**2)
    compare("外区格林核积分的 Ex+iEy",actual,expected,1e-11)


if __name__ == "__main__":
    for case in (membrane, fresnel_disk, finite_quantization, finite_tail, sphere, eccentric, cavity, rotation):
        case()
    print("八道题的全部数值对照通过。")
