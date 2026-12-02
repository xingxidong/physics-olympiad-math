"""新版线性代数与矢量运算算例复算。只需 Python 3 标准库，失败返回非零。"""
from math import atan, atan2, cos, hypot, pi, sin, sqrt

TALLY = []


def check(label, numerical, analytical, tolerance):
    err = abs(numerical - analytical)
    TALLY.append(err <= tolerance)
    print(f'{"通过" if err <= tolerance else "未通过"}  {label}  '
          f'数值={numerical:.12g}  解析={analytical:.12g}  |差|={err:.3g}  限值={tolerance:g}')


def solve(matrix, rhs):
    """带部分选主元的稠密消元，输入矩阵保留原值。"""
    rows = [list(row) + [b] for row, b in zip(matrix, rhs)]
    size = len(rows)
    for j in range(size):
        pivot = max(range(j, size), key=lambda i: abs(rows[i][j]))
        if abs(rows[pivot][j]) < 1e-12:
            raise ArithmeticError('矩阵奇异')
        rows[pivot], rows[j] = rows[j], rows[pivot]
        divisor = rows[j][j]
        rows[j] = [v / divisor for v in rows[j]]
        for i in range(size):
            if i != j:
                scale = rows[i][j]
                rows[i] = [u - scale*v for u,v in zip(rows[i], rows[j])]
    return [r[-1] for r in rows]


def multiply(matrix, vector):
    return [sum(a*b for a,b in zip(row,vector)) for row in matrix]


def square_matrix(R, diagonal=0., removed=()):
    """B接地，按AB,BC,CD,DA逐边应用欧姆定律形成A,C,D的节点方程。"""
    M = [[0.]*3 for i in range(3)]
    edges = [('AB',0,None),('BC',None,1),('CD',1,2),('DA',2,0),('DB',2,None)]
    for name, a, b in edges:
        g = diagonal if name == 'DB' else 1/R
        if name in removed:
            continue
        for k in (a,b):
            if k is not None:
                M[k][k] += g
        if a is not None and b is not None:
            M[a][b] -= g
            M[b][a] -= g
    return M


def linear_tests():
    print('线代3.6　面内应力 [[8,3],[3,0]] MPa，平面应力，E=200 GPa，泊松比0.30。')
    # Independent traction calculation on each cut. No use of the characteristic polynomial.
    def shear(theta):
        c,s = cos(theta),sin(theta)
        tx,ty = 8*c+3*s,3*c
        return -s*tx+c*ty

    lo,hi = 0.,pi/4
    for _ in range(55):
        mid = (lo+hi)/2
        if shear(mid) > 0: lo = mid
        else: hi = mid
    angle=(lo+hi)/2
    check('逐截面切应力过零所给主轴角 / rad',angle,atan(1/3),1e-13)
    # Construct strain in the original axes before rotating to the measured direction.
    for t,expected in [(angle,46.5),(angle+pi/2,-18.5)]:
        c,s=cos(t),sin(t)
        strain=(8*c*c-0.3*8*s*s+2*(1+0.3)*3*c*s)/200000
        check('轴上应变 / 微应变',1e6*strain,expected,1e-9)

    print('线代10.2–10.3　四边各为2 Ω，B接地；按各实际边重新组装节点电导矩阵。')
    R=2.
    M0=square_matrix(R)
    Gcols=[solve(M0,[float(i==j) for i in range(3)]) for j in range(3)]
    for r in (0.25,2.,11.):
        with_edge=square_matrix(R,1/r)
        potentials=solve(with_edge,[1.,0.,0.])
        check(f'正跨阻 r={r:g} Ω 时 AB 端阻 / Ω',potentials[0],
              3*R/4-R*R/(4*(r+R)),2e-12)
        discrepancy=0.
        for j in range(3):
            actual=solve(with_edge,[float(i==j) for i in range(3)])
            for i in range(3):
                predicted=Gcols[j][i] - Gcols[2][i]*Gcols[j][2]/(r+Gcols[2][2])
                discrepancy=max(discrepancy,abs(actual[i]-predicted))
        check(f'r={r:g} Ω 逆矩阵各元最大偏差 / Ω',discrepancy,0.,1e-11)
    check('拆除原边AB后的端阻 / Ω',solve(square_matrix(R,removed=('AB',)),[1.,0.,0.])[0],3*R,1e-12)
    active=square_matrix(R,-1/R)
    zero_mode=Gcols[2]
    check('有源对角支路 r=-R 下 Gd 的节点残差',max(map(abs,multiply(active,zero_mode))),0.,1e-12)
    check('有源失配：A送流B抽流时电流与零模的内积',zero_mode[0],R/2,1e-12)
    check('有源相容：A送流C抽流时电流与零模的内积',zero_mode[0]-zero_mode[1],0.,1e-12)


def scattering(b, charge_sign):
    # In units v∞=1, |potential coefficient per unit mass|=1.
    # Solve the differential form of angular momentum + radial Newton's equation
    # u'' = -u - sign/b² starting from the incoming asymptote with u=0, u'=1/b.
    step=0.0001
    phi,u,w=0.,0.,1/b
    source=-charge_sign/(b*b)
    while phi < 2*pi:
        k1u,k1w=w,source-u
        k2u,k2w=w+0.5*step*k1w,source-u-0.5*step*k1u
        k3u,k3w=w+0.5*step*k2w,source-u-0.5*step*k2u
        k4u,k4w=w+step*k3w,source-u-step*k3u
        new_u=u+step*(k1u+2*k2u+2*k3u+k4u)/6
        w+=step*(k1w+2*k2w+2*k3w+k4w)/6
        if new_u <= 0 and u > 0:
            phi+=step*u/(u-new_u)
            return abs(phi-pi)
        phi,u=phi+step,new_u
    raise ArithmeticError('未在一次回转内找到出射渐近方向')


def vector_tests():
    print('矢量1.3　以μ=r₁=1，r₂=3，辛Verlet推进近点切向出发的引力轨道至半周期。')
    radius=1.; ratio=3.; semimajor=(1+ratio)/2
    speed=sqrt(2*ratio/(1+ratio)); duration=pi*semimajor**1.5
    steps=20000; dt=duration/steps
    x,y,vx,vy=radius,0.,0.,speed
    for _ in range(steps):
        rinv3=(x*x+y*y)**(-1.5)
        vx-=0.5*dt*x*rinv3; vy-=0.5*dt*y*rinv3
        x+=dt*vx; y+=dt*vy
        rinv3=(x*x+y*y)**(-1.5)
        vx-=0.5*dt*x*rinv3; vy-=0.5*dt*y*rinv3
    check('半周后触及的外圆半径',hypot(x,y),ratio,1e-6)
    check('外圆圆化速度增量',1/sqrt(ratio)-hypot(vx,vy),
          (1-sqrt(2/(1+ratio)))/sqrt(ratio),1e-6)
    print('矢量1.3　引力和斥力取单位势参数、单位质量与来速；按径向牛顿方程数值推进。')
    b=1.8
    for s in (-1,1):
        check('引力偏角' if s<0 else '卢瑟福斥力偏角',scattering(b,s),2*atan(1/b),2e-8)
    h=0.001
    small,large=scattering(b+h,1),scattering(b-h,1)
    d_area=pi*((b+h)**2-(b-h)**2)
    d_omega=2*pi*(cos(small)-cos(large))
    angle=2*atan(1/b)
    check('入射环带面积除以数值出射立体角',d_area/d_omega,(0.5/sin(angle/2)**2)**2,1.5e-5)
    f=0.9; plane=4
    residual=0.
    for i in range(61):
        rho=1.6*i/60; z=rho*rho/(4*f)
        residual=max(residual,abs((plane-z+hypot(rho,z-f))-(plane+f)))
    check('抛物面61条射线的几何路程偏差',residual,0.,1e-13)

    print('矢量3.2　平面三角孔顶点为三个正轴单位点。直接在孔面累加投影面元。')
    # Triangular centroid quadrature. On x+y+z=1 the oriented area vector is
    # (1,1,1) dx dy. The cosine for a Lambert source contributes z/r.
    n=260; total=lambert=0.
    for i in range(n):
        for j in range(n-i):
            offsets=(1/3,2/3) if i+j<n-1 else (1/3,)
            for off in offsets:
                x,y=(i+off)/n,(j+off)/n
                z=1-x-y; r=sqrt(x*x+y*y+z*z)
                d_omega=1/(2*n*n*r**3)
                total+=d_omega;lambert+=d_omega*z/r
    check('三角孔各向同性收光份额',total/(4*pi),1/8,2e-6)
    check('同一孔的朗伯半球收光份额',lambert/pi,1/4,4e-6)
    print('矢量9.2　在笛卡儿系求位置二阶差分，再投影到瞬时柱坐标基。')
    def pos(t):
        s=2+.7*t+.15*t*t;angle=.3+1.4*t+.25*t*t
        return s*cos(angle),s*sin(angle),.1-.3*t+.3*t*t
    h=0.0001
    pos_plus,pos_zero,pos_minus=pos(h),pos(0.),pos(-h)
    ax,ay,az=[(p+m-2*c)/(h*h) for p,c,m in zip(pos_plus,pos_zero,pos_minus)]
    check('加速度径向分量',ax*cos(.3)+ay*sin(.3),.3-2*1.4**2,2e-6)
    check('加速度方位分量',-ax*sin(.3)+ay*cos(.3),2*.5+2*.7*1.4,2e-6)
    check('加速度轴向分量',az,.6,2e-6)
    # Integrate the bead equation in the ring coordinate and sum the motor work.
    mass0, radius, offset, omega, gravity = 0.62, 0.91, 1.48, 2.2, 9.81
    def rhs(state):
        angle, rate = state[:2]
        distance = offset+radius*sin(angle)
        distance_rate = radius*cos(angle)*rate
        torque_power = 2*mass0*omega**2*distance*distance_rate
        return rate, (omega**2*distance*cos(angle)-gravity*sin(angle))/radius, torque_power
    def energy(state):
        angle, rate = state[:2]
        distance = offset+radius*sin(angle)
        height = -radius*cos(angle)
        return mass0*((radius*rate)**2+(omega*distance)**2)/2+mass0*gravity*height, mass0*omega*distance**2
    state = (0.25, -1.1, 0.0)
    e0,l0 = energy(state)
    step = .0005
    for _ in range(2400):
        k1 = rhs(state)
        k2 = rhs(tuple(c+step*d/2 for c,d in zip(state,k1)))
        k3 = rhs(tuple(c+step*d/2 for c,d in zip(state,k2)))
        k4 = rhs(tuple(c+step*d for c,d in zip(state,k3)))
        state = tuple(c+step*(a+2*b+2*d+e)/6 for c,a,b,d,e in zip(state,k1,k2,k3,k4))
    e1,l1 = energy(state)
    check('小珠机械能增量与电机输功', e1-e0, state[2], 2e-8)
    check('小珠转动系雅可比积分', e1-omega*l1, e0-omega*l0, 2e-8)
    # Slice perpendicular to x in Cartesian coordinates, not into cylindrical shells.
    # strip inertia per unit density/height is integral of (x²+y²) over the strip.
    n=50000; width=4/n; mass=moment=0
    for i in range(n):
        x=-2+(i+.5)*width
        outer=sqrt(max(0,4-x*x)); inner=sqrt(max(0,1-x*x))
        mass+=2*width*(outer-inner)
        moment+=2*width*(x*x*(outer-inner)+(outer**3-inner**3)/3)
    check('厚壁圆筒截条积分 I/M（内外半径1、2）',moment/mass,2.5,4e-7)


if __name__=='__main__':
    linear_tests()
    vector_tests()
    print(f'{sum(TALLY)}/{len(TALLY)} 项通过')
    raise SystemExit(0 if all(TALLY) else 1)
