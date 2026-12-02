"""用 Python 标准库复算修订模型；数值参数仅用于重现计算。"""
from math import cos, cosh, exp, hypot, log, pi, sin, sinh, sqrt, tanh


def bisect(f, low, high):
    flo = f(low)
    if flo * f(high) >= 0:
        raise ValueError((low, high))
    for _ in range(70):
        mid = (low + high) / 2
        if f(mid) * flo > 0:
            low = mid
        else:
            high = mid
    return (low + high) / 2


def simpson(f, a, b, n=6000):
    h = (b-a) / n
    return h/3 * (f(a) + f(b) + sum((2 if j % 2 == 0 else 4)*f(a+j*h) for j in range(1,n)))


def verify(label, actual, expected, tolerance):
    error = abs(actual - expected)
    print(f'{label}　数值 {actual:.12g}　对照 {expected:.12g}　绝对差 {error:.3g}')
    if not error <= tolerance:
        raise AssertionError(label)


def elasticity():
    epsilon = .001
    x = bisect(lambda u: u+epsilon*u**3-1, .9, 1.1)
    verify('静载非线性位移，三阶余项系数',
           (1-epsilon+3*epsilon**2-x)/epsilon**3, 12, .07)
    # 以 x=A sin z 消去转折点，直接对精确 Duffing 能量积分。
    timescale = simpson(lambda z: 1/sqrt(1+epsilon*(1+sin(z)**2)/2),0,pi/2)/(pi/2)
    verify('能量积分给弱非线性频率的一阶系数',(1/timescale-1)/epsilon,3/8,.00009)


def fastest_track():
    a, u, g, n = .73, 2*pi/3, 9.81, 24000
    # 每个圆弧以直线段代替；该段初末速度已知，耗时为 2*段长/(初速+末速)。
    previous_x = previous_y = previous_speed = time = 0.
    for i in range(1,n+1):
        t = u*i/n
        x, y = a*(t-sin(t)), a*(1-cos(t))
        speed = sqrt(2*g*y)
        time += 2*hypot(x-previous_x,y-previous_y)/(speed+previous_speed)
        previous_x, previous_y, previous_speed = x, y, speed
    verify('最速降线上各小段独立计时',time,sqrt(a/g)*u,3e-9)
    # 同一首末点的直斜线，由切向恒加速度求时。
    straight = hypot(x,y)*sqrt(2/(g*y))
    assert time < straight
    print(f'同端点直线耗时 {straight:.10g}，摆线耗时 {time:.10g}')


def chain_and_film():
    # 取 d=a=1，根据轮廓导数而非参数长度式对链长积分。
    length = 2*simpson(lambda x:hypot(1,sinh(x)),0,1)
    verify('悬链的真实弧长',length,2*sinh(1),1e-12)
    # 微小端点固定变化：对载荷等于曲线切向张力之差作独立平衡。
    verify('悬链端点张力的竖直分量（μg=1）',sinh(1),length/2,1e-12)
    peak = bisect(lambda z:z*tanh(z)-1,1,1.4)
    verify('旋转膜允许的最大半间距与环径比',peak/cosh(peak),.66274341935,1e-11)
    u = 1.
    area = 4*pi*simpson(lambda x:cosh(x)*hypot(1,sinh(x)),0,u)
    verify('旋转膜按环带积得的实际面积',area,2*pi*(u+sinh(2*u)/2),8e-12)


def contact():
    # 参数轨道用向量位置的一、二阶导数构造曲率，再投影重力。
    a,g,m,u = .6,9.81,.8,1.1
    dx,dy = a*(1+cos(u)),a*sin(u)
    ddx,ddy = -a*sin(u),a*cos(u)
    length = hypot(dx,dy)
    curvature = (dx*ddy-dy*ddx)/length**3
    y = a*(1-cos(u))
    speed_squared = 2*g*(2*a-y)
    normal = m*(speed_squared*curvature + g*dx/length)
    verify('由参数曲率求最高释放对应的支持力',normal,2*m*g*cos(u/2),2e-13)
    verify('生成圆在有限参数 π 到达的横坐标',a*(pi+sin(pi)),pi*a,1e-12)


def regression():
    def slope(x,y,w):
        weight = sum(w)
        xbar = sum(p*t for p,t in zip(w,x))/weight
        ybar = sum(p*t for p,t in zip(w,y))/weight
        return sum(p*(h-xbar)*(z-ybar) for p,h,z in zip(w,x,y))/sum(p*(h-xbar)**2 for p,h in zip(w,x))
    verify('半对数余辉寿命',-1/slope([0,2,4],[log(x) for x in (8,4,2)],[1,1,1]),2/log(2),1e-13)
    verify('双对数振动幂指数',slope([log(x) for x in (1,4,9)],[log(x) for x in (2,4,6)],[1,1,1]),.5,1e-13)
    # 让二维微小误差精确等概率地取四种组合，第一项的符号模拟公共校准。
    sigma = 1e-5
    gs = [(1+sigma*i)/(1+sigma*(.6*i+.8*j))**2 for i in (-1,1) for j in (-1,1)]
    mean = sum(gs)/4
    var = sum((g-mean)**2 for g in gs)/4
    verify('偏导传播含长度、周期正相关项',var/sigma**2,1+4-4*.6,3e-8)
    # 以 10000 个等宽样品时间方案逐项计算独立泊松率的方差。
    s,b,T = 8.,1.,1.
    best = min(range(1,10000),key=lambda n:(s+b)/(n/10000*T)+b/((1-n/10000)*T))
    verify('17.3 样品分时比例',best/10000,.75,1e-12)
    verify('17.3 柯西取等时合方差',(s+b)/(.75*T)+b/(.25*T),(sqrt(s+b)+sqrt(b))**2/T,1e-12)


if __name__ == '__main__':
    for model in (elasticity, fastest_track, chain_and_film, contact, regression):
        model()
