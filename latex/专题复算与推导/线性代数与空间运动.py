"""物理竞赛数学讲义两册复算。运行 python3 check_lv.py，仅用 Python 标准库。"""

from cmath import exp, phase
from math import cos, dist, isclose, pi, radians, sin, sqrt, tan


def check(label, actual, expected, tol=1e-10):
    """每次输出实际值、参考值和绝对容差。"""
    if not isclose(actual, expected, rel_tol=0.0, abs_tol=tol):
        raise AssertionError(f"{label}: {actual} != {expected}, atol={tol}")
    print(f"{label:<20} {actual: .10f}  参考 {expected: .10f}  容差 {tol:g}")


def bisection(fn, a, b):
    fa = fn(a)
    if fa * fn(b) > 0:
        raise ValueError("区间两端应异号")
    for _ in range(60):
        mid = (a + b) / 2
        fm = fn(mid)
        if fm == 0:
            return mid
        if fa * fm <= 0:
            b = mid
        else:
            a, fa = mid, fm
    return (a + b) / 2


def thick_lens():
    # y 的单位为 cm，p 为 n*theta。逐面折射，再在玻璃内传播。
    def trace(y, p):
        p -= (1.5 - 1.0) * y / 10.0
        y += 10.0 * p / 1.5
        p -= (1.0 - 1.5) * y / -10.0
        return y, p

    a, c = trace(1, 0)
    b, d = trace(0, 1)
    check("厚透镜 det M", a * d - b * c, 1)
    check("等效焦距 / cm", -1 / c, 12)
    check("前主面偏移 / cm", (d - 1) / c, 4)
    check("后主面偏移 / cm", (1 - a) / c, -4)
    check("平行光到后顶点焦距 / cm", -a / c, 8)


def apertures():
    # 先追迹后按两处真实孔径筛选。a=1、f=10，角度网格步长 1e-5。
    for h, limits in [(0, (-.05, .05)), (2, (-.10, -.05)),
                      (3, (-.10, -.10)), (-2, (.05, .10))]:
        passed = []
        for i in range(-25000, 25001):
            theta = i / 100000.0
            y_lens = h + 20 * theta
            y_stop = y_lens + 10 * (theta - y_lens / 10)
            if max(abs(y_lens), abs(y_stop)) <= 1 + 1e-12:
                passed.append(theta)
        check(f"物高 {h}，通光下端 / rad", min(passed), limits[0], 1.1e-5)
        check(f"物高 {h}，通光上端 / rad", max(passed), limits[1], 1.1e-5)


def stokes():
    # 将主轴 Jones 场主动转 30 度，实验室基不变。
    psi = radians(30)
    ex = 2 * cos(psi) - 1j * sin(psi)
    ey = 2 * sin(psi) + 1j * cos(psi)
    terms = [abs(ex)**2 + abs(ey)**2, abs(ex)**2 - abs(ey)**2,
             2 * (ex.conjugate() * ey).real, 2 * (ex.conjugate() * ey).imag]
    for i, (value, expected) in enumerate(zip(terms, [5, 1.5, 1.5*sqrt(3), 4])):
        check(f"半轴 (2,1)，S{i}", value, expected)
    check("共轭椭圆 S3", 2 * (ex * ey.conjugate()).imag, -4)


def polarization_loop():
    h = (1, 0)
    d = (1 / sqrt(2), 1 / sqrt(2))
    r = (1 / sqrt(2), 1j / sqrt(2))

    def project(v, u):
        z = sum(x.conjugate() * y for x, y in zip(u, v))
        return tuple(z * x for x in u)

    for name, axes, sign in [("DRH", (d, r, h), -1), ("RDH", (r, d, h), 1)]:
        v = h
        for axis in axes:
            v = project(v, axis)
        z = v[0]
        check(name + " 透过率", abs(z)**2, .125)
        check(name + " 路径相位 / rad", phase(z), sign*pi/4)
        intensities = [abs(exp(1j * 2*pi*j/1024) + z)**2 for j in range(1024)]
        check(name + " 条纹可见度", (max(intensities)-min(intensities)) /
              (max(intensities)+min(intensities)), 4 * sqrt(2) / 9)


def cube_rotation():
    # 用 r'=n×r 的四阶 RK 积分旋转单位棱；实际路径弧长由短弦累加。
    def deriv(v):
        x, y, z = v
        return [(z-y)/sqrt(3), (x-z)/sqrt(3), (y-x)/sqrt(3)]

    def advance(v, k, h):
        return [a + h*b for a, b in zip(v, k)]

    v = [1., 0., 0.]
    length = 0.0
    step = 2*pi/(3*2048)
    for _ in range(2048):
        k1 = deriv(v)
        k2 = deriv(advance(v, k1, step/2))
        k3 = deriv(advance(v, k2, step/2))
        k4 = deriv(advance(v, k3, step))
        dv = [(a+2*b+2*c+d)/6 for a, b, c, d in zip(k1,k2,k3,k4)]
        w = advance(v, dv, step)
        length += dist(v, w)
        v = w
    check("立方体末点到 +y 的距离", dist(v, (0, 1, 0)), 0)
    check("单位棱点圆弧长", length, (2*pi/3)*sqrt(2/3), 1e-7)


def suspended_cone():
    # m=g=h=r=1，omega=5。尖端相对质心的力臂为 3h/4，T_z=1。
    omega = .75 / (.30 * 5)
    check("悬挂锥进动角速度", omega, .5)

    def radial_imbalance(angle):
        tension = 1 / cos(angle)
        return tension*sin(angle) - omega**2*(.75+.5*sin(angle))

    tilt = bisection(radial_imbalance, 0, radians(70))
    check("悬杆外偏角 / rad", tilt, .2104495301791331)
    check("悬杆拉力 / mg", 1/cos(tilt), 1.0225606462340822)


def tilted_cone():
    # 用固定 Euler 角速度时拉格朗日函数的倾角驻值独立求双支。
    theta = pi/6
    spin = 4
    def lagrangian(angle, rate):
        return (.75 * (rate*cos(angle))**2 / 2
                + .30 * (spin+rate*sin(angle))**2 / 2
                - .75 * sin(angle))

    def tilt_derivative(rate):
        h = 1e-5
        return (lagrangian(theta+h, rate)-lagrangian(theta-h, rate))/(2*h)

    slow = bisection(tilt_derivative, 0, 2)
    fast = bisection(tilt_derivative, 3, 6)
    check("固定锥慢支 / rad s^-1", slow, .7230160350515666, 1e-8)
    check("固定锥快支 / rad s^-1", fast, 4.610317298281767, 1e-8)
    for rate in [slow, fast]:
        axial_spin = spin + rate*sin(theta)
        check("轴向读数代回力矩式", -.75*sin(theta)*rate**2+.30*axial_spin*rate,
              .75, 1e-8)


def screw_axis():
    # 通过比较 O 和任意 O' 的刚体速度反读轴上点，带负轴向滑移。
    u, w, omega = 3, -4, 2
    moving_origin = (.4, -.7, 1.1)
    def from_o(v):
        x, y, _ = v
        return (u-omega*y, omega*x, w)
    vx, vy, vz = from_o(moving_origin)
    x0, y0, _ = moving_origin
    center = (x0-vy/omega, y0+vx/omega, 0)
    check("换原点后的螺旋轴位置", dist(center, (0,1.5,0)), 0)
    check("轴上速度距 (0,0,-4)", dist(from_o(center), (0,0,-4)), 0)
    check("A 点速度距 (3,3,-4)", dist(from_o((u/omega,0,0)), (3,3,-4)), 0)


if __name__ == "__main__":
    for case in (thick_lens, apertures, stokes, polarization_loop,
                 cube_rotation, screw_axis, suspended_cone, tilted_cone):
        print("\n" + case.__name__)
        case()
