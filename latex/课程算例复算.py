#!/usr/bin/env python3
"""六册物理竞赛数学讲义的确定性复算。运行：python3 课程算例复算.py

每项列出场景、代入参数、书中的解析预期和绝对误差容限。
数值方法独立进行积分、运动推进、离散方程求解或射线追迹。
若有任一项超过容限，进程返回非零退出码。仅依赖 Python 标准库。
"""
import cmath
from math import asin, atan, cos, cosh, degrees, exp, hypot, log, pi, radians, sin, sqrt, tanh
from typing import NamedTuple, Callable


def midpoint(function, left, right, count=8192):
    width = (right - left) / count
    return width * sum(function(left + (i + 0.5) * width) for i in range(count))


def tridiagonal(lower, diagonal, upper, rhs):
    """消去三对角矩阵下对角，回代。可用于实系数与复系数方程。"""
    d = list(diagonal)
    y = list(rhs)
    for i in range(1, len(d)):
        multiplier = lower[i - 1] / d[i - 1]
        d[i] -= multiplier * upper[i - 1]
        y[i] -= multiplier * y[i - 1]
    y[-1] /= d[-1]
    for i in range(len(y) - 2, -1, -1):
        y[i] = (y[i] - upper[i] * y[i + 1]) / d[i]
    return y


def drag_return():
    # 令 s=t/τ，长度单位为 gτ²。对 y'=v, v'=-1-v 做二阶中点推进。
    step = 0.0001
    time, height, velocity = 0.0, 0.0, 1.0
    while time < 3.0:
        middle_v = velocity + step * (-1 - velocity) / 2
        next_height = height + step * middle_v
        next_v = velocity + step * (-1 - middle_v)
        if next_height < 0:
            return time + step * height / (height - next_height)
        time, height, velocity = time + step, next_height, next_v
    raise ArithmeticError("在指定时间内未返回出发高度")


def cycloid_time():
    # 从给定的摆线轨迹重建弧长元，经能量守恒积分第一次下滑时间。
    b, gravity, release = 2.7, 9.81, 1.8

    def time_density(z):
        u = release * (1 - z * z)
        dx_du = b * (1 + cos(u)) / 4
        dy_du = b * sin(u) / 4
        drop = b * sin((release + u) / 2) * sin((release - u) / 2) / 2
        return hypot(dx_du, dy_du) * (2 * release * z) / sqrt(2 * gravity * drop)

    return midpoint(time_density, 0, 1)


def drain_interval():
    # 在水深坐标直接积分 A/q(h)。采用有理化的正流量根。
    area, a, b = 2.0, 3.0, 0.5
    q0, q1 = 4.0, 0.8

    def time_per_height(h):
        flow = 2 * h / (a + sqrt(a * a + 4 * b * h))
        return area / flow

    return midpoint(time_per_height, a*q1+b*q1*q1, a*q0+b*q0*q0, 32768)


def smallest_bead_frequency_squared():
    # 固定端三珠链的三个局部受力方程形成 K。反幂迭代收敛到最低模。
    shape = [1.0, 0.4, 0.2]
    for _ in range(32):
        displacement = tridiagonal([-1, -1], [2, 2, 2], [-1, -1], shape)
        norm = sqrt(sum(x * x for x in displacement))
        shape = [x / norm for x in displacement]
    a, b, c = shape
    restoring = (2*a-b, 2*b-a-c, 2*c-b)
    return sum(x*y for x, y in zip(shape, restoring))


def bridged_resistance():
    # 四边形 A-B-C-D-A；B 接地，A 注入 1 A，额外接 D-B。
    resistance, bridge = 2.0, 0.5
    # 取 A,D,C 顺序，非接地相邻节点成链；对角元包含通向 B 的电导。
    conductance = 1 / resistance
    voltages = tridiagonal([-conductance]*2,
                           [2*conductance, 2*conductance + 1/bridge, 2*conductance],
                           [-conductance]*2, [1.0, 0.0, 0.0])
    return voltages[0]


def pendulum_fit():
    # 按每个数据点的不确定度使两列设计矩阵白化，用正交投影消去截距列。
    x = (0.300, 0.500, 0.700, 0.900)
    y = (1.225, 2.011, 2.846, 3.628)
    sigma = (0.010, 0.010, 0.020, 0.020)
    first = [1/s for s in sigma]
    length = sqrt(sum(u*u for u in first))
    first = [u/length for u in first]
    second = [value/s for value, s in zip(x, sigma)]
    projection = sum(u*v for u, v in zip(first, second))
    perpendicular = [v - projection*u for u, v in zip(first, second)]
    target = [value/s for value, s in zip(y, sigma)]
    return sum(v*t for v, t in zip(perpendicular, target)) / sum(v*v for v in perpendicular)


def tracer_collection():
    # 两端均可收集，取端值 1；内部用中心差分求 Dp''-λp=0。
    length, diffusion, decay, count = 4.2, 1.7, 0.8, 420
    h = length / count
    rhs = [0.0] * (count - 1)
    rhs[0] = rhs[-1] = 1.0
    inside = tridiagonal([-1.0]*(count-2), [2+decay*h*h/diffusion]*(count-1),
                         [-1.0]*(count-2), rhs)
    return inside[92]  # 第 93 个内点，x=0.93


def beam_equilibrium_variance():
    # 对一维双峰密度积分两个原点矩；未加漂移的另两维各贡献 s²。
    fraction, drift, variance = 1/3, 3.0, 2.0
    norm = sqrt(2*pi*variance)

    def density(v):
        return (fraction * exp(-(v-drift)**2/(2*variance))
                + (1-fraction) * exp(-(v+drift)**2/(2*variance))) / norm

    mean = midpoint(lambda v: v*density(v), -17, 17)
    second = midpoint(lambda v: v*v*density(v), -17, 17)
    return (second - mean*mean + 2*variance) / 3


def loaded_string_maximum():
    # 对每个内点列竖直力平衡，两端位移为零，取挠度最大的内点。
    length, tension, end_load, count = 2.4, 100.0, 0.2, 3000
    h = length / count
    rhs = [h*h * end_load*(i*h/length)/tension for i in range(1, count)]
    inside = tridiagonal([-1.0]*(count-2), [2.0]*(count-1), [-1.0]*(count-2), rhs)
    return h * (1 + max(range(len(inside)), key=inside.__getitem__))


def insulated_tip_amplitude():
    # 用复数中心差分解 DΘ''=iωΘ。左端 Θ=1；右端镜像虚点给出绝热条件。
    length, diffusion, omega, count = 1.5, 0.7, 1.3, 800
    h = length/count
    diagonal = [2 + 1j*omega*h*h/diffusion] * count
    lower = [-1.0]*(count-1)
    lower[-1] = -2.0
    rhs = [0.0]*count
    rhs[0] = 1.0
    return abs(tridiagonal(lower, diagonal, [-1.0]*(count-1), rhs)[-1])


def prism_minimum_degrees():
    # 光线在各界面按切向分量连续折射，再直接寻找出射偏角的极小值。
    apex, index = pi/3, sqrt(2)
    def deviation(incidence):
        inside_y = sin(incidence)/index
        inside_x = sqrt(1-inside_y*inside_y)
        # 第二界面切向单位矢量为 (-sin A, cos A)，法向方向角为 A。
        outgoing_tangent = index * (-sin(apex)*inside_x + cos(apex)*inside_y)
        outgoing_angle = apex + asin(outgoing_tangent)
        return incidence - outgoing_angle

    left, right = radians(28), radians(75)
    for _ in range(75):
        a = (2*left+right)/3
        b = (left+2*right)/3
        if deviation(a) < deviation(b):
            right = b
        else:
            left = a
    return degrees(deviation((left+right)/2))


def hoop_azimuthal_force():
    # 直接对小珠在地面系的笛卡尔 y(t) 二次差分。t=0 时 +y 即 +eφ。
    radius, offset, omega, mass = 0.4, 0.8, 2.2, 0.7
    theta, speed = 0.37, -0.8
    theta_accel = ((offset+radius*sin(theta))*omega**2*cos(theta)-9.81*sin(theta))/radius
    def position_y(t):
        angle = theta + speed*t + theta_accel*t*t/2
        return (offset+radius*sin(angle))*sin(omega*t)

    h = 1e-4
    return mass * (position_y(h)-2*position_y(0)+position_y(-h))/(h*h)


def cylinder_lift():
    # 伯努利压强作用在柱面每一小段的内法线上，积出单位柱长的竖直分力。
    radius, density, free_speed, circulation = 0.6, 1.4, 2.5, 0.9
    def vertical_force(theta):
        tangent = -2*free_speed*sin(theta) + circulation/(2*pi*radius)
        pressure = 11.0 + density*(free_speed**2-tangent**2)/2
        return -pressure*radius*sin(theta)
    return midpoint(vertical_force, 0.0, 2*pi)


def insulation_heat_loss():
    # 把保温层分成薄圆筒串联，每层以中面面积从傅里叶定律求热阻。
    inner, outer, conductivity, hot, cold = 0.02, 0.045, 0.12, 350.0, 290.0
    resistance = midpoint(lambda r: 1/(2*pi*r*conductivity), inner, outer)
    return (hot-cold)/resistance


def bisect_increasing(function, target, low, high):
    """对连续递增函数二分，同时检查两端夹住目标值。"""
    if not function(low) <= target <= function(high):
        raise ArithmeticError("给定区间未夹住目标值")
    for _ in range(48):
        middle = (low + high) / 2
        if function(middle) < target:
            low = middle
        else:
            high = middle
    return (low + high) / 2


def square_wave_samples(low, high, count=8192):
    """对 w'+w=u(t) 按恒输入分段推进，在稳态的一周期内记录各小格中心。"""
    period = 2*pi  # 时间用系统时间常数作单位；ωτ=1
    step = period / count
    damping = exp(-step/2)
    value = 0.0
    for _ in range(8):  # 8 周期后初态误差小于 exp(-16π) 倍
        value = low + (high + (value-high)*exp(-pi) - low)*exp(-pi)
    samples = []
    for j in range(count):
        level = high if j < count//2 else low
        middle_value = level + (value-level)*damping
        samples.append(middle_value)
        value = level + (middle_value-level)*damping
    return samples


def discrete_amplitude(samples, cycles):
    """按给定圈数对整段记录投影，返回实信号的谐波峰值。"""
    count = len(samples)
    coefficient = sum(value*cmath.exp(-2j*pi*cycles*j/count)
                      for j, value in enumerate(samples))
    return 2*abs(coefficient)/count


def chopped_heat_ratio():
    temperatures = square_wave_samples(0.0, 1.0)
    return discrete_amplitude(temperatures, 3) / discrete_amplitude(temperatures, 1)


def accelerometer_readout():
    # 实际施加一段平滑加速；用中点法推进相对振动，按记录面积还原速度变化。
    omega_squared, friction, duration, step = 4.0, 1.8, 1.0, 0.001
    target_velocity = 1.7
    def base_acceleration(t):
        if t >= duration:
            return 0.0
        return target_velocity*(1-cos(2*pi*t/duration))/duration

    z, velocity, area = 0.0, 0.0, 0.0
    for j in range(35000):
        t = j*step
        acceleration = -friction*velocity - omega_squared*z - base_acceleration(t)
        middle_z = z + step*velocity/2
        middle_v = velocity + step*acceleration/2
        area += step*middle_z
        z += step*middle_v
        velocity += step*(-friction*middle_v - omega_squared*middle_z
                          - base_acceleration(t+step/2))
    return -omega_squared*area


def two_pushes():
    # 各个恒力时段内围绕各自的新平衡点作转动，逐段衔接位移和速度。
    mass, omega, impulse, width, separation = 1.5, 2.3, 0.8, 0.4, 1.15
    x, v = 0.0, 0.0
    stages = [(width, impulse/width), (separation-width, 0), (width, -impulse/width)]
    for duration, force in stages:
        centre = force/(mass*omega**2)
        phase = omega*duration
        offset = x-centre
        x, v = (centre + offset*cos(phase) + v*sin(phase)/omega,
                -omega*offset*sin(phase) + v*cos(phase))
    return hypot(x, v/omega)


def camera_ratio():
    # 真实 34 Hz，积分每帧曝光的光斑重心，然后直接在表观 6 Hz 处拟合。
    def record(exposure):
        samples = []
        for j in range(40):
            t = j/40
            integrated = midpoint(lambda u: cos(2*pi*34*u+0.57),
                                  t-exposure/2, t+exposure/2, 1024)
            samples.append(integrated/exposure)
        return discrete_amplitude(samples, 6)
    return record(1/40) / record(1/80)


def rotor_fractional_bin():
    # 从圆周上的 16 个复坐标求两条 DFT 谱线，再反调圈数。
    def ratio(epsilon):
        positions = [cmath.exp(1j*(0.45 + 2*pi*(3+epsilon)*j/16)) for j in range(16)]
        def bin_height(k):
            return abs(sum(z*cmath.exp(-2j*pi*k*j/16) for j, z in enumerate(positions)))
        return bin_height(4)/bin_height(3)
    return bisect_increasing(ratio, 0.3344, 0.0, 0.5)


def leaky_charge_ratio():
    # 一段矩形电流注入 RC 支路，通过微分方程跟踪漏出的电荷。
    capacitance, resistance, current = 0.04, 5.0, 0.9
    duration = resistance*capacitance
    step = duration/8192
    voltage = 0.0
    for _ in range(8192):
        middle = voltage + 0.5*step*(current-voltage/resistance)/capacitance
        voltage += step*(current-middle/resistance)/capacitance
    return capacitance*voltage/(current*duration)


def scintillator_peak():
    # 峰值处指示变化率为零，即此刻输入和输出相等。推进读数直到首次相交。
    source_time, detector_time, step = 2.0, 0.5, 0.0005
    def light(t):
        return exp(-t/source_time)/source_time

    value = 0.0
    for j in range(6000):
        t = j*step
        difference = light(t)-value
        middle = value + step*difference/(2*detector_time)
        updated = value + step*(light(t+step/2)-middle)/detector_time
        next_difference = light(t+step)-updated
        if next_difference <= 0:
            return t + step*difference/(difference-next_difference)
        value = updated
    raise ArithmeticError("未找到闪烁信号的峰值")


def coil_missing_power():
    # 从分段驱动产生的时域电流同时读取总发热、一次和三次谐波发热。
    samples = square_wave_samples(-0.5, 0.5)
    resistance = 8.0
    total = resistance*sum(i*i for i in samples)/len(samples)
    kept = resistance*sum(discrete_amplitude(samples, n)**2/2 for n in (1, 3))
    return 1000*(total-kept)  # mW


def half_contrast_path():
    # 对每个波数独立计算明、暗相位的强度，再按谱密度相加。
    sigma = 2.0
    def contrast_loss(path):
        def intensity(q, phase):
            return exp(-q*q/(2*sigma**2))*(1+cos(q*path+phase))
        bright = midpoint(lambda q: intensity(q, 0), -9*sigma, 9*sigma, 512)
        dark = midpoint(lambda q: intensity(q, pi), -9*sigma, 9*sigma, 512)
        return 1-(bright-dark)/(bright+dark)
    return bisect_increasing(contrast_loss, 0.5, 0.0, 1.0)


def capacitor_joule_heat():
    # 用两电容的电压与支路电感电流作三个状态，直接累计电阻瞬时发热。
    cap, resistance, inductance, step = 0.5, 1.6, 0.8, 0.0005
    v1, v2, current, heat = 3.0, 0.0, 0.0, 0.0
    for _ in range(50000):
        current_rate = (v1-v2-resistance*current)/inductance
        middle_i = current + step*current_rate/2
        middle_v1 = v1 - step*current/(2*cap)
        middle_v2 = v2 + step*current/(2*cap)
        heat += step*resistance*middle_i**2
        v1 -= step*middle_i/cap
        v2 += step*middle_i/cap
        current += step*(middle_v1-middle_v2-resistance*middle_i)/inductance
    return heat


class Case(NamedTuple):
    book: str
    problem: str
    setup: str
    formula: str
    expected: float
    tolerance: float
    compute: Callable[[], float]


def cases():
    decay_length = sqrt(1.7/0.8)
    wave_number = (1+1j)*sqrt(1.3/(2*0.7))
    return [
        Case("高等数学", "第一讲 · 线性阻力下的返回时刻", "bv₀/(mg)=1，时间单位 m/b",
             "2(1−exp(−s))=s 的正根", 1.59362426004004, 2e-8, drag_return),
        Case("高等数学", "第七讲 · 等时下滑轨道", "b=2.7 m，g=9.81 m/s²，u₀=1.8 rad",
             "τ=(π/2)√(b/g)，单位 s", (pi/2)*sqrt(2.7/9.81), 2e-8, cycloid_time),
        Case("高等数学", "第二讲 · 细管排水的末段", "SI 制，A=2，a=3，b=0.5，q₀=4，q₁=0.8",
             "Aa ln(q₀/q₁)+2Ab(q₀−q₁)，单位 s", 6*log(5)+6.4, 1e-7, drain_interval),
        Case("线性代数", "第七讲 · 固定端三珠链的最低模", "相同质量、弹簧，k/m 为频率平方单位",
             "mω₁²/k=2−√2", 2-sqrt(2), 1e-12, smallest_bead_frequency_squared),
        Case("线性代数", "第十讲 · 一条跨接线改变多少电阻", "四边形各边 R=2 Ω，跨接电阻 r=0.5 Ω",
             "3R/4−R²/[4(r+R)]，单位 Ω", 1.5-4/10, 1e-12, bridged_resistance),
        Case("概率论", "第八讲 · 粒子在退激以前能否到达收集片", "L=4.2，D=1.7，λ=0.8，x₀=0.93（单位相容）",
             "cosh[(x₀−L/2)/ℓ]/cosh[L/(2ℓ)]，ℓ=√(D/λ)",
             cosh((0.93-2.1)/decay_length)/cosh(2.1/decay_length), 3e-6, tracer_collection),
        Case("概率论", "第八讲 · 两股漂移气体混合后的温度", "f=1/3，u=3，组内分量方差 s²=2",
             "kT末/m=s²+4f(1−f)u²/3", 14/3, 2e-11, beam_equilibrium_variance),
        Case("概率论", "第十九讲 · 摆长与周期平方的加权拟合", "采用题表四组摆长、周期平方和标准差",
             "k=Σw(x−x̄)(y−ȳ)/Σw(x−x̄)²=3571.9/890，单位 s²/m",
             3571.9/890, 2e-12, pendulum_fit),
        Case("数学物理方法", "第七讲 · 逐渐增大的线荷载", "L=2.4 m，T=100 N，f₀=0.2 N/m；3000 个等长小段",
             "最大下垂位置 x=L/√3，单位 m", 2.4/sqrt(3), 2.4/3000, loaded_string_maximum),
        Case("数学物理方法", "第十讲 · 末端绝热的有限杆", "L=1.5，D=0.7，ω=1.3，端面振幅取 1",
             "末端振幅比=1/|cosh[(1+i)L√(ω/2D)]|", 1/abs(cmath.cosh(1.5*wave_number)),
             1e-6, insulated_tip_amplitude),
        Case("矢量运算", "第八讲 · 棱镜转到什么姿态，光斑会折返", "顶角 A=60°，空气中相对折射率 n=√2",
             "2arcsin[n sin(A/2)]−A，单位为度", 30.0, 2e-10, prism_minimum_degrees),
        Case("矢量运算", "第九讲 · 偏轴竖直环的环力", "SI 制，R=0.4，a=0.8，Ω=2.2，m=0.7，θ=0.37，θ̇=−0.8",
             "Fφ=2mRΩθ̇ cos θ，单位 N", 2*0.7*0.4*2.2*(-0.8)*cos(0.37), 3e-7,
             hoop_azimuthal_force),
        Case("场论", "第八讲 · 环流与压力的竖直合力", "SI 制，a=0.6，ρ=1.4，U=2.5，逆时针 Γ=0.9",
             "Fy/单位柱长=−ρUΓ，单位 N/m", -1.4*2.5*0.9, 2e-11, cylinder_lift),
        Case("场论", "第七讲 · 圆筒保温层", "SI 制，a=0.02，b=0.045，k=0.12，两壁温度为 350 K 和 290 K",
             "Q/单位长度=2πk(Ta−Tb)/ln(b/a)，单位 W/m", 2*pi*0.12*60/log(0.045/0.02),
             2e-7, insulation_heat_loss),
    ]


def transform_cases():
    book = "数学物理方法"
    omega, width, separation, impulse, mass = 2.3, 0.4, 1.15, 0.8, 1.5
    push_amplitude = (2*impulse/(mass*omega) * abs(sin(omega*width/2)/(omega*width/2))
                      * abs(sin(omega*separation/2)))
    dft_angle = pi/16
    dft_fraction = 16/pi*atan(0.3344*sin(dft_angle)/(1+0.3344*cos(dft_angle)))
    coil_remainder = 1000*(2*(1-2*tanh(pi/2)/pi) - 8/pi**2 - 16/(90*pi**2))
    return [
        Case(book, "第三讲 · 例1 断续光照测热时间常数", "取 ωτ=1，光照占空比 1/2",
             "温升振幅比 A₃/A₁=1/(3√5)", 1/(3*sqrt(5)), 2e-7, chopped_heat_ratio),
        Case(book, "第三讲 · 例2 惯性测振仪恢复底座速度", "ω₀=2 rad/s，2γ=1.8 s⁻¹；1 s 内平滑增速 1.7 m/s",
             "−ω₀²∫z dt=ΔV，单位 m/s", 1.7, 2e-6, accelerometer_readout),
        Case(book, "第三讲 · 练习1 两次相反推力后的余振", "SI 制，m=1.5，Ω=2.3，J=0.8，w=0.4，d=1.15",
             "2|J sinc(Ωw/2) sin(Ωd/2)|/(mΩ)，单位 m",
             push_amplitude, 2e-12, two_pushes),
        Case(book, "第三讲 · 练习2 两次曝光辨认频率", "34 Hz 小珠，40 帧/s，曝光分别为 1/40、1/80 s",
             "长短曝光振幅比=cos(34π/80)", cos(34*pi/80), 7e-7, camera_ratio),
        Case(book, "第三讲 · 练习3 非整数圈的两条谱线", "16 帧，m=3，r=0.3344，按两坐标同时读取",
             "ε=(16/π)arctan[r sin(π/16)/(1+r cos(π/16))]",
             dft_fraction, 2e-12, rotor_fractional_bin),
        Case(book, "第三讲 · 练习4 漏电积分器的末端读数", "R=5 Ω，C=0.04 F，矩形电流 0.9 A，w=RC",
             "Cv(w)/Q=1−exp(−1)", 1-exp(-1), 2e-8, leaky_charge_ratio),
        Case(book, "第三讲 · 练习5 闪烁体记录的峰时", "发光 τs=2 s，探测 τd=0.5 s，初始指示为零",
             "tp=τsτd ln(τs/τd)/(τs−τd)，单位 s", 2*0.5*log(4)/1.5, 4e-7, scintillator_peak),
        Case(book, "第三讲 · 练习6 方波线圈的漏计发热", "U=4 V，R=8 Ω，ωL=R",
             "总热功率减 P₁、P₃，单位 mW", coil_remainder, 3e-5, coil_missing_power),
        Case(book, "第三讲 · 练习7 条纹对比度的半高光程差", "高斯谱 σk=2 m⁻¹，取 Δ>0",
             "Δ=√(2 ln 2)/σk，单位 m", sqrt(2*log(2))/2, 2e-12, half_contrast_path),
        Case(book, "第三讲 · 练习8 两只电容接通的总焦耳热", "两只 C=0.5 F；U=3 V、L=0.8 H、R=1.6 Ω",
             "∫Ri²dt=CU²/4，单位 J", 0.5*3**2/4, 3e-6, capacitor_joule_heat),
    ]



def main():
    results = cases() + transform_cases()
    passed = 0
    for case in results:
        value = case.compute()
        error = abs(value - case.expected)
        ok = error <= case.tolerance
        passed += int(ok)
        print(f"[{'通过' if ok else '未通过'}] {case.book} · {case.problem}")
        print(f"  {case.setup}")
        print(f"  解析 {case.formula} → {case.expected:.12g}")
        print(f"  复算 {value:.12g}，绝对误差 {error:.3g}，容限 {case.tolerance:.3g}")
    print(f"通过 {passed}/{len(results)} 项")
    return 0 if passed == len(results) else 1


if __name__ == "__main__":
    raise SystemExit(main())
