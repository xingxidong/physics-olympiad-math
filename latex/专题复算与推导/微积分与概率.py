#!/usr/bin/env python3
"""复算高等数学与概率论的八道题。用法：python3 check_cp.py

仅使用标准库。每个读数均注明参考值和绝对容限，超出容限时返回状态 1。
"""
from math import cos, cosh, erf, exp, fsum, hypot, inf, isfinite, pi, sin, sqrt, tan
from typing import NamedTuple


class Reading(NamedTuple):
    quantity: str
    value: float
    reference: float
    tolerance: float


def increasing_root(function, left, right):
    if not function(left) <= 0 <= function(right):
        raise ArithmeticError("二分区间没有夹住给定方程的根")
    for _ in range(70):
        middle = (left+right)/2
        if function(middle) < 0:
            left = middle
        else:
            right = middle
    return (left+right)/2


def simpson(function, a, b, n=1024):
    h = (b-a)/n
    odd = fsum(function(a+h*j) for j in range(1, n, 2))
    even = fsum(function(a+h*j) for j in range(2, n, 2))
    return h*(function(a)+4*odd+2*even+function(b))/3


def refraction():
    n1, n2, a, b, width = 1.0, 1.45, 0.8, 1.3, 2.1

    def span(p):
        return a*p/sqrt(n1*n1-p*p) + b*p/sqrt(n2*n2-p*p)

    p = increasing_root(lambda p: span(p)-width, 0, 0.99999999)
    x = a*p/sqrt(n1*n1-p*p)
    # 独立参照：传播时间对界面交点的导数为零。
    ref = increasing_root(lambda v: n1*v/hypot(a,v) - n2*(width-v)/hypot(b,width-v),
                          0, width)
    return [Reading("折射点横坐标 x", x, ref, 1e-12),
            Reading("两段光线的切向折射量之差", p-n2*(width-x)/hypot(b,width-x), 0, 1e-12)]


def layered_ray():
    hscale, lowest, x_end = 2.0, 0.6, 1.7
    dx = x_end/2000
    height, angle = lowest, 0.0

    def rates(y, phi):
        return tan(phi), 1/(hscale+y)

    for _ in range(2000):
        y1, a1 = rates(height, angle)
        y2, a2 = rates(height+dx*y1/2, angle+dx*a1/2)
        y3, a3 = rates(height+dx*y2/2, angle+dx*a2/2)
        y4, a4 = rates(height+dx*y3, angle+dx*a3)
        height += dx*(y1+2*y2+2*y3+y4)/6
        angle += dx*(a1+2*a2+2*a3+a4)/6
    scale = hscale+lowest
    return [Reading("光线高度 y(x)", height, scale*cosh(x_end/scale)-hscale, 2e-11)]


def charged_ring():
    radius, z, n = 1.0, 2.0, 1000
    distances = [hypot(z, hypot(radius*cos(2*pi*j/n), radius*sin(2*pi*j/n)))
                 for j in range(n)]
    v = fsum(z/d for d in distances)/n
    u = (radius/z)**2
    residual = v-(1-u/2)
    # 次项给出的界是单边不等式，以越界量作为独立判据。
    return [Reading("Φz/(kQ)", v, 1/sqrt(1+u), 2e-13),
            Reading("两项近似超出书中误差界的部分", max(-residual,residual-3*u*u/8,0),
                    0.0, 1e-15)]


def velocity_samples():
    total, a, b, v0 = 3.0, 0.2, 3.0, 1.0

    def trapezoid(n):
        h = total/n
        speeds = [v0+a*(j*h)+b*(j*h)**2 for j in range(n+1)]
        return h*(fsum(speeds[1:-1])+(speeds[0]+speeds[-1])/2)

    exact = total*v0+a*total**2/2+b*total**3/3
    coarse, fine = trapezoid(5), trapezoid(10)
    return [Reading("粗网格多计的位移", coarse-exact, b*total*(total/5)**2/6, 2e-12),
            Reading("两网格消差后的位移", (4*fine-coarse)/3, exact, 2e-12)]


def split_counts():
    # paths[d] 是当前差为 d 的二进制路径条数。全程使用整数。
    paths = {0: 1}
    for j in range(100):
        paths = {d: paths.get(d-1,0)+paths.get(d+1,0) for d in range(-j-1,j+2,2)}
    exact = sum(count for d,count in paths.items() if abs(d)<=10)/2**100
    normal = simpson(lambda x: (2*pi)**(-0.5)*exp(-x*x/2),-1.1,1.1)
    return [Reading("精确事件概率（与书中五位小数比）", exact, 0.72875, 5e-6),
            Reading("连续性修正后正态概率", normal, erf(1.1/sqrt(2)), 1e-12),
            Reading("D=12 与 D=10 的柱高之比", paths[12]/paths[10], 45/56, 1e-14)]


def mounting_allocation():
    def enumerate_plan(tc,tr,sc,sr,total):
        admissible = range(1, int((total-tc)//tr)+1)
        optimum = (inf, 0)
        for m in admissible:
            g = int(total//(tc+m*tr))
            # 用一批协方差阵中全部对角项和所有非对角项求均值方差。
            v = (m*(sc*sc+sr*sr) + m*(m-1)*sc*sc)/(g*m*m)
            optimum = min(optimum,(v,m))
        return optimum

    boundary_v, boundary_m = enumerate_plan(9,1,4,1,112)
    interior_v, interior_m = enumerate_plan(4,1,1,3,180)
    return [Reading("边端情形最优 m", boundary_m, 1, 0),
            Reading("边端情形最小方差", boundary_v, 17/11, 1e-14),
            Reading("内点情形最优 m", interior_m, 6, 0),
            Reading("内点情形最小方差", interior_v, (1+9/6)/18, 1e-14)]


def small_sample_interval():
    data = [998,1001,999,1002,1000,1000]
    average = fsum(data)/len(data)
    variance = fsum((v-average)**2 for v in data)/(len(data)-1)
    def central_probability(t):
        return 2*simpson(lambda x: 8/(3*pi*sqrt(5))*(1+x*x/5)**(-3),0,t)
    critical = increasing_root(lambda t: central_probability(t)-0.95,0,5)
    half = critical*sqrt(variance/len(data))
    return [Reading("95% 区间下端（ms，与书中两位小数比）", average-half, 998.52, 0.005),
            Reading("95% 区间上端（ms，与书中两位小数比）", average+half, 1001.48, 0.005)]


def common_clock():
    x = [0.3,0.5,0.7,0.9]
    y = [1.225,2.011,2.846,3.628]
    weights = [10000,10000,2500,2500]

    def refit(alpha):
        observed = [value*(1+alpha)**2 for value in y]
        s = fsum(weights)
        sx = fsum(w*v for w,v in zip(weights,x))
        sy = fsum(w*v for w,v in zip(weights,observed))
        sxx = fsum(w*v*v for w,v in zip(weights,x))
        sxy = fsum(w*u*v for w,u,v in zip(weights,x,observed))
        slope = (s*sxy-sx*sy)/(s*sxx-sx*sx)
        return 4*pi*pi/slope

    scale_error = 0.002
    g = refit(0)
    half_span = (refit(-scale_error)-refit(scale_error))/2
    sigma_random = (g*g/(4*pi*pi))/sqrt(890)
    return [Reading("整列重拟合的刻度半宽（m/s²）", half_span, 2*g*scale_error, 5e-7),
            Reading("合成标准不确定度（m/s²，与书中三位小数比）",
                    hypot(half_span,sigma_random), 0.091, 0.0005)]


def main():
    tests = [
        ("高数第六讲 · 两个均匀介质中的最短传播时间", "n₁=1，n₂=1.45，a=0.8，b=1.3，L=2.1",
         "二分切向折射量；与直接最小化传播时间的驻点比较", refraction),
        ("高数第六讲 · 线性分层介质中的弯曲光线", "H=2，yₘ=0.6，x=1.7",
         "四阶推进光线角度与位置；参照双曲余弦轨迹", layered_ray),
        ("高数第五讲 · 轴上圆环电势远场展开能用到多近", "R=1，z=2，1000 个等电荷元",
         "用源点的三维坐标逐项叠加库仑势；与精确势及交错余项界比较", charged_ring),
        ("高数第五讲 · 等距测速记录的位移", "T=3，v₀=1，a=0.2，b=3，5 段和 10 段",
         "直接对各次读数求梯形和；与原函数给出的位移比较", velocity_samples),
        ("概率第四讲 · 等强两路计数的差", "100 光子，各以 1/2 概率进入任一路",
         "整数动态规划数路径，另以辛普森积分求带半格修正的正态概率", split_counts),
        ("概率第四讲 · 给定测量时间的重复装夹次数", "依次取 (t_c,t_r,σc,σr,T)=(9,1,4,1,112)、(4,1,1,3,180)",
         "按协方差阵求总平均方差，对所有可行整数 m 枚举，覆盖端点与内部最优", mounting_allocation),
        ("概率第十八讲 · 六次周期读数的平均值区间", "读数 998、1001、999、1002、1000、1000 ms",
         "对 t₅ 密度积分后反解中央面积；乘样本均值标准误", small_sample_interval),
        ("概率第十九讲 · 同一只钟带来的相关性", "四个摆长使用原表，公共刻度标准差 0.002",
         "分别整体上调、下调秒表刻度，对两套数据完整重拟合；与一阶传播比较", common_clock),
    ]
    n_ok = 0
    for title, inputs, method, calculate in tests:
        print(title, "\n  输入", inputs, "\n  算法", method)
        good = True
        for row in calculate():
            delta = abs(row.value-row.reference)
            ok = isfinite(delta) and delta <= row.tolerance
            good = good and ok
            status = "通过" if ok else "超出容限"
            print(f"  [{status}] {row.quantity}：复算 {row.value:.12g}，参照 {row.reference:.12g}，"
                  f"误差 {delta:.3g}，绝对容限 {row.tolerance:.3g}")
        n_ok += int(good)
    print(f"通过 {n_ok}/{len(tests)} 题")
    return 0 if n_ok == len(tests) else 1


if __name__ == "__main__":
    raise SystemExit(main())
