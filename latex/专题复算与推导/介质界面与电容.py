#!/usr/bin/env python3
"""场论第五讲。用保守的有限体积离散独立计算偏心弦同轴电容；再从四个接续条件解薄球壳。"""
from math import acos, atan2, cos, degrees, exp, hypot, log, pi, sqrt


def midpoint(f, a, b, n):
    step = (b-a)/n
    return step * sum(f(a+(i+0.5)*step) for i in range(n))


def bounds():
    """按题图的射线区段直接积分。以真空介电常数为电容单位。"""
    width = log(3)
    limit = acos(2/3)
    def ray(angle, dual):
        piece = log(2/cos(angle)) if angle < limit else width
        if dual:
            return 1/(piece + (width-piece)/5)
        return (piece+5*(width-piece))/width**2
    return tuple(2*(midpoint(lambda t:ray(t,dual),0,limit,32768)
                    +(pi-limit)/width) for dual in (True,False))


def ring_capacity(nr, na, contrast):
    """u=ln(r/a) 后等势圆柱化为矩形两端，角度方向周期。电压0和1相差1 V。"""
    du, da = log(3)/nr, 2*pi/na
    count = nr*na
    perm = [contrast if exp((i+.5)*du)*cos((j+.5)*da)>2 else 1.0
            for i in range(nr) for j in range(na)]
    edges = []
    diagonal = [0.0]*count
    fixed = [0.0]*count
    rhs = [0.0]*count
    for i in range(nr):
        for j in range(na):
            k = i*na+j
            if i in (0,nr-1):
                fixed[k]=2*perm[k]*da/du
                diagonal[k]+=fixed[k]
                if i==0:
                    rhs[k]=fixed[k]
            for other,ratio in [(i*na+(j+1)%na,du/da)]+([(k+na,da/du)] if i+1<nr else []):
                coeff=2*ratio/(1/perm[k]+1/perm[other])
                edges.append((k,other,coeff))
                diagonal[k]+=coeff
                diagonal[other]+=coeff

    def apply(x):
        y=[a*b for a,b in zip(x,diagonal)]
        for k,j,c in edges:
            y[k]-=c*x[j]
            y[j]-=c*x[k]
        return y

    def dot(u,v):
        return sum(a*b for a,b in zip(u,v))

    # 雅可比预条件共轭梯度。初值是均匀环隙的径向精确解。
    x=[1-(i+.5)/nr for i in range(nr) for _ in range(na)]
    residual=[b-v for b,v in zip(rhs,apply(x))]
    z=[r/c for r,c in zip(residual,diagonal)]
    direction=z[:]
    rz=dot(residual,z)
    target=2e-12*sqrt(dot(rhs,rhs))
    for _ in range(2000):
        if sqrt(dot(residual,residual))<target:
            break
        product=apply(direction)
        step=rz/dot(direction,product)
        x=[u+step*v for u,v in zip(x,direction)]
        residual=[r-step*v for r,v in zip(residual,product)]
        z=[r/c for r,c in zip(residual,diagonal)]
        rz_new=dot(residual,z)
        direction=[a+(rz_new/rz)*b for a,b in zip(z,direction)]
        rz=rz_new
    else:
        raise ArithmeticError('圆环电势迭代尚未收敛')
    incoming=sum(fixed[j]*(1-x[j]) for j in range(na))
    outgoing=sum(fixed[-1-j]*x[-1-j] for j in range(na))
    assert abs(incoming-outgoing)<2e-8, (incoming,outgoing)
    return (incoming+outgoing)/2


def shell():
    # E0=b=1。按腔内、壳层两支、外部诱导势四个原始系数依次消元。
    a=.99
    k=10
    matrix=[[1,-1,-a**-3,0,0],
            [1,-k,2*k*a**-3,0,0],
            [0,1,1,1,1],
            [0,k,-2*k,-2,1]]
    for i in range(4):
        pivot=max(range(i,4),key=lambda j:abs(matrix[j][i]))
        matrix[i],matrix[pivot]=matrix[pivot],matrix[i]
        c=matrix[i][i]
        matrix[i]=[x/c for x in matrix[i]]
        for j in range(4):
            if j!=i:
                c=matrix[j][i]
                matrix[j]=[v-c*w for v,w in zip(matrix[j],matrix[i])]
    return matrix[0][-1]


if __name__=='__main__':
    lo,hi=bounds()
    assert abs(lo-6.128730891665)<1e-8 and abs(hi-7.268281699134)<1e-8
    print(f'分区圆柱电容与偏心弦界面。角积分给出 c-/ε₀={lo:.8f}，c+/ε₀={hi:.8f}。')
    uniform=ring_capacity(24,80,1)
    assert abs(uniform-2*pi/log(3))<2e-10
    print(f'均匀环隙 24×80 单元，c/ε₀={uniform:.8f}，与 2π/ln3 比较。')
    previous=None
    for nr,na in [(24,80),(48,160)]:
        actual=ring_capacity(nr,na,5)
        assert lo<actual<hi
        if previous is not None:
            assert abs(actual-previous)<.04
        print(f'偏心弦 {nr}×{na} 单元，c/ε₀={actual:.7f}；内外电极电荷差在 2×10⁻⁸ 以内。')
        previous=actual
    # 练习“电场线穿过介质界面”解图中两个箭头的端点。用长度与方向反推物理分量。
    e1=(1.2,-2.07846)
    e2=(1.2,-.519615)
    ratio=hypot(*e2)/hypot(*e1)
    theta=degrees(atan2(abs(e2[0]),abs(e2[1])))
    assert abs(ratio-sqrt(19)/8)<1e-6 and abs(theta-66.5867756)<2e-5
    assert abs(e1[0]-e2[0])<1e-12 and abs(e1[1]-4*e2[1])<1e-12
    print(f'电场线穿过介质界面。同标度箭头的长度比 {ratio:.7f}，第二侧法线角 {theta:.5f}°。')
    internal=shell()
    assert abs(internal-.9492513159945618)<5e-12
    print(f'薄壳和高介电常数的极限次序。κ=10，t/b=0.01，四个接续方程给 Ec/E₀={internal:.10f}。')
