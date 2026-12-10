"""以方程实解、符号区间和坐标几何复算第 5 期第 15 讲。"""

from fractions import Fraction
from itertools import product

import sympy as sp

from check_vol3_lec05_06 import verify_answers


def determinant(point, other):
    return point[0]*other[1]-point[1]*other[0]


def polygon_area(vertices):
    twice = sum(determinant(point, other) for point, other in
                zip(vertices, vertices[1:]+vertices[:1]))
    return abs(twice)/2


def check_graphs_and_parameters():
    x,m,b = sp.symbols("x m b", real=True)
    minus_two, minus_three, zero, one, two, three = map(sp.Integer, (-2,-3,0,1,2,3))

    # 例 1：逐一按原图记录斜率（升降）、纵截距与双曲线系数的符号。
    examples = (
        ({"A":(-1,-1,-1),"B":(-1,1,-1),"C":(1,0,1),"D":(1,1,1)},
         lambda p,q,r: q == -1 and p == r, "A"),
        ({"A":(-1,-1,1),"B":(1,-1,-1),"C":(1,1,1),"D":(-1,1,-1)},
         lambda p,q,r: p == q == r, "C"),
        ({"A":(-1,1,1),"B":(1,1,1),"C":(-1,-1,-1),"D":(1,1,-1)},
         lambda p,q,r: p*q == r, "B"),
    )
    for options, feasible, expected in examples:
        assert [key for key, coords in options.items() if feasible(*coords)] == [expected]

    assert sp.solve((x+m-3, (m+1)/x-3), (x,m)) == {x:1,m:2}
    # 例 3：用满足交点和图中斜率的精确坐标，独立求解不等式。
    assert sp.solve_univariate_inequality(x-1 > 6/x, x, relational=False) == sp.Union(
        sp.Interval.open(minus_two,zero), sp.Interval.open(three,sp.oo))
    # 例 4：枚举两轴截距符号，只留下第一象限点的直线。
    candidates = [(a,b0,sp.Integer(b0)-sp.Rational(b0,a))
                  for a,b0 in product((-1,1), repeat=2)]
    assert [(a,b0,yc) for a,b0,yc in candidates if yc > 0] == [(-1,1,2)]
    # 例 5：必要条件由端点精确取得，反向逐一检查有理数网格和边界。
    assert sp.reduce_inequalities([sp.Abs(m+1) <= 1], m).as_set() == sp.Interval(-2,0)
    grid = [Fraction(i,40) for i in range(41)]
    for sample_a, sample_x in product([Fraction(-i,20) for i in range(41)], grid):
        assert abs(sample_a*sample_x**2+sample_x) <= 1

    # 习题 2、3 和补充练习 1–3，直接比较有理函数及交点。
    assert sp.solve_univariate_inequality(x+2 >= 3/x,x,relational=False) == sp.Union(
        sp.Interval.Ropen(minus_three,zero),sp.Interval(one,sp.oo))
    assert sp.solve_univariate_inequality(3/x > x+2,x,relational=False) == sp.Union(
        sp.Interval.open(-sp.oo,minus_three),sp.Interval.open(zero,one))
    for slope in (sp.Rational(1,3),1,5):
        first, second = sp.solve(slope*x-4/x,x)
        assert sp.simplify(2*first*slope*second-7*second*slope*first) == 20
    assert sp.solve((3*x+b-6,(b-3)/x-6),(x,b)) == {x:sp.Rational(1,3),b:5}
    assert sp.solve(3*x+5-2/x,x) == [-2,sp.Rational(1,3)]
    assert sp.solve(-sp.Rational(5,9)*x+sp.Rational(50,9)-5/x,x) == [1,9]
    assert sp.solve_univariate_inequality(x+1 >= 6/x,x,relational=False) == sp.Union(
        sp.Interval.Ropen(minus_three,zero),sp.Interval(two,sp.oo))
    assert sp.solve(2*x-2-12/x,x) == [-2,3]
    assert sp.solve(-x+6-9/x,x) == [3]
    assert sp.solve_univariate_inequality(x-1 > -6/x,x,relational=False) == sp.Interval.open(0,sp.oo)


def check_areas_and_folds():
    u,t,a,n,k = sp.symbols("u t a n k", positive=True)
    root_three = sp.sqrt(3)
    a06,c06 = sp.Point(-root_three,2),sp.Point(root_three,0)
    assert a06.distance(sp.Point(0,0))/a06.distance(c06) == sp.sqrt(7)/4

    # 例 7、8、拓展 1：用顶点行列式而非拆分公式复算面积。
    original = [(0,0),(-u,-u/4),(-u,-u/2),(-u/2,-u/2)]
    assert sp.solve(polygon_area(original)-4,u) == [4]
    assert sp.Line(sp.Point(-4,-2),sp.Point(2,2)).slope == sp.Rational(2,3)
    assert sp.solve((u*(a-u)-1,a/2-2),(u,a)) == [(2-root_three,4),(2+root_three,4)]
    assert sp.solve_univariate_inequality(
        n*n*(1-n)>=1,n,domain=sp.Interval.open(0,sp.oo),relational=False) == sp.EmptySet
    assert sp.solve(polygon_area([(0,0),(2,3),(u,3),(u+2,0)])-18,u) == [6]
    assert sp.Rational(6,6)/(3-sp.Rational(6,6)) == sp.Rational(1,2)

    # 拓展折叠：用等距、反射和坐标面积相互交叉复核。
    e,d = sp.symbols("e d", real=True)
    assert sp.solve((10-e)**2+64-100,e) == [4,16]
    assert sp.solve((8-d)**2-d*d-16,d) == [3]
    assert sp.Point(0,3).distance(sp.Point(10,8)) == 5*sp.sqrt(5)
    segment = sp.Segment(sp.Point(0,-3),sp.Point(sp.Rational(11,2),8))
    assert segment.intersection(sp.Line(sp.Point(0,0),sp.Point(1,0))) == [sp.Point(sp.Rational(3,2),0)]
    g = (u*u+64)/(2*u)
    assert sp.simplify(polygon_area([(0,0),(u,0),(g,8),(0,8)])-(6*u+128/u)) == 0
    assert sp.reduce_inequalities([(64-u*u)/16 >= 0,g <= 10],u).as_set() == sp.Interval(4,8)

    # 习题 4 与同模型练习：保持双曲线参数从独立面积方程得到两支。
    assert polygon_area([(4,2),(-4,-2),(1,8)]) == 30
    assert sp.solve(4*(16/t-t)-24,t) == [2]
    assert sp.solve(4*(16/t-t)+24,t) == [8]
    assert sp.solve(6*(4/t-t)-18,t) == [1]
    assert sp.solve(6*(4/t-t)+18,t) == [4]
    assert sp.solve(sp.diff(6*u+128/u,u),u) == [8*sp.sqrt(3)/3]
    assert (6*u+128/u).subs(u,8*sp.sqrt(3)/3) == 32*sp.sqrt(3)

    # 挑战：均含端点或离散分支，逐一代回原函数、面积关系。
    x = sp.symbols("x",real=True)
    expected = {0:[-1],1:[-1],-2:[-1,sp.Rational(3,2)],sp.Rational(1,2):[-1],
                sp.Rational(1,3):[-2,-1],2:[-1,sp.Rational(1,2)]}
    for value, roots in expected.items():
        assert sp.solve(value*x+1-(value-1)/x,x) == roots
    geometric = (k/n + n*n/(k/n))*n/2
    derivative = sp.diff(geometric,n)
    assert sp.simplify(derivative-2*n**3/k) == 0
    assert sp.limit(geometric,n,0,dir="+") == k/2
    assert sp.limit(geometric,n,sp.oo) == sp.oo


def verify_lec15(data):
    check_graphs_and_parameters()
    check_areas_and_folds()
    verify_answers(data, {
        'h01': '（1）A。（2）C。（3）B。',
        'h02': r'（1）$x_0=1$。（2）$y=x+2$ 与 $y=\frac3x$（$x\ne0$）。',
        'h03': '$-2<x<0$ 或 $x>3$。',
        'h04': r'（1）$A=(-1,0),B=(0,1),D=(1,0)$。（2）$y=x+1$，$y=\frac2x$（$x\ne0$）。',
        'h05': r'$-2\le a\le0$。',
        'h06': r'（1）$k=-2\sqrt3,m=2$。（2）$\sqrt7:4$。',
        'h07': r'（1）$A=(8,2),B=(-8,-2),k=16$。（2）$y=\frac23x+\frac23$。',
        'h08': '（1）$A=(4,0)$。（2）无满足条件的 $k$。',
        'h09': '（1）校订后 $k_1=-3,k_2=6$。（2）校订后 $PE:PC=1:2$。',
        'h10': '（1）① $E=(4,0),DB=5\\sqrt5$。② $M=(\\frac32,0),N=(6,0)$。\n（2）$S=6x+\\frac{128}{x}$。',
        'h11': '$AB=CD$。',
        'w01': '（1）A。（2）B。',
        'w02': r'（1）$y_1=x+2,y_2=\frac3x$，$B=(-3,-1)$。（2）$-3\le x<0$ 或 $x\ge1$。',
        'w03': '$20$。',
        'w04': '（1）$k=8$。（2）$30$。（3）$P=(2,4)$ 或 $P=(8,1)$。',
        'w05': '$5$。',
        'w06': r'（1）$y=\frac3x$ 与 $y=x+2$。（2）$x<-3$ 或 $0<x<1$。',
        'w07': r'（1）$a=1+\frac5k$（$k>0$）。（2）$25$。',
        'v01': r'$[-3,0)\cup[2,\infty)$。',
        'v02': '$k=8$，切点 $(2,4)$。',
        'v03': '$k=-12$。',
        'e11': '$(3,4),(-2,-6)$。',
        'e12': '$b<6$ 时零个，$b=6$ 时一个，$b>6$ 时两个。',
        'e13': '$x>0$。',
        'e21': r'$P=(1,6)$ 或 $P=(4,\frac32)$。',
        'e22': '$A=(0,6),D=(6,0)$，$AB/CD=1$。',
        'e23': r'最小值 $32\sqrt3$，在 $x=\frac8{\sqrt3}$ 时取得。',
        'c01': r'$t<0$：两个，分别在第二、四象限。$0<t<1$ 且 $t\ne\frac12$：两个，均在第二象限。$t=\frac12$：一个，在第二象限。$t>1$：两个，分别在第一、三象限。$t=0$：一个，在第二象限。$t=1$：一个，在 $x$ 轴负半轴。',
        'c02': r'面积取遍 $\left(\frac k2,\infty\right)$；每个可取面积对应唯一 $P$。',
    }, "vol5/lec15")
