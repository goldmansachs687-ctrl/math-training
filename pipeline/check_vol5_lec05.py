"""用交点、长度、面积及独立符号计算复核梅塞定理一讲。"""

from cmath import rect
from itertools import product
from math import pi

import sympy as sp

from check_vol3_lec05_06 import angle, area, equal, intersection, verify_answers


def project(point, start, end):
    direction = end - start
    return start + direction * ((point - start) / direction).real


def check_classical_examples():
    # 例 1：直接构造三组交点，从欧氏长度取比。
    a, b, c = 2j, -3, 5
    d = (b + c) / 2
    for t in (.2, .4, .8):
        f = a + (b-a)*t
        e = intersection(c, f, a, d)
        equal(abs(e-a)/abs(e-d), 2*t/(1-t))
    a, b, c = 2, 2j, 0j
    m = (b + c) / 2
    d = project(c, a, m)
    e = intersection(c, d, a, b)
    equal(abs(e-a)/abs(e-b), 2)
    b, a, c = 0j, 5, 8*rect(1, pi/3)
    f = (a + 2*c)/3
    for t in (1, 2, 4):
        d, e = t*a/5, t*c/8
        p = intersection(b, f, d, e)
        equal(abs(p-d)/abs(p-e), 16/5)

    # 例 2：对不同高重复垂足构造。例 3：实测三角形的面积。
    for height in (1, 3, 9):
        a, b, c, d = height*1j, -3, 1, 0j
        e = project(d, a, b)
        f = project(d, a, c)
        g = intersection(e, f, b, c)
        equal(g.real, 1.5)
        equal(g.imag, 0)
    a, b, c = 3j, 0j, 5
    for p, q, r in ((2, 3, 4), (1, 1, 1), (.5, 2, .25)):
        d, e, f = (b+p*c)/(1+p), (c+q*a)/(1+q), (a+r*b)/(1+r)
        points = (intersection(b,e,c,f), intersection(c,f,a,d), intersection(a,d,b,e))
        equal(area(*points)/area(a,b,c), (p*q*r-1)**2/((1+q+q*r)*(1+r+p*r)*(1+p+p*q)))

    # 例 7：不对称梯形及两种底边次序。
    for scale in (.38, 1.65):
        a, b, h = 0j, 8, 6+5j
        d, c = h+(a-h)*scale, h+(b-h)*scale
        e = intersection(a,c,b,d)
        f = intersection(a,d,e,e+1)
        g = intersection(b,c,e,e+1)
        p = intersection(a,g,b,f)
        equal(((p-e)/(h-e)).imag, 0)
        equal(((e-h)/((a+b)/2-h)).imag, 0)

    # 例 9：构造等边三角形，检查 LMN 的三条边长。
    a, b, c, e = 2+4j, 0j, 6, 4+2j
    for t in (.15, .43, .7):
        g = t*e
        d, f = intersection(a,g,b,c), intersection(c,g,a,b)
        n = intersection(d,d+(g-c),b,g)
        l = g + (d-g)*rect(1, pi/3)
        m = g + (f-g)*rect(1,-pi/3)
        equal(abs(l-m), abs(l-n))
        equal(abs(m-n), abs(l-n))


def check_intercepts_and_extensions():
    # 例 10：直接选取线上若干位置，重建所有交点。
    a, b, c = 0j, 1, 2j
    for g, t in product((.2, .4, .7, .9), (.1, .6, 1.4)):
        d = (1-t)*g+t*c
        e, f = intersection(a,d,b,c), intersection(b,d,a,c)
        h = intersection(e,f,a,b)
        equal(h.real, g/(2*g-1))
        equal(h.imag, 0)
    # 例 11：用一般四边形对边和对角线重建调和分点。
    a, b, c, d = 0j, 7, 5+4j, 2+6j
    l, k = intersection(a,b,c,d), intersection(a,d,b,c)
    f, g = intersection(k,l,b,d), intersection(k,l,a,c)
    equal(abs(k-f)/abs(l-f), abs(k-g)/abs(l-g))

    # 例 8、拓展 3–4：取一般分点，比较截线与底边的分割方向。
    a, b, c = 1+3j, 0j, 6
    for p in (2+1j, 3+1j, (a+b+c)/3):
        d, e, f = intersection(a,p,b,c), intersection(b,p,a,c), intersection(c,p,a,b)
        g = intersection(a,p,e,f)
        assert (abs(d-b)-abs(d-c))*(abs(g-f)-abs(g-e)) >= -1e-10
        if p == (a+b+c)/3:
            equal(abs(g-f), abs(g-e))

    # 拓展 5、6：从垂足、角平分线构图，再测角和实际点积。
    for a, b, c in ((3j,-2,4), (5j,-2,1), (4j,-4,3)):
        for t in (.2, .5, .85):
            h = t*a
            e, f = intersection(b,h,a,c), intersection(c,h,a,b)
            equal(angle(e,h), angle(f,h))
        u, v = (b-a)/abs(b-a), (c-a)/abs(c-a)
        m = intersection(a,a+u+v,b,c)
        e, f = project(m,a,b), project(m,a,c)
        p = intersection(c,e,b,f)
        equal(((p-a).conjugate()*(c-b)).real, 0)

    # 拓展 2、挑战 1–2：独立枚举代数候选并检验端点。
    t, k = sp.symbols("t k", real=True)
    assert sp.solve(6*t**2-t-1,t) == [-sp.Rational(1,3),sp.Rational(1,2)]
    assert sp.solve(7*(k-1)**2-(1+k+k**2),k) == [sp.Rational(1,2),2]
    ratio = (1+2*t)**2/((1+3*t)*(2+3*t))
    assert ratio.subs(t,0) == sp.Rational(1,2)
    assert sp.limit(ratio,t,sp.oo) == sp.Rational(4,9)
    derivative = sp.factor(sp.diff(ratio,t))
    assert sp.cancel(derivative + (2*t+1)/((3*t+1)**2*(3*t+2)**2)) == 0


def check_workbook_calculations():
    # 习题 2、3：求出各交点，直接计算分段和四边形面积。
    a, b, c = 3j, 0j, 3
    d, e, f = (a+c)/2, 1, 2
    m, n = intersection(a,e,b,d), intersection(a,f,b,d)
    equal(abs(m-b)/abs(d-b), .5)
    equal(abs(n-b)/abs(d-b), .8)
    d, e = (3*a+2*c)/5, (a+b)/2
    f = intersection(b,d,c,e)
    equal((area(a,e,f)+area(a,f,d))*40/area(a,b,c), 11)

    # 补充练习 1–3：截距与面积都从真实交点重新计算。
    d = (b+c)/2
    e, f = (a+d)/2, (a+7*d)/8
    g, h = intersection(c,e,a,b), intersection(c,f,a,b)
    equal(abs(g-a)/abs(b-a), 1/3)
    equal(abs(h-g)/abs(b-a), 4/9)
    for m,n in product((0,.7,3),(0,1.5,5)):
        d, e = (b+m*c)/(1+m), (c+n*a)/(1+n)
        f = intersection(a,d,b,e)
        equal(area(a,b,f)/area(a,b,c), m/(1+m+m*n))
    g, f, e = 1, 2, (a+2*c)/3
    p, q = intersection(a,g,b,e), intersection(a,f,b,e)
    equal((area(p,g,f)+area(p,f,q))/area(a,b,c), 5/42)

    # 补充练习 4：按角平分线单位方向定位，比较 BF 与 NC。
    for a in (3j,1+3j,2+5j):
        ray = b+(a-b)/abs(a-b)+(c-b)/abs(c-b)
        d = intersection(b,ray,a,c)
        e = intersection(a,(b+c)/2,b,d)
        f = intersection(c,e,a,b)
        n = intersection(f,f+(a-c),b,c)
        equal(abs(b-f), abs(n-c))


def verify_lec05(data):
    check_classical_examples()
    check_intercepts_and_extensions()
    check_workbook_calculations()
    verify_answers(data, {
        'h01': '（1）$AE:ED=2AF:FB$。（2）$2$。（3）$16:5$。',
        'h02': r'$CG=\frac12$。',
        'h03': r'$\frac{(pqr-1)^2}{(1+q+qr)(1+r+pr)(1+p+pq)}$。',
        'h04': '（1）$P,Q,R$ 共线。（2）三个外角平分线与各自对边延长线的交点共线。',
        'h05': '$P,Q,R$ 共线。',
        'h06': '（1）三条中线共点。（2）三条内角平分线共点。（3）三条高线共点。',
        'h07': '$AG,BF,EH$ 三线共点。',
        'h08': r'$BF\ge CF$ 当且仅当 $EG\ge DG$。',
        'h09': r'$\triangle LMN$ 为正三角形。',
        'h10': r'归一化 $A=(0,0),B=(1,0),G=(g,0)$ 后，$H=(\frac{g}{2g-1},0)$。',
        'h11': r'$\frac{KF}{LF}=\frac{KG}{LG}$。',
        'h12': r'$\frac{BE}{EA}+\frac{CF}{FA}=1$。',
        'h13': '$M,N$ 分别为 $AC,CD$ 的中点。',
        'h14': '$EG=FG$。',
        'h15': '$BD=CD$。',
        'h16': r'$\angle EDH=\angle FDH$。',
        'h17': r'$AP\perp BC$。',
        'w01': r'$\frac{FA}{FC}=\frac{EA}{EB}$。',
        'w02': '$BM:MN:ND=5:3:2$。',
        'w03': '$11$。',
        'w04': r'$EF\parallel BC$。',
        'w05': '$MN$ 经过 $AB,CD$ 的中点。',
        'w06': '$AD,BE,CF$ 相交于一点。',
        'w07': '$EF,AC,HG$ 三线共点或平行。',
        'w08': '$3:4:9$。',
        'w09': r'$\frac{m}{1+m+mn}$。',
        'w10': r'$\frac5{42}\ \mathrm{cm}^2$。',
        'w11': '$BF=NC$。',
        'w12': "$AX',BY',CZ'$ 三线共点或平行。",
        'v01': '$6:5$。',
        'v02': '$1:6$。',
        'v03': '$1:10$。',
        'e11': '在 $B$ 外侧，$BD=3$。',
        'e12': '$-2$。',
        'e13': r'$g<\frac12$ 时 $H$ 在 $A$ 外侧，$g>\frac12$ 时 $H$ 在 $B$ 外侧，$g=\frac12$ 时 $EF\parallel AB$。',
        'e21': r'$EF\parallel BC$ 当且仅当 $BD=DC$。',
        'e22': r'$5:3,\ 2:5,\ 3:2$。',
        'e23': '有向比分别为 $1,-2,-1/2$，三线彼此平行。',
        'c01': '$k=2$ 或 $k=1/2$。',
        'c02': r'$\left(\frac49,\frac12\right)$。',
    }, "vol5/lec05")
