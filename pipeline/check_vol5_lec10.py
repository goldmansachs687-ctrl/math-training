"""独立构图、量角并复算圆中的全等与相似。"""

from cmath import rect
from math import pi, sqrt, tan

import sympy as sp

from check_vol3_lec05_06 import angle, equal, intersection, verify_answers


def project(point, a, b):
    direction = b - a
    return a + direction * ((point-a)/direction).real


def circumcenter(a, b, c):
    return intersection((a+b)/2, (a+b)/2+1j*(b-a), (a+c)/2, (a+c)/2+1j*(c-a))


def other_on_circle(known, direction, center):
    """沿一个已知圆上交点求同一直线的另一圆上交点。"""
    direction /= abs(direction)
    return known + 2*((center-known)/direction).real*direction


def check_handout():
    # 例 1、2：直接在圆上取点，在各条弦上构造垂足、交点。
    for degrees in (15, 27, 42):
        m, a, b = 1, rect(1,pi/3), rect(1,-pi/3)
        c = rect(1,-degrees*pi/180)
        x = project(m,a,c)
        equal(abs(a-x), abs(x-c)+abs(c-b))

    a,b,c,f = -1,1,rect(1,3*pi/4),rect(1,-pi/4)
    direction = 1-3j
    d = other_on_circle(c,direction,0j)
    e = other_on_circle(f,direction,0j)
    m,n = intersection(c,d,a,b),intersection(e,f,a,b)
    equal(abs(a-c),abs(b-f))
    equal(abs(a-m),abs(b-n))

    # 例 3：取等腰直角三角形，反射 D 得到等根配置。
    a,b,c = 1j,-1j,1
    for theta in (155, 180, 208):
        d = rect(1,theta*pi/180)
        e = 2*project(c,a,d)-d
        assert ((e-a)/(d-a)).real < 0
        equal(abs(e-c),abs(c-d))
        equal(abs(e-a),abs(b-d))
        equal(abs(a-d)+abs(b-d),sqrt(2)*abs(c-d))

    # 例 4：验证两个解确实都给出圆，不只有图示那一支。
    for x,y in ((1,sqrt(2)),(sqrt(2),1)):
        s = 1+sqrt(2)
        a,p,e,f = 0j,s*(1+1j)/2,x,y*1j
        o = circumcenter(a,e,f)
        equal(abs(o),sqrt(3)/2)
        equal(abs(p-o),abs(o))
        equal(s-x,y)

    # 例 5：在同一条公共弦上构造不同的两圆并作实际切割线。
    a,b = 1j,0j
    for x,y in ((-.35,.6),(-.9,.4),(.15,.8)):
        o1,o2 = x+.5j,y+.5j
        m = other_on_circle(a,(a-o2)*1j,o1)
        n = other_on_circle(a,(a-o1)*1j,o2)
        p = other_on_circle(b,m-b,o2)
        q = other_on_circle(b,n-b,o1)
        equal(abs(m-p),abs(n-q))

    # 例 6：用不同斜度的平行四边形重建第三圆的外心。
    for a,c in ((2,1+4j),(3,-1+3j),(1,1.5+4j)):
        b,d = 0j,a+c
        o2 = circumcenter(b,c,d)
        r = abs(o2)
        vertical = sqrt(r*r-abs(a/2)**2)
        for o1 in (a/2+vertical*1j,a/2-vertical*1j):
            if abs(o1-o2) < 1e-8:
                continue
            m = 2*project(b,o1,o2)-b
            if min(abs(m-b), abs(m-a), abs(m-d)) < 1e-8:
                continue
            equal(abs(circumcenter(a,m,d)-a),r)

    # 例 7：弦 BE 平行于过 C 的实际切线，相似与点幂用距离验证。
    c = -1j
    b,e = .8-.6j,-.8-.6j
    for a in (1j,-.6+.8j,.6+.8j):
        f = intersection(b,e,a,c)
        equal(abs(b-c)**2-abs(c-f)**2,abs(b-f)*abs(e-f))

    # 例 8：重建新圆的第二交点 F，并量角而非套相似结果。
    b,c,a = 0j,1,.5+1.3j
    o1 = circumcenter(a,b,c)
    for o2 in (.38j,.60j,.90j):
        d = 2*project(b,o1,o2)-b
        e = other_on_circle(b,a-b,o2)
        f = other_on_circle(d,a-d,o2)
        g = intersection(a,d,b,c)
        equal((f-e).imag,0)
        equal(angle(a-g,b-g),angle(a-f,e-f))

    # 例 9：依次在弧和弦上三等分，实测生成的顶角。
    for v in (8, 17, 28):
        u = v*pi/180
        a,b = rect(1,-pi/2-3*u),rect(1,-pi/2+3*u)
        m,n = rect(1,-pi/2-u),rect(1,-pi/2+u)
        e,f = (2*a+b)/3,(a+2*b)/3
        p = intersection(m,e,n,f)
        equal(angle(a,b),3*angle(a-p,b-p))

    # 例 10、11：用数值几何检验量角、乘积和有限交点。
    a,b,o = 2j,-2j,0j
    for ae in (.5,1,1.75):
        e = (2-ae)*1j
        d = e+sqrt(4-e.imag**2)
        c = e-sqrt(4-e.imag**2)
        f = rect(2,5*pi/4)
        h = intersection(a,f,c,e)
        equal(angle(a-c,h-c),angle(a-f,c-f))
        equal(abs(a-h)*abs(a-f),ae*abs(a-b))
        if ae == .5:
            equal(ae*abs(c-e)/(abs(b-o)*abs(d-e)),.25)
    for theta in (127,154,216):
        a,b,c,d = 1,rect(1,.8),rect(1,-.8),rect(1,theta*pi/180)
        e = a+abs(a-b)*(d-a)/abs(d-a)
        equal(angle(c-a,d-a),2*angle(d-b,e-b))
        equal(abs(d-a)**2-abs(b-a)**2,abs(d-b)*abs(d-c))


def check_extensions():
    # 拓展 1：构造出与原书每个数值一致的圆及割线。
    t = sqrt(32/3)
    unit = 1/sqrt(6)+sqrt(5/6)*1j
    a,b,c,d,f = -6*t*unit.real,2*sqrt(6)*t,4*t*unit,-3*t*unit,-6*t*unit
    o = (a+b)/2
    equal(abs(a-f),sqrt(30)*t)
    equal(abs(a-c),8*sqrt(5))
    equal(abs(o-c),abs(o-d))
    equal(abs(o-a),abs(o-c))
    equal(abs(a-b),24)

    # 拓展 2、3：换多条割线，直接重建两个交点、D 和 E。
    o,p,r = 6,0j,3
    a = 4.5+sqrt(27-4.5**2)*1j
    d = project(a,p,o)
    for degrees in (-19, -5, 0, 8, 22):
        unit = rect(1,degrees*pi/180)
        projection = (o/unit).real
        offset = sqrt(r*r-((o/unit).imag)**2)
        b,c = (projection-offset)*unit,(projection+offset)*unit
        e = other_on_circle(c,unit,circumcenter(a,d,c))
        equal(angle(b-a,e-a),angle(a-c,b-c))
        equal(abs(a-d)**2,abs(b-d)*abs(c-d))

    # e12、c01：沿圆心连线作割线也能得到题目要求的乘积。
    for po, radius, expected in ((10, 6, sp.Rational(576, 25)),
                                  (sp.Rational(25, 2), sp.Rational(15, 2), 36)):
        pd = (po**2 - radius**2) / sp.sympify(po)
        pb, pc = po - radius, po + radius
        assert pb < pd < po < pc
        assert (pd - pb) * (pc - pd) == expected

    # e13：原圆与以 PO 为直径的圆相交，两交点都是切点。
    x, y = sp.symbols('x y', real=True)
    cut_points = sp.solve(((x - 3)**2 + y**2 - 1, x*x + y*y - 8), (x, y))
    assert set(cut_points) == {(sp.Rational(8, 3), sign * 2 * sp.sqrt(2) / 3)
                               for sign in (-1, 1)}

    # 拓展 4：从两圆与给定点实际求交、取中垂关系。
    b,o,o1 = 1,0j,.5
    for theta in (11,30,49):
        c = rect(1,theta*pi/180)
        d = other_on_circle(o,c,o1)
        e = (abs(d)-abs(c-d))*c
        f = other_on_circle(b,e-b,o1)
        equal(angle(b,c),angle(d-o1,f-o1))


def check_workbook():
    # 习题 3：单圆验证托勒密在正方形构型中的数值对应。
    a,b,c = -1-1j,1-1j,1+1j
    for theta in (148,180,212):
        p = rect(sqrt(2),theta*pi/180)
        equal(abs(p-a)+abs(p-c),sqrt(2)*abs(p-b))

    # 习题 4：从两组二维几何构造角度条件。
    for h in (1.7,2.4):
        a,b,d = h*1j,-1,1
        e = 1/3
        c = other_on_circle(a,e-a,circumcenter(a,b,d))
        direction = c-a
        phi = angle(b-a,d-a)*pi/180
        fs = [intersection(a,c,b,b+direction*rect(1,k*phi)) for k in (1,-1)]
        f = next(f for f in fs if 0 < ((f-a)/(e-a)).real < 1)
        equal(angle(b-f,c-f),2*angle(d-f,c-f))
        equal(abs(e-b)/abs(d-e),2)

    # 习题 5–6：推导横截距方程，另对不同两个圆直接构切割线。
    p,a = sp.symbols("p a", positive=True)
    equation = sp.expand(4*(p-a)**2-(4*a**2+p**2))
    assert sp.solve(equation,p) == [8*a/3]
    b,c,d = 1,4,2
    for k in (1,2):
        o = 2.5+k*1j
        radius = abs(o-b)
        a = 4*o/abs(o)**2+2*radius*o*1j/abs(o)**2
        e = other_on_circle(a,d-a,o)
        equal(abs(e-b)**2,abs(d-e)*abs(a-e))
        equal(abs(d-a)*abs(d-e),2*b*b)

    # 补充练习 1、3：核对原数值下几何对象均能存在。
    r,large = 3,5
    a,b,c = -r,large,-r+6j
    t = project(0j,b,c)
    equal(abs(t),r)
    equal(abs(b-c),10)
    equal(large**2-r**2,16)
    a,e,c,o = 3j,-1.5,-4,-1.5+1.875j
    r = abs(a-o)
    equal(r,15/8)
    equal(((o-a)/(c-a)).imag,0)
    b,f = 2*o-a,other_on_circle(a,1j,o)
    equal(angle(b-a,e-a),angle(e-a,f-a))

    # 补充练习 4–6：取圆上样点及直线交点直接核对长度。
    a,b,c = 1j,rect(1,7*pi/6),rect(1,11*pi/6)
    for theta in (225, 270, 313):
        p = rect(1,theta*pi/180)
        d = intersection(a,p,b,c)
        equal(abs(p-a)**2,abs(b-c)**2+abs(p-b)*abs(p-c))
        equal(abs(p-a)*abs(p-d),abs(p-b)*abs(p-c))
    a,b,c = 1+4j,-2,3
    o = circumcenter(a,b,c)
    phi = angle(b-a,c-a)*pi/180
    p = c+2/tan(phi)+2j
    m,n = intersection(a,b,p,p+1),intersection(a,c,p,p+1)
    equal(abs(a-n)*abs(c-n),abs(m-n)*abs(n-p))
    equal(abs(project(o,p,c)-o),abs(c-o))
    a,b,c,d = 0j,4,2+2j,4j
    o = (a+b)/2
    e = project(c,a,d)
    f = other_on_circle(b,e-b,o)
    equal(abs(e-f)*abs(e-b),abs(a-e)*abs(e-d))


def verify_lec10(data):
    check_handout()
    check_extensions()
    check_workbook()
    verify_answers(data, {
        'h01': '$AX=XC+CB$。',
        'h02': r'（1）$\widehat{BEC}=\widehat{ADF}$。（2）$AM=BN$。',
        'h03': r'（1）$AE=BD$。（2）$AD+BD=\sqrt2CD$。',
        'h04': r'（1）$DE=AF$。（2）图示为 $\frac{\sqrt2}{2}$，仅凭文字也可能为 $\sqrt2$。',
        'h05': '$MP=NQ$。',
        'h06': r'$\triangle AMD$ 的外接圆半径为 $R$。',
        'h07': r'（1）$BE\parallel DG$。（2）$CB^2-CF^2=BF\cdot FE$。',
        'h08': r'$\angle G=\angle AFE$。',
        'h09': r'$\angle AOB=3\angle APB$。',
        'h10': r'（1）$\triangle ACH\sim\triangle AFC$。（2）$AH\cdot AF=AE\cdot AB$。（3）$AE=\frac12$，即 $OE=\frac32$。',
        'h11': r'（1）$\angle CAD=2\angle DBE$。（2）$AD^2-AB^2=BD\cdot DC$。',
        'h12': '$24$。',
        'h13': r'$\angle BAE=\angle ACB$。',
        'h14': r'$AD^2=BD\cdot CD$。',
        'h15': r'$\triangle BOC\sim\triangle DO_1F$。',
        'w01': '$AM=DC+CM$。',
        'w02': '$AE=BD+DE$。',
        'w03': '$PC=3$。',
        'w04': r'$\frac{BE}{DE}=2$。',
        'w05': r'$CP=\frac{2a}{3}$。',
        'w06': r'$2BP^2=AD\cdot DE$。',
        'w07': r'（1）$BC$ 与小圆相切。（2）$BC=AC+AD$。（3）$16\pi\ \mathrm{cm}^2$。',
        'w08': '（1）原文无法判定。（2）原文无法确定数值。',
        'w09': r'（1）$CD$ 与 $\odot O$ 相切于 $E$。（2）直径为 $\frac{15}{4}$。',
        'w10': r'（1）$PA^2=BC^2+PB\cdot PC$。（2）两根为 $PB,PC$，弧中点时为等根。',
        'w11': r'（1）$DN\cdot NE=MN\cdot NP$。（2）$PC$ 是 $\odot O$ 的切线。',
        'w12': r'$EF\cdot EB=AE\cdot DE$。',
        'v01': '$AX=9,XC=4$。',
        'v02': '$DE=6$。',
        'v03': '$PC=7$。',
        'e11': '$PA=6$。',
        'e12': r'$\frac{576}{25}$。',
        'e13': r'切点 $\left(\frac83,\pm\frac{2\sqrt2}{3}\right)$，切线长 $2\sqrt2$。',
        'e21': r'$AF=3$，半径为 $\frac{\sqrt{13}}{2}$。',
        'e22': r'$PA=8,BC=7,PD=\frac{15}{8}$。',
        'e23': r'$BD\cdot DC=24$。',
        'c01': r'$OA=\frac{15}{2},PO=\frac{25}{2},PD=8$。',
        'c02': r'$0<PD\le \frac{s}{2\sqrt3}$，当且仅当 $P$ 为劣弧 $BC$ 中点时取最大值。',
    }, "vol5/lec10")
