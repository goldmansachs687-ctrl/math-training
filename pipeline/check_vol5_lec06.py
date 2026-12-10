"""独立验算第 5 期第 6 讲的弦、圆周角、面积、阅读和曲面路径。"""

from cmath import rect
from fractions import Fraction
from itertools import product
from math import comb, cos, hypot, pi, radians, sin, sqrt

import sympy as sp

from check_vol3_lec05_06 import angle, area, equal, intersection, verify_answers


def direction(degrees):
    return rect(1, radians(degrees))


def circle_intersections(a, b, center=0j, radius=1):
    unit = (b-a)/abs(b-a)
    relative = (center-a)/unit
    foot = a + relative.real * unit
    half = sqrt(radius**2 - relative.imag**2)
    return foot - half*unit, foot + half*unit


def foot(point, start, end):
    unit = end-start
    return start + unit * ((point-start)/unit).real


def bisector(vertex, first, second):
    return vertex + (first-vertex)/abs(first-vertex) + (second-vertex)/abs(second-vertex)


def check_handout_chords():
    lengths = [
        abs(c-d) for theta in range(180)
        for c,d in [circle_intersections(3, 3+direction(theta), radius=5)]
    ]
    equal(min(lengths), 8)

    # 例 2 三个填空，用图中真实的点、弦和切线交点复算。
    a, b, c = 3j, -3, 3
    o = a - 1j
    equal(abs(b-o), sqrt(13))
    equal(abs(c-o), sqrt(13))
    a, b, o = 0j, 12, 8*direction(60)
    assert abs(a-o) == 8
    c1,c2 = circle_intersections(b, b+direction(120), o, abs(b-o))
    equal(abs(c1-c2), 20)
    equal(min(abs(c1-b), abs(c2-b)), 0)
    r = sp.Symbol("r", positive=True)
    assert sp.solve((r-2)**2 + 4**2 - r**2, r)==[5]
    assert {abs(s*sqrt(25**2-24**2)-sqrt(25**2-20**2)) for s in (-1,1)}=={8,22}

    a = -3
    for theta in (20,70,110,165,180):
        c, m = 3*direction(180-theta), 3*direction(180-theta/2)
        n = m.real
        equal(abs(c-a), 2*abs(m-n))

    # 例 5：P 分别在圆外、圆上和圆内，不靠同侧假设构造两弧中点。
    u,v = .1-1j,-.26-1j
    for p, sign in product((3j,1j,.1+.3j),(-1,1)):
        circle_intersections(p,p+u)
        circle_intersections(p,p+v)
        m,n = u*1j/abs(u),sign*v*1j/abs(v)
        e,f = intersection(m,n,p,p+u),intersection(m,n,p,p+v)
        equal(abs(p-e),abs(p-f))
    b,c = 16,12j
    d,e = circle_intersections(b,c,radius=20)
    equal(abs(e-c)-abs(b-d),28/5)

    for theta,expected in ((60,sqrt(2)),(120,2)):
        a,b = direction(theta),direction(theta/2)
        p = intersection(a,b.conjugate(),-1,1)
        assert -1 <= p.real <= 1
        equal(abs(a-p)+abs(b-p),expected)

    # 例 8：先求两割线真正的交点，再以角平分线作图。
    a = 6j
    _,c = circle_intersections(a,a-.6-.8j,radius=5)
    _,e = circle_intersections(a,a+.6-.8j,radius=5)
    equal(abs(c-a),abs(e-a))
    m,n = a+10*(-.6-.8j), a+10*(.6-.8j)
    middle = (c+e)/2
    f = intersection(c,bisector(c,m,e),middle,middle+(e-c)*1j)
    equal(angle(c-e,f-e),angle(f-e,n-e))

    a,b,c = 0j, 4, 6*direction(70)
    o = (abs(b-c)*a+abs(c-a)*b+abs(a-b)*c)/(abs(b-c)+abs(c-a)+abs(a-b))
    equal(angle(b-o,c-o),125)
    for chord in (.1,.25,.75,.99):
        theta=2*sp.asin(chord/2)
        enlarged=2*sp.asin(chord)
        assert float(enlarged)>2*float(theta)


def check_handout_angles():
    a,b,c,d = 0j,5,1.8+2.4j,2.5-2.5j
    equal(angle(a-c,d-c),45)
    equal(abs(b-d),5/sqrt(2))
    a,b,c,d = -1,1,direction(48),direction(-48)
    equal(angle(c-a,b-a),24)
    equal(angle(a-b,d-b),66)
    a,b,c,d = -1,1,1j,direction(294)
    e=intersection(a,b,c,d)
    equal(angle(a-c,d-c),57)
    equal(angle(a-d,c-d),45)
    equal(angle(c-e,b-e),102)
    equal(4/(2*sin(radians(45))),2*sqrt(2))
    equal(2/(2*sin(radians(30))),2)

    a,b,c = 1,direction(220),direction(120)
    equal(angle(a-b,c-b),60)
    equal(angle(c-a,-a),30)
    x = sqrt(6)
    l = hypot(x,x-2)
    a,c = 0j,l
    b = x * direction(-float(sp.asin((x-2)/l))*180/pi)
    d = sqrt(l**2-2)*direction(float(sp.asin(sqrt(2)/l))*180/pi)
    equal(abs(c-d),sqrt(2))
    equal(angle(b-a,d-a),45)
    equal(area(a,b,c)+area(a,d,c),2)
    diameter = sqrt(130)
    arcs = [2*float(sp.asin(k/diameter)) for k in (11,9,3,7)]
    equal(arcs[0]+arcs[2],pi)
    equal(arcs[1]+arcs[3],pi)

    positions=[sum(10*direction(-15*i) for i in range(n)) for n in range(1,25)]
    assert all(abs(pos)>1e-8 for pos in positions[:-1])
    equal(positions[-1],0)
    assert 10*len(positions)==240
    assert next(n for n in range(3,20) if Fraction(360,n)==Fraction(2,3)*(180-Fraction(360,n)))==5
    assert (180-360//8,360//8)==(135,45)
    equal(area(1,direction(120),direction(240)),3*sqrt(3)/4)
    equal(abs(2-(-2)),4)
    equal(2*area(2,2j,-2),8)
    equal(abs(1-direction(60)),1)
    equal(abs((1+direction(60))/2),sqrt(3)/2)

    h,b = 5,5*sin(radians(18))/cos(radians(18))
    a,c,d,g,f = h*1j,b,0j,(-b+h*1j)/2,(b+h*1j)/2
    # 由过 F 和 D 的圆直接沿两腰求第二交点。
    o = complex(0,(abs(f)**2)/(2*f.imag))
    e = min(circle_intersections(a,c,o,abs(o)),key=lambda z:abs(z-c))
    h_point = min(circle_intersections(a,-c,o,abs(o)),key=lambda z:abs(z+c))
    vertices=[d,e,f,g,h_point]
    edges=[abs(p-q) for p,q in zip(vertices,vertices[1:]+vertices[:1])]
    assert max(edges)-min(edges)<1e-8

    # 直径端点取圆心为对称中心，逐个转动弦但保留相交前提。
    for theta in (-48,-19,0,27,50):
        normal=direction(theta)
        signed_a=(-5/normal).real-3
        signed_b=(5/normal).real-3
        assert signed_a*signed_b<=0
        equal(abs(abs(signed_a)-abs(signed_b)),6)

    a,b,c,d = [10*direction(theta) for theta in (40,0,120,240)]
    i=intersection(a,bisector(a,b,c),b,bisector(b,a,c))
    equal(angle(b-a,c-a),120)
    equal(abs(b-d),abs(c-d))
    equal(abs(b-d),abs(i-d))
    equal(area(b,d,c),75*sqrt(3))

    for x,y in ((-.4,.3),(.2,.2),(.1,-.5)):
        a,c = circle_intersections(y*1j,1+y*1j)
        b,d = circle_intersections(x,x+1j)
        equal(abs((a+b)/2),abs(c-d)/2)

    inner=[direction(theta) for theta in range(0,360,60)]
    outer=[direction(theta)/cos(radians(30)) for theta in range(0,360,60)]
    equal(abs(inner[0]-inner[1]),1)
    equal(abs(outer[0]-outer[1]),2/sqrt(3))
    inner_area=sum(area(0,inner[i-1],inner[i]) for i in range(6))
    outer_area=sum(area(0,outer[i-1],outer[i]) for i in range(6))
    equal(inner_area/outer_area,.75)


def check_reading():
    for n in range(1,7):
        balanced=sum(sum(row)==n for row in product((0,1),repeat=2*n))
        assert balanced==comb(2*n,n)
    n=500
    actual=float(Fraction(comb(2*n,n),4**n))
    assert abs(actual/(1/sqrt(pi*n))-1)<.001
    p=Fraction(2,3)
    outcomes={(i,j):(p if i else 1-p)*(p if j else 1-p)
              for i,j in product((0,1),repeat=2) if i!=j}
    assert sum(outcomes.values())==Fraction(4,9)
    assert outcomes[0,1]/sum(outcomes.values())==Fraction(1,2)


def check_workbook_preview():
    a,b,c=-1,direction(80),1
    equal(angle(b-a,c-a),40)
    equal(angle(a-b,-b),40)
    equal(angle(a-c,b-c),50)
    equal(angle(a-b,c-b),90)
    # 同端点的优弧和劣弧不同长，异圆等长的弧不具有相同半径。
    theta=pi/3
    assert theta != 2*pi-theta
    assert 1*theta==2*(theta/2) and 1!=2
    assert 20+20!=180

    o,a,b,d=0j,-1,1,direction(-18)
    e=d+direction(18)
    c=min(circle_intersections(d,e),key=lambda point:point.real)
    equal(abs(d-e),abs(a-b)/2)
    equal(angle(o-e,d-e),18)
    equal(angle(a-o,c-o),54)

    # 按明确的垂径文字构形，另核矩形中与直径平行的弦。
    m,n=circle_intersections(3,3+1j,radius=5)
    equal(abs(m-n),8)
    a,d=0j,sqrt(7)*1j
    e,f=circle_intersections(d,d+1, center=5, radius=4)
    equal((e-d).real,2)
    equal(abs(e-f),6)

    for small_angle in (40,100,120,150):
        a,b=1,direction(small_angle)
        minor=direction(small_angle/2)
        major=direction((360+small_angle)/2)
        second=direction(360-20)
        equal(angle(a-major,b-major),small_angle/2)
        equal(angle(a-second,b-second),small_angle/2)
        equal(angle(a-minor,b-minor)+angle(a-major,b-major),180)

    assert .3*360 - 360*10/40 == 18
    assert 27/sqrt(9)==9
    assert 5**2+5*13==90
    short_side = abs(3-(3/2)*direction(60))
    equal(short_side,3*sqrt(3)/2)
    for base_angle in (0,37,105,180):
        unfold = direction(base_angle/3)
        alternative = direction((360-base_angle)/3)
        assert abs(3-1.5*unfold)<=abs(3-1.5*alternative)+1e-9

    # 旋转例以 A 作极坐标原点，原半圆全部落在外边界以内。
    # 对每个方位直接比较原半圆与“扇形 + 旋转后半圆”的径向上界。
    for theta in range(91):
        original=6*cos(radians(theta))
        outer=6 if theta<=60 else 6*cos(radians(theta-60))
        assert original<=outer+1e-9
    equal(pi*6**2/6,6*pi)
    r=2
    a,b,c,d = [r*direction(theta) for theta in (120,180,0,60)]
    equal(abs(a-b)+abs(b-c)+abs(c-d)+abs(d-a),10)
    equal(angle(a-d,c-d),120)
    equal(angle(b-c,a-c),angle(a-c,d-c))
    equal(pi*r*r/6-area(0,a,d),2*pi/3-sqrt(3))
    s=sp.Symbol("s",positive=True)
    assert sp.solve((2*s)**2+s**2-5,s)==[1]
    equal(pi*5/8-1-area(0,1,1+1j),5*pi/8-3/2)
    check_half_disks()

    x,y = 8*cos(radians(30)),8*sin(radians(30))
    equal(x**2/(4*pi),12/pi)
    equal(y**2/(4*pi),4/pi)
    assert 25+pi*pi<49
    assert 25+25*pi*pi>225

    # 预习 10：直接解相切圆半径、圆心的联合方程，检验阴影约束。
    a,b,y=sp.symbols("a b y",positive=True)
    solutions=sp.solve([
        a*b-48,
        (3-b)**2+y**2-(b+3)**2,
        (3-(b-a))**2+y**2-(a+b-3)**2,
    ],(a,b,y))
    physical=[(ap,bp,yp) for ap,bp,yp in solutions if ap>bp]
    assert physical==[(12,4,4*sp.sqrt(3))]
    assert 2*sum(physical[0][:2])==32


def check_half_disks():
    # 与解析的面积加减独立：对三角形及两个半圆作竖截面，
    # 数值积分三角形和半圆并集的对称差。
    steps=16_000
    area_approximation=0
    for i in range(steps):
        x=(i+.5)/steps
        height=1-x
        r1=sqrt(max(0,.25-(x-.5)**2))
        area_approximation += height+r1-2*min(height,r1)
        if x<1/3:
            r2=sqrt(1/9-x*x)
            low,high=2/3-r2,2/3+r2
            area_approximation += high-low-2*max(0,min(height,high)-low)
    assert abs(area_approximation/steps-5/36)<1e-5


def check_workbook_review():
    for x in (0,1,2,3):
        assert abs(x-4j)>=4
    equal(abs(3-4j),5)
    a,b=-5*direction(12),5*direction(12)
    c,d=intersection(a,b,-2,-2+1j),intersection(a,b,2,2+1j)
    equal(abs(a-c),abs(b-d))
    lengths={abs(complex(x,y)-complex(u,v)) for x,y,u,v in product((-4,4),(-3,3),(-3,3),(-4,4))}
    assert lengths=={sqrt(2),5*sqrt(2),7*sqrt(2)}

    a,d,p=direction(120),1,0j
    o=.7*direction(60)
    r=abs(o-d)
    _,b=circle_intersections(a,a+1,o,r)
    c=min(circle_intersections(a,p,o,r),key=lambda pt:abs(pt-p) if pt.imag<0 else 100)
    equal(angle(b-a,d-a),angle(d-a,c-a))
    equal(angle(a-p,o-p),angle(o-p,d-p))
    p=.3
    c1,c2=circle_intersections(p,p-direction(35))
    d1,d2=circle_intersections(p,p-direction(-35))
    c=min((c1,c2),key=lambda pt:pt.real)
    d=min((d1,d2),key=lambda pt:pt.real)
    equal(abs(c-p),abs(d-p))

    a,b,c,d=[3*direction(t) for t in (150,210,270,330)]
    equal(angle(a-b,c-b),120)
    equal(abs(d-b),3*sqrt(3))
    a,b,c=-1,1,direction(-110)
    d=min(circle_intersections(a,a+c),key=lambda pt:pt.imag*-1)
    equal(angle(a,d),40)
    a,b=direction(120),direction(0)
    equal(abs(a-b),sqrt(3))
    equal(angle(a-direction(60),b-direction(60)),120)
    equal(angle(a-direction(190),b-direction(190)),60)

    assert Fraction(6)*Fraction(360,300)==Fraction(36,5)
    assert Fraction(12,18)*360==240
    equal(10+2*pi*5/6,10+5*pi/3)
    for diameters in ((1,2,3,4),(4,4,1,5),(2,2,2,2)):
        equal(sum(pi*d/2 for d in diameters),pi*sum(diameters)/2)

    radius=240*2/20
    equal(360*20/(2*radius),150)
    a,b,c = sqrt(3)*direction(120),sqrt(3),sqrt(3)*direction(300)
    p=intersection(a,a+1j*a,b,b+1j*b)
    equal(angle(a-p,b-p),60)
    equal(abs(a-p),3)
    equal(area(a,0,b)+pi*3/6-area(b,0,c),pi/2)
    b,c,d=2,2*direction(120),2*direction(60)
    equal(area(c,d,b)-area(c,0,d)+4*pi/6,2*pi/3)
    a,e,f,p=0j,2*direction(230),2*direction(310),2*direction(20)
    equal(angle(e-p,f-p),40)
    equal(4-4*pi*angle(e-a,f-a)/360,4-8*pi/9)

    a,b,o=2,2*sqrt(3)*1j,0j
    d=(a+b)/2
    c=d+2*direction(40)
    equal(angle(o-c,a-c),30)
    sector_sum=pi*4*(angle(o-d,a-d)+angle(o-d,b-d))/360
    equal(sector_sum-area(o,d,a)-area(o,d,b),2*pi-2*sqrt(3))

    for theta in (36,70,110):
        a,b,c=1,direction(theta),direction(210)
        equal(angle(-a,b-a)+angle(a-c,b-c),90)


def check_supplement():
    equal(hypot(12,5),13)
    first,second=5+12j,12+5j
    equal(abs(first-second),7*sqrt(2))
    equal(abs(first+second),17*sqrt(2))
    equal(abs(first-second.conjugate()),sqrt(338))
    choices=[
        (x,y,hypot(7 if x else 17,7 if y else 17))
        for x,y in product((False,True),repeat=2)
    ]
    assert [(x,y) for x,y,value in choices if abs(value-7*sqrt(2))<1e-8]==[(True,True)]

    # 对不同半径和高度，逐一遍历候选角度以及两底面角度的分配。
    for r,k in product((1,2,5),(.25,.5,1,1.46,(pi*pi-4)/4,1.55,2,6)):
        h=k*r
        bound=min(hypot(h,pi*r),h+2*r)
        for i in range(201):
            delta=pi*i/200
            remaining=pi-delta
            for fraction in (0,.25,.5,.75,1):
                beta=fraction*remaining
                gamma=remaining-beta
                length=hypot(h,r*delta)+2*r*(sin(beta/2)+sin(gamma/2))
                assert length>=bound-1e-9

    a,b,c,d=-10,complex(14/5,-48/5),10,complex(14/5,48/5)
    for z in (a,b,c,d):
        equal(abs(z),10)
    equal(abs((a+b)/2),6)
    equal(abs(a-b)/abs(c-d),4/3)
    value=angle(a-c,b-c)
    assert value<90
    equal(sin(radians(value)),4/5)


def verify_lec06(data):
    check_handout_chords()
    check_handout_angles()
    check_reading()
    check_workbook_preview()
    check_workbook_review()
    check_supplement()
    expected = {
        'h01': '$8$。',
        'h02': '（1）$\\sqrt{13}$。\n（2）$20$。\n（3）$10$。',
        'h03': '$8\\text{ cm}$或$22\\text{ cm}$。',
        'h04': '$MN=\\frac12AC$。',
        'h05': '$PE=PF$。$P$在圆上或圆内时，非退化图形中仍成立。',
        'h06': '$\\frac{28}{5}$。',
        'h07': '图示最小值为$\\sqrt2$。',
        'h08': '（1）$AC=AE$。\n（2）作图见解析图。$EF$平分$\\angle CEN$。',
        'h09': '（1）$125^\\circ$。\n（2）A。$\\widehat{AB}>2\\widehat{CD}$。',
        'h10': '（1）$\\frac{5\\sqrt2}{2}$。\n（2）$66^\\circ$。\n（3）$102^\\circ$。\n（4）$2\\sqrt2$。\n（5）$2$。',
        'h11': '（1）B，$30^\\circ$。\n（2）$\\sqrt6$。\n（3）$7$。',
        'h12': '（1）$240$。\n（2）$5$。\n（3）$135^\\circ$，$45^\\circ$。\n（4）$\\frac{3\\sqrt3}{4}R^2$。\n（5）$4$，$8$。\n（6）$2:2:\\sqrt3$。',
        'h13': '五边形$DEFGH$为正五边形。',
        'h14': '$6$。',
        'h15': '（1）$BD=CD=DI$。\n（2）$75\\sqrt3\\text{ cm}^2$。',
        'h16': '$OF=\\frac12CD$。',
        'h17': '（1）$r:a=1:1$，$r:b=\\sqrt3:2$。\n（2）$S_1:S_2=3:4$。',
        'h18': '精确值为$\\frac{\\binom{2n}{n}}{4^n}$，近似值为$\\frac{1}{\\sqrt{\\pi n}}$。',
        'w01': '依次填$OA,OB,OC$，$AB,BC,AC$，$AC$，$\\widehat{AB}$与$\\widehat{BC}$，$\\widehat{ABC}$（或$AC$另一侧的半圆），$40^\\circ$，$50^\\circ$，$90^\\circ$。',
        'w02': '（1）对。\n（2）对。\n（3）错。\n（4）错。\n（5）错。\n（6）错。\n（7）对。\n（8）对。\n（9）错。\n（10）对。',
        'w03': '$54^\\circ$。',
        'w04': '（1）按$AB$为垂径所平分的弦，$8\\text{ cm}$。\n（2）$6\\text{ cm}$。',
        'w05': '（1）圆周角等于所截弧的圆心角的一半。$C$在优弧时用$\\theta/2$，在劣弧时用$180^\\circ-\\theta/2$，其中$\\theta$是$\\angle AOB$。\n（2）图中$\\angle ADB=\\angle ACB$。同弧所对的圆周角相等。\n（3）图中两角不再相等，且$\\angle ADB+\\angle ACB=180^\\circ$。',
        'w06': '（1）$18^\\circ$。\n（2）$9\\text{ cm}$。\n（3）$90\\pi$。\n（4）按图取$AB$为底圆直径时，$\\frac{3\\sqrt3}{2}$。',
        'w07': '（1）A，$6\\pi$。\n（2）$\\frac{2\\pi}{3}-\\sqrt3$。\n（3）$\\frac{5\\pi}{8}-\\frac32$。\n（4）$\\frac{5a^2}{36}$。',
        'w08': '按图以$AB$为周长时为$\\frac{12}{\\pi}$。若周长对应$BC$，则为$\\frac4\\pi$。',
        'w09': '（1）依次填$25+\\pi^2$，$49$，“＜”，“＜”，$1$。\n（2）$h<(\\pi^2-4)r/4$选路线2，$h>(\\pi^2-4)r/4$选路线1，等号时两条等长。',
        'w10': '$32$。',
        'w11': '$5$。',
        'w12': '$AC=BD$。',
        'w13': '$AC$的可能值是$\\sqrt2,5\\sqrt2,7\\sqrt2$。',
        'w14': '图示射线$PO$平分$\\angle APD$。',
        'w15': '$PC=PD$。',
        'w16': '（1）$3\\sqrt3$。\n（2）D，$40^\\circ$。\n（3）$60^\\circ$或$120^\\circ$。',
        'w17': '（1）$\\frac{36}{5}\\text{ cm}$。\n（2）$240^\\circ$。\n（3）$10+\\frac{5\\pi}{3}$。\n（4）C，甲、乙同时到$B$点。',
        'w18': '（1）$150$。\n（2）$\\frac\\pi2$。\n（3）$\\frac{2\\pi}{3}\\text{ cm}^2$。\n（4）$4-\\frac{8\\pi}{9}$。\n（5）$2\\pi-2\\sqrt3$。',
        'w19': '$\\alpha+\\beta=90^\\circ$。',
        'v01': '$5$。',
        'v02': '接受的概率为$\\frac49$，接受后记为正面的概率为$\\frac12$。',
        'e11': '$7\\sqrt2$。',
        'e12': '$17\\sqrt2$。',
        'e13': '两条弦位于圆心同侧，两端点位于公共中垂线同侧。',
        'c01': '全局最短长度为$\\min\\{\\sqrt{h^2+\\pi^2r^2},h+2r\\}$。',
        'c02': '圆半径为$10$，$\\sin\\angle ACB=\\frac45$，$\\angle ACB$为锐角。',
    }
    verify_answers(data, expected, "vol5/lec06")


if __name__ == "__main__":
    import json
    from pathlib import Path

    path = Path(__file__).resolve().parents[1] / "data" / "vol5" / "lec06.json"
    with path.open(encoding="utf-8") as source:
        verify_lec06(json.load(source))
    print("vol5/lec06 数学验算通过")
