"""复算第 3 期第 5–6 讲的原题、变式与专项练。"""

import cmath
from itertools import product
from math import cos, isclose, pi, sin, sqrt

import sympy as sp


R = sp.Rational


def equal(a, b):
    assert abs(a-b) < 1e-8, (a,b)


def cross(a, b):
    return (a.conjugate()*b).imag


def angle(a, b):
    return abs(cmath.phase(a/b))*180/pi


def intersection(a, b, c, d):
    u,v = b-a,d-c
    return a+cross(c-a,v)/cross(u,v)*u


def reflect(z, a, b):
    u=(b-a)/abs(b-a)
    return a+u*((z-a)/u).conjugate()


def distance(z, a, b):
    return abs(cross(z-a, b-a))/abs(b-a)


def area(a, b, c):
    return abs(cross(b-a,c-a))/2


def verify_answers(data, expected, lecture):
    actual={question["id"]:question["answer"] for question in data["questions"]}
    assert actual.keys()==expected.keys(), f"{lecture} 题号须完整：{actual.keys() ^ expected.keys()}"
    for question, answer in expected.items():
        assert actual[question]==answer, f"{lecture} {question}：核验结果与答案不同"
    assert {q["id"] for q in data["questions"] if q["tier"]=="L4"}=={"c01","c02"}


def check_lec05_handout():
    a,b,c=2+4j,0j,7+0j
    bisector=lambda v,l,r: v+(l-v)/abs(l-v)+(r-v)/abs(r-v)
    x=intersection(a,bisector(a,b,c),c,bisector(c,a,b))
    equal(distance(x,a,b),distance(x,b,c))
    equal(angle(a-b,x-b),angle(x-b,c-b))
    y=intersection(a,a+1j*(bisector(a,b,c)-a),c,c+1j*(bisector(c,a,b)-c))
    equal(distance(y,a,b),distance(y,b,c))
    equal(angle(a-b,y-b),angle(y-b,c-b))

    # 例 2：既检查轴向垂距，也用两座不同大小的等边三角形检验交点。
    b,d=0j,3+0j
    a,c=2+3j,2-3j
    for p in (2+0j,4+0j):
        equal(distance(p,a,d),distance(p,c,d))
    for p,q in ((2,5),(5,2),(3,3)):
        a,c,b=0j,p+0j,p+q+0j
        m=(a+c)/2+sqrt(3)*p/2*1j
        n=(b+c)/2+sqrt(3)*q/2*1j
        f=intersection(a,n,b,m)
        equal(angle(a-f,c-f),angle(c-f,b-f))

    # 例 3：三种相对边长中的严格方向。
    for a_side,c_side in ((2,5),(5,2),(3,3)):
        a,b,c=0j,a_side*(1+1j)/sqrt(2),c_side*(1-1j)/sqrt(2)
        p,q=2+0j,2j
        assert abs(q-b)+abs(q-c)>a_side+c_side
        diff=abs(p-c)-abs(p-b)-c_side+a_side
        if a_side==c_side:
            equal(diff,0)
        else:
            assert diff*(c_side-a_side)<0

    # 例 4：从 B 的 60 度模型作交点；另构造可精确反射的四边形。
    b,a,c=0j,3*cmath.exp(pi/3*1j),5+0j
    d=intersection(a,bisector(a,b,c),b,c)
    e=intersection(c,bisector(c,a,b),a,b)
    f=intersection(a,d,c,e)
    equal(abs(f-e),abs(f-d))
    a,b,c,d,p=.84-1.12j,-3+0j,0j,-4j,-3.5-3.5j
    equal(abs(a-b)+abs(b-c),abs(c-d)+abs(d-a))
    equal(reflect(a,p,b),-7+0j)
    equal(reflect(a,p,d),-7j)
    equal(angle(a-p,b-p),angle(c-p,d-p))

    # 例 5、6：以内外轴的投影直接核对长度；以角平分线比例复算特殊角。
    a,b,c=0j,2+2j,4-4j
    m=(b+c)/2
    equal(abs(m-c.real),(abs(a-c)-abs(a-b))/2)
    equal(abs(m-c.imag*1j),(abs(a-c)+abs(a-b))/2)
    for apex in (108,100):
        base=(180-apex)/2
        b,c=0j,2*cos(base*pi/180)+0j
        a=cmath.exp(base*pi/180*1j)
        d=(abs(b-c)*a+abs(a-b)*c)/(abs(a-b)+abs(b-c))
        equal(abs(b-c), abs(a-b)+abs(c-d) if apex==108 else abs(a-d)+abs(b-d))

    # 例 7：先用一条直角高度构造五边形，再用坐标面积复核。
    for t,h,offset in ((.3,1,0),(.4,2,.2),(.6,1,-.1)):
        c,d,f=0j,1+0j,t+0j
        a=t+offset+h*1j
        b,e=reflect(f,a,c),reflect(f,a,d)
        equal(abs(a-b),abs(a-e))
        equal(abs(b-c)+abs(d-e),abs(c-d))
        equal(angle(a-b,c-b)+angle(a-e,d-e),180)
        equal(angle(c-d,a-d),angle(a-d,e-d))
        if offset==0:
            equal(area(a,b,c)+area(a,c,d)+area(a,d,e),1)

    for u,s in ((.5,1),(1.2,3),(.2,2)):
        a,b,c,d=u+s*1j,0j,2*s+0j,s+s*1j
        e=intersection(b,d,c,c+1j*(a-b))
        equal(abs(a-b)+abs(a-e),abs(c-e))

    # 拓展 1、2：同一数据同时检查内分、外分和外分在相反方向的边界。
    for a,b,c in ((2+3j,0j,6+0j),(4+3j,0j,6+0j)):
        d=intersection(a,bisector(a,b,c),b,c)
        e=intersection(a,a+1j*(bisector(a,b,c)-a),b,c)
        ratio=abs(a-b)/abs(a-c)
        equal(ratio,abs(b-d)/abs(c-d))
        equal(ratio,abs(b-e)/abs(c-e))
        sign=1 if ratio>1 else -1
        equal(1/abs(b-d)+sign/abs(b-e),2/abs(b-c))

    # 拓展 3：固定顶角 100 度，改变另两个角，独立作交点。
    for beta in (15,22,35,40,50,70):
        gamma=80-beta
        b,c=0j,1+0j
        a=sin(gamma*pi/180)/sin(100*pi/180)*cmath.exp(beta*pi/180*1j)
        d=intersection(a,a+cmath.exp((beta+260)*pi/180*1j),b,c)
        e=intersection(c,bisector(c,a,b),b,a)
        equal(angle(c-e,d-e),10)

    for d,h in ((1,2),(2,1),(3,4)):
        b,c,a=0j,d+h*h/d+0j,d+h*1j
        o=intersection(b,bisector(b,a,c),a,d+0j)
        e=intersection(b,bisector(b,a,c),a,c)
        equal(h-e.imag,o.imag)
        on_b,on_c=reflect(a,b,bisector(b,a,c)),reflect(a,c,bisector(c,a,b))
        off_b,off_c=reflect(a,b,b+1j*(bisector(b,a,c)-b)),reflect(a,c,c+1j*(bisector(c,a,b)-c))
        equal(on_b.imag,on_c.imag)
        equal(abs(off_b-off_c),abs(a-b)+abs(a-c)+abs(b-c))

    b,c=0j,sin(pi/3)/sin(2*pi/9)+0j
    a=cmath.exp(4*pi/9*1j)
    p=intersection(a,bisector(a,b,c),b,c)
    q=intersection(b,bisector(b,a,c),a,c)
    equal(abs(q-b)+abs(q-a),abs(a-b)+abs(p-b))
    for u in (0,.25,.75,1):
        a,d,b=1j,1+1j,0j
        e=u+0j
        f=intersection(a,bisector(a,d,e),d,1+0j)
        equal(abs(b-e)+abs(d-f),abs(a-e))

    return {
        "h01":r"（1）三条内角平分线共点；（2）$PB$ 平分 $\angle ABC$。",
        "h02":r"（1）$PM=PN$；（2）$CF$ 平分 $\angle AFB$。",
        "h03":r"（1）$PB+PC>AB+AC$；（2）当 $AB<AC$ 时，$PC-PB<AC-AB$。等边长时取等，$AB>AC$ 时不等号反向。",
        "h04":r"（1）$FE=FD$；（2）$\angle APB=\angle CPD$。",
        "h05":r"（1）$MF=\frac12(AC-AB)$；（2）不成立，此时 $MF=\frac12(AB+AC)$。",
        "h06":r"（1）$BC=AB+CD$；（2）$BC=AD+BD$。",
        "h07":r"（1）$AD$ 平分 $\angle CDE$；（2）面积为 $1$。",
        "h08":r"$AB+AE=CE$。",
        "h09":r"（1）$AB/AC=BD/CD$；（2）当外角平分线与 $BC$ 相交于有限点 $E$ 时，$AB/AC=BE/CE$。",
        "h10":r"图示 $E$ 在 $C$ 外侧时，$1/BD+1/BE=2/BC$。",
        "h11":r"$\angle CED=10^\circ$。",
        "h12":r"$AF=OD$。",
        "h13":r"$MN\parallel BC$，$MN=\frac12(AB+AC+BC)$。",
        "h14":r"$GH\parallel BC$。",
        "h15":r"$BQ+AQ=AB+BP$。",
        "h16":r"$BE+DF=AE$。",
    }


def check_lec05_workbook():
    bisector=lambda v,l,r: v+(l-v)/abs(l-v)+(r-v)/abs(r-v)
    # 原题 1 的比例 AE:EB=2:5 迫使 AC:BC=2:5。
    side=14
    base=5*side/sqrt(21)
    ac=2*side/sqrt(21)
    a,b,c=side*side/base+side*ac/base*1j,0j,base+0j
    e=intersection(c,bisector(c,a,b),a,b)
    f=intersection(c,e,a,a.real+0j)
    g=intersection(f,f+1,b,a)
    equal(abs(a-e),4)
    equal(abs(b-g),4)

    for base in (2,4):
        b,c=0j,base+0j
        a=(b+c)/2+base/2*1j
        unit=bisector(b,a,c)
        d=intersection(b,unit,a,c)
        equal(distance(c,b,unit),abs(b-d)/2)

    for a in (-1+3j,2+4j,6+2j):
        b,c=0j,5+0j
        u,v=reflect(a,b,bisector(b,a,c)),reflect(a,c,bisector(c,a,b))
        equal(abs(u-v),abs(a-b)+abs(a-c)-abs(b-c))

    for gamma in (10,25,45,55):
        b,c=0j,1+0j
        a=sin(gamma*pi/180)/sin(3*gamma*pi/180)*cmath.exp(2*gamma*pi/180*1j)
        d=intersection(a,bisector(a,b,c),b,c)
        equal(abs(a-b)+abs(b-d),abs(a-c))
    a,b,c=1j,1+0j,0j
    d=intersection(a,bisector(a,b,c),b,c)
    equal(abs(a-b),abs(a-c)+abs(c-d))
    a,b,c,d,e,f=1j,0j,1+0j,1+1j,.75+0j,1+.5j
    equal(angle(d-a,f-a),angle(f-a,e-a))
    equal(abs(a-e),abs(e-c)+abs(c-d))

    for p,h in ((1,2),(2,3),(4,1)):
        b,c,a=0j,p+h*h/p+0j,p+h*1j
        e=intersection(b,bisector(b,a,c),a,c)
        f=intersection(c,bisector(c,a,b),a,b)
        g=intersection(b,e,a,p+0j)
        j=intersection(c,f,a,p+0j)
        equal(((e+g)/2).imag,((f+j)/2).imag)

    a,b,c=2+3j,0j,6+0j
    d=intersection(b,bisector(b,a,c),c,bisector(c,a,b))
    e=intersection(d,d+a-b,b,c)
    f=intersection(d,d+a-c,b,c)
    equal(abs(d-e)+abs(e-f)+abs(f-d),6)

    # 翻折后，互补角等价于底角相等；考察两种长短顺序。
    for u,v in ((2,4),(4,2),(3,3)):
        a=0j
        b=u*cmath.exp(pi/6*1j)
        d=v*cmath.exp(-pi/6*1j)
        c=(u+v)/(2*cos(pi/6))+0j
        equal(abs(c-b),abs(c-d))
        if u!=v:
            equal(angle(a-b,c-b)+angle(a-d,c-d),180)
        a=(3+0j)*cmath.exp(pi/4*1j)
        b=u+0j
        image=reflect(b,0j,cmath.exp(pi/8*1j))
        p=intersection(0j,cmath.exp(pi/8*1j),(a+image)/2,(a+image)/2+1j*cmath.exp(pi/4*1j))
        c=(p+reflect(p,0j,cmath.exp(pi/4*1j)))/2
        equal(abs(a)+abs(b),2*abs(c))

    angles=[alpha for alpha in range(46,90) if isclose(cos(3*alpha*pi/180),-.5,abs_tol=1e-12)]
    assert angles==[80]
    for phi in (25,35,60):
        a=0j
        b=2*cmath.exp(phi*pi/180*1j)
        c=cmath.exp(-phi*pi/180*1j)
        d=abs(b)**2/(2*b.real)+0j
        equal(abs(a-d),abs(b-d))
        equal(((d-c)/(a-c)).real,0)

    for phi in (15,30,75):
        a=0j
        b=3*cmath.exp(phi*pi/180*1j)
        c=cmath.exp(-phi*pi/180*1j)
        d=intersection(a,1+0j,b,c)
        e=b.real+0j
        equal(abs(a-d),abs(d-e))

    beta=48*pi/180
    a=cmath.exp(beta*1j)
    b,c,e=0j,(sin(18*pi/180)/sin(114*pi/180))+0j,(sin(99*pi/180)/sin(33*pi/180))+0j
    equal(abs(b-e),abs(a-b)+abs(a-c))
    for a in (2+3j,2+.3j):
        b,c=0j,4+0j
        for d in (0j,1+0j,4+0j):
            equal(distance(c,a,b),distance(d,a,b)+distance(d,a,c))
    return {
        "w01":"$4$。", "w02":r"$CE=\frac12BD$。", "w03":r"$MN\parallel BC$，$MN=\frac12(AB+AC-BC)$。",
        "w04":"$AB+BD=AC$。", "w05":"$AB=AC+CD$。", "w06":"$AE=EC+CD$。",
        "w07":r"$MN\parallel BC$。", "w08":"$6$。", "w09":"$BC=CD$。", "w10":"$OA+OB=2OC$。",
        "w11":r"$\angle A=80^\circ,\angle B=80^\circ,\angle C=160^\circ,\angle D=40^\circ$。",
        "w12":r"$DC\perp AC$。", "w13":"$AD=DE$。", "w14":r"$48^\circ$。", "w15":"$CH=DF+DE$。",
    }


def verify_lec05(data):
    expected=check_lec05_handout() | check_lec05_workbook()
    assert R(7+9-12,2)==2 and R(10*3,2)==15
    assert R(6+7+8,2)==R(21,2) and R(9-6+8,2)==R(11,2)
    p,s=sp.symbols("p s", positive=True)
    assert sp.solve([p-s-4,p+s-20],(p,s))=={p:12,s:8}
    assert R(abs((9+7)-5),2)==R(11,2)
    for i,j,k in product(range(1,9),repeat=3):
        if max(i,j,k)*2>=i+j+k:
            continue
        distances=[abs(a-b)/2 for a,b in product((i,-i),(k-j,k+j))]
        equal(max(distances)-min(distances),max(i,j,k))
    a,b,c=2+4j,0j,4+0j
    for x in (1,2,3):
        z=x+1j
        total=abs(b-c)*distance(z,b,c)+abs(c-a)*distance(z,c,a)+abs(a-b)*distance(z,a,b)
        equal(total,2*area(a,b,c))
        equal(distance(z,c,a)+distance(z,a,b),(2*area(a,b,c)-abs(c-b))/abs(a-b))
    expected.update({
        "v01":"$MN=2$。", "v02":"$15$。", "e11":"$MN=21/2$。", "e12":"$MN=11/2$。", "e13":"$BC=8$。",
        "c01":r"（1）差为 $\max(AB,AC,BC)$；（2）当且仅当 $BC$ 是最长边之一时，差等于 $s$。",
        "c02":r"（1）定值为 $2S_{ABC}$；（2）$y+z=(2S_{ABC}-BC\cdot x)/AB$，在所给线段上恒定。",
    })
    verify_answers(data,expected,"lec05")
    print("第 3 期第 5 讲：38 题通过反射、坐标、面积和边界验算。")


def direction(degrees):
    return cmath.exp(1j*pi*degrees/180)


def perpendicular_foot(point, a, b):
    return (point+reflect(point,a,b))/2


def bisector_direction(vertex, a, b):
    return (a-vertex)/abs(a-vertex)+(b-vertex)/abs(b-vertex)


def check_lec06_handout():
    # 例 1：独立求周长、相交点、底角与两种位置。
    assert 18-2*5==8 and 20-R(30,2)==5
    b,c=0j,10+0j
    a=5+5*sin(68*pi/180)/cos(68*pi/180)*1j
    middle=(a+b)/2
    d=intersection(middle,middle+1j*(a-b),a,c)
    equal(angle(d-b,c-b),24)
    a,b,c=0j,2+0j,1+1j*sin(65*pi/180)/cos(65*pi/180)
    for alpha,expected in ((55,70),(75,30)):
        d=1+1j*sin(alpha*pi/180)/cos(alpha*pi/180)
        equal(angle(c-a,d-a),10)
        equal(angle(a-d,b-d),expected)
    b,c=0j,21+0j
    a=(b+c)/2+10.5/sqrt(3)*1j
    x,y=(a+b)/2,(a+c)/2
    d=intersection(x,x+1j*(a-b),b,c)
    e=intersection(y,y+1j*(a-c),b,c)
    equal(abs(d-e),7)

    # 例 2、3：用坐标求交，核对锐角、直角、钝角与原题双垂距。
    for a,b,c in ((1+2j,0j,4+0j),(1+2j,0j,1+0j),(1+.2j,0j,4+0j)):
        u,v=(a+b)/2,(a+c)/2
        o=intersection(u,u+1j*(a-b),v,v+1j*(a-c))
        equal(abs(o-a),abs(o-b))
        equal(abs(o-a),abs(o-c))
        h=intersection(a,a+1j*(b-c),b,b+1j*(c-a))
        equal(((h-c).conjugate()*(b-a)).real,0)
        d=(b+c)/2
        e=intersection(a,a+bisector_direction(a,b,c),d,d+1j*(c-b))
        f,g=perpendicular_foot(e,a,b),perpendicular_foot(e,a,c)
        equal(abs(f-b),abs(g-c))

    a,b,c=-5+3j,0j,3+5j
    equal(abs(a-b),abs(c-b))
    equal(((a-b).conjugate()*(c-b)).real,0)
    equal(abs(a-c),2*sqrt(17))
    for alpha,beta in ((10,45),(30,70),(5,6)):
        a,b,d=0j,1+0j,1j
        u,v=direction(alpha),direction(beta)
        k,l=perpendicular_foot(b,a,u),perpendicular_foot(b,a,v)
        m,n=perpendicular_foot(d,a,u),perpendicular_foot(d,a,v)
        equal(abs(k-l),abs(m-n))
        equal(((k-l).conjugate()*(m-n)).real,0)

    for a,b,c in ((2+3j,0j,5+0j),(6+2j,0j,5+0j),(6j,2+0j,7+0j)):
        f,h=a-1j*(b-a),a+1j*(c-a)
        equal(abs(c-f),abs(b-h))
        m=(f+h)/2
        equal(((m-a).conjugate()*(c-b)).real,0)
        assert cross(c-b,m-a)>0

    a,d,c=3+0j,0j,4*direction(30)
    b=a+direction(-60)*(c-a)
    equal(abs(b-d),5)
    equal(angle(a-d,c-d),30)
    equal(abs(c-d),4)
    assert isclose(abs(a-b),abs(a-c)) and isclose(abs(a-c),abs(b-c))

    b,d=0j,1+0j
    a=sin(76*pi/180)/sin(44*pi/180)*direction(60)
    for theta,expected_angle in ((208,16),(152,None)):
        v=direction(theta)
        projection=((d-a).conjugate()*v).real
        disc=projection**2-abs(d-a)**2+abs(a-b)**2
        positive=-projection+sqrt(disc)
        assert -projection-sqrt(disc)<0<positive
        c=d+positive*v
        equal(abs(a-b),abs(a-c))
        if expected_angle is not None:
            equal(angle(d-b,c-b),expected_angle)
        else:
            cut=intersection(d,c,a,b)
            assert 0<((cut-a)/(b-a)).real<1
            assert 0<((cut-c)/(d-c)).real<1

    a,b,c=0j,1+0j,direction(20)
    d=abs(b-c)+0j
    equal(angle(b-d,c-d),30)

    # 拓展 1、2：由给定角直接构造作图点。
    for beta,gamma in ((25,55),(35,50),(40,65)):
        b,c=0j,1+0j
        a=intersection(b,direction(beta),c,c+direction(180-gamma))
        d=intersection(b,c,a,a+bisector_direction(a,b,c))
        e=intersection(b,c,a,a+direction(beta-gamma))
        equal(angle(c-a,e-a),beta)
        equal(abs(e-a),abs(e-d))
    for t in (.4,1,2.5):
        b=-1-sqrt(2)+0j
        a,c=1j,t+0j
        d=(a+b)/2
        d=intersection(d,d+1j*(a-b),b,c)
        equal(angle(a-b,c-b),22.5)
        g=intersection(d,d+1j*(c-a),a,0j)
        equal(abs(g),t)

    # 拓展 3、4 的参数从不同点位直接求交。
    for t in (.125,.25,.45):
        a,b,c=0j,1+0j,1j
        d,e=t+0j,t*1j
        f=intersection(a,a+1j*(e-b),b,c)
        g=intersection(f,f+1j*(d-c),b,e)
        assert ((g-b)/(e-b)).real>1
        equal(abs(b-g),abs(a-f)+abs(f-g))
    for t in (.2,.4,.75):
        b,c=0j,1+0j
        a=direction(60)
        d=t+0j
        e=a+(1-t)*(c-a)
        p=intersection(a,d,b,e)
        q=perpendicular_foot(b,a,d)
        equal(abs(b-p),2*abs(p-q))
    for a,b,c,d in ((1+2j,0j,5+0j,4+2j),(2+6j,3+0j,9+0j,6+6j)):
        e=a-1j*(b-a)
        f=d+1j*(c-d)
        midpoint=(a+d)/2
        m=intersection(e,f,midpoint,midpoint+1j)
        equal(abs(m-e),abs(m-f))

    a,b=0j,1+0j
    c=intersection(a,direction(80),b,b+direction(100))
    m=intersection(a,c,b,b+direction(120))
    n=intersection(a,direction(50),b,c)
    equal(angle(n-m,b-m),30)
    return {
        "h01":r"（1）$8\mathrm{cm}$；（2）$5$；（3）$24^\circ$；（4）$30^\circ$ 或 $70^\circ$；（5）$7$。",
        "h02":"（1）三条垂直平分线交于外心；（2）三条高所在直线交于垂心。",
        "h03":"$BF=CG$。", "h04":r"$2\sqrt{17}$。",
        "h05":r"$KL=MN$，且两射线不重合时 $KL\perp MN$。",
        "h06":"（1）$CF=BH$；（2）$MF=MH$。", "h07":"B，$4$。",
        "h08":r"$16^\circ$。", "h09":r"$30^\circ$。",
        "h10":"$E$ 在线段 $AD$ 的垂直平分线上。",
        "h11":"$EG=EC$。", "h12":"$BG=AF+FG$。", "h13":"$BP=2PQ$。",
        "h14":"$M$ 为 $EF$ 的中点。", "h15":r"$30^\circ$。",
    }


def check_lec06_workbook():
    # 复习 1：依图还原三个配置，分别计算两空、线段与四条判断。
    b,c=0j,8+0j
    a=4+4*sin(35*pi/180)/cos(35*pi/180)*1j
    u,v=(a+b)/2,(a+c)/2
    d=intersection(u,u+1j*(a-b),b,c)
    e=intersection(v,v+1j*(a-c),b,c)
    equal(angle(d-a,e-a),40)
    equal(abs(a-d)+abs(d-e)+abs(e-a),8)
    b,d=0j,6*sqrt(2)+0j
    a=d+6+6j
    c=a.real+2*sqrt(3)+0j
    assert isclose(angle(a-b,c-b),22.5) and isclose(angle(b-c,a-c),60)
    equal(abs(a-b),2*abs((a+b)/2-b))
    equal(abs(a-d),abs(b-d))
    equal(c.real-a.real,2*sqrt(3))

    beta,gamma=25,95
    b,c=0j,1+0j
    a=intersection(b,direction(beta),c,c+direction(180-gamma))
    d=intersection(b,c,a,a+bisector_direction(a,b,c))
    u=(a+d)/2
    e=intersection(a,b,u,u+1j*(a-d))
    f=intersection(b,c,u,e)
    assert f.real>c.real
    result=(
        isclose(angle(c-a,f-a),beta),
        isclose(cross(e-d,c-a),0,abs_tol=1e-12),
        isclose(angle(e-f,b-f),beta),
        isclose((angle(b-a,c-a)+angle(a-f,c-f))/2,90-beta),
    )
    assert result==(True,True,False,True)

    equal(angle(-3+1j,-2-1j),45)
    upright=sp.symbols("s1:5")
    constraints=[upright[i]+upright[i+1]-target for i,target in enumerate((1,2,3))]
    solution=sp.solve(constraints,upright[:3])
    assert sp.expand(sum(upright).subs(solution))==4
    equal(sum(angle(1+0j,i+1j) for i in (1,2,3)),90)

    for t,h in ((.4,1),(2.5,5),(1.5,.8)):
        b,c,a,d=0j,5+0j,t+h*1j,t+2+h*1j
        e,f=a-1j*(b-a),d-1j*(c-d)
        equal(area(a,e,d)+area(a,d,f),3)
    a,b,c=0j,1+0j,2*direction(50)
    u=direction(108)
    f,g=b/u,c*u
    n=intersection(b,g,c,f)
    equal(abs(b-g),abs(c-f))
    equal(angle(g-n,c-n),108)

    for b_side,c_side,theta in ((1,20,20),(20,1,20),(2,3,80),(2,3,125),(2,3,160)):
        a,b,c=0j,b_side+0j,c_side*direction(theta)
        d,e=b*direction(-60),c*direction(60)
        o=intersection(c,d,b,e)
        equal(angle(d-o,e-o),120)
        expected=60 if theta<120 else 120
        equal(angle(d-o,a-o),expected)
        equal(angle(a-o,e-o),expected)
    a,b,c=0j,1+0j,direction(120)
    d,e=b*direction(-60),c*direction(60)
    equal(intersection(c,d,b,e),0j)

    # 补充 1：验证对称垂距、四个数值量及末项倍长。
    a,b,c=2+1j,0j,2-1j
    e=perpendicular_foot(a,b,c)
    p=intersection(a,e,b,1+0j)
    equal(distance(p,b,a),abs(p-e))
    assert 24-10==14 and 2*(24-10)+10==38
    o=0j
    b,c=direction(-52),direction(52)
    a=-1+0j
    equal(angle(b-a,c-a),52)
    equal(angle(c-o,b-o),104)
    a,c=0j,1+0j
    b=intersection(a,direction(25),c,c+direction(140))
    d=(a+c)/2
    d=intersection(d,d+1j,b,a)
    equal(angle(c-d,b-d),50)
    b,c=0j,2*direction(30).real+0j
    a=direction(30)
    d=(a+b)/2
    f=intersection(d,d+1j*(a-b),b,c)
    equal(abs(c-f),2*abs(b-f))

    for theta in (10,20,35):
        c,a,b=0j,1j,1+0j
        u=direction(theta)
        e,d=perpendicular_foot(a,c,u),perpendicular_foot(b,c,u)
        equal(abs(a-e),abs(b-d)+abs(d-e))
    for shift in (.1,.3,.6):
        e,f=.1+1j,.1+shift+0j
        g,h=.1j,1+(.1+shift)*1j
        equal(((f-e).conjugate()*(h-g)).real,0)
        equal(abs(f-e),abs(h-g))

    for p,q in ((2,3),(3,2),(1,7)):
        b,c,d=-p+0j,0j,q+0j
        a,e,f=(p+q)*1j,b-q*1j,d-p*1j
        equal(angle(b-a,e-a),angle(d-a,f-a))
    e,c,d,b=-sqrt(3)+0j,1+0j,-sqrt(3)+1j,1+sqrt(3)*1j
    m=(b+d)/2
    equal(abs(m-e),abs(m-c))
    equal(angle(e-m,c-m),90)
    for q in (0,.4,.8,1):
        a,b,c=0j,1+0j,1j
        d=q+(1-q)*1j
        f,e=perpendicular_foot(d,a,b),perpendicular_foot(d,a,c)
        m=(b+c)/2
        equal(abs(m-e),abs(m-f))
        equal(angle(e-m,f-m),90)
    for t in (.2,1,2):
        b,d,a,c=0j,2+0j,2+2j,2+t+0j
        f=intersection(a,d,b,b+1j*(c-a))
        m,n=(b+f)/2,(a+c)/2
        equal(abs(d-m),abs(d-n))
        equal(angle(m-d,n-d),90)

    c,a,b=0j,10j,10+0j
    u=direction(60)
    f,e=perpendicular_foot(a,c,u),perpendicular_foot(b,c,u)
    equal(abs(f-e),5*(sqrt(3)-1))
    a,b=sp.symbols("a b", real=True)
    values=sp.solve([a+b-1,a*a+b*b-R(2,3)],(a,b))
    assert values and all(sp.simplify((bb-aa)**2-R(1,3))==0 for aa,bb in values)

    u=direction(60)
    tangent=sin(22*pi/180)/cos(22*pi/180)
    p=tangent/(sqrt(3)/2-tangent/2)
    a,c,b=0j,p+0j,p+1+0j
    m,n=p*u,p+u
    equal(angle(m-b,n-b),38)
    equal(angle(a-n,b-n),82)
    for p,q in ((2,4),(4,2),(3,3),(1,7)):
        b,c,d=-p+0j,0j,q+0j
        a,e=p*direction(120),q*direction(60)
        m=intersection(a,c,b,e)
        n=intersection(c,e,a,d)
        equal(abs(c-n),abs(c-m))
    for gamma in (31,35,40,44):
        b,c=0j,1+0j
        a=intersection(b,direction(2*gamma),c,c+direction(180-gamma))
        d=perpendicular_foot(a,b,direction(gamma))
        equal(abs(a-c),2*abs(b-d))
    return {
        "w01":r"（1）第一空 $40^\circ$，第二空 $8$；（2）$2\sqrt3$；（3）$3$。",
        "w02":r"（1）$45^\circ$；（2）$4$。",
        "w03":r"$90^\circ$。", "w04":"$3$。",
        "w05":r"（1）$BG=CF$；（2）$\angle GNC=108^\circ$。",
        "w06":r"当 $\angle BAC<120^\circ$ 时，$OA$ 平分 $\angle DOE$。",
        "w07":r"（1）$3\mathrm{cm}$；（2）$38$；（3）$104^\circ$；（4）$50^\circ$；（5）$CF=2BF$。",
        "w08":"（1）$AE=BD+DE$；（2）$EF=GH$。",
        "w09":r"$\angle BAE=\angle DAF$。",
        "w10":r"（1）$\triangle EMC$ 是以 $M$ 为直角顶点的等腰直角三角形；（2）$\triangle MEF$ 是以 $M$ 为直角顶点的等腰直角三角形；（3）$DM=DN$ 且 $DM\perp DN$。",
        "w11":r"$5(\sqrt3-1)$。", "w12":r"$\sqrt3/3$。",
        "w13":r"$82^\circ$。", "w14":"$r$。", "w15":"$AC=2BD$。",
    }


def verify_lec06(data):
    expected=check_lec06_handout() | check_lec06_workbook()
    assert 2*(4**2+5**2)==82 and R(14,2)==7 and 3**2+7**2==58
    x,y=sp.symbols("x y", real=True)
    assert sp.expand((x+sp.I*y)*(x-sp.I*y)).simplify()==x*x+y*y
    u,v=perpendicular_foot(8+2j,0j,1+1j),perpendicular_foot(-2+8j,0j,1+1j)
    equal(abs(u-v),2*sqrt(2))
    u,v=perpendicular_foot(6+2j,0j,1+1j),perpendicular_foot(-2+6j,0j,1+1j)
    equal(abs(u-v),2*sqrt(2))
    for b,c in ((0j,6+0j),(6+0j,0j)):
        for a in (2+1j,2+2j,4+1j):
            f,h=a-1j*(b-a),a+1j*(c-a)
            equal((f+h)/2-a,1j*(c-b)/2)
    for a,b,c in ((1+2j,0j,4+0j),(1+2j,0j,1+0j),(1+.2j,0j,4+0j),(direction(60),0j,1+0j)):
        u,v=(a+b)/2,(c+b)/2
        o=intersection(u,u+1j*(a-b),v,v+1j*(c-b))
        g=(a+b+c)/3
        h=intersection(a,a+1j*(b-c),b,b+1j*(a-c))
        equal(h-o,3*(g-o))
        assert isclose(abs(h-o),0,abs_tol=1e-8)==(isclose(abs(a-b),abs(b-c)) and isclose(abs(a-c),abs(b-c)))
    a,b,c=15,14,13
    semi=R(a+b+c,2)
    heron=sp.sqrt(semi*(semi-a)*(semi-b)*(semi-c))
    assert heron==sp.sqrt(a*a*c*c-R(a*a+c*c-b*b,2)**2)/2==84
    expected.update({
        "v01":r"$\sqrt{82}$。","v02":"$7$。","e11":r"$2\sqrt2$。","e12":r"$\sqrt{58}$。",
        "e13":"$PQ^2=a^2+b^2$；当且仅当 $PQ$ 平行于 $l$ 或与 $l$ 重合时，$PQ=a$。",
        "c01":r"（1）$\overrightarrow{AX}=R\overrightarrow{BC}/2$；（2）$X$ 遍历 $A$ 所在平行直线沿 $R\overrightarrow{BC}/2$ 平移后的直线。",
        "c02":r"（1）$\overrightarrow{OH}=3\overrightarrow{OG}$；（2）$O=H$ 当且仅当 $ABC$ 为等边三角形。",
    })
    verify_answers(data,expected,"lec06")
    print("第 3 期第 6 讲：37 题通过坐标、投影、全等、圆周角与边界复算。")
