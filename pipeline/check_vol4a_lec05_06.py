"""第 4 期上册第 5、6 讲的坐标、对称、面积和边界验算。"""

from fractions import Fraction
from itertools import combinations
from math import cos, pi, sin, sqrt, tan

import sympy as sp

from check_vol3_lec05_06 import (
    angle, area, cross, direction, distance, equal, intersection,
    perpendicular_foot, reflect, verify_answers,
)


def check_lec05_handout():
    b,c,a,d=0j,2*sqrt(3)+0j,2j,2*sqrt(3)+2j
    o=(a+c)/2
    equal(angle(a-o,b-o),60)
    equal(abs(a-c),4)
    b,c,a,d=0j,10+0j,3j,10+3j
    o=(a+c)/2
    equal(abs(a-b)+abs(b-c)+abs(c-a)-abs(a-b)-abs(b-o)-abs(o-a),abs(d-a))
    b,a,c=0j,1j,1/tan(pi/8)+0j
    f=perpendicular_foot(a,b,c+a)
    equal(angle(c-a,f-a),45)
    equal(angle(c+a-a,f-a),67.5)

    b,c,a,d=0j,8+0j,2j,8+2j
    o=(a+c)/2
    e=intersection(o,o+1j*(c-a),a,d)
    equal(abs(c-d)+abs(d-e)+abs(e-c),10)
    b,a,e,c=0j,1j,1+0j,sqrt(3)+0j
    o=(a+c)/2
    equal(angle(c-a,e-a),15)
    equal(angle(b-o,e-o),75)

    for a in (2+3j,1+3j):
        b,c,d=0j,4+0j,2+0j
        e=(a+d)/2
        f=intersection(c,e,a,a+1)
        equal(abs(a-f),abs(b-d))
        equal(abs(c-d),abs(b-d))
        if abs(a-b)==abs(a-c):
            equal(((f-a).conjugate()*(d-a)).real,0)

    a,b,c,d=6j,0j,8+0j,8+6j
    for x in (0,2,7,8):
        p=x+6j
        equal(distance(p,a,c)+distance(p,b,d),Fraction(24,5))
    for p in (1+2j,7+5j,0j):
        equal(area(a,p,d)+area(b,p,c),24)
        equal(area(a,p,b)+area(c,p,d),24)
        equal(abs(p-a)**2+abs(p-c)**2,abs(p-b)**2+abs(p-d)**2)
    for w,h in ((2,1),(1,2),(7,3)):
        a,b,c,d=h*1j,0j,w+0j,w+h*1j
        e=perpendicular_foot(c,b,d)
        f=c+(c-e)*abs(b-d)/abs(c-e)
        equal(angle(d-a,f-a),45)
        equal(angle(b-a,f-a),45)

    # 例 7：由给出的两条折痕验证两个角分别叠合，并从原框直接读出长宽。
    a,b,c,d=4.8j,0j,5+0j,5+4.8j
    e,f,g,h=2.4j,3.2+0j,5+2.4j,1.8+4.8j
    equal(abs(e-h),3)
    equal(abs(e-f),4)
    equal(reflect(a,e,h),reflect(b,e,f))
    equal(reflect(c,g,f),reflect(d,g,h))
    equal(abs(a-d)/abs(a-b),Fraction(25,24))

    assert sqrt(3**2+4**2)==5
    assert 10*sqrt((52/4)**2-(10/2)**2)==120
    for side,other in ((2,2),(2*sqrt(3),6)):
        diag=(side,side*sqrt(3))
        equal(abs(diag[0]-diag[1]),abs(other-2*sqrt(3)))
    # B 的等腰梯形反例，验证对角线确实垂直，但底边一长一短。
    a,b,c,d=-1+1.5j,-2-1.5j,2-1.5j,1+1.5j
    equal(((c-a).conjugate()*(d-b)).real,0)
    equal(abs(a-b),abs(c-d))
    assert abs(a-d)!=abs(b-c)
    beta=sp.symbols("beta")
    assert sp.solve(180-beta-(420-4*beta),beta)==[80]
    b,c,a,d=0j,1+0j,direction(60),1+direction(60)
    e,f=(b+c)/2,(c+d)/2
    equal(angle(e-a,f-a),60)
    a=direction(80)
    e=2*a.real+0j
    f=reflect(e,a,c)
    equal(abs(a-e),1)
    equal(angle(e-a,f-a),60)

    a,b,d=0j,3+0j,3*direction(60)
    c=b+d
    f=2*direction(60)
    g=perpendicular_foot(f,b,c)
    candidates=[]
    for theta in (-45,-15):
        e=intersection(f,f+direction(theta),a,b)
        equal(angle(e-f,g-f),15)
        if 0<=e.real<=3:
            candidates.append(e.real)
    assert len(candidates)==1
    equal(candidates[0],1+sqrt(3))

    a,b,c=1+3j,5+0j,0j
    d=(abs(b-c)*a+abs(c-a)*b+abs(a-b)*c)/(abs(b-c)+abs(c-a)+abs(a-b))
    e=intersection(d,d+c-a,b,c)
    f=intersection(d,d+c-b,a,c)
    equal(abs(d-e),abs(e-c))
    equal(abs(e-c),abs(c-f))
    s=1/sin(pi/3)
    a,b,c,d=s*direction(60),0j,s+0j,s+s*direction(60)
    equal(distance(d,b,c),1)
    equal(distance(c,b,a),1)
    equal(2*area(a,b,c),2/sqrt(3))

    a,b,c,d=-2+1j,2+1j,2-1j,-2-1j
    o=(a+c)/2
    m=sqrt(5)*1j
    equal(((a-m).conjugate()*(c-m)).real,0)
    equal(((b-m).conjugate()*(d-m)).real,0)
    equal(abs(a-c),abs(b-d))

    for p in (.2,1,2.7):
        c,a,b=0j,3+0j,3j
        q=3-p
        z=p+q*1j
        e,f=p+0j,q*1j
        g=perpendicular_foot(z,e,f)
        d=z+(z-g)*abs(z-c)/abs(z-g)
        equal(abs(d-b),abs(c-b))
        equal(((d-b).conjugate()*(c-b)).real,0)
    a,b,p=0j,1+0j,.5+sqrt(3)/2*1j
    crease=(a+b+p)/2
    equal(reflect(b,a,crease),p)
    equal(abs(a-p),abs(b-p))

    ux,uy,vx,vy,x,y=sp.symbols("ux uy vx vy x y", real=True)
    gap=(x-ux)**2+(y-uy)**2+(x+ux)**2+(y+uy)**2-((x-vx)**2+(y-vy)**2+(x+vx)**2+(y+vy)**2)
    assert sp.expand(gap)==2*ux**2+2*uy**2-2*vx**2-2*vy**2
    a,b,c,d=5*direction(60),0j,5+0j,5+5*direction(60)
    equal(abs(a-c),5)
    equal(abs(b-d),5*sqrt(3))
    equal(2*area(a,b,c),25*sqrt(3)/2)
    return {
        "h01":r"（1）B，$4$；（2）$10\mathrm{cm}$；（3）$45^\circ$。",
        "h02":r"（1）D，$10\mathrm{cm}$；（2）$75^\circ$。",
        "h03":"（1）$BD=CD$；（2）$AFBD$ 是矩形。",
        "h04":"$24/5$。", "h05":"（1）两对三角形的面积和均为 $S_{ABCD}/2$；（2）$PA^2+PC^2=PB^2+PD^2$。",
        "h06":r"$\angle DAF=\angle BAF=45^\circ$。", "h07":"$25/24$。",
        "h08":r"（1）A，$5$；（2）$120\mathrm{cm}^2$；（3）$2$ 或 $6$；（4）D。",
        "h09":r"（1）$60^\circ$；（2）$80$。",
        "h10":r"D，$1+\sqrt3$。", "h11":"$DECF$ 为菱形。",
        "h12":r"第一空：菱形。第二空：$2\sqrt3/3$。",
        "h13":"$ABCD$ 是矩形。", "h14":r"$BC\perp BD$，且 $BC=BD$。",
        "h15":"可以。先折短边的垂直平分线，再固定底边一端，将另一端折到该线，三个点组成等边三角形。",
        "h16":"$ABCD$ 为矩形。", "h17":r"$AC=5\mathrm m$，$BD=5\sqrt3\mathrm m$，面积 $25\sqrt3/2\mathrm{m}^2$。",
    }


def check_lec05_workbook():
    assert sqrt((2*5)**2-6**2)==8
    for a,b,c,d in ((0j,3+0j,3+2j,2j),(0j,1+2j,5j,-1+3j)):
        o=(a+c)/2
        equal(abs(a-o),abs(c-o))
        equal(abs(b-o),abs(d-o))
    # 复习题 2、3：两条对角线的垂距，与共用一条对称轴的两条底边。
    a,b,c,d=2j,0j,5+0j,5+2j
    equal(distance(b,a,c),distance(c,b,d))
    a,b,c,d,e=4j,-2+0j,2+0j,-2+2j,2+2j
    equal(angle(b-a,d-a),angle(c-a,e-a))
    equal(abs(d-e),abs(b-c))
    equal(((d-b).conjugate()*(c-b)).real,0)

    b,a,d=3j,0j,5+0j
    e,f=3+3j,1j
    equal(abs(e-f),abs(e-d))
    equal(((e-f).conjugate()*(e-d)).real,0)
    equal(angle(b-a,e-a),angle(e-a,d-a))

    for t in (0,.2,.5,1):
        e,f=1j*(1-t),t+0j
        m=.5+.5j
        equal(abs(e-m),abs(f-m))
        equal(angle(e-m,f-m),90)
    a,b,c,d=0j,8+0j,8+4j,4j
    b_image=reflect(b,a,c)
    e=intersection(a,b_image,d,c)
    equal(abs(d-e),3)
    equal(abs(a-e),abs(c-e))
    for t in (0,.23,.8,1):
        p=a+t*(c-a)
        equal(distance(p,e,a)+distance(p,e,c),4)

    pool={1,3,5,7}
    assert max(sum(pair)*sum(pool-set(pair)) for pair in combinations(pool,2))==64
    b,c,a=0j,5+0j,5*direction(60)
    equal(abs(a-c),5)
    a,o,d=4.8j,0j,3.6+0j
    equal(abs(a-d),6)
    equal(abs((a+d)/2-o),3)
    equal(2*area(0j,2+0j,2*direction(60)),2*sqrt(3))
    assert Fraction(5*4,2)==10

    x=16*direction(60)
    equal(angle(x,16-x),120)
    a,b=1j,0j
    c=sin(70*pi/180)+cos(70*pi/180)*1j
    p=c.real+.5j
    f=(b+c)/2
    equal(angle(f-p,c-p),55)
    # 补充 1：直角梯形、等腰梯形和菱形面积反例。
    a,b,c,d=0j,4+0j,2+1j,1j
    equal(angle(b-a,d-a)+angle(a-d,c-d),180)
    assert cross(c-b,d-a)!=0
    a,b,c,d=-2+0j,2+0j,1+2j,-1+2j
    equal(abs(a-c),abs(b-d))
    assert cross(b-a,c-d)==0 and cross(d-a,c-b)!=0

    a,b,d=0j,1+0j,2j
    a1=1+(2-sqrt(3))*1j
    mid=(a+a1)/2
    e=intersection(d,mid,a,b)
    equal(reflect(a,d,e),a1)
    equal(angle(e-a1,b-a1),60)
    a,b,c,d=3j,0j,2+0j,2+3j
    lower=(3-sqrt(5))/2
    e,g=lower*1j,2+(3-lower)*1j
    h,f=(a+d)/2,(b+c)/2
    equal(angle(e-f,g-f),90)
    tiled=area(e,h,f)+area(g,h,f)
    equal(tiled,3)
    equal(area(a,b,c)+area(a,c,d)-tiled,tiled)

    a,b,c,d=0j,1j,4+1j,4+0j
    o=(a+c)/2
    e=intersection(o,o+1j*(c-a),a,d)
    f=intersection(o,o+1j*(c-a),b,c)
    equal((e+f)/2,o)
    equal(abs(a-f),abs(f-c))
    a,b,c,d,e=0j,2+1j,2-1j,2+0j,4+0j
    equal(abs(a-e),2*abs(a-d))
    equal(abs(a-b),abs(b-e))
    equal(abs(c-a),abs(e-c))
    a,e,b,d=0j,1+0j,2+0j,direction(70)
    c=e+d
    equal(abs(a-e),abs(e-c))
    equal(((a-c).conjugate()*(b-c)).real,0)
    o,a,b,c,d=0j,sqrt(3)*1j,-1+0j,-sqrt(3)*1j,1+0j
    e=intersection(a,d,o,direction(30))
    f=intersection(b,c,o,e)
    equal(e,-f)
    equal(abs(c-e),sqrt(21)/2)
    return {
        "w01":"（1）$8$；（2）D。",
        "w02":"（1）$ABCD$ 为矩形；（2）$BE=CF$。", "w03":"$BCED$ 是矩形。",
        "w04":r"$AE$ 平分 $\angle BAD$。", "w05":r"$\triangle MEF$ 是以 $M$ 为直角顶点的等腰直角三角形。",
        "w06":r"（1）$\triangle AED\cong\triangle CEB'$；（2）$PG+PH=4$。",
        "w07":"$64$。",
        "w08":r"（1）D，$5$；（2）$3$；（3）$2\sqrt3$；（4）A，$10\mathrm{cm}^2$。",
        "w09":r"（1）$120$；（2）D，$55^\circ$。",
        "w10":"（1）假；（2）真；（3）假；（4）假；（5）假。共 $1$ 个，选 A。",
        "w11":"（1）$60$；（2）$1:1$。",
        "w12":r"例如补充 $EF\perp AC$。", "w13":"当且仅当 $AE=2AD$。",
        "w14":r"（1）$AECD$ 是菱形；（2）$\triangle ABC$ 为以 $C$ 为直角顶点的直角三角形。",
        "w15":r"（1）$\triangle AOE\cong\triangle COF$；（2）$\sqrt{21}/2$。",
    }


def verify_lec05(data):
    expected=check_lec05_handout() | check_lec05_workbook()
    assert 2*(15+20)==70 and sqrt(15**2+20**2)==25
    assert Fraction(12*16,2)==96
    assert Fraction(10**2-6**2,2)==32
    assert 3*3+4*4==2*2+21
    equal(cos(pi/3),20/(2*5*4))
    for p in (0j,1+1j,8j):
        a,b,c,d=0j,3+0j,4+2j,1+2j
        equal(abs(p-a)**2+abs(p-c)**2-abs(p-b)**2-abs(p-d)**2,6)
    s,p,q=sp.symbols("s p q", positive=True)
    assert sp.rem(4*s*s-2*p*q-(p-q)**2,4*s*s-p*p-q*q,s)==0
    assert round(441*144/337,1)==188.4 and round(441*12/25,1)==211.7
    expected.update({
        "v01":"$70$。","v02":"$96$。","e11":"$32$。","e12":"是矩形。","e13":r"$60^\circ$。",
        "c01":"$k=(AC^2-BD^2)/2$ 时为整个平面，其余情形为空集。",
        "c02":"面积最大为 $s^2$，等号当且仅当菱形也是矩形。",
    })
    verify_answers(data,expected,"vol4a lec05")
    print("第 4 期上册第 5 讲：39 题通过坐标、反射、距离与解析边界验算。")


def check_lec06_handout():
    a,b,d,e=1+1j,1j,1+0j,1+sqrt(3)/2+.5j
    equal(angle(a-e,b-e),15)
    a,b,c,d=1+1j,1+0j,0j,1j
    f=intersection(b,d,e,c)
    equal(angle(a-f,d-f),60)
    a,b,e,d1=0j,1+0j,1+(sqrt(2)-1)*1j,direction(45)
    equal(area(a,b,e)+area(a,e,d1),sqrt(2)-1)

    # 例 2–3：直接求交，再复核角与矩形条件。
    a,b,c,d=1j,0j,1+0j,1+1j
    e,f=.5+1j,.75+1j
    equal(abs(b-f),abs(a-d)+abs(f-d))
    equal(angle(a-b,e-b)*2,angle(c-b,f-b))
    g=intersection(b,e,a,1+.5j)
    equal(abs(c-g),1)
    for u in (.2,.3,.5):
        a,b,c,d=0j,1+0j,1+1j,1j
        f=u+(1-u)*1j
        e=intersection(f,f+1j*(c-f),a,b)
        equal(abs(e-a)/abs(f-d),sqrt(2))
    for height in (.5,1,2):
        b,c,a,d=-1+0j,1+0j,height*1j,0j
        e=perpendicular_foot(c,a,a+1)
        equal(((d-a).conjugate()*(e-a)).real,0)
        equal(abs(c-d),abs(e-a))
        assert (abs(d-a)==abs(c-d))==(angle(b-a,c-a)==90)

    a,b,c,d=0j,3+0j,3+3j,3j
    e,f,g,h=2+0j,3+2j,1+3j,1j
    equal(abs(e-f),abs(f-g))
    equal(angle(e-f,g-f),90)
    o=intersection(e,g,f,h)
    seam=abs(o-e)+abs(o-f)
    equal(seam**2-abs(a-b)**2,1)
    for t in (0,.2,1):
        a,b,c,d=1j,0j,1+0j,1+1j
        m=t+0j
        n=intersection(c,c+1j*(m-d),a,b)
        o=(a+c)/2
        equal(angle(m-o,n-o),90)

    s=1
    for u in (.1,.3,.6,.8):
        v=(s*s-s*u)/(s+u)
        equal((s-u)*(s-v),2*u*v)
        equal(angle(u+s*1j,s+v*1j),45)
    a,b,c=7+5j,0j,-5+7j
    equal(abs(a-b),abs(c-b))
    equal(angle(a-b,c-b),90)
    equal(abs(a-b)**2,74)
    h=sp.symbols("h",positive=True)
    assert sp.solve(h*h+(2*h)**2-25,h)==[sp.sqrt(5)]
    # 例 8：逆推正方形，使各平行截线真正等间距。
    x=sqrt(5)
    # 令 AB 的横、纵分量分别为 2h,-h，随后作垂直的 BC。
    b,a,c,d=0j,-2*x+1j*x,-x-2j*x,-3*x-1j*x
    e=intersection(a,d,b,b+1)
    f=intersection(b,c,d,d+1)
    equal(abs(a-b),5)
    equal(area(a,b,e),area(f,b,e))
    equal(area(a,b,e),area(e,d,f))
    equal(area(a,b,e),area(c,d,f))

    for a,b,c in ((1+2j,0j,5+0j),(6+4j,0j,5+0j),(5j,.5+0j,7+0j)):
        e,g=a-1j*(b-a),a+1j*(c-a)
        equal(area(a,b,c),area(a,e,g))
        p=intersection(a,a+1j*(c-b),e,g)
        equal(2*abs(p-a),abs(b-c))

    a,b,c,d=2+3j,0j,7+0j,5+3j
    e,f=a-1j*(b-a),d+1j*(c-d)
    equal(distance(e,(a+d)/2,(a+d)/2+1j),distance(f,(a+d)/2,(a+d)/2+1j))
    a,b,c,d=2+3j,0j,7+0j,2+3j
    e,f=a-1j*(b-a),a+1j*(c-a)
    equal(distance(e,a,a+1j),distance(f,a,a+1j))

    b,c,a,d=0j,1+0j,1j,1+1j
    e,f=2+1j,1+sqrt(2)+1j
    h=intersection(b,f,c,d)
    g=intersection(b,f,c,e)
    equal(abs(g-d),abs(g-h))

    p=.5+sqrt(3)/2*1j
    q=1-sqrt(3)/2+.5j
    m=intersection(p,b,d,q)
    equal(abs(p-m),abs(q-m))
    for t in (0,.3,.7):
        a,b,c,d,e=0j,1+0j,1+1j,1j,t+0j
        f=intersection(e,e+1j*(e-d),b,b+1+1j)
        equal(abs(e-d),abs(e-f))
    for t in (.2,.5,.8):
        a,b,c,d,q=1j,1+1j,1+0j,0j,t+0j
        p=intersection(d,d+1j*(q-a),b,c)
        o=(a+c)/2
        equal(abs(p-o),abs(q-o))
        equal(angle(p-o,q-o),90)
    h,f=.2+1j,.7+0j
    e,g=(.5+1/3)*1j,1+.5j
    equal(abs(f-h),sqrt(5)/2)
    equal(angle(f-h,g-e),45)
    equal(abs(g-e),sqrt(10)/3)

    for a,b,c in ((2+2j,0j,5+0j),(5+1j,0j,4+0j),(4j,0j,7+0j)):
        e,d=a-1j*(b-a),b-1j*(b-a)
        f,g=a+1j*(c-a),c+1j*(c-a)
        n,m=b-1j*(c-b),c-1j*(c-b)
        lengths=sorted((abs(f-e),abs(n-d),abs(m-g)))
        assert lengths[0]+lengths[1]>lengths[2]
        p=sum(lengths)/2
        heron=sqrt(p*(p-lengths[0])*(p-lengths[1])*(p-lengths[2]))
        equal(heron,3*area(a,b,c))
    for alpha in (15,30,45,70):
        height=tan(alpha*pi/180)
        a,b,c,d=height*1j,0j,3+0j,2+height*1j
        e=d+1j*(c-d)
        equal(area(e,a,d),1)
    points=(.5+.5j,-.5+.5j,-.5-.5j,.5-.5j)
    for alpha in (0,10,45,70,90):
        equal(sum(distance(point,0j,direction(alpha))**2 for point in points),1)
    for c in (-3+2j,1+4j,6+5j):
        a,b=0j,4+0j
        e=a+1j*(c-a)
        f=b+1j*(b-c)
        p=(e+f)/2
        equal(p,2+2j)

    # 阅读探索：用整数坐标的系数独立检查非零位移的直角旋转。
    for i in range(-4,5):
        for j in range(-4,5):
            if i==j==0:
                continue
            dx=sp.Rational(i)+sp.Rational(j,2)
            dy=j*sp.sqrt(3)/2
            row=sp.simplify(2*dx/sp.sqrt(3))
            column=sp.simplify(-dy-row/2)
            assert not (row.is_integer and column.is_integer)
    return {
        "h01":r"（1）$15^\circ$；（2）A，$60^\circ$；（3）$\sqrt2-1$。",
        "h02":r"（1）$\angle ABE=\frac12\angle CBF$；（2）$CG=BC$；（3）图示内点时为 $\sqrt2$。",
        "h03":r"（1）$ADCE$ 为矩形；（2）当且仅当 $\angle BAC=90^\circ$ 时为正方形。",
        "h04":"（1）$EFGH$ 是正方形；（2）$1$。",
        "h05":r"$OM\perp ON$。", "h06":r"$45^\circ$。", "h07":"$74$。",
        "h08":r"（1）四个三角形的面积相等；（2）$h=\sqrt5$。",
        "h09":r"$S_{\triangle ABC}=S_{\triangle AEG}$。", "h10":"$BC=2AP$。",
        "h11":"（1）$EP=FQ$；（2）仍成立。",
        "h12":r"$GD=GH$，故 $\triangle GHD$ 为等腰三角形。",
        "h13":r"（1）$PM=QM$；（2）$E\ne B$ 时 $DE=FE$；（3）$OP=OQ$ 且 $OP\perp OQ$；（4）$\sqrt{10}/3$。",
        "h14":r"（1）能；（2）所构三角形的面积是 $S_{\triangle ABC}$ 的 $3$ 倍。",
        "h15":"（1）$1$；（2）$1$；（3）与角度无关，恒为 $1$。",
        "h16":r"取值集合是 $\{1\}$。", "h17":"点 $P$ 到直线 $AB$ 的距离为 $AB/2$。",
        "h18":r"不能。任何非零格点位移旋转 $90^\circ$ 后都不是格点位移。",
    }


def check_lec06_workbook():
    a,b,c,d=0j,1+0j,1+1j,1j
    for alpha in (5,17,34):
        e=intersection(a,direction(alpha),b,c)
        f=intersection(a,direction(alpha+50),c,d)
        m=intersection(a,e,b,d)
        n=intersection(a,f,b,d)
        equal(angle(c-m,e-m)+angle(c-n,f-n),100)
    for t in (.1,.27,.9):
        a,b,c,d=1j,0j,1+0j,1+1j
        p=t+t*1j
        e=perpendicular_foot(p,b,c)
        f=perpendicular_foot(p,c,d)
        equal(abs(a-p),abs(e-f))
    a,e,b=4j,3+0j,0j
    answers=[]
    for f in (3+4j,4+3j):
        equal(abs(b-f),abs(a-e))
        m=intersection(a,e,b,f)
        assert 0<((m-a)/(e-a)).real<1
        answers.append(abs(m-b))
    equal(answers[0],Fraction(5,2))
    equal(answers[1],Fraction(12,5))

    a,b,c,d=1j,0j,1+0j,1+1j
    e=(a+c)/2+sqrt(3)/2*(1+1j)
    equal(abs(a-e),abs(a-c))
    equal(abs(c-e),abs(a-c))
    equal(angle(a-e,d-e),2*angle(e-a,d-a))
    equal(abs(a-c),abs(b-d))

    a,b,c,d=0j,1+0j,1+1j,1j
    e,f=1+.5j,.75+1j
    equal(abs(a-f),abs(b-c)+abs(c-f))
    equal(angle(b-a,f-a),2*angle(b-a,e-a))
    equal(abs(4+3j),5)
    h=sp.symbols("h",positive=True)
    assert sp.solve((h+1)**2+h**2-25,h)==[3]
    a,d,b,c=4j,3+1j,-1+1j,2-2j
    e=intersection(a,b,d,d+1)
    f=intersection(c,d,b,b+1)
    equal(abs(a-e),abs(c-f))
    equal(abs(e-d),abs(f-b))
    equal(abs(a-d),abs(c-b))
    for height in (.4,1,3):
        a,b,c,d=1+height*1j,0j,5+0j,3+height*1j
        e,f=a-1j*(b-a),d+1j*(c-d)
        m=(e+f)/2
        equal(abs(m-a),abs(m-d))

    # 补充 1：复算原字母拼法，并逐格验算特殊比例的更大正方形。
    a,b=sp.symbols("a b",positive=True)
    assert sp.expand((a+2*b)**2)==a*a+4*a*b+4*b*b
    tiles=(
        (0,0,2,2),(2,0,2,2),(4,0,2,2),(6,0,3,3),
        (0,2,3,2),(3,2,3,2),(6,3,3,3),(0,4,3,2),(3,4,3,2),
        (0,6,3,3),(3,6,3,3),(6,6,3,3),
    )
    cells=[(i,j) for x,y,w,h in tiles for i in range(x,x+w) for j in range(y,y+h)]
    assert len(cells)==len(set(cells))==9*9 and all(0<=i<9 and 0<=j<9 for i,j in cells)
    assert [sum(w*h==area for _,_,w,h in tiles) for area in (4,6,9)]==[3,4,5]
    assert 3+4*10+5*100==543 and all(n*n%10>3 for n in (22,23))

    ratio=sum(Fraction(1,2**k) for k in range(5))
    assert (31/ratio)*6==96
    s=(1+sqrt(3))/2
    a,e,f=s*1j,s-1+0j,s+1j
    for u,v in ((a,e),(a,f),(e,f)):
        equal(abs(u-v),sqrt(2))
    square=(0j,1+0j,1+1j,1j)
    for _ in range(4):
        square=tuple(2*z-square[i-1] for i,z in enumerate(square))
    equal(area(*square[:3])+area(square[0],square[2],square[3]),625)

    for m in (1,1.85,2,2.1,4/sqrt(3)):
        a,b,c,d=4j,0j,4+0j,4+4j
        p,e=m+0j,sqrt(3)*m*1j
        f=intersection(p,p+direction(30),c,d)
        b1,c1=reflect(b,p,e),reflect(c,p,f)
        equal(cross(b1-p,c1-p),0)
        assert (c1-p).real>0
        total=area(e,b1,c1)+area(f,b1,c1)
        equal(total,2*abs(4-m*m)/sqrt(3))
        if m==1:
            equal(total,2*sqrt(3))
        if m==2:
            equal(b1,c1)
    assert sqrt(3)*(4/sqrt(3))==4

    # 纸板同边：三角形上边与右侧边的两种逐段计数。
    c=sp.Symbol("c")
    t=sp.Rational("2.2")+sp.Rational("2.1")
    assert sp.solve(2*c-2*t,c)==[sp.Rational("4.3")]
    a,b,c,d=5j,0j,5+0j,5+5j
    e,f=(a+b)/2,(b+c)/2
    m=intersection(c,e,d,f)
    equal(abs(a-m),5)
    for t in (.3,.6,1.5,4):
        a,b,c=1j,0j,1+0j
        e=t+0j
        f=intersection(e,e+1j*(e-a),c,c+1+1j)
        equal(abs(a-e),abs(e-f))
        assert f.imag>0
    return {
        "w01":r"$100^\circ$。", "w02":"按图 $P$ 在 $BD$ 上时，$AP=EF$。",
        "w03":"$5/2$ 或 $12/5$。",
        "w04":"（1）$ABCD$ 是菱形；（2）在新增角度条件下是正方形。",
        "w05":r"$\angle BAF=2\angle BAE$。", "w06":"$5$。",
        "w07":r"（1）$\triangle AED\cong\triangle CFB$；（2）$h=3$。",
        "w08":"$MA=MD$。",
        "w09":"通用字母分块选 D，$a+2b$。若仅按 $b>a$ 的字面条件，答案不唯一，例如 $a=2,b=3$ 时选 C。",
        "w10":r"D，$96\mathrm m$。", "w11":r"A，$(\sqrt3+1)/2$。", "w12":"$625$。",
        "w13":r"（1）$2\sqrt3$；（2）$2|4-m^2|/\sqrt3$，其中 $0<m\le4/\sqrt3$ 且 $m\ne2$。",
        "w14":"$4.3$。", "w15":r"$5\mathrm{cm}$。", "w16":"（1）小颖正确，$AE=EF$；（2）小华正确，$AE=EF$。",
    }


def verify_lec06(data):
    expected=check_lec06_handout() | check_lec06_workbook()
    assert 4**2+6**2==52 and 4*5**3==500
    b,c,a=0j,6+0j,1+2j
    x,y=a-1j*(b-a),a+1j*(c-a)
    equal((x+y)/2,1+5j)
    assert Fraction(4,2)+3==5
    a,b,c=3+5j,0j,8+0j
    p=((a-1j*(b-a))+(a+1j*(c-a)))/2
    equal(area(b,c,p),36)
    a=2+3j
    p=((a-1j*(b-a))+(a+1j*(c-a)))/2
    equal(p,2+7j)
    u,v,p,q=sp.symbols("u v p q",real=True)
    assert sp.expand(sum((x*u+y*v)**2 for x in (-p/2,p/2) for y in (-q/2,q/2)))==p*p*u*u+q*q*v*v
    for a,b,c in ((2+4j,0j,5+0j),(6+3j,0j,5+0j)):
        d,e,f=(b+c)/2-a,(a+c)/2-b,(a+b)/2-c
        equal(d+e+f,0)
        equal(area(0j,d,d+e),3*area(a,b,c)/4)
    expected.update({
        "v01":"$52$。","v02":"$500$。","e11":"$P=(1,5)$。","e12":"两者都为 $5$。","e13":"面积恒为 $36$。",
        "c01":r"（1）$[\min(a^2,b^2),\max(a^2,b^2)]$；（2）当且仅当 $a=b$。",
        "c02":"（1）可以；（2）新三角形与原三角形的面积比为 $3:4$。",
    })
    verify_answers(data,expected,"vol4a lec06")
    print("第 4 期上册第 6 讲：41 题通过剪拼、坐标、旋转和边界验算。")
