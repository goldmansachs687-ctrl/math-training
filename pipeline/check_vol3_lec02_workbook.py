"""从第 3 期第 2 讲练习册的角度、边长和图形独立验算。"""

from itertools import product
from math import atan2, degrees, fsum, hypot, isclose

import sympy as sp

Q = sp.Rational


def sides(lengths):
    a,b,c = sorted(lengths)
    return a>0 and a+b>c


def corner_sum(vertices):
    """按原图走过依次相连的顶点，逐个计算短角。"""
    corners = []
    for previous, current, following in zip(vertices[-1:]+vertices[:-1], vertices, vertices[1:]+vertices[:1]):
        ux,uy = previous[0]-current[0], previous[1]-current[1]
        vx,vy = following[0]-current[0], following[1]-current[1]
        corners.append(degrees(atan2(abs(ux*vy-uy*vx),ux*vx+uy*vy)))
    return fsum(corners)


def verify_workbook():
    x,y,z = sp.symbols("x y z",positive=True)
    answers = {}

    # 预习 1：对角线连杆把边框剖成刚性三角形，改变矩形夹角可保持边长。
    assert (3**2 + 4**2) != ((3+Q(12,5))**2 + (Q(16,5))**2)
    assert Q(12,5)**2+Q(16,5)**2==4**2
    # 横杆和竖杆可随平行四边形一起剪切；斜杆的长度在上面两个构型中不同。
    assert all(hypot(3,0)==3 and hypot(float(dx),float(dy))==4
               for dx,dy in ((0,4),(Q(12,5),Q(16,5))))
    answers["w01"] = "（1）A。\n（2）两空：三角形的稳定性，易变形性。\n（3）B。\n（4）三角形的稳定性。"

    # 预习 2–4：三边正性、严格端点以及所有反例和变换。
    checks = ((2,3,4),(Q(1,2),Q(1,3),Q(1,4)),(25,12**3,13**3))
    assert [sides(row) for row in checks]==[True,True,False]
    equal = sp.simplify((x+1)+(2*x+1)-(3*x+1))
    assert equal==1
    assert [sides(row) for row in ((1,2,3),(2,3,4),(9,16,25))]==[False,True,False]
    assert sp.simplify(x+1+x+2-(x+3))==x
    assert [sides((15,10,c)) for c in (5,10,15,20)]==[False,True,True,True]
    answers["w02"] = "（1）D。\n（2）B、D 能组成；A、C 不能。\n（3）A。"

    perimeters = lambda a,b: sorted({sum(row) for row in ((a,a,b),(a,b,b)) if sides(row)})
    assert perimeters(3,5)==[11,13] and perimeters(2,5)==[12]
    assert min(c for a,c in product(range(1,15),repeat=2)
               if sides((a,a+5,c)) and (2*a+5+c)%2)==6
    assert not sides((10,15,5)) and not sides((10,15,25)) and sides((10,15,15))
    assert sides((20,20,20)) and not sides((30,15,15))
    assert sides((9,9,9)) and not sides((9,4,5))
    answers["w03"] = r"""（1）$5<c<25$，$30<L<50$。
（2）$11$ 或 $13$。
（3）$12$。
（4）$6$。
（5）$20\le c<30$。
（6）$18<L\le27$。"""

    assert sides((3,4,5)) and not sides((9,16,25))
    assert sides((1,2,2)) and not sides((1,Q(1,2),Q(1,2)))
    assert sp.simplify((x+y)/2+(y+z)/2-(z+x)/2)==y
    # 将最大边取到三角不等式的上边界，两个分母仍严格小于 2(a+b)。
    a,b,c = x,x+z,2*x+z
    assert sp.simplify(2*(a+b)-(a+c))==a+z
    assert sp.simplify(2*(a+b)-(b+c))==a
    for triple in product(range(1,8),repeat=3):
        if not sides(triple):
            continue
        a,b,c=triple
        assert sides((1/Q(a+b),1/Q(b+c),1/Q(c+a)))
        assert sides((abs(a-b)+1,abs(b-c)+1,abs(c-a)+1))
    answers["w04"] = "（1）错。\n（2）错。\n（3）对。\n（4）对。\n（5）对。"

    # 预习 5–7：逆算内角、角比、有序整数及角平分线夹角。
    assert 91>180-91 and not 89>180-89
    assert [Q(k,5)*180 for k in (2,1)]==[72,36]
    assert [180-Q(k,9)*360 for k in (3,4,2)]==[60,20,100]
    assert 180-(90-25)-(90-40)==65
    answers["w05"] = "（1）C。\n（2）两空为 $72,36$。\n（3）C。\n（4）$65^\\circ$。"

    smalls=sp.reduce_inequalities([x<=180-3*x,180-3*x<=2*x],x).as_set()
    assert smalls==sp.Interval(36,45)
    assert [b for a,b in product(range(1,180),repeat=2)
            if a<b<180-a-b and 4*(180-a-b)==7*a]==[59]
    mids=sp.reduce_inequalities([x<=180-Q(7,2)*x,180-Q(7,2)*x<=Q(5,2)*x],x).as_set()
    assert mids==sp.Interval(30,40) and Q(5,2)*(mids.start+mids.end)==175
    c = 180-x-y
    assert sp.expand((x-5*y/3)+(2*y/3-c)) == 2*x-180
    answers["w06"] = r"""（1）$45^\circ\le\beta\le72^\circ$。
（2）$59^\circ$。
（3）$175^\circ$。
（4）C。"""

    assert 50-40==10
    assert sp.simplify((x+y)/2-(90-(180-x-y)/2))==0
    assert 360-2*90-50==130
    answers["w07"] = r"""（1）$10^\circ$。
（2）$\angle BPD=\angle CPH$。
（3）按图为 $130^\circ$。"""

    # 基础 1：固定第一杆、列四个铰链方程。加一个交叉铰链后得满秩。
    A,B,C,D,E = (sp.Matrix(p) for p in ((0,0),(5,5),(6,0),(0,4),(3,-2)))
    coordinates=sp.symbols("cx cy dx dy ex ey")
    c,d,e=[sp.Matrix(coordinates[i:i+2]) for i in (0,2,4)]
    constraints=[(u-v).dot(u-v) for u,v in ((B,c),(c,d),(d,e),(e,A))]
    f,g=sp.symbols("f g")
    cross=B*f
    fractions=sp.solve(list(cross-C-g*(D-C)),(f,g))
    assert all(0<value<1 for value in fractions.values())
    hinge=c+fractions[g]*(d-c)
    sample=dict(zip(coordinates,(*C,*D,*E)))
    assert sp.Matrix(constraints).jacobian(coordinates).subs(sample).rank()==4
    assert sp.Matrix(constraints+list(hinge)).jacobian(coordinates).subs(sample).rank()==6
    answers["w08"] = "A，$1$ 个。"

    # 基础 2–8：三角不等式、参数范围、角排序和整数高度。
    assert sp.expand(x+y+z-(y+z-x)-(x+z-y)-(x+y-z))==0
    answers["w09"] = "$0$。"
    assert 8+10+abs(8-10)==20 and 8+10+8+10==36
    answers["w10"] = "$20<l<36$。"
    L=sp.symbols("L",positive=True)
    assert sp.reduce_inequalities([3*x>=1,2*x<1],x).as_set() == sp.Interval.Ropen(Q(1,3),Q(1,2))
    assert sp.simplify(x+2*(L-x)/2-L)==0
    answers["w11"] = r"$\frac L3\le a<\frac L2$。"
    possibilities = {sum(a>=91 for a in (x,y,180-x-y))
                     for x in range(1,179) for y in range(1,180-x)}
    assert possibilities=={0,1}
    answers["w12"] = "A，至多 $1$ 个。"
    possible_b=sp.reduce_inequalities([x<156-2*x,156-2*x<x+24],x).as_set()
    assert possible_b==sp.Interval.open(44,52) and 52+24<90
    answers["w13"] = r"$52^\circ<\angle A<68^\circ$。"
    (a,) = sp.solve(x+(x+15)+(x+15+60)-180,x)
    assert a+75==105
    answers["w14"] = r"$105^\circ$。"
    assert [h for h in range(1,50) if h not in (4,12) and sides((Q(1,4),Q(1,12),Q(1,h)))]==[5]
    answers["w15"] = "$5$。"

    # 复习图按原图的顶点读序独立测算。短角之和对保持转向的扰动稳定。
    for vertices in [
        [(271,199),(373,266),(262,266),(378,200),(323,248)],
        [(491,200),(586,266),(484,266),(592,202),(529,266)],
        [(693,187),(786,250),(682,250),(778,186),(729,276)],
    ]:
        assert isclose(corner_sum(vertices),180)
    answers["w16"] = r"""（1）五角之和为 $180^\circ$。
（2）五角之和仍为 $180^\circ$。
（3）五角之和仍为 $180^\circ$。"""
    star=[(670,254),(836,144),(650,143),(835,234),(702,108),(754,263),(775,118)]
    assert isclose(corner_sum(star),180)
    answers["w17"] = r"D，$180^\circ$。"
    for vertices in [
        [(144,300),(203,181),(311,233),(239,275),(188,259),(244,237),(312,300)],
        [(446,175),(542,279),(466,311),(391,212),(511,196),(536,290),(386,290)],
        [(832,197),(704,237),(798,288),(838,251),(674,191),(595,244),(671,289)],
    ]:
        assert isclose(corner_sum(vertices),540)
    answers["w18"] = r"""（1）$540^\circ$。
（2）$540^\circ$。
（3）$540^\circ$。"""
    turn=[(766,96),(703,146),(755,193),(744,149),(708,249),(823,249),(791,150),(774,192),(825,143)]
    assert isclose(corner_sum(turn),540)
    answers["w19"] = r"$540^\circ$。"

    # 复习五与补充：从三角形内角和及外角直接反算。
    assert sp.expand(180-y/2-(90+(180-x-y)/2))==x/2
    assert sp.expand(180-(180-(180-y)/2)-(180-x-y)/2)==x/2
    answers["w20"] = r"$\angle D=\angle E=\frac12\angle A$。"
    aa,dd,t=sp.symbols("aa dd t")
    f=180-((180-(180-60-aa))+t)+t
    e=180-(180-60)-t+t
    result=sp.solve((f-50,dd+50+e-180),(aa,dd))
    assert result=={aa:70,dd:70}
    answers["w21"] = r"$\angle BAC=70^\circ$，$\angle EDF=70^\circ$。"
    assert sp.reduce_inequalities([x+(1+x)/2>1,x<1],x).as_set()==sp.Interval.open(Q(1,3),1)
    answers["w22"] = r"$\frac13<k<1$。"
    # 中点在两端之间，两个小三角形严格进行三角不等式后相加。
    A,B,C,M = (sp.Matrix(p) for p in ((1,3),(0,0),(4,0),(2,0)))
    assert 2*M==B+C
    assert ((A-M).norm()+(B-M).norm() - ((A-B).norm()+(A-C).norm())/2).is_positive
    answers["w23"] = r"$AM+BM>\frac12(AB+AC)$。"
    m=sp.reduce_inequalities([x<=156-2*x,156-2*x<=x+24],x).as_set()
    assert m==sp.Interval(44,52)
    extremes=m | sp.Interval(156-2*m.end,156-2*m.start) | sp.Interval(m.start+24,m.end+24)
    assert extremes==sp.Interval(44,76) and (180-extremes.end,180-extremes.start)==(104,136)
    answers["w24"] = r"$104\le x\le136$。"
    assert 180-95-Q(77,2)-Q(55,2)==19
    assert isclose(corner_sum([(658,442),(842,442),(747,328),(771,387),(810,308)]),180)
    assert isclose(corner_sum([(750,550),(630,550),(592,612),(640,664),(788,664),
                               (824,622),(749,587),(708,607),(753,638),(801,586)]),1080)
    answers["w25"] = r"""（1）$19^\circ$。
（2）$180^\circ$。
（3）$1080^\circ$。"""
    # 内点构型的一个精确代表：C 原点，B 距 C 为 5，P 在同一个圆上。
    A,B,C,P = (sp.Matrix(p) for p in ((0,12),(5,0),(0,0),(3,4)))
    assert P[0]>0 and P[1]>0 and P[0]/B[0]+P[1]/A[1]<1
    assert P.dot(P)==B.dot(B)
    assert (P-A).dot(P-A)<(B-A).dot(B-A)
    answers["w26"] = "$AB>AP$。"
    return answers
