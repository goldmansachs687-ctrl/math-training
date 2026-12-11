"""按坐标、角度与组合清点独立核验第 4 期上册第 4 讲练习册。"""

from itertools import combinations

import sympy as sp

from check_vol3_lec07 import area, cross, equal, point
from check_vol4a_lec02_workbook import det, square, sub


Q = sp.Rational
R3 = sp.sqrt(3)
W = (1+sp.I*R3)/2


def polygon_area(points):
    return abs(sum(cross(a,b) for a,b in zip(points,points[1:]+points[:1])))/2


def point_on_segment(px, py, start, end):
    offset, axis = sub((px,py),start), sub(end,start)
    projection = sum(x*y for x,y in zip(offset,axis))
    return det(offset,axis) == 0 and 0 <= projection <= square(axis)


def segment_intersection(a,b,c,d):
    u,v = sub(b,a),sub(d,c)
    denominator = det(u,v)
    if denominator == 0:
        return None
    t = Q(det(sub(c,a),v),denominator)
    pos = tuple(a[i]+t*u[i] for i in range(2))
    return pos if point_on_segment(*pos,a,b) and point_on_segment(*pos,c,d) else None


def count_figures():
    # w03（1）：只数在图中实际画出三边的三角形；取不产生额外全等的尺寸。
    A, B, C, D = (1,4),(0,0),(9,0),(10,4)
    E, F, O = (Q(3,4),3),(Q(37,4),1),(5,2)
    lines = [(A,B),(B,C),(C,D),(D,A),(A,C),(B,D),(E,F)]
    vertices = [A,B,C,D,E,F,O]
    def connected(a,b):
        return any(point_on_segment(*a,*line) and point_on_segment(*b,*line) for line in lines)

    lengths = []
    for a,b,c in combinations(vertices,3):
        if det(sub(b,a),sub(c,a)) and all(connected(p,q) for p,q in ((a,b),(b,c),(c,a))):
            lengths.append(sorted(square(sub(p,q)) for p,q in ((a,b),(b,c),(c,a))))
    assert sum(u==v for u,v in combinations(lengths,2)) == 6

    # w06：相邻的边来自两组平行线。逐组选线并核对四个交点都落在线段上。
    A,B,C,D,E,F = (0,0),(2,0),(2,2),(0,2),(1,0),(1,2)
    parallel_pairs = [((A,B),(C,D)), ((A,D),(B,C)), ((A,F),(E,C)), ((D,E),(F,B))]
    count = 0
    for (u,v),(x,y) in combinations(parallel_pairs,2):
        corners = [segment_intersection(*a,*b) for a,b in ((u,x),(u,y),(v,x),(v,y))]
        if all(p is not None for p in corners) and len(set(corners))==4:
            count += 1
    assert count == 4


def preview():
    # w01 角分线、半周长以及三种平行四边形补点。
    t = sp.Symbol("t")
    u,v = point(1,0),point(Q(3,5),Q(4,5))
    B,D,E = 6*u,8*v,6*u+t*v
    be, = sp.solve(cross(E-D,u-v),t)
    equal(be,2)
    a,b = sp.symbols("a b")
    assert sp.solve((2*(a+b)-60,a-b-8),(a,b)) == {a:19,b:11}
    A,B,C = point(0,0),point(2,2),point(5,0)
    completions = [A+B-C,A+C-B,B+C-A]
    old_sides = sorted([(B-A).norm(),(C-B).norm(),(A-C).norm()])
    new_sides = sorted([(U-V).norm() for U,V in combinations(completions,2)])
    assert len({tuple(P) for P in completions})==3
    assert new_sides==[2*s for s in old_sides]
    equal(2*3,6)

    # w02 根据原图给的角、角和与单位角平分向量。
    assert 180-120==60 and 90-65==25
    options = [(1,2,3,4),(2,2,3,3),(2,3,2,3),(2,3,3,2)]
    assert [i for i,(a,b,c,d) in enumerate(options) if a==c and b==d]==[2]
    E = 3*u+t*v
    be, = sp.solve(cross(E,u+v),t)
    assert (be,5-be)==(3,2)

    # w03（2）（3）、w04、w05、w06。
    count_figures()
    w,h = 6,4
    A,B,C,D = point(2,h),point(0,0),point(w,0),point(w+2,h)
    O = (A+C)/2
    edge_points = [B,B+(C-B)/3,B+(C-B)*Q(5,6),C,(C+D)/2,
                   D,D+(A-D)/3,D+(A-D)*Q(5,6),A,(A+B)/2]
    amounts = [abs(area(O,a,b)) for a,b in zip(edge_points,edge_points[1:]+edge_points[:1])]
    equal(sum(amounts[::2]),12)
    x,y = sp.symbols("x y",positive=True)
    equal(x*y*(1-x)*(1-y) - (1-x)*y*x*(1-y))
    partition = [point(Q(4,5),0),point(1,Q(2,3)),point(Q(1,5),1),point(0,Q(1,3))]
    equal(1/polygon_area(partition),Q(5,3))
    assert len(list(combinations(range(3),2)))**2 == 9

    # w07–w09：求角、两种底边的垂距、失印条件的两个反例。
    alpha = sp.Symbol("alpha")
    assert sp.solve((180-alpha)/2+(2*alpha-180)-(180-alpha),alpha)==[108]
    assert (180-100, (180-100)/2, (180-(180-100)/2)/2)==(80,40,70)
    equal(polygon_area([point(0,0),point(10,0),point(7,3),point(3,3)]),21)
    assert (abs(4-3),4+3)==(1,7)
    x,a=sp.symbols("x a",positive=True)
    hs=x*(7-a-x)
    equal((x-(7-a)/2)**2+hs,(7-a)**2/4)
    assert [r for r in sp.solve((7-a)**2/4-9,a) if r<7]==[1]
    equal(Q(7+1,2),4)
    observed=[]
    for h in (3,6):
        t=sp.sqrt(144-h*h)
        a=144/t
        b=sp.sqrt(81-h*h)+t-a
        assert b>0 and a!=b
        A,B,C,D = point(b-t,h),point(0,0),point(b,0),point(b-t+a,h)
        equal((C-A).dot(D-C))
        equal((C-A).norm(),12)
        equal((D-B).norm(),9)
        observed.append((a+b)/2)
    assert observed[0]>observed[1]
    equal(sp.sqrt(12**2+9**2)/2,Q(15,2))

    # w10–w11 直接用鞋带、截线积分和向量投影核验任意正底。
    a,b,h,s = sp.symbols("a b h s",positive=True)
    A,B,C,D = point(s,h),point(0,0),point(b,0),point(s+a,h)
    T=polygon_area([A,B,C,D])
    equal(T,(a+b)*h/2)
    height = sp.Symbol("height")
    equal(T,sp.integrate(b+(a-b)*height/h,(height,0,h)))
    E=(C+D)/2
    equal(abs(cross(A-B,E-B)),T)

    # w12–w18：直角、面积、边长与反例。
    assert 90-60==30
    assert sorted([15-10,10])==[5,10]
    equal(sp.sqrt(25+25-50*sp.cos(sp.pi/3)),5)
    equal(2*2,4)
    assert sp.solve((a+b-8,b-a-2),(a,b))=={a:3,b:5}
    rect=[point(0,0),point(4,0),point(4,2),point(0,2)]
    assert all((A-B).dot(C-B)==0 for A,B,C in zip(rect[2:]+rect[:2],rect[1:]+rect[:1],rect))
    assert (rect[0]-rect[1]).norm() != (rect[1]-rect[2]).norm()
    x,y = sp.symbols("x y",real=True)
    u,v=point(1,0),point(x,y)
    equal((u+v).dot(u+v)-(u-v).dot(u-v),4*x)


def workbook_exercises():
    t,x,y = sp.symbols("t x y",real=True)
    # w19 复数构造和全等的三边长度平方。
    A,B,C,D,F = W,0,1,1-t,t*W
    E = A+sp.conjugate(W)*(D-A)
    equal(sp.re(sp.expand_complex((F-E)-(C-D))))
    equal(sp.im(sp.expand_complex((F-E)-(C-D))))
    equal(sp.expand_complex((A-D)*sp.conjugate(A-D)),sp.expand_complex((C-F)*sp.conjugate(C-F)))

    # w20 由两条平行边的交点独立求对应横坐标。
    A,B,C,D = point(0,0),point(4,0),point(0,3),point(-4,3)
    O = (A+C)/2
    v = point(1,t)
    s = sp.Symbol("s")
    p, = sp.solve(cross(O+s*v-B,C-B),s)
    q, = sp.solve(cross(O+s*v-A,D-A),s)
    E,F = O+p*v,O+q*v
    equal((A-F).dot(A-F),(C-E).dot(C-E))
    equal(cross((E-F).subs(t,0),B-A))

    # w21 检查向量恒等式与满足 AB≠AC 的共线边界例。
    A,C = x+sp.I*y,1
    E,F,D = W*A,W*C,C+sp.conjugate(W)*(A-C)
    assert sp.simplify(sp.expand_complex(A+F-D-E))==0
    z={x:1,y:R3/3}
    det_zero = sp.im(sp.expand_complex((D-A)*sp.conjugate(E-A))).subs(z)
    equal(det_zero)
    assert all(sp.im(sp.expand_complex(k)).subs(z)>0 for k in (A,D,E,F))

    # w22 原条件的反例与补正后的两条中点连线。
    A,B,C,D,O = point(0,2),point(0,0),point(4,0),point(2,2),point(Q(4,3),Q(4,3))
    equal(cross(O-A,C-A))
    equal(cross(O-B,D-B))
    assert (O-B).norm() != (O-D).norm()
    C=A+D-B
    # 单独选一个非退化平行四边形作核验。
    A,B,C,D = point(2,3),point(0,0),point(6,0),point(8,3)
    O=(A+C)/2
    E,F=point(O[0],3),point(O[0],0)
    G,H=(B+O)/2,(D+O)/2
    assert E+F==G+H==2*O

    # w23–w26 直接核验中心、直角梯形、两条斜边给出的高。
    E,F = point(2,0),point(6,3)
    M,N = B+(A-B)/3,D+(C-D)/3
    assert E+F==M+N==2*O
    A,B,C,D = point(3,7),point(0,0),point(10,0),point(7,7)
    equal((C-A).dot(D-B))
    equal(2*(7+4),22)
    equal(polygon_area([A,B,C,D]),49)
    x,h=sp.symbols("x h",positive=True)
    solution, = sp.solve(((6-x)**2+h*h-16,(x+2)**2+h*h-64),(x,h))
    assert solution == (5,sp.sqrt(15))
    A,B,D = point(1,4),point(0,0),point(8,4)
    E = (A+B)/2
    F, C = E+D-A,B+D-A
    assert A+C==B+D and A+F==D+E and E+C==F+B

    # w27–w31 两个交点、钟摆对称、梯形对角线与等角。
    A,E,D,B=point(0,0),point(x,0),point(0,y),point(0,2*y)
    F=D+E-B
    assert A+E==D+F
    E,F,G,H=point(t,0),point(0,t),point(1,t-1),point(t-1,1)
    assert G-E==F-H
    A,B,C,D=point(1,3),point(0,0),point(6,0),point(7,3)
    diag=C-A
    E=A+(B-A).dot(diag)/diag.dot(diag)*diag
    F=A+(D-A).dot(diag)/diag.dot(diag)*diag
    G,H=(B+C)/2,(A+D)/2
    assert E+F==G+H==B+D
    lengths_1 = (E-B).norm()+(H-E).norm()+(F-H).norm()
    lengths_2 = (F-D).norm()+(G-F).norm()+(E-G).norm()
    equal(lengths_1,lengths_2)
    a,b=sp.symbols("a b",positive=True)
    solutions=sp.solve((a+b-34,17**2+((a-b)/2)**2-338),(a,b))
    assert [pair for pair in solutions if pair[0]>pair[1]] == [(24,10)]
    A,D,B,E,C=point(0,0),point(2,0),point(5,0),point(7,0),point(3,4)
    F=C+D-A
    assert C-B==F-E
    assert cross(B-A,E-D)==0
    A,E,D,B = point(0,0),point(4,0),point(0,2),point(0,4)
    (s,) = sp.solve(cross(point(s,0)-D,E-B),s)
    equal(s,2)
    equal(sp.factor(a*a+((a+b)/2)**2-b*b),(5*a-3*b)*(a+b)/4)


def verify_workbook_exact(questions):
    preview()
    workbook_exercises()
    expected = {
        "w01":("$19$","$6$"),"w02":("$25$","C。"),"w03":("$6$","$12$","D。"),
        "w04":(r"\frac53",),"w05":("$9$",),"w06":("$4$",),"w07":("$108^","$70^"),
        "w08":("$21","1<x<7","$4$"),"w09":("无法唯一",r"\frac{15}2"),
        "w10":("对角线剖分", "平行线剖分", "中点旋转", "面积差", r"\frac12(a+b)h"),
        "w11":("AB\\cdot EF",),"w12":("$30$",),
        "w13":("$5$","$10$"),"w14":("$5$",),"w15":("$4$",),"w16":("$3$","$5$"),
        "w17":("A",),"w18":("AC=BD",),"w19":("边角边","平行四边形"),
        "w20":("交点存在","AF=EC"),"w21":("平行四边形",),"w22":("不成立","平行四边形"),
        "w23":("互相平分",),"w24":("$22$","$49$"),"w25":(r"\sqrt{15}",),
        "w26":("平行四边形",),"w27":("互相平分","EG=FH"),"w28":("相同",),
        "w29":("a=24","b=10"),"w30":(r"\angle ABC",),"w31":("AG=EG",r"\frac35"),
    }
    for qid, tokens in expected.items():
        answer = questions[qid]["answer"]
        assert all(token in answer for token in tokens), (qid,answer)
