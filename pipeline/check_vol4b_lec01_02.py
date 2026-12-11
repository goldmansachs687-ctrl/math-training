"""复核第 4 期下册轴对称（一）、（二）的几何量及数据快照。"""

from hashlib import sha256
from itertools import product
from math import acos, degrees, hypot, radians, tan

import sympy as sp

from check_vol4b_lec02_workbook import verify_workbook


Q = sp.Rational
SQRT3 = sp.sqrt(3)


def equal(obtained, expected=0):
    value = sp.simplify(obtained - expected)
    assert value == 0 or abs(float(value.evalf())) < 1e-11, (obtained, expected)


def point(x, y):
    return sp.Matrix((x, y))


def unit(angle):
    turn = angle * sp.pi / 180
    return point(sp.cos(turn), sp.sin(turn))


def norm(vector):
    return sp.sqrt(vector.dot(vector))


def cross(left, right):
    return left[0] * right[1] - left[1] * right[0]


def reflect(value, start, direction):
    delta = value - start
    return sp.simplify(start + 2 * delta.dot(direction) / direction.dot(direction) * direction - delta)


def intersect(start, direction, other, other_direction):
    offset = other - start
    fraction = sp.simplify(cross(offset, other_direction) / cross(direction, other_direction))
    return sp.simplify(start + fraction * direction)


def angle(first, second):
    u = tuple(float(value.evalf()) for value in first)
    v = tuple(float(value.evalf()) for value in second)
    cosine = sum(x * y for x, y in zip(u, v)) / (hypot(*u) * hypot(*v))
    return degrees(acos(max(-1, min(1, cosine))))


O = point(0, 0)
X = point(1, 0)
Y = point(0, 1)


def workbook_01():
    # 习题 1：折痕上没有孔，反射后同向的两条斜长轴互为中心对称。
    punched = point(Q(1, 5), Q(1, 4))
    assert len({tuple(point(s * punched[0], t * punched[1])) for s, t in product((-1, 1), repeat=2)}) == 4
    assert reflect(point(1, -1), O, X) == point(1, 1)

    # 习题 2：像点的垂足与较低边的正向相交。
    C = point(2, 0)
    C_image = reflect(C, O, unit(30))
    N = point(C_image[0], 0)
    M = intersect(C_image, Y, O, unit(30))
    assert 0 < M[1] < C_image[1] and N[0] > 0
    equal(norm(C - M) + norm(M - N), SQRT3)

    # 习题 3：统一由两条射线方向定位，包含异侧存在与不存在的分支。
    B, C, A = O, X, unit(60)
    for direction, expected in [(60, 30), (40, 30), (110, 30), (-30, 150), (-100, None)]:
        P = unit(direction)
        ray = unit(Q(direction, 2))
        r = float((A.dot(A) / (2 * A.dot(ray))).evalf())
        if expected is None:
            assert r < 0
        else:
            assert r > 0
            D = r * ray
            assert abs(angle(B - P, D - P) - expected) < 1e-9

    # 习题 4：等距点在 AC 内，点 C 实现反三角界。
    A, C, D, M = (point(0, 8), point(8, 0), point(8, 8), point(8, 6))
    N = intersect(A, C - A, point(0, 7), X)
    assert N == point(1, 7)
    equal(norm(D - N), norm(M - N))
    equal(norm(C - D) - norm(C - M), norm(D - M))
    equal(norm(D - M), 2)

    # 习题 5：不同内点的展开路径及原处夹角。
    for direction in (8, 20, 33):
        # 坐标计算使用双精度，避免简化不规则角度的符号嵌套。
        P = unit(direction).evalf()
        ray = unit(40).evalf()
        first, last = reflect(P, O, ray), reflect(P, O, X)
        A = intersect(first, last - first, O, ray)
        B = intersect(first, last - first, O, X)
        assert A[0] > 0 and B[0] > 0
        assert abs(angle(A - P, B - P) - 100) < 1e-9

    # 习题 6：以相交的两条对角线参数化，检验向量和与乘积恒等式。
    x, z, k = sp.symbols("x z k", positive=True)
    AD, BC, AB, CD = point(x, k * z), point(z, k * x), point(x, k * x), point(z, k * z)
    equal(norm(AD + BC), norm(AB) + norm(CD))
    equal(AD.dot(AD) * BC.dot(BC) - AB.dot(AB) * CD.dot(CD), k**2 * (x**2 - z**2)**2)

    # 练习 1–4：分别从坐标与镜像端点计算极小值。
    A, B, C = O, X, Y
    first, last = reflect(A, B, C - B), reflect(B, A, C - A)
    M = intersect(first, last - first, B, C - B)
    N = intersect(first, last - first, A, C - A)
    equal(norm(B - M) / norm(C - M), 2)
    assert N == (A + C) / 2
    A, B, C, D, E = point(2, 2 * SQRT3), O, point(4, 0), point(6, 2 * SQRT3), point(2, 0)
    assert reflect(C, B, D - B) == A
    equal(norm(A - E), 2 * SQRT3)
    length = 2 * SQRT3
    A, B, C, D = point(0, length), O, point(length, 0), point(length, length)
    E = point(3, SQRT3)
    assert reflect(D, A, C - A) == B and cross(C - A, E - A) * cross(C - A, B - A) < 0
    equal(norm(E - B), 2 * SQRT3)
    A, B = point(-4, 3), point(3, -1)
    assert intersect(A, B - A, O, Y) == point(0, Q(5, 7))

    # 练习 5：直接投影到三边，计算周长并核对像点共线。
    A, B = O, point(10, 0)
    C = intersect(A, unit(60), B, unit(135))
    F = (B + reflect(B, A, C - A)) / 2
    E = (A + reflect(A, B, C - B)) / 2
    D = point(C[0], 0)
    first, last = reflect(D, A, C - A), reflect(D, B, C - B)
    equal(cross(F - first, E - first))
    equal(cross(F - first, last - first))
    equal(norm(D - E) + norm(E - F) + norm(F - D), 5 * sp.sqrt(6))

    # 练习 6：三条有向距离的共零线性式在两角平分线上定位。
    a, b, c = sp.symbols("a b c", positive=True)
    # P 的重心坐标权重为 u,v,w，距离成比例于 u/a,v/b,w/c。
    # 令 M,N 分别为 B,C 的角平分线交点，写出对应未归一化权重。
    def functional(weights):
        u, v, w = weights
        return u/a - v/b - w/c
    equal(functional((a, 0, c)))
    equal(functional((a, b, 0)))


def handout_01():
    # 例 1–3：对角线反射孔群、两条折痕平分顶角、等边图的轴像。
    holes = {(i, Q(3, 4)) for i in (Q(-1, 3), Q(0), Q(1, 3))}
    opened = set()
    for x, y in holes:
        opened.update({(x, y), (y, x), (-y, -x), (-x, -y)})
    assert len(opened) == 12
    assert sum(x == Q(3, 4) for x, y in opened) == 3
    assert {120//2, (180-120)//2} == {30, 60}
    A, B, C = unit(60), O, X
    for direction in (22, 35, 45):
        ray = unit(direction).evalf()
        D = ray / (2 * A.dot(ray))
        E = reflect(C, B, ray)
        assert abs(angle(B-E, D-E)-30) < 1e-10

    # 例 4 九问：检验原图两侧关系、共线取等、垂足与固定桥。
    for sides, difference in (((3, -2), False), ((3, 2), False), ((3, 2), True), ((-3, 2), True)):
        A, B = point(5, sides[0]), point(2, sides[1])
        end = reflect(A, O, X) if (A[1]*B[1] > 0) != difference else A
        P = intersect(end, B - end, O, X)
        if difference:
            equal(abs(norm(A-P)-norm(B-P)), norm(end-B))
        else:
            equal(norm(A-P)+norm(B-P), norm(end-B))
    A, B = point(5, 3), point(2, -2)
    end = reflect(A, O, X)
    P = intersect((end+B)/2, point(1, 3), O, X)
    equal(norm(A-P), norm(B-P))
    ray = unit(45)
    P = point(3, 1)
    left = reflect(P, O, ray)
    right = reflect(P, O, X)
    C = intersect(left, right - left, O, ray)
    D = intersect(left, right - left, O, X)
    equal(norm(P-C)+norm(C-D)+norm(D-P), norm(left-right))
    C = right.dot(ray) * ray
    D = intersect(right, C - right, O, X)
    assert D[0] > C[0] > 0
    equal(norm(P-D)+norm(D-C), norm(right-C))
    C, D = point(3, 2), point(4, 1)
    left, right = reflect(C, O, ray), reflect(D, O, X)
    E = intersect(left, right - left, O, ray)
    F = intersect(left, right - left, O, X)
    equal(norm(C-E)+norm(E-F)+norm(F-D), norm(left-right))
    A, B = point(20, 4), point(1, 3)
    right = reflect(A - 10 * X, O, X)
    M = intersect(right, B-right, O, X)
    equal(norm(A-M-10*X) + norm(B-M), norm(B-right))

    # 例 5–6：两次反射加两条边的可行位置。
    first = reflect(2 * unit(30), O, X)
    last = reflect(6 * X, O, unit(30))
    equal(norm(first-last), 2*sp.sqrt(10))
    assert intersect(first,last-first,O,X)[0] > 0
    assert intersect(first,last-first,O,unit(30))[0] > 0
    D = 28 * point(4,3)/25
    first,last = reflect(D,O,X), reflect(D,O,point(1,1))
    equal(norm(first-last),28*sp.sqrt(2)/5)
    assert intersect(first,last-first,O,X) == point(4,0)
    assert intersect(first,last-first,O,point(1,1)) == point(Q(7,2),Q(7,2))

    # 例 7–8：不同高度上的平方差恒定和直角等号。
    b,c,h,u = sp.symbols("b c h u", positive=True)
    equal((c*c+h*h)-(b*b+h*h), (c*c+u*u)-(b*b+u*u))
    equal(b + c*u - (c + b*u), (b-c)*(1-u))
    equal((b-c)*(1-sp.sin(sp.pi/2)))

    # 拓展 1–3：端点、展开后线段、非平角的交点。
    M,N = point(-Q(3,2),-2), point(Q(3,2),-2)
    equal(norm(reflect(M,O,X) - N), 5)
    A,B,C,D,M = point(0,8),O,point(8,0),point(8,8),point(8,6)
    equal(norm(B-M),10)
    assert (norm(A-D)+norm(A-M)) > (norm(C-D)+norm(C-M))
    equal(norm(A-D)+norm(A-M),8+2*sp.sqrt(17))
    for theta, expected in ((30, 3), (60, 3*SQRT3)):
        P = 3 * unit(theta//2)
        F,G = reflect(P,O,X), reflect(P,O,unit(theta))
        equal(norm(F-G), expected)
        assert intersect(F,G-F,O,X)[0] > 0
        assert intersect(F,G-F,O,unit(theta))[0] > 0
    A,M,C = point(1,SQRT3), point(Q(1,2),SQRT3/2), point(2,0)
    equal((norm(A-C)+norm(M-C))**2-norm(reflect(A,O,X)-M)**2,4*SQRT3)

    # 拓展 4–7：半角方程的正根和固定高度/周长的边界。
    width = sp.symbols("width", positive=True)
    assert sp.solve(2*width*(1-width**2/4)-width, width) == [sp.sqrt(2)]
    A,B,C = O,point(7,0),point(0,24)
    for t in (Q(1,10),Q(1,2),Q(4,5)):
        P,Q0 = (1-t)*B+t*C,t*B+(1-t)*C
        equal(norm(reflect(P,O,X)-reflect(Q0,O,Y)),25)
    h,b = sp.symbols("h b", positive=True)
    equal(norm(point(b,2*h)),2*norm(point(b/2,h)))
    equal(norm(point(b,2*h))**2-b*b,4*h*h)


def handout_02():
    # 例 1–3：倍角参数化，等距点和等边三角形的另一面验算。
    for t in (24, 35, 41):
        A = intersect(O,unit(2*t).evalf(),X,unit(180-t).evalf())
        D = point(A[0],0)
        equal(norm(A)+norm(D),norm(X-D))
    P = point(-Q(1,2),1-SQRT3/2)
    equal(norm(P-Y),1)
    equal(norm(P),norm(P+X))
    assert abs(angle(-X,P)-15)<1e-10
    for t in (32, 40, 52):
        A = intersect(O,unit(t).evalf(),X,unit(180-2*t).evalf())
        marked = abs(float(A[0])-0.5)
        y = A[1]-sp.sqrt(norm(A-X)**2-marked**2)
        P = point(Q(1,2),y)
        equal(norm(A-P),norm(A-X))
        assert abs(angle(-A,X-A)-3*angle(-A,P-A))<1e-9

    # 例 4–6：在对称轴两侧比较内角与距离，用射线轨迹反算特殊角。
    A,B,C = point(0,5),point(-3,0),point(3,0)
    for P in (point(-1,2),point(-Q(1,20),Q(9,2)),point(-2,Q(1,2))):
        assert angle(A-P,B-P)>angle(A-P,C-P)
    for t in (4, 10, 22):
        B = intersect(O,unit(t).evalf(),Y,unit(t-60).evalf())
        C = intersect(O,unit(-t).evalf(),Y,unit(-60-t).evalf())
        equal(norm(B-Y),norm(C-Y))
    A = point(Q(1,2),Q(1,2)*tan(radians(50)))
    P = intersect(O,unit(10).evalf(),X,unit(150).evalf())
    assert abs(angle(A-P,-P)-70)<1e-10

    # 例 7、拓展面积练习：构造拼接后的两直角三角形，反射回原图。
    for ab,cd,ad,bc,diagonal,total in ((30,40,48,14,50,936),(25,60,63,16,65,1254)):
        u,v = Q(bc,diagonal),Q(ad,diagonal)
        A = ab * point(u,v)
        C1 = cd * point(v,-u)
        D = point(A[0]+C1[0],0)
        C = reflect(C1,D/2,Y)
        equal(norm(A),ab)
        equal(norm(C-D),cd)
        equal(norm(A-D),ad)
        equal(norm(C),bc)
        equal((abs(cross(A,D))+abs(cross(C,D)))/2,total)

    # 例 8：从 M 将 C、D 同时作旋转，验证弦长度与另一个端点的等距。
    for theta in (90, 120, 135, 170):
        turn = unit(2*theta-360)
        rotation = sp.Matrix([[turn[0],-turn[1]],[turn[1],turn[0]]])
        A,B,C,D = 3*unit(theta),-2*X,2*X,4*X
        equal(norm(A-D),norm(A-rotation*D))
        equal(norm(B-rotation*C),-4*unit(theta)[0])

    # 拓展 1、2：独立从内切圆、点坐标、面积行列式计算比例。
    for a,b,c in ((3,4,5),(5,12,13),(8,15,17)):
        A,B,C = point(b,0),point(0,a),O
        # 由平分线的单位向量和求交，而非引用成稿中的分段式。
        D = intersect(A, (B-A)/c-X, C,Y)
        E = intersect(B, (A-B)/c-Y, C,X)
        r = Q(a+b-c,2)
        I = point(r,r)
        area_abi = abs(cross(B-A,I-A))/2
        equal((a*b-abs(cross(D,E)))/2,2*area_abi)
    A = point(Q(116,13),sp.sqrt(144-Q(116,13)**2))
    B,C = O,point(13,0)
    equal(norm(A-B),12)
    equal(norm(A-C),9)
    axis_b = (A-B)/12+X
    axis_c = (A-C)/9-X
    N = (A+reflect(A,B,axis_b))/2
    M = (A+reflect(A,C,axis_c))/2
    equal(abs(cross(M-A,N-A))/abs(cross(B-A,C-A)),Q(2,13))

    # 拓展 3–5：角度方向、正根和指定两条对角线交点的等距。
    D, C = unit(70).evalf(),X+unit(10).evalf()
    assert abs(angle(-D,C-D)-85)<1e-10
    h = sp.symbols("h",positive=True)
    assert sp.solve(h**2-5*h-6,h)==[6]
    assert (h**2-h+6).subs(h, h+Q(1,2)).expand().is_positive
    A = intersect(O,unit(80).evalf(),X,unit(150).evalf())
    D = intersect(O,unit(50).evalf(),X,unit(130).evalf())
    P = intersect(O,D,X,A-X)
    equal(norm(P-A),norm(P-D))

    # 拓展 6：确证面积的复数恒等式与严格/取等的数值图形。
    z,w,u,v = sp.symbols("z w u v")
    equal((z-u)*(w-v), (z-w)*(u-v)+(z-v)*(w-u))
    for A,B,C,D,expected in (
        (point(-3,0),point(0,4),point(3,0),point(0,-Q(9,4)),True),
        (point(-3,0),point(0,4),point(3,0),point(0,-2),False),
    ):
        area = abs(cross(A-C,B-D))/2
        bound = (norm(A-B)*norm(C-D)+norm(B-C)*norm(D-A))/2
        assert (area==bound) == expected
        assert area<=bound


def additional_01():
    # 变式：镜像、截点、同底同高的最短周长。
    assert reflect(point(3,2),X,Y) == point(-1,2)
    A,B = point(1,3),point(8,1)
    C = reflect(A,O,X)
    assert intersect(C,B-C,O,X) == point(Q(25,4),0)
    equal(norm(C-B),sp.sqrt(65))
    equal(8+norm(point(8,6)),18)

    # 三组拓展：用坐标、等距与端点重算。
    P = point(-2,5)
    P1 = reflect(P,O,X+Y)
    assert P1 == point(5,-2) and (P+P1)/2 == point(Q(3,2),Q(3,2))
    assert reflect(reflect(point(4,-3),O,X),O,Y) == point(-4,3)
    assert reflect(2*X,O,unit(30)) == point(1,SQRT3)
    equal(norm(point(-2,3))+norm(point(-4,1)),sp.sqrt(13)+sp.sqrt(17))
    A,B,C = point(2,-3),point(8,3),point(10,0)
    assert intersect(A,B-A,O,X) == 5*X
    equal(norm(A-B),6*sp.sqrt(2))
    equal(norm(A)+norm(B),norm(C-A)+norm(C-B))
    equal(norm(A)+norm(B),sp.sqrt(13)+sp.sqrt(73))
    A,B = point(9,4),point(1,2)
    C = reflect(A-2*X,O,X)
    assert intersect(C,B-C,O,X) == 3*X
    equal(norm(A-B)+norm(B-C)+2,2+2*sp.sqrt(17)+6*sp.sqrt(2))
    y = sp.symbols("y", positive=True)
    f = norm(point(5,y))-norm(point(2,y))
    assert sp.diff(f,y).subs(y,2)<0
    equal(f.subs(y,0),3)
    equal(f.subs(y,4),sp.sqrt(41)-sp.sqrt(20))
    equal((6-4)*(1-unit(30)[1]),1)
    equal(6*sp.sqrt(5**2-3**2)/2,12)

    # 二试：近于直角两侧数值枚举，以及不同桥长的端点限制。
    for theta in (35,89,90,100,155):
        r = radians(theta)
        for direction in (r/9,r/2,8*r/9):
            p = (float(sp.cos(direction)),float(sp.sin(direction)))
            lower = 2 * float(sp.sin(r)) if theta<90 else 2
            for x,y in product([i/15 for i in range(31)],repeat=2):
                m = (x*float(sp.cos(r)),x*float(sp.sin(r)))
                n = (y,0)
                length = hypot(p[0]-m[0],p[1]-m[1])+hypot(m[0]-n[0],m[1])+hypot(n[0]-p[0],p[1])
                assert length>=lower-1e-10
    for bridge in (0,Q(1,2),1,2,5,6):
        A,B = point(7-bridge,-4),point(-3,2)
        actual = max(0,intersect(A,B-A,O,X)[0])
        equal(actual,max(0,Q(1-bridge,3)))
        assert 0<=actual<=6-bridge
        objective = lambda t: hypot(float(t-B[0]),2)+hypot(float(t-A[0]),4)
        assert all(objective(actual)<=objective(t)+1e-12 for t in [Q(i,10) for i in range(int(10*(6-bridge))+1)])


def additional_02():
    # 变式中的高、等边三角形、和角方程。
    equal(norm(point(2,sp.sqrt(21))),5)
    assert abs(angle(X,point(2,sp.sqrt(21)))-2*angle(X,point(7,sp.sqrt(21))))<1e-10
    P = point(2,4-2*SQRT3)
    equal(norm(P-4*Y),4)
    assert abs(angle(X,P)-15)<1e-10
    h = (3+sp.sqrt(17))/2
    equal(h*h-3*h-2)

    # 拓展练习：映射面积、三角边与反射后的方位。
    equal(10+4,14)
    equal(Q(6+5-9,9)/4,Q(1,18))
    equal(13+2*sp.sqrt(13**2-12**2),23)
    A,B,C,P = point(0,5),point(-3,0),point(3,0),point(0,2)
    assert reflect(B,O,Y)==C
    assert abs(angle(A-P,B-P)-angle(A-P,C-P))<1e-11
    P = point(-1,2)
    assert norm(P-B)<norm(P-C)
    assert angle(A-P,B-P)>angle(A-P,C-P)
    A,B,C,D = point(0,12),O,point(9,0),point(4,12)
    F=(4*C+9*D)/13
    E=6*Y
    assert reflect(A,E,D-E)==F and reflect(B,E,C-E)==F
    equal(norm(E-F),6)
    assert 63**2+16**2==65**2==25**2+60**2
    equal(Q(25*60+63*16,2),1254)
    B,D=O,unit(60)
    A = X
    C = unit(150)
    assert abs(angle(A-D,C-D)-105)<1e-10
    assert Q(6**2+8**2,2)-6*8==2

    # 二试的任意角旋转公式由 handout_02 验证，继续核对取等构造。
    A,B,C,D = point(-2*sp.sqrt(5),0),point(0,sp.sqrt(5)),point(2*sp.sqrt(5),0),point(0,-4*sp.sqrt(5))
    equal(norm(A-B),5)
    equal(norm(A-D),10)
    equal(abs(cross(A-C,B-D))/2,50)
    equal((B-A).dot(D-A))


def snapshot(data, expected):
    observed = {row["id"]: sha256("\n".join(
        row[field] for field in ("stem", "answer", "level3_solution")
    ).encode()).hexdigest() for row in data["questions"]}
    assert observed.keys() == expected.keys(), (observed.keys()-expected.keys(),expected.keys()-observed.keys())
    for qid, digest in expected.items():
        assert observed[qid] == digest, f"{data['id']}/{qid} 的题干、答案或解析与已复核版本不同"


def verify_lec01(data):
    handout_01()
    workbook_01()
    additional_01()
    snapshot(data, LEC01)


def verify_lec02(data):
    handout_02()
    verify_workbook(data)
    additional_02()
    snapshot(data, LEC02)


LEC01 = {
    "h01": "5ca84b775851d4d2d9b6ac0d6742b2cc30a6a6106a9e5f09778bcb7111cd1376",
    "h02": "9d249c032be830f17fb471cdec13815813a28dcd40ea0b6b010a01ea393963e2",
    "h03": "02fd3743ded5960ac7c93999ccc88be0aca07195a6b3e4616ac2e6a1bce4ce6f",
    "h04": "9b49ada63cd93cb0192fa26ebacc1747f0d067663ea80ba7cb32b3292c4f6650",
    "h05": "48d81174c44def38f63676d8f0e04581729e800b163f35321cfcd4ac2a8dfbda",
    "h06": "86777d72a144c3b077669c0e51794fbfe8cd1367bed57623dd8a01290e8f254f",
    "h07": "c48826ba6bb9c10aad206c8302aeefae069c4700bc244ef0bf848ce0c8ec223c",
    "h08": "b1f899ba739a90ac3b67d1e98147d0b451384644048a19aab35bafbc52e75103",
    "h09": "df69d936a975b256451c0ffe611664f386bafabc603d577189f4865643d54ee0",
    "h10": "60b237ebbe80537547ef932476b597b90aa13cf454ebb82949062c5c6020b139",
    "h11": "bd894bbfca3565d08e53e3533c7bb7c30791f47a9ece26822cb52e43d91e0588",
    "h12": "f0942ba73f603e9ecb1d8d509c2d3cda7ad0b968da58b7068bd139d7f72a4915",
    "h13": "1e0c4bf727ed7ec4858b4a6a2b711c43851c412f21b406a704c2088c52514241",
    "h14": "bf4a44059115b0d03bf9bf764e365098ad228e7b3c8a8ee3afb482e2522d066e",
    "h15": "ea9750746c1eed8591e8161ea4470cacd792b97002402a504da3429669f3ee76",
    "w01": "a480c287ebc8d644eb8be5174bd973bbaa253b4df3d0165803134bee7ab44085",
    "w02": "447dd2db78a4deebaa46087c13566c3cdb7cffe776806b75eb3017c30db0c1b2",
    "w03": "7d16c2a721f5fe518bb924cb2adcf65d53f395b80ebabe4944d8acb805feadd8",
    "w04": "50a120d2e5a7f7b45346c1b123b53b0625a7e110b7661652dac64028cffb6037",
    "w05": "c97323eee104bee195185a8703cb3ecee2f2270435858bff189ba9eb12e4fc37",
    "w06": "0f1c0928cca8365e7d3d531cbbfafee0ee32e7cbf0283273ad51091b91b89a76",
    "w07": "b79294b91e9be4db316a78a1acde04078b13daf0f7ed4cb366b35588a10b6097",
    "w08": "331e3a0bb3712523cda0146207116ac8a22c1b9d69f7b4edc54ea5a245f77c7c",
    "w09": "b4a1aff0b3bddede16125b6927755e8d13a6cb3dba55f882f9ac5b61fcb5933e",
    "w10": "da7d688a65893721b96fbf6ee06425e78139eaeaa76c7ce19af16deb2d9cdfe9",
    "w11": "a34c795ccb312101199ca0dd1467e6acebc606aaa2bc0159686905c270a78431",
    "w12": "49479ebf65ab010e3abcd19769cca3a447b54e5a7a45143341e43b7075368052",
    "v01": "0951cd189c3181ce730230318581c3e7f017de36bdeeaad310226cbfe547236c",
    "v02": "e810462651ad2056bf2aaa15cbfcc959a4246b5ba4972f13fa6839ec99212dd9",
    "v03": "cd523e67f42324c66916fca4836eddfccebfc5e0b387ce71fe9529edf491b2d3",
    "e11": "4ce8f6f3f42f5aebd16e0ece26cef21e98a711a93da9225edd2d6e86f1665003",
    "e12": "f8e11e86fd2763c23eba5eb0e1a70cd0f77b084b6380d3fe0dde4ba9e47c764d",
    "e13": "031023dafa4c5ed2652d661f8189aad4948ea179ac6ddc4666848a41ba4bdae5",
    "e21": "f6a0e1458a429432a4f910519db41fef71f1948d99d475e22fae909808f797a2",
    "e22": "8c6e3c339fdd7b913e85d3182aaff5410faeb88fe8a341f0bc045945a2af114d",
    "e23": "f79a5e8efcc7474afd8df26303c89edc7b934160a847086cb6ebb3e828a28561",
    "e31": "2b64eb659a702d8bc521d4e7b839db67059eaded28c3ff58c50691dc392c05e6",
    "e32": "9336fb0ea85de504b109e350512f5be1b697d211760d1018984f84bbee5f0f54",
    "e33": "45fb18e4516ae160d2e1781fb8669fd1c68e975f4cb8409707860be5ad9e5820",
    "c01": "ecbc4dee34a83bfa5b11745abfdbd946dda6c7173535ced7da7d023121d0ad72",
    "c02": "0a900027a100cdfe88c13a680492050076cbc332c1312c5c90f31d23040d4137",
}

LEC02 = {
    "h01": "ffc555b81e721270ba945138887e353215cb80adadb3974bd042835a66091d23",
    "h02": "033dd4a569b1888cf13b01930f76ec37170c2d6ea85509b473b4ecdbc65ae584",
    "h03": "812e2caf13c4b5f9273d9a166c3bbad1a9215d168c3f22393c799473a8766401",
    "h04": "8a8a6e3fec4f3af02bc48c7a39dd8365354f0602cea2a43d7f537fcd4fc4db28",
    "h05": "b6fb4b34f6507f8909ade5d0e6fc4fe2ea7e91448187963aea0cf9b254cfab98",
    "h06": "08777ad609f57117631d0f9a2d93c70ba8b0225beec47644e09fc495b07bd1ae",
    "h07": "284d0c8e2919be40ad4e5824309d56d1f1a8e97a993d5eff07aea0b2a0ba3bd8",
    "h08": "bde309099b97b5ebb642a684b84dffcf651dee82acd823a6c3cbe90bae6ad60e",
    "h09": "df17bcf340e213ff6c09926f62abdc92df9d66028ae901c2d43b24eb66a32a9b",
    "h10": "3ad7978d7aa52c0dccf088cb2793ec67c499c9948af019c2d7df6d7718eeeb45",
    "h11": "683b4817acf1b260efb45968f7f7b125cc5c61a659354c9d8ed06eaca378b662",
    "h12": "4d1311e7ef44f43cc95e0be2fc41742cbfe1ba6d35a18e452c5c40f23682e17d",
    "h13": "6994073530c975a18d5ec3bcff3a2f60010a4fd9b44f530c2d3082ff352c0768",
    "h14": "d4a3e13003ff52bc8ca627e0de65f5c88c9188c1126b7f0681e09026400fedac",
    "w01": "9c75acafd778a332668d9d9b9aac946cede38bbcf1fba075f2d69bd51118496a",
    "w02": "94163f7038112d0669cd4d9f0959da8fe16e07b7b4a5f8a0a8019589ef074515",
    "w03": "8f1ee406a15151eb774e0609fbda9ce616a98f5a4d72ed750db2745e991de446",
    "w04": "8ea4e03ce936d140b91027212a8a99a3e7e69ac09f1435834b392f2518ed05c2",
    "w05": "f63aa54a9c78e63eafe97d989305e095f8145396e9afbe2c3eb479e117a44b97",
    "w06": "14b4b5bd572cb7ae914a2af09b2202830ac976889ce1b19185261344670fbe9f",
    "w07": "7e34479fe47bd864f5c411f3fcd31b502e7812900cf195dfe7b92b6e0025dc5d",
    "w08": "09593d672e4b22a1e5d85b349646fa19d2d74c7a9e533b119c0c6469593c9bf3",
    "w09": "8a9fd53efb6b02960124bb8271c5dd9bc0e4b1b41ec02e407c1f924f05ea2b2b",
    "w10": "19255ff9f089025e4b2118cc3213575b0f73f64f51cf13adb49673cf7dd7480c",
    "w11": "dce7e821e3874027ffc7931f0592030d43f18c652856a1151785c786c7e9ed56",
    "w12": "8aea39ed60252dbcb4db0278e431591c9a3aac44b868de8b8324cfc93733c5a8",
    "w13": "ba91cab8987bb6c9b014cfc5955f7f676737302e986a8406de407c16d9d6ea37",
    "v01": "cc61e15d2735a260d1fe89b91dce76693297a81e5960770665f6478e01c8673b",
    "v02": "d441c1543b7457bf17ca45d7b8ed412a8fa5702c64ee222fdd46dd47a386dca8",
    "v03": "8623b8b614a81ef3252d5431304f6ba30a562d450e238f55410539c906605184",
    "e11": "549b611b9258704a2b428d35ff1e3726a833d8b5392dcb81ca2ed36462850ffd",
    "e12": "65e8fb40cedc829118bd1946070a9c75a1497e0cdd002c0a7fdcaf402aff25f7",
    "e13": "1f9605f893e072bdab37e2ae5e32577dd8bc41f481dbf8006ca7f4993c628255",
    "e21": "4e13406feb0680964b33b3ef5ab81247377acc88d625d7a79ae543450ea3d133",
    "e22": "60e206e421da0e66190e5b5d378c8bf7eedb1b5220a4572f3969ffce18e7440e",
    "e23": "ed49fcec31aad79f7ba7d9e68d60cab51d15ea1fe4fdf8ebc653de0257bbf6c5",
    "e31": "316573053c5eca0a22c84528554a66311ef5452c7af3abc9c85e694c4ac9ed57",
    "e32": "5aacf890370fa89fbcc369613c33a590c7e418a09d7e799903df8b6a36c217c7",
    "e33": "4d7ab79dc7cf600dfbdefa875eb722d39c0aa3ceb7b0f21c907caabd0a0e67c8",
    "c01": "8e3fa8c06dd67748243b68eacefe329a58c4c28ca508ff79928236d2096de68a",
    "c02": "93d6430e5e648532ff3238b448b4827a05ab8ad360779c6725698a22b894d8fb",
}
