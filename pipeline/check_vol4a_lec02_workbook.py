"""以代数、坐标和无重复面展开核验第 4 期上册第 2 讲练习册。"""

from fractions import Fraction
from itertools import product

import sympy as sp

from check_vol3_lec07 import area, cross, equal, point


def sub(a, b):
    return tuple(left-right for left,right in zip(a,b))


def det(a, b):
    return a[0]*b[1]-a[1]*b[0]


def square(a):
    return sum(i*i for i in a)


def unfold_neighbor(current, corners, shared):
    start, end = sorted(shared)
    a, b = current[start], current[end]
    dx, dy = sub(b, a)
    length = abs(dx) + abs(dy)
    normal = (-dy//length, dx//length)
    inside = next(v for v in current if v not in shared)
    sign = -1 if det((dx,dy), sub(current[inside],a)) > 0 else 1
    new = {start:a, end:b}
    for vertex in corners - shared:
        source = min((start,end), key=lambda v: square(sub(v,vertex)))
        distance = sum(abs(i) for i in sub(vertex,source))
        new[vertex] = tuple(q+sign*distance*d for q,d in zip(new[source],normal))
    return new


def edge_parameter(origin, finish, a, b):
    direction = sub(finish,origin)
    edge = sub(b,a)
    offset = sub(a,origin)
    denominator = det(direction,edge)
    if denominator:
        t = Fraction(det(offset,edge),denominator)
        s = Fraction(det(offset,direction),denominator)
        return (t,t) if 0 <= s <= 1 else None
    if det(offset,direction):
        return None
    axis = 0 if direction[0] else 1
    t = Fraction(offset[axis],direction[axis])
    u = Fraction(b[axis]-origin[axis],direction[axis])
    return tuple(sorted((t,u)))


def box_distance_squared():
    sizes = (15,10,20)
    start, finish = (0,10,0),(5,0,20)
    corners = list(product(*[(0, side) for side in sizes]))
    faces = [set(c for c in corners if c[axis] == side)
             for axis,size in enumerate(sizes) for side in (0,size)]
    finish_faces = {i for i,face in enumerate(faces)
                    if all(min(v[axis] for v in face)<=finish[axis]<=max(v[axis] for v in face)
                           for axis in range(3))}
    lengths = []

    def search(index, used, coords, seams, origin):
        if index in finish_faces:
            # B 在线段 (0,0,20) 到 (15,0,20) 的三分点。
            a,b = coords[(0,0,20)],coords[(15,0,20)]
            goal = tuple(x+Fraction(y-x,3) for x,y in zip(a,b))
            t = Fraction(0)
            for a,b in seams:
                interval = edge_parameter(origin,goal,a,b)
                if interval is None:
                    break
                t = max(t,interval[0])
                if t > min(1,interval[1]):
                    break
            else:
                lengths.append(square(sub(goal,origin)))
        for other,face in enumerate(faces):
            if other in used:
                continue
            shared = face & faces[index]
            if len(shared) != 2:
                continue
            seam = tuple(coords[v] for v in sorted(shared))
            net = unfold_neighbor(coords,face,shared)
            search(other,used | {other},net,seams+[seam],origin)

    for index,face in enumerate(faces):
        if start in face:
            axes = [i for i in range(3) if len({v[i] for v in face}) > 1]
            coords = {vertex:tuple(vertex[i] for i in axes) for vertex in face}
            search(index,{index},coords,[],coords[start])
    # 每两个相邻折痕间的直线段处于凸矩形内；若路径重复进入同一面，
    # 可在该面内用相应的弦代替。因此只需枚举不重复的面序列。
    return min(lengths)


def verify_workbook(data):
    checked = {q["id"]:q["answer"] for q in data["questions"] if q["id"].startswith("w")}
    assert set(checked) == {f"w{i:02}" for i in range(1,16)}

    n, a, b, c, d = sp.symbols("n a b c d",positive=True)
    # w01–w03：恒等式、精确方程和数值面积的两轮合并。
    a0,b0,c0 = 2*n*(n+1),2*n+1,2*n*(n+1)+1
    equal(a0*a0+b0*b0,c0*c0)
    assert sp.solve((b-a-1,a*a+b*b-13),(a,b)) == [(2,3)]
    equal(2**3+3**4,89)
    equal(sp.Rational(3*4,5),sp.Rational(12,5))
    p,q,r,s = sp.symbols("p q r s",positive=True)
    area_tree = (p*p+q*q)+(r*r+s*s)
    equal(area_tree.subs(s,sp.sqrt(49-p*p-q*q-r*r)),49)

    # w04：从折叠角度和折痕方程核验三幅图。
    M,N = point(0,0),point(13,0)
    P = point(sp.Rational(25,13),sp.Rational(60,13))
    equal((M-P).dot(N-P))
    equal((M-P).norm(),5)
    equal((N-P).norm(),12)
    equal(30*P[1],sp.Rational(1800,13))
    B,D,C = point(0,0),point(16,8),point(16,0)
    mirror = 2*(D-B)*((C-B).dot(D-B)/(D-B).dot(D-B))-C
    k = sp.Symbol("k")
    ratio, = sp.solve(k*mirror[1]-8,k)
    E = ratio*mirror
    equal((D-E).norm(),10)
    B,D = point(0,0),point(9,3)
    ends = []
    for height in (3,0):
        H = point(k,height)
        solution, = sp.solve((H-B).dot(H-B)-(H-D).dot(H-D),k)
        ends.append(H.subs(k,solution))
    equal((ends[0]-B).norm(),5)
    equal((ends[1]-ends[0]).norm(),sp.sqrt(10))

    # w05–w09：非共线性、鞋带面积、直角和中线。
    U,V = point(b,-c),point(a,c+d)
    equal(cross(U,V),a*c+b*c+b*d)
    assert sp.expand(cross(U,V)).is_positive
    A,B,C = point(0,15),point(36,0),point(0,0)
    D = point(sp.Rational(36,5),sp.Rational(27,5))
    equal((B-A).norm(),39)
    equal((D-A).dot(D-C))
    equal(abs(area(A,B,C))-abs(area(A,D,C)),216)
    A,E,F = point(0,4),point(3,0),point(4,2)
    equal((A-F).dot(E-F))
    equal((a*a+b*b/4+b*b+a*a/4)/(a*a+b*b),sp.Rational(5,4))

    # w10–w12：枚举所有无重复面的展开，并验曲线单位面积。
    assert box_distance_squared()==625
    for factor in (sp.pi/8,sp.sqrt(3)/4):
        equal(factor*(sp.sqrt(a*a+b*b))**2-factor*a*a-factor*b*b)
    differences = [square((8+16*j,6)) for j in range(-2,3)]
    assert min(differences)==100

    # w13–w15：分类边界、独立海伦公式和严格三角不等式。
    equal(n*n+(n+1)**2-(n+2)**2,(n-3)*(n+1))
    assert [(j,j*j+(j+1)**2-(j+2)**2) for j in range(2,5)]==[(2,-3),(3,0),(4,5)]
    a0,b0,c0 = sp.sqrt(13),sp.sqrt(89),sp.sqrt(170)
    half = (a0+b0+c0)/2
    assert half > c0
    equal(half*(half-a0)*(half-b0)*(half-c0),sp.Rational(1,4))
    assert cross(point(a,c),point(0,d)).is_positive

    for qid, token in {
        "w01":"直角三角形","w02":"89","w03":"49","w04":"1800","w05":"严格",
        "w06":"ac+bc+bd","w07":"216","w08":"直角","w09":r"\frac54","w10":"25",
        "w11":"S_1=S_2+S_3","w12":"10","w13":"(2,3,4)","w14":r"\frac12","w15":"严格",
    }.items():
        assert token in checked[qid], (qid, checked[qid])
