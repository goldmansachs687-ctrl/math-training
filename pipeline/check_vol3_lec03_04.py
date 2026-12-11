"""以精确坐标、角度方程与组合枚举独立核对第 3 期第 3–4 讲。"""

from collections import Counter
from hashlib import sha256
from itertools import combinations, permutations
from math import comb

import sympy as sp


def equal(left, right=0):
    assert sp.simplify(left - right) == 0, (left, right)


def point(x, y):
    return sp.Matrix([x, y])


def length2(start, end):
    return (end - start).dot(end - start)


def signature(vertices):
    return tuple(sorted(length2(a, b) for a,b in combinations(vertices,2)))


def det(a, b):
    return sp.det(sp.Matrix.hstack(a,b))


def midpoint(a,b):
    return (a+b)/2


def reflected_across(point_, base, direction):
    direction2 = direction.dot(direction)
    relative = point_ - base
    return base + 2*relative.dot(direction)/direction2*direction - relative


def drawn_congruent_pairs(points, lines):
    edges = {frozenset(edge) for line in lines for edge in combinations(line,2)}
    counts = Counter()
    for triangle in combinations(points,3):
        if not all(frozenset(edge) in edges for edge in combinations(triangle,2)):
            continue
        a,b,c = (points[label] for label in triangle)
        if det(b-a,c-a) != 0:
            counts[signature((a,b,c))] += 1
    return sum(comb(number,2) for number in counts.values())


def check_03_handout():
    # 例 1：两组顺序与全部填写量，角仍按照对应顶点记录。
    correspondence = dict(zip("ABC","DEF",strict=True))
    assert ''.join(correspondence[p] for p in "AB") == "DE"
    assert ''.join(correspondence[p] for p in "AC") == "DF"
    assert correspondence["C"] == "F"
    assert ''.join(correspondence.keys()) == "ABC"
    triangle = (point(0,0),point(3,0),point(1,2))
    translated = tuple(p+point(4,6) for p in triangle)
    assert signature(triangle) == signature(translated)
    assert abs(det(triangle[1]-triangle[0], triangle[2]-triangle[0])) == abs(
        det(translated[1]-translated[0],translated[2]-translated[0]))
    values = {"AE":2,"BE":sp.Rational(3,2),"B":48,"A":25}
    correspond = {"DE":"AE","EC":"BE","C":"B","D":"A"}
    assert [values[correspond[name]] for name in ("DE","EC","C","D")] == [2,sp.Rational(3,2),48,25]

    # 例 2：重叠线段具体配置和交替两边的平行。
    a,b,c,d,e,f = (point(0,0),point(3,0),point(5,0),point(8,0),point(4,2),point(4,-2))
    assert signature((a,c,e)) == signature((d,b,f))
    assert length2(a,b) == length2(c,d) and length2(a,c) == 25
    equal(det(e-c,f-b))

    # 例 3–5：尺规各个交点判定、各组三边及补角化简。
    x,y = sp.symbols("x y", real=True)
    b,c = point(0,0),point(4,0)
    alternatives = sp.solve((x*x+y*y-13,(x-4)**2+y*y-5),(x,y))
    assert set(alternatives) == {(3,-2),(3,2)}
    angle = sp.pi/3
    assert signature((b,point(3,0),point(2*sp.cos(angle),2*sp.sin(angle)))) == (4,7,9)
    assert sp.pi-sp.pi/4-sp.pi/3 == sp.Rational(5,12)*sp.pi
    assert sp.solve(y*y+9-25, y) == [-4,4]
    a,b,c = point(1,2),point(0,0),point(3,0)
    d,e,f = a+point(2,0),b+point(2,0),c+point(2,0)
    assert length2(b,e) == length2(c,f) and length2(b,c) == length2(e,f)
    assert signature((a,b,c)) == signature((d,e,f))
    a,b,c,d = point(1,2),point(0,0),point(5,0),point(4,2)
    assert signature((a,b,c)) == signature((d,c,b))
    equal((a-b).dot(d-b),(d-c).dot(a-c))
    equal(length2(a,b)*length2(d,b),length2(d,c)*length2(a,c))

    # 例 6–8：半周映射、直角距离与刚性保长。
    u,v,s = sp.symbols("u v s", real=True)
    a,b = point(u,2),point(v,2)
    c,d = -a,-b
    e = a+s*(b-a)
    f = c+s*(d-c)
    assert (e+f).applyfunc(sp.expand) == point(0,0)
    a,c = point(0,0),point(10,0)
    e,f,d,b = point(3,0),point(7,0),point(3,2),point(7,-2)
    assert length2(a,d) == length2(c,b) and length2(d,e) == length2(f,b)
    equal(det(b-a,c-d))
    translation = point(11,6)
    m = midpoint(a,c)
    assert midpoint(a+translation,c+translation)-m == translation
    assert reflected_across(c,a,d-a).dot(reflected_across(c,a,d-a)) == c.dot(c)

    # 拓展 1：前三命题用不同独立配置否定，第四个核对五元素组成。
    origin = point(0,0)
    for c in (point(1,2),point(-1,2)):
        assert length2(origin,c)==5 and c[1]==2
    assert sorted(length2(point(4,0),c) for c in (point(1,2),point(-1,2))) == [13,29]
    assert length2(point(0,2), point(1,0)) == length2(point(0,2),point(-1,0))
    equal(sp.sin(sp.pi/4),sp.sin(3*sp.pi/4))
    assert all(len(set(items)&{"a","b","c"}) >= 2
               for items in combinations(("a","b","c","A","B","C"),5))

    # 拓展 2–3：竖足、圆、射线端点以及钝角时的单调分支。
    for radius, count in ((2,0),(3,1),(4,2),(5,1),(6,1)):
        viable = sp.solveset((x-4)**2+9-radius*radius,x,domain=sp.Interval.open(0,sp.oo))
        assert len(viable)==count
    for radius, count in ((4,0),(5,0),(6,1)):
        viable = sp.solveset((x+4)**2+9-radius*radius,x,domain=sp.Interval.open(0,sp.oo))
        assert len(viable)==count

    # 拓展 4：中点直角关系与等长条件化出的正切恒等式。
    a,b,e,f,c = sp.symbols("a b e f c", real=True)
    s,t = e-a,f-b
    distance_difference = e**2-e*(a+b*c)-f**2+f*(a*c+b)
    equal(t*(f-c*e)-s*(e-c*f),-distance_difference)
    pa, pe = point(u,v),point(u,0)
    equal(length2(midpoint(pa,point(0,0)),pe),length2(pa,point(0,0))/4)


def check_03_workbook():
    # 习题 1：角度求和、旋转反例、逐问选项。
    assert (180-58-72,180//3,180-90-60,180*2//9) == (50,60,30,40)
    a,b,c,e,f = point(0,1),point(-2,0),point(1,0),point(-1,3),point(-1,0)
    assert signature((a,b,c)) == signature((a,e,f))
    equal((e-a).dot(b-a))
    assert (f-a).dot(b-a)>0
    assert all(0<angle<180 for angle in (50,58,72))
    assert 100-30-25==45 and 2*20//5==8  # 习题 2
    # 习题 3：对称图上只允许已画线段，不把未画的边纳入。
    p = {"O":point(0,0),"A":point(8,4),"C":point(2,1),"B":point(8,-4),"D":point(2,-1)}
    p["E"]=point(sp.Rational(16,5),0)
    assert drawn_congruent_pairs(p,("OCA","ODB","DEA","CEB","OE"))==4

    # 习题 4–7：公共斜边、镜像外角与半周平行。
    a,d,b,c = point(0,0),point(5,0),point(sp.Rational(9,5),sp.Rational(12,5)),point(sp.Rational(9,5),-sp.Rational(12,5))
    assert length2(a,b)==length2(a,c)==9 and length2(d,b)==length2(d,c)==16
    equal((a-b).dot(d-b)); equal((a-c).dot(d-c))
    assert signature((a,b,d))==signature((a,c,d))
    a,b,c,d,e,f = point(-4,0),point(-2,0),point(2,0),point(4,0),point(-3,3),point(3,3)
    assert signature((a,e,c))==signature((d,f,b))
    equal((e-c).dot(d-c),(f-b).dot(a-b))
    a,b,c = point(0,0),point(5,0),point(1,-3)
    d,f,e = point(7,0),point(2,0),point(6,3)
    assert signature((a,b,c))==signature((d,f,e)) and length2(a,f)==length2(b,d)
    assert sp.sqrt(13*13-5*5)==12  # HL 的另一条直角边

    # 补充 1–6：两类图的全枚举、边长替换及夹角计算。
    assert comb(5,2)==10
    x,y = sp.symbols("x y")
    assert [result[x] for p,q in permutations((5,7))
            if (result:=sp.solve([3*x-2-p,2*x-1-q],x))] == [3]
    sums = [result[x]+result[y] for p,q in permutations((7,10))
            if (result:=sp.solve([3*x-2-p,2*y+1-q],(x,y)))]
    assert set(sums)=={sp.Rational(15,2),7}
    assert (120-10)//2+10+25==90
    a,b,c = point(0,4),point(-3,0),point(3,0)
    f,g = a+sp.Rational(2,5)*(b-a),a+sp.Rational(2,5)*(c-a)
    assert signature((a,b,g))==signature((a,c,f))
    p = {"A":point(-2,5),"B":point(6,0),"C":point(-6,0),"D":point(2,-5),
         "O":point(0,0),"E":point(-2,0),"F":point(2,0)}
    assert drawn_congruent_pairs(p,("AB","AC","CD","BD","CEOFB","AE","DF","AOD"))==7

    # 补充 7–9：面积高度一一对应，正相似反例，动点端点。
    a,b = point(0,0),point(5,0)
    c,d = point(sp.Rational(9,5),sp.Rational(12,5)),point(sp.Rational(16,5),sp.Rational(12,5))
    assert length2(b,c)==length2(a,d) and c[1]==d[1]
    assert sp.sqrt(3*3-(4*sp.sin(sp.pi/6))**2) < 4*sp.cos(sp.pi/6)
    assert [1,1,1] != [2,2,2]
    s,t = sp.symbols("s t", positive=True)
    p,e,f = point(s,t),point(s,0),point(0,t)
    d=p+point(t,s)
    equal((d-p).dot(f-e))
    equal(length2(d,p),length2(point(0,0),p))
    assert d.subs(t,1-s)==point(1,1)


def check_03_training():
    assert "RPQ"[1]=="P" and "RPQ"[::2]=="RQ"  # 变式 1
    assert sp.sqrt(13**2-5**2)==12
    x = sp.Symbol("x", real=True)
    unrestricted=sp.solveset((x-5*sp.sqrt(3))**2+25-36,x,domain=sp.S.Reals)
    assert unrestricted==sp.FiniteSet(5*sp.sqrt(3)-sp.sqrt(11),5*sp.sqrt(3)+sp.sqrt(11))
    example=sp.solveset((x-3*sp.sqrt(3))**2+9-13,x,domain=sp.S.Reals)
    assert example==sp.FiniteSet(3*sp.sqrt(3)-2,3*sp.sqrt(3)+2)
    expected = {(3,0),(4,1),(5,2),(8,1),(9,1)}
    for radius,count in expected:
        assert len(sp.solveset((x-4*sp.sqrt(3))**2+16-radius**2,
                              x,domain=sp.Interval.open(0,sp.oo)))==count
    assert comb(3,2)==3 and comb(4,2)==6
    assert [n for n in range(2,30) if comb(n,2)==21]==[7]
    b,c=point(0,3),point(0,-3)
    a=point(3*sp.sqrt(3),0)
    assert length2(a,b)==length2(a,c)==36
    a,b,c,d = point(-4,0),point(0,5),point(4,0),point(0,-5)
    assert length2(a,b)==length2(c,d)
    o=point(0,0)
    assert length2(a,o)==length2(c,o) and length2(b,o)==length2(d,o)
    assert 18//2==9
    assert [n for n in range(1,30) if n*n>75 and n<10]==[9]
    equal(sp.sqrt(81-75)*5*sp.sqrt(3),15*sp.sqrt(2))
    assert [n for n in range(2,30) if comb(n,2)==28]==[8]
    assert 2*comb(8,2)+7==63


def check_04_handout():
    # 例 1：用具体坐标核对两个补线模型的对应结论。
    a,b,c,d = point(1,3),point(5,3),point(4,0),point(0,0)
    assert signature((b,a,c))==signature((d,c,a))
    assert length2(a,d)==length2(b,c)
    a,b,c,d = point(1,2),point(4,2),point(5,0),point(0,0)
    equal((d-a).dot(c-a)); equal((c-b).dot(d-b))
    assert length2(a,c)==length2(b,d) and length2(a,d)==length2(b,c)

    # 例 2–3：反射固定点及两种补角等正弦的恒等式。
    a,b,c,d,e,f = point(0,5),point(-3,3),point(-2,0),point(2,0),point(3,3),point(0,0)
    axis=a-f
    assert reflected_across(b,f,axis)==e and reflected_across(c,f,axis)==d
    equal(axis.dot(d-c)); equal(axis.dot(e-b))
    theta,beta = sp.symbols("theta beta", real=True)
    gamma=sp.pi-2*theta-beta
    equal(sp.sin(gamma+theta),sp.sin(beta+theta))

    # 例 4–6：倍长后的边长、两边和中线唯一给出底边、平方差。
    u,v,w = sp.symbols("u v w", real=True)
    a,b,c=point(u,v),point(-w,0),point(w,0)
    e=-a
    equal(length2(c,a),length2(b,e))
    equal(length2(a,e),4*length2(a,point(0,0)))
    equal(length2(a,b)+length2(a,c),2*length2(a,point(0,0))+length2(b,c)/2)
    equal(length2(point(2*w,0),a)-4*length2(point(w/2,0),a),3*(w*w-u*u-v*v))

    # 例 7：符号旋转验方向垂直及倍长。
    x,y = sp.symbols("x y", real=True)
    b,c=point(u,v),point(x,y)
    rotation=sp.Matrix([[0,-1],[1,0]])
    e,g=-rotation*b,rotation*c
    m=midpoint(b,c)
    equal((g-e).dot(m))
    equal(length2(g,e),4*m.dot(m))

    # 例 8：用独立坐标回代第（1）问；第（2）问核对同一反射目标、严格性。
    b,c,a=point(-1,0),point(1,0),point(1,2)
    e=sp.Rational(3,5)*a
    f=point(1,sp.Rational(3,2))
    equal(det(e-b,f-b))
    assert length2(a,f)==length2(e,f)
    assert length2(a,c)==length2(b,e)==4
    length,half = sp.symbols("L d",positive=True)
    assert sp.simplify(half-length*half/(length+half)).is_positive
    a,d,b,c,p = point(0,3),point(0,0),point(-2,0),point(2,0),point(0,2)
    e,f = point(-sp.Rational(6,5),sp.Rational(6,5)),point(sp.Rational(6,5),sp.Rational(6,5))
    assert reflected_across(b,d,e-d)==p and reflected_across(c,d,f-d)==p
    assert det(f-e,p-e)!=0
    assert sp.sqrt(length2(b,e))+sp.sqrt(length2(c,f))>sp.sqrt(length2(e,f))

    # 拓展 1–3：有向高度、中点坐标的直角条件、沿平分线投影。
    a,b,c=point(0,4),point(-3,0),point(3,0)
    e=b+sp.Rational(2,5)*(a-b)
    f=c+sp.Rational(2,5)*(c-a)
    assert length2(e,b)==length2(f,c)
    assert midpoint(e,f)[1]==0
    m,n=point(u,v),point(x,y)
    b,c=point(-w,0),point(w,0)
    equal(length2(b,m)+length2(c,n)-m.dot(m)-n.dot(n),2*w*(u-x+w))
    equal(((m-b).dot(n-c)-m.dot(n)).subs(x,u+w))
    # 端点反例也满足书上相等条件。
    a,b,c,m,n=point(-1,2),point(-1,0),point(1,0),point(-1,0),point(0,1)
    equal(m.dot(n))
    equal(length2(b,m)+length2(c,n),m.dot(m)+n.dot(n))
    assert a.dot(a)==5 and (length2(a,b)+length2(a,c))/4==3
    assert sp.Rational(14+6,2)-6==4


def check_04_workbook():
    # 习题 1–2：镜像给出的边长、角度相等及垂线。
    a,b,c,d = point(-3,0),point(3,0),point(2,5),point(-2,5)
    assert signature((a,c,b))==signature((b,d,a))
    equal((a-c).dot(b-c),(b-d).dot(a-d))
    mirror=point(0,1)
    assert reflected_across(point(-2,0),point(0,0),mirror)==point(2,0)
    assert reflected_across(point(-3,3),point(0,0),mirror)==point(3,3)

    # 习题 3–4：取非对称底边，分别独立计算反射像、斜率和平行。
    a,b,c,d = point(0,0),point(4,4),point(2,-2),point(sp.Rational(8,3),0)
    e,f,g=midpoint(b,c),point(-1,1),point(1,1)
    assert length2(b,g)==length2(c,f)
    equal(det(d-a,f-e))
    gp=2*e-g
    assert length2(c,gp)==length2(c,f)
    e=2*d-c
    f=point(sp.Rational(4,3),0)
    g=2*d-f
    assert length2(e,f)==length2(a,c)==length2(c,g)
    equal(det(f-e,b-a))
    # 习题 5：方向分别为 +90 度和 -90 度。
    u,v,x,y = sp.symbols("u v x y",real=True)
    b,e=point(u,v),point(x,y)
    rotation=sp.Matrix([[0,-1],[1,0]])
    c,d=rotation*b,-rotation*e
    equal((d-c).dot(midpoint(b,e)))
    # 补充 1–3：严格边界、同一三角形角序、梯形中位线。
    assert ((9-5)/2,(9+5)/2)==(2,7)
    a,b,c=point(0,4),point(-2,0),point(5,0)
    d=midpoint(b,c); e=2*d-a
    assert length2(b,e)==length2(a,c)>length2(a,b)
    a,b,c,d=point(0,6),point(0,0),point(4,0),point(2,6)
    m,n=midpoint(c,d),midpoint(a,b)
    assert length2(m,n)==length2(b,n)==9
    equal(det(m-n,c-b))
    # 补充 4：三问分别直接用余弦、海伦和面积乘积式算。
    bd2=sp.Rational(2+26,2)-6
    assert bd2==8
    cos=(6+bd2-2)/(2*sp.sqrt(6*bd2))
    equal(cos,sp.cos(sp.pi/6))
    semiperimeter=sp.Rational(5+3+4,2)
    assert sp.sqrt(semiperimeter*(semiperimeter-5)*(semiperimeter-3)*(semiperimeter-4))==6
    assert ((sp.Rational(5,2))**2-4)/4==sp.Rational(9,16)


def check_04_training():
    # 三变式及拓展一的边长、面积和开端点。
    assert (sp.Rational(11-3,2),sp.Rational(11+3,2))==(4,7)
    assert 6**2+8**2==10**2 and 6*8//2==24
    assert 2*5==10
    assert sp.sqrt(sp.Rational(2*25+2*25-36,4))==4
    equal(sp.sqrt(2*(25+49)-4*13),4*sp.sqrt(6))
    assert (2*(36+64)-100)//4==25
    m = sp.Symbol("m",real=True)
    assert sp.reduce_inequalities([m>0,148-4*m*m>74,148-4*m*m<144],m).as_set()==(
        sp.Interval.open(1,sp.sqrt(74)/2)
    )
    # 拓展二的同、异向旋转及数值。
    rotation=sp.Matrix([[0,-1],[1,0]])
    assert -rotation*point(2,0)==point(0,-2)
    assert rotation*point(1,3)==point(-3,1)
    assert 12//2==6
    u,v = sp.symbols("u v",real=True)
    delta=point(u,v)
    equal((rotation*delta).dot(delta))
    equal((rotation*delta).dot(rotation*delta),delta.dot(delta))
    # 拓展三的独立坐标和联立。
    assert midpoint(point(2,6),point(8,-2))==point(5,2)
    assert (14+6)//2-6==4
    b,c,m,n=point(-3,0),point(3,0),point(-1,2),point(2,1)
    equal(m.dot(n))
    assert length2(b,m)+length2(c,n)==m.dot(m)+n.dot(n)==10
    a=point(0,3)
    equal(det(m-b,a-b)); equal(det(n-c,a-c))
    # 两道二试分别用三边和等距直线的一般式。
    base=sp.sqrt(2*(25+49)-4*16)
    equal(base,2*sp.sqrt(21))
    semi=(5+7+base)/2
    equal(semi*(semi-5)*(semi-7)*(semi-base),300)
    cos=(25+49-base**2)/70
    assert cos==-sp.Rational(1,7)
    e,g,q=point(0,-2),point(-3,1),point(u,v)
    midpoint_eg=midpoint(e,g)
    equal(length2(q,e)-length2(q,g),2*(q-midpoint_eg).dot(g-e))
    equal((g-e).dot(point(3,3)))


def check_cards(data, reviewed, handout_count, workbook_count):
    cards = {card["id"]:card for card in data["questions"]}
    expected = {
        *(f"h{i:02}" for i in range(1,handout_count+1)),
        *(f"w{i:02}" for i in range(1,workbook_count+1)),
        "v01","v02","v03","e11","e12","e13","e21","e22","e23","e31","e32","e33","c01","c02",
    }
    assert len(cards)==len(data["questions"]) and cards.keys()==reviewed.keys()==expected
    for qid,card in cards.items():
        payload = "\n".join(card[field] for field in ("stem","answer","level3_solution"))
        digest = sha256(payload.encode("utf-8")).hexdigest()
        assert digest==reviewed[qid], f"{qid} 原题、结论或分步解析已改变，须重新验算"
    assert {ext["id"] for ext in data["extensions"]}=={"ext01","ext02","ext03"}


def verify_lec03(data):
    check_03_handout()
    check_03_workbook()
    check_03_training()
    check_cards(data,REVIEWED_03,12,16)
    print("第 3 期第 3 讲：42 题，图形全等、反例、交点及逐问计算通过独立验算。")


def verify_lec04(data):
    check_04_handout()
    check_04_workbook()
    check_04_training()
    check_cards(data,REVIEWED_04,11,9)
    print("第 3 期第 4 讲：34 题，补线全等、中线、反射与旋转通过独立验算。")


# 逐题复核过的题干、答案与分步解析。
REVIEWED_03 = {
    "h01": "0b1c3528c3a4c11e64e941be4781595a5b5c5b556b9607c5e558ea264cf0d2d5",
    "h02": "29c1f439e2c053e61c8acf99bfeea46332e9f147ec3a85ad6283153d83ee3f7a",
    "h03": "29add9cf542d517f9f47e8fe04afa137cec7315a8c0ee396a8ceb21cec7f8380",
    "h04": "8cbd01db5c72422ea423cb4115840e1fb247f783f135748f301aded46ea78c34",
    "h05": "63ea206ef5d81f858e1b17dc521932ecd4d78b9c95801f60603cf98050dfdc36",
    "h06": "4c150689cd6222dd4ccd586a187e81b8083febc9b68c1a6c8a298f0892590de8",
    "h07": "0a1e09a6630eabe5c0cecc6f0535e4e3706bdb6b0d73384a7df23ec88dc42a8e",
    "h08": "96a609ffd85551c84a7f5055636ed55e161f7582d6f723eea0c5494e4b5a134f",
    "h09": "c8b5210c781c81db3e5724a49ee7b5b6e0f05bf4a80a6b7d1a7e437c44fb6774",
    "h10": "d4e5912a96dbc1c69cfe15683e096b07e268f2b8e377ad90640ec1b1374531ba",
    "h11": "858b0de82eb0b9ab787a9653aa064122a1158ccff1691a38ed49106bdc0ca0b4",
    "h12": "1728ebbbbdfd01a28ccf64e60509bb99691393c675e692e485365d5a9b5c0b11",
    "w01": "ab455d030874e9e751dc417b4dd2ba4bf55a896a1c7c4fcd9b08bf69d17fac08",
    "w02": "79baac7ff2f6ac34754f5d48a4fe4897973a9cef16ff234547c5b4d62f886f51",
    "w03": "224d701b66b3ee5fd0703a74d55d0251d23ec69f322b49ceab833d2cdbf53ed1",
    "w04": "b389d42cdcc92aaefed7652816ef0e97df6b0b8dfcec81226d58ad865c45dad5",
    "w05": "b3b212c25cdb584e82ba138173b82b0cdb1d2a17a99dc2aa12cc07cd3676b263",
    "w06": "f8ad2ac8fc180fb15915e05daad1516d7fc7599ad064fb75e2d4c6b7468c1915",
    "w07": "477bd47b8d1887e0ef1711809f429b789ea95865c994189912241a8e52910533",
    "w08": "97b6ded7828c96603f1ea9495f40ffb74034d086ce4e6297802cb8ac09194168",
    "w09": "7fa2d48fb5ba8d9f1f1ce0c6612e28c197b78c30c935beede466a6e8ce60593f",
    "w10": "04055db07b996d453304735569d0984b970aa7c1c7fa5cc8fee3aab6be0f6bb0",
    "w11": "04b121b7b7d1854ee1d06d8021eccf43b0a0502787501b486a5040cb37ce1d32",
    "w12": "5e5c1c23991fc818fcaa1b2bcebba7f41a4bf5568c299d7bd12da4237a91027f",
    "w13": "8a5f0dda5f40b2d2bdbb29166e9d5aa437f157a36f97a4944d76c7f8f1cdf5b0",
    "w14": "909d6c1f8106e1db3cbd1debc7ba5e01dba0fdf3f5054f58f0a6e8253fa117c3",
    "w15": "bc03e68edf10f42d31a3529a48c3a7c336d40efc62f9af8878ad5d720d021732",
    "w16": "1f5c1c8086ff53b049882b679ee15c7eb1d28081937797e87f374eb729edcf65",
    "v01": "ebfb44d6428d2d4c01d4e2b934f901f1ee251465f42d7281c3ac8f4e86a7f74c",
    "v02": "f14ab13ed8c4eeb42adefa1416952771d8104d440f87bd18d747b7612341f801",
    "v03": "62f999c7a2838c92763c254abde19fbffe5d1a5f880304eb09166d8162fdbeb1",
    "e11": "53393a4350b90e6f9eb1735eefbb43df0ea5f06d181f1edfee14aeb92230b4d6",
    "e12": "d012238d4989d82e85c77969c1ac3405f424b52c2ea2c692dda86de30f1887a9",
    "e13": "e64820c8f0a8e52cc02328a78b8848165a779d884a84513a266c2081de0d0704",
    "e21": "c534f385adfc0906a808b8127c9b078e23ba68019bb6e8bbb8c0b7d0a96b51d1",
    "e22": "60fad4425cfd83704903b43a7a639b037752ce6af7155372fe15ae9374eb8bff",
    "e23": "dcb56d766d4a59713f5e77b5fb3c2e08a54ca9f546618a9ee2002225dbccdc2c",
    "e31": "a6c71530220413fcc74129a12354a5f0a09c0a0d9e7cbfd97ab9c01d12ed3b51",
    "e32": "b6599364f62a918f4d327df40d54acbe327413d00e8fe6744fc7a2f3d3b5562f",
    "e33": "553b65c0703053a8ebb327180fa4f0d13ca1314d9f07f2c4d75ef329230d026f",
    "c01": "59cdd714a597da645d5470a089cfeda69db01f1a7a6681c1afc78de2b5f4e665",
    "c02": "941ad229c03d9fa19e5bebaa3f345479469bfcf85610ce087040c51b77aa47a6",
}

REVIEWED_04 = {
    "h01": "bb6b04f9e62871abab06155aec10d58914d886eaf4147db42ec956ce98ddaeb3",
    "h02": "f01576c0828c1b9f59e4c1dc5f9f53d7e7be4c1769f924f2f1695c08af1c3fc3",
    "h03": "44a11ee5f4b11759c28af28d584aec5e157e87b237cd342cdf480e85e07ae966",
    "h04": "3c132c97a06a408a3d112cf423b9bd3252106fd20fdeeab2e0dffd2fee6a201a",
    "h05": "bc6df17c10924069a61d206bc3a356a460ecc281f7eddf805bf3cc2fc319e643",
    "h06": "82db986cdea72302bcaf66da3484a88f286d013f63e7d0237ee01a3bdf35cf08",
    "h07": "f8a9ec253c5976a0a02c69d780b0dc60ae901ca4ae2b489fe49f5447ebfd0445",
    "h08": "9da9a2634c4179cd78ec43ad60372ed8fbcf69fae81d289db4eb704dd05ae55b",
    "h09": "66f603cd3d2888fef0c34f8547cc6d7c07430d612dfe34387575b18c84a44f13",
    "h10": "5b1d87d9f9d444561aff7c592f32100475127a20b7ff10124464682fac383658",
    "h11": "4269e1c70c7c6d58af371a7ac92eeee516dff93b046621da8f3f8da7f21632f8",
    "w01": "617611f1b44d28095a0323b15c800765e9727b07aa782f56ad5deb24ba222b6d",
    "w02": "3c1ad3e70edddc987f1a2c30af280e4ce195f1de676a6f204227e7d5a5532376",
    "w03": "6c8bcfa52a848702ee03393e0147d5a83c75d6b9eb3df21f430a1985a8f4c19e",
    "w04": "1debbb38809e1e8dedb93c90611075b01031fbf8fe6793b32922c7c911fb824e",
    "w05": "07b6c8b984366a0f55eacb208e425b9c1b5ef34b59b061a2526c52ee98f8b790",
    "w06": "56621207608241548a4e0832c8f8da592353b8648ebef9db3d7d85f830190949",
    "w07": "c3c18b7450946018ee4f585c3c4c7bdd0949fd7a10a5b173c7d37d6978c1aec3",
    "w08": "104ce03f980c54d9e71b76b76bf326c931b79713ca2b182d042ee8b91cacc72c",
    "w09": "3359412d1e75bc82b94c2b172c9a6dd3d1c4d9ca7de37eedd3b10b6e30458357",
    "v01": "fd1e6c2feb51faa5337b43c20670ef30d9b3596fd837112724b7259442b436da",
    "v02": "d9c0b9542f2b2302e8cb8c99bdeef3ae75f349898632071881695bae47803f95",
    "v03": "7c89afdbe5fc07bf87e66312f7231ca02c90079b94f5419689022df48dd50ec3",
    "e11": "7573a3cbe56b71e3f568c3b46d1e9f716b7ec55fdbc808c3f04b15630c949ed6",
    "e12": "269080721f099871d34ab5ff49a2ae735cd0819ee75531a5d8386ffcdd4a43fe",
    "e13": "4e99761c75db0e2ea7f4b4e42a6f524b2fe33aa37e51be63ca55112daa2daa88",
    "e21": "28a668b8e492d3805e0075af92133fdbef50cd4ef51479479bc2e1713d72d5dc",
    "e22": "08b53f1ec82907e69ec3b1a91c3f7788f7f0b8c709ae2feabc570abeca342730",
    "e23": "2ab5ecd8a9b733fad736fa1edaf957cd7bfe667f95a80061fb74923eb2fd0967",
    "e31": "b0cab1256b58eb421045ad6c56e536714a818884fa7f0d0ac32d6eaa2948a2e9",
    "e32": "5384c633d28ecb08af3a84e12a8daa2cd07947db894d1254bcab358ff12d2686",
    "e33": "84dee2193de8ebfc4f6741c8549fd40c7a1ac47bd5e50a3f0e399b519ca626b4",
    "c01": "a878b3f6bea6de73a6e42c440d1f086e3c3c8151e82629d9c8f44b1dec77359e",
    "c02": "e9a98547217b014fa3a275929106663da5dc1eee9cd91cdb7529ba2bb94b0990",
}
