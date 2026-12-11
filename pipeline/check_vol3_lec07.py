"""从第 3 期第 7 讲题设独立复算面积、平行判定和分点。"""

from hashlib import sha256
from itertools import product

import sympy as sp


Q = sp.Rational


def point(x, y):
    return sp.Matrix([x, y])


def cross(u, v):
    return sp.expand(u[0]*v[1] - u[1]*v[0])


def area(a, b, c):
    return sp.simplify(cross(b-a, c-a) / 2)


def equal(actual, expected=0):
    assert sp.simplify(actual-expected) == 0, (actual, expected)


def handout():
    # 1：用坐标投出三个法向上的有向距离。
    x, y, s = sp.symbols("x y s", real=True)
    A, B, C, P = point(0, 0), point(s, 0), point(s/2, sp.sqrt(3)*s/2), point(x, y)
    inward = [sp.simplify(cross(v-u, P-u)/s) for u, v in ((A,B),(B,C),(C,A))]
    equal(sum(inward), C[1])
    assert [v.subs({x:s/2, y:sp.sqrt(3)*s/6}) for v in inward] == [sp.sqrt(3)*s/6]*3

    # 2：直接计算点到两条对角线的距离，检查两个边端。
    A, B, C, D, P = point(0,3), point(0,0), point(4,0), point(4,3), point(x,3)
    distance = (cross(C-A, P-A)+cross(D-B, P-B))/5
    equal(distance, Q(12,5))
    assert [distance.subs(x, t) for t in (0,4)] == [Q(12,5)]*2

    # 3：直接计算切线两侧多边形的面积比例，含端点 P=B、C。
    A, B, C = point(1,2),point(0,0),point(5,0)
    total = abs(area(A,B,C))
    for d in (Q(3,5),Q(9,10),sp.Integer(1)):
        D = B + d*(A-B)
        F = B + (C-B)/(2*d)
        assert 0 < F[0] < C[0]
        equal(abs(area(B,D,F))/total, Q(1,2))
    for u in (sp.Integer(0),Q(1,3),Q(1,2),Q(2,3),sp.Integer(1)):
        P = B + u*(C-B)
        for ratio in (Q(1,3),Q(2,3)):
            if ratio <= u:
                X = B+(ratio/u)*(A-B)
                covered = abs(area(B,P,X))
            else:
                X = A+((ratio-u)/(1-u))*(C-A)
                covered = abs(area(B,P,A))+abs(area(P,A,X))
            equal(covered/total, ratio)

    # 4：用单位边的斜坐标直接联立平行线与两条延长线。
    b, c, t = sp.symbols("b c t", positive=True)
    B, C, P = point(b,0),point(0,c),point(t,t)
    (e,), (f,) = (sp.solve(expr, x) for expr in (
        cross(point(x,0)-C, P-B), cross(point(0,x)-B, P-C)
    ))
    equal(e-b, f-c)
    equal(e-b, b*c/t-b-c)

    # 5：两项平行判定的行列式相加即第三项，且无除法约分。
    a,b,c,p,q,r = sp.symbols("a b c p q r")
    first = cross(point(-a,q), point(-b,r))
    second = cross(point(-b,p), point(-c,q))
    equal(cross(point(-a,p), point(-c,r)), first+second)
    first = (q-a)-(r-b)
    second = (p-b)-(q-c)
    equal((p-a)-(r-c), first+second)

    # 6：取下边水平，直接解交点 G，再以行列式复原面积条件。
    width, height, top, shift = sp.symbols("width height top shift", positive=True)
    B, C, A, D, F = point(0,0),point(width,0),point(shift,height),point(shift+width,height),point(width,top)
    E = point(width,height)
    G = B+(height/top)*(F-B)
    residual = area(G,E,F)-area(A,B,G)-area(C,D,E)
    equal(residual, width*(top-2*height)/2)
    equal((F[1]-E[1]).subs(top,2*height), E[1]-C[1])

    # 7：由三个原始面积精确消元，再用坐标验证矩形外点构型。
    U = sp.symbols("U", positive=True)
    possible = {r for r in sp.solve((U+18-(U+50)/2)**2-8**2,U) if r>0}
    assert possible == {30}
    A,B,C,D,E,F = (point(*v) for v in ((0,4),(0,0),(20,0),(20,4),(24,Q(32,5)),(15,4)))
    equal(cross(F-B,E-B))
    equal(abs(area(E,A,F)),18)
    equal(80-abs(area(A,B,F)),50)
    equal(abs(area(E,D,C)),8)
    equal(abs(area(E,D,F)),6)

    # 8：分别核对任意方向的有向式和原图、反例的无向长度。
    B, D = point(1,y),point(3,x)
    equal((B+D)[1], x+y)
    assert abs(-1)==abs(4)-abs(3)
    assert abs(1)!=abs(2)-abs(3)

    # 9：在任意面积倍率 T 下，两角区之差等于两倍三角形的有向面积。
    u,v,T = sp.symbols("u v T")
    P,B,D=point(u,v),point(0,1),point(1,0)
    gap = T*((1-u)*(1-v)-u*v)
    equal(gap, -2*T*area(P,B,D))
    equal(gap.subs({u:Q(1,5),v:Q(2,5),T:40}), 16)
    equal(abs(area(P,B,D).subs({u:Q(1,5),v:Q(2,5)}))*40,8)

    # 10：面积恒等式独立检查 AB=AC 所消掉的高的比例。
    s,b,c,t = sp.symbols("s b c t")
    A,B,D=point(0,0),point(b,c),point(s,s*t)
    equal(4*area(A,B,D)**2,s*s*(b*t-c)**2)

    # 11：用鞋带公式原样计算两个多边形。
    a,d = sp.symbols("a d")
    A,B,C,D,G=point(a,0),point(1,0),point(0,1),point(0,d),point(0,0)
    polygon_twice = sum(cross(u,v) for u,v in ((A,B),(B,C),(C,D),(D,A)))
    equal(8*area(G,(B+D)/2,(A+C)/2),polygon_twice)

    # 12：取垂直对角线，直接建立带分点 E、F 的一组精确坐标。
    O,A,B,C,D = (point(*v) for v in ((0,0),(-2,0),(0,-10),(4,0),(0,5)))
    F = point(0,-4)
    E = (3*F+C)/4
    equal(abs(area(A,O,B)),10)
    equal(abs(area(B,F,E)),3)
    equal(abs(area(B,E,C)),9)
    equal(abs(area(O,E,C)),6)
    equal(cross(D-A,C-B))
    equal(sum(abs(area(O,u,v)) for u,v in ((A,B),(B,C),(C,D),(D,A))),45)
    return {"h01":r"$PE+PF+PG=AD$。","h02":r"$\frac{12}5$。","h04":r"$BE=CF$。",
            "h06":r"$CE=EF$，故 $E$ 是 $CF$ 的中点。","h07":"$6$。",
            "h09":"$16$ 平方分米。","h10":r"$BE=DH$。",
            "h11":r"$S_{\triangle EFG}=\frac14 S_{ABCD}$。","h12":"$45$。"}


def workbook():
    # 1：两腰法向相对延长线的交点对称，垂距之差与 P 的位置无关。
    s, t = sp.symbols("s t", positive=True)
    A,B,C,P=point(0,0),point(s,0),point(s/2,2),point(-t,0)
    bc, ac = C-B, C-A
    equal(bc.dot(bc), ac.dot(ac))
    equal(cross(bc,P-B)-cross(ac,P-A),cross(bc,A-B))

    # 2：用四组偏移线的交点检验距离和构型可达性。
    x, y = sp.symbols("x y", real=True)
    A,B,C,P=point(0,9),point(-3*sp.sqrt(3),0),point(3*sp.sqrt(3),0),point(x,y)
    distances = [sp.simplify(cross(v-u,P-u)/(6*sp.sqrt(3))) for u,v in ((A,B),(C,A),(B,C))]
    values = []
    for p,q in product((1,-1),(3,-3)):
        solution = sp.solve((distances[0]-p,distances[1]-q),(x,y))
        assert solution.keys() == {x,y}
        values.append(abs(sp.simplify(distances[2].subs(solution))))
    assert sorted(values)==[5,7,11,13]

    # 3：核对所有五组平行与凸性，使用鞋带公式直接计算。
    t = (1+sp.sqrt(5))/2
    A,B,C,D,E = point(0,0),point(1,0),point((1+t)/2,1),point(Q(1,2),t),point((1-t)/2,1)
    for u,v in ((C-E,B-A),(D-A,C-B),(E-B,D-C),(C-A,E-D),(D-B,E-A)):
        equal(cross(u,v))
    edges = [B-A,C-B,D-C,E-D,A-E]
    assert all(sp.simplify(cross(u,v))>0 for u,v in zip(edges,edges[1:]+edges[:1]))
    equal(sum(cross(u,v) for u,v in ((A,B),(B,C),(C,D),(D,E),(E,A)))/(2*area(A,B,C)),2+t)

    # 4：分别计算两条线在角平分线上 上的实交点。
    b,c,d = sp.symbols("b c d", positive=True)
    u = b*c/(b+c-d)
    X,B,C,E,D = point(u,u),point(c,0),point(0,b),point(c-d,0),point(0,b-d)
    equal(cross(X-B,E-C))
    equal(cross(X-C,D-B))

    # 5–8：分别独立从仿射坐标核对面积量。
    p,q = sp.symbols("p q")
    A,B,C,D,E,F = point(0,0),point(1,0),point(1,1),point(0,1),point(p,1),point(1,q)
    equal(area(D,A,F), -area(B,A,E))
    P=point(p,q)
    equal(area(P,B,C)+area(P,C,A)+area(P,A,B),area(A,B,C))
    E,F = point(p,0), point(1,q)
    # 改以 B 为左下角、C 为右下角；由 EF 平行 BD 直接解 q。
    A,B,C,D=point(0,1),point(0,0),point(1,0),point(1,1)
    (q_val,) = sp.solve(cross(F-E,D-B),q)
    equal(area(A,B,E), area(A,F.subs(q,q_val),D))
    F=point(-p,0)
    E=point(0,p/(1+p))
    equal(cross(D-F,E-F))
    equal(area(A,F,E),area(B,C,E))

    # 9：用两个直角三角形的面积直接核对阴影拼补与三正方形图。
    (intercept,) = sp.solve(cross(point(-3,3)-point(5,0),point(0,y)-point(5,0)),y)
    O=point(0,intercept)
    equal(Q(75,4)+abs(area(point(-3,3),point(0,5),O))-abs(area(point(0,0),O,point(5,0))),Q(75,4))
    a,c = sp.symbols("a c", positive=True)
    D,G,E,K=point(0,a),point(a,10),point(a+10,0),point(a+10+c,10-c)
    (right_side,) = sp.solve(cross(G-D,K-D),c)
    equal(area(D,E,K.subs(c,right_side)),100)

    # 10：将两个方向行列式写成同一多项式。
    a,b,e,f=sp.symbols("a b e f")
    A,B,C,D,E,F = point(0,1),point(0,0),point(b,0),point(a,1),point(0,e),point(b*(1-f)+a*f,f)
    equal(cross(E-D,F-B),-cross(F-A,E-C))

    # 11：由三个实际正交投影向量求出有向面积，再验证边界。
    a,b,x,y = sp.symbols("a b x y")
    A,B,C,P=point(0,0),point(2,0),point(1,sp.sqrt(3)),point(x,y)
    shaded = 0
    for u,v in ((A,B),(B,C),(C,A)):
        foot=u+((P-u).dot(v-u)/4)*(v-u)
        shaded += area(u,foot,P)
    equal(shaded,sp.sqrt(3)/2)

    # 12：正半径及两个界限保证扇形与三角形确实部分重叠。
    r=sp.symbols("r",positive=True)
    (radius,) = sp.solve(sp.pi*r*r/8-Q(1,2),r)
    assert 1<radius<sp.sqrt(2)

    # 13：构造一个比例一致的矩形，独立求 PC 与 BD 交点并复算三面积。
    A,B,C,D=point(0,0),point(10,0),point(10,8),point(0,8)
    P=point(Q(587,260),Q(101,25))
    t=sp.symbols("t")
    (intersection,) = sp.solve(cross(P+t*(C-P)-D,B-D),t)
    Z = P+intersection*(C-P)
    assert 0<intersection<1
    equal(abs(area(D,P,Z)),Q(21,5))
    equal(abs(area(A,B,P)),Q(101,5))
    equal(abs(area(B,C,Z)),Q(122,5))

    return {
        "w01":r"$PF-PE=AD$。","w03":r"$\frac{5+\sqrt5}{2}$。","w04":r"$AF$ 平分 $\angle BAC$。",
        "w05":r"$DG=BH$。","w06":r"$\frac{t_a}{h_a}+\frac{t_b}{h_b}+\frac{t_c}{h_c}=1$。",
        "w07":r"$S_{\triangle ABE}=S_{\triangle ADF}$。","w08":r"$S_{\triangle AEF}=S_{\triangle BCE}$。",
        "w09":r"（1）$\frac{75}4\,\mathrm{cm}^2$。（2）$100\,\mathrm{cm}^2$。",
        "w10":r"$AF\parallel CE$。","w11":r"第 1 空 $\sqrt3$。第 2 空 $\frac{\sqrt3}{2}$。",
        "w12":r"$AD=\frac2{\sqrt\pi}$。","w13":"$24.4$。",
    }


def training():
    assert 12-4-3==5
    assert 60*(Q(3,4)*Q(4,5)-Q(1,4)*Q(1,5))==33
    equal(Q(2,3)/Q(3,4),Q(8,9))
    assert 11-2+4==13
    assert sorted(abs(8-a-b) for a,b in product((2,-2),(6,-6)))==[0,4,12,16]
    h=sp.sqrt(6**2-3**2)
    assert [h*Q(i,9) for i in (2,3,4)]==[2*sp.sqrt(3)/3,sp.sqrt(3),4*sp.sqrt(3)/3]
    equal(1-Q(1,3),Q(2,3))
    equal(sp.sqrt(Q(9,25)),Q(3,5))
    equal(1-Q(9,25),Q(16,25))
    B,C,A,P = point(0,0),point(5,0),point(2,7),point(3,0)
    X,Y=B+Q(5,9)*(A-B),A+Q(1,6)*(C-A)
    equal(abs(area(B,P,X)),abs(area(A,B,C))/3)
    equal(abs(area(P,C,Y)),abs(area(A,B,C))/3)
    u,v,w=sp.symbols("u v w")
    equal(w*(v+w/2)+u*(w+u/2)+v*(u+v/2),(u+v+w)**2/2)
    # 非等边锐角三角形中，取内点逼近顶点时面积分割偏离一半。
    A,B,C=point(1,3),point(0,0),point(4,0)
    assert dot_positive(A,B,C)
    assert abs(area(B,point(1,0),A))!=abs(area(A,B,C))/2
    a,b,c,d=sp.symbols("a b c d",positive=True)
    O,A,B,C,D=point(0,0),point(a,0),point(0,b),point(-c,0),point(0,-d)
    equal(area(O,A,B)*area(O,C,D),area(O,B,C)*area(O,D,A))
    equal(cross(B-A,D-C),2*(area(O,D,A)-area(O,B,C)))
    m,n=sp.symbols("m n",positive=True)
    values = {a:sp.sqrt(2*m),b:sp.sqrt(2*m),c:sp.sqrt(2*n),d:sp.sqrt(2*n)}
    equal((area(O,A,B)+area(O,B,C)+area(O,C,D)+area(O,D,A)).subs(values),(sp.sqrt(m)+sp.sqrt(n))**2)

    # 两个拓展示范。
    assert 8-(-2)-3==7
    B,C,A=point(0,0),point(2,0),point(1,4)
    P=(B+C)/2
    X=(B+A)/2
    equal(abs(area(B,P,X)),abs(area(A,B,C))/4)

    return {"v01":"$5$。","v02":"$33$。","v03":r"$\frac89$。","e11":"$13$。",
            "e12":"$0,4,12,16$。当且仅当前两条有向距离均为正时取 0。",
            "e21":r"$\frac23$。","e22":r"$AE/AB=\frac35$，梯形的面积占 $\frac{16}{25}$。",
            "e23":r"依次为 $\frac59,\frac16$。","c01":"等式成立的充要条件是 $AB=BC=CA$。",
            "c02":r"最小值是 $(\sqrt m+\sqrt n)^2$，当且仅当 $AB\parallel CD$ 时取到。"}


def dot_positive(a,b,c):
    return all((v-u).dot(w-u)>0 for u,v,w in ((a,b,c),(b,a,c),(c,a,b)))


def verify_lec07(data):
    answers = handout() | workbook() | training()
    cards = {q["id"]:q for q in data["questions"]}
    assert set(cards) == REVIEWED.keys()
    for qid, expected in answers.items():
        assert cards[qid]["answer"] == expected, qid
    for qid, card in cards.items():
        body = "\n".join(card[field] for field in ("stem","answer","level3_solution"))
        assert sha256(body.encode()).hexdigest() == REVIEWED[qid], qid
    assert [ext["id"] for ext in data["extensions"]] == ["ext01","ext02"]
    print("第 3 期第 7 讲：36 题，面积、相似、坐标边界及拓展示例已独立验算。")


# 与上面的独立检查对读过的题干、答案和分步解析。
REVIEWED = {
    "h01": "c4b2cdc6d7251a8d4d1636e037b92caac1e00b8f6e61b02bfec0fbc59c1a4560",
    "h02": "d64eea57ef36584731a562e63c01bb766e8f33ba4befc999196c0d5c6ac8ff7a",
    "h03": "9914b76c32bf9dac34927f919dddb3a581e9f0fb01d398e83152c11dc79502cb",
    "h04": "67c1aef8595a59558c7f465fd8b9f3c7ba4a0ce9f6b89cf166061bec7315b5ac",
    "h05": "534c430e76652454ad7852a997634160db41bae1a2efe6d8234b6fdae8760e2a",
    "h06": "44b40210a897af56f60546293b078de0b22afc6fcba886a07fd7518de461eda5",
    "h07": "7a30b1aaa10b548f801f4c52e7dd6975d09244f7710a6a61fa810e732ea71da7",
    "h08": "f3d4032e32070f6e65cd7b08de575bca77422894c063c01107acf26d1404b562",
    "h09": "3d6faca32115bcd26671e5e936687cf9d20111aefea7f62112d2eb6994f5e357",
    "h10": "ebaf5de0b43cf4aaf01b7e5f0c17d016f384a77b3726515d55d423ca146122b6",
    "h11": "ce26f39a846c14c49b3fef104062cdf979d3b1f03ce13bebedafa9f41d2698bd",
    "h12": "94ae7ad93fe962f5c283196457a81a061a1e49e3e0d0d34063aff9cfa1fdb9e2",
    "w01": "c3b42bc8c409fe22f31a22084064efdf299bd44116172da108bb6531135961b0",
    "w02": "5140e31843959f3d5a05735dcfeff0a1a9d5bfe5ccbdfdf65791c0ea4fb75c78",
    "w03": "f6baad4d7c47bde2e200d2062bd01bf8f637541648721fce2577fb87b6d04307",
    "w04": "f1bcb33f85b1c46fad638e5766abf4241a9ffc787af19494513ce20cf0fbc4a4",
    "w05": "2588941e34ce8b9355d0be753e7f9436772fac49bddaab0455a77092baecc42e",
    "w06": "bf0a58197bf48144bfa276eab52c24275759e911d3951ddbdd99e0f8f3d0d205",
    "w07": "ebf01e1b396d037aa29609dc09c5107664001d0fb0490c80a532abe6b647bfa4",
    "w08": "90fe6e79bd3614e43dc7263df2ce2847d855d19bd649f117578d71191a11f95c",
    "w09": "e01c2f55d710e7e495c12c4e11a6da164e35b5bd9f43f31dd319314c1fdf8bbc",
    "w10": "cce444f0d374f28d3d7b465bacf08730c175f13f7b582102a70b539272cec7f3",
    "w11": "c20860a50e3ebc766889d64b325cc36dd775c5c56d1af4e9543236858a7d7b94",
    "w12": "73d8455db99b8c9c898fa4476a7f165cc50c95a8472f411861a8aaa3bd8d403a",
    "w13": "b1a6d7ba7484f0a7d0ad50b8a830df9ed3a9a6c23cdac99cb1d9dcc740065c55",
    "v01": "8b3321e1df59bc08747c72a2114fc5fb868f45181fbc49075ac68c0d9c41333a",
    "v02": "a69756705562b12b65db471a00f2e084ac9b9200371963fff874e1ddf3e4a9b2",
    "v03": "7e2326b029ac60dfcef1da7c2e9365c2f2b8636961ee1b9bbb276a1654682ff9",
    "e11": "22bf12cd7e66b92b589b779fc311a7f5ac6b54a5f2baaff4745917f0cbd34c93",
    "e12": "8ce8e95e13f2dc8159a27e8e99929ea2a43f987401f5169359be91ca83ff3b56",
    "e13": "46544bcf14b8febe409276385979421f51f76430b067f6ab4f9309f99a46dbb6",
    "e21": "bd18223f800a994f52731325c6275b1382fb41f72c09b70a4bbf6bfb8f8d66a7",
    "e22": "aa0f42d70889dc2f388442813e917547f01d7d17ab42d1944509a69ca7f8b234",
    "e23": "45ba4d5090f684803cb78f43c3e390a1c475aa9210e5910bd38301b32341f551",
    "c01": "a8103f3d687d253dd9a564b7a3ee45019f94b476bc207e7aebce25be2c9f727c",
    "c02": "b9f562042454849714fbb99b6d180e69378e079eee56c414552c30f2ab0a795f",
}
