"""以逻辑真值、角度方程、整数枚举及坐标验算第 3 期第 1、2 讲。"""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
from math import atan2, degrees

import sympy as sp


Q = sp.Rational


def angle(first, second):
    difference = (first - second) % 360
    return min(difference, 360 - difference)


def arcseconds(degree, minute=0, second=0):
    return 3600*degree + 60*minute + second


def equal(left, right=0):
    assert sp.simplify(left-right)==0


def classify(left, right):
    sufficient = all(not a or b for a, b in zip(left, right))
    necessary = all(not b or a for a, b in zip(left, right))
    return sufficient, necessary


def line_through(p, q):
    x1, y1 = p
    x2, y2 = q
    a, b = y2-y1, x1-x2
    c = a*x1+b*y1
    scale = a or b
    return tuple(Fraction(value, scale) for value in (a,b,c))


def intersections(lines):
    points = set()
    for (a,b,c), (d,e,f) in combinations(lines, 2):
        determinant = a*e-b*d
        if determinant:
            points.add((Fraction(c*e-b*f, determinant), Fraction(a*f-c*d, determinant)))
    return points


def three_family_lines(horizontal, vertical, diagonal):
    return (
        [(0,1,i) for i in range(horizontal)]
        + [(1,0,i) for i in range(vertical)]
        + [(-1,1,horizontal+1+i) for i in range(diagonal)]
    )


def trace_turns(points):
    oriented = [
        degrees(atan2(second[1]-first[1], second[0]-first[0]))
        for first, second in zip(points, points[1:]+points[:1])
    ]
    turns = [
        (second-first+180)%360-180
        for first,second in zip(oriented,oriented[1:]+oriented[:1])
    ]
    return turns


def pointing_sum(points):
    turns = trace_turns(points)
    assert abs(abs(sum(turns))-sum(abs(d) for d in turns))<1e-7, turns
    return round(180*len(points)-sum(abs(d) for d in turns))


def check_01_handout():
    # 知识导航例及例 1–4：真假、量词、直接否定与两方向推理。
    x,y,a,b,c,p,t=sp.symbols("x y a b c p t", real=True)
    equal(x*x+4*x+4,(x+2)**2)
    assert not sp.isprime(1) and 1<4
    assert 8<10 and not 8>10
    assert {(i>j) for i,j in ((2,1),(1,2))}=={True,False}
    assert not [v for v in (False,True) if v == (not v)]
    assert sp.isprime(2) and 2%2==0
    for half in (False,True):
        assert (not any([half])) == all([not half])
        assert (not all([half])) == any([not half])
    for i,j in product(range(-3,4), repeat=2):
        assert (i>j)==(i-1>j-1)
        assert (i<=j)==(i-1<=j-1)
    samples=(-2,-1,0,1,2)
    assert classify([i==1 for i in samples],[i>0 for i in samples]) == (True,False)
    assert classify([i==1 for i in samples],[(i-1)**2<=0 for i in samples]) == (True,True)
    assert classify([i*i==1 for i in samples],[i==1 for i in samples]) == (False,True)

    # 例 5–8：用同一基准线的方向角单独核对各类折线、平分角关系。
    s,z=sp.symbols("s z", real=True)
    equal(360-(180-s)-(180-z),s+z)
    sample=(22,56,14,162,39,35)
    first = [180-i for i in sample[:4]]
    last = [180-i for i in sample[4:]]
    assert sum(first)-sum(last)==180
    assert sum(180-i for i in (130,125,125,160))==180
    assert sum(180-i for i in (80,75,85))-sum(180-i for i in (120,120))==180
    assert (360-140)/2==110
    equal((s+z)/2,s/2+z/2)

    # 例 9–10：凹凸图角和以及垂线方向。
    assert (5-2)*180-180==360
    assert angle(90-30,50-30)==40

    # 拓展 1–5：取同向/反向射线、四种赋值和动点角方程。
    for value in (10,30,55):
        assert angle(0,value)==angle(180,value+180)
    boolean=list(product((False,True), repeat=2))
    both=[i and j for i,j in boolean]
    either=[i or j for i,j in boolean]
    not_both=[not v for v in both]
    truth_for_p=[i for i,j in boolean]
    not_p=[not i for i,j in boolean]
    tests=((both,either,(True,False)),(not_both,either,(True,False)),
           (either,both,(True,False)),(either,truth_for_p,(False,True)),(not_p,not_both,(False,True)))
    assert [i for i,(l,r,want) in enumerate(tests,1) if classify(l,r)==want]==[1,4]
    equal((80+2*t)/2-t,40)
    equal(t/(2*t),Q(1,2))
    assert sp.solve(40+t-(80-t),t)==[20]
    assert angle(70,180-147)==37
    assert 93-(180-116)==29


def check_01_workbook():
    # 预习测试 1–5。坐标同时覆盖延长线和所有点序。
    pair=(0,5)
    assert len({tuple(sorted(pair)),tuple(sorted(pair[::-1]))})==1
    assert pair!=pair[::-1]
    assert ((0-3)**2+0**2)**.5 + ((3-7)**2+0**2)**.5 == 7
    c,t=sp.symbols("c t", real=True)
    equal(15-(15-c)/3-c/3,10)
    equal((t+4)/2-t/2,2)
    assert {abs(9+s-Q(9,2)) for s in (-3,3)}=={Q(3,2),Q(15,2)}
    assert {abs(3+s+t0) for s,t0 in product((-2,2),(-4,4))}=={1,3,5,9}
    assert arcseconds(20,18)==arcseconds(Q(203,10))
    assert arcseconds(32,25,48)==arcseconds(Q(3243,100))
    assert arcseconds(65,43,12)==arcseconds(Q(6572,100))
    assert arcseconds(51,49)+arcseconds(24,21)==arcseconds(76,10)
    assert arcseconds(39,41)-arcseconds(24,45)==arcseconds(14,56)
    assert arcseconds(23,13,42)*3==arcseconds(69,41,6)
    assert arcseconds(12,13)/4==arcseconds(3,3,15)

    # 预习测试 6–10。角的补配按无序组合统计。
    assert 90-50+90==130
    assert sp.solve(180-t-4*(90-t)+15,t)==[55]
    wedges=[angle(i,j) for i,j in combinations((0,30,60,90,180),2)]
    assert sum(i+j==180 for i,j in combinations(wedges,2))==6
    assert {angle(i,j) for i,j in product((70,290),(110,230))}=={40,60,160,180}
    reflected=2*(-50)-0
    assert angle(reflected+180,180)==100
    check_01_workbook_angles()
    assert angle(30,60)==angle(210,240)
    assert (180-51)+51==180

    # 基础过关测试 1–8。两侧的距离逐一检查；同位角按截线组合枚举。
    assert (4+10)/2==7
    assert 2*(14/2-1)==12
    assert {abs((10+y)/2-5) for y in (4,16)}=={2,8}
    assert arcseconds(Q(3828,100))==arcseconds(38,16,48)
    assert arcseconds(86,30,27)==arcseconds(Q(865075,10000))
    equal((t+c)/2-c/2,t/2)
    assert (90+30)/2-30/2==45
    lines=three_family_lines(3,0,0)+[(1,2,4),(2,-1,3)]
    degrees_=[]
    for first in lines:
        degrees_.append(sum(bool(first[0]*right[1]-first[1]*right[0]) for right in lines))
    assert sum(4*d*(d-1)//2 for d in degrees_)==60
    assert 2*4*len(list(combinations(range(3),2)))==24
    assert angle(62,31)==angle(31,0)
    assert angle(128,163)==angle(163,198)

    # 复习巩固 1–7。从真实变量域检查逻辑和四种折角关系。
    assert all((not (i<=4))==(i>=5) for i in range(21))
    for i,j in product(range(-3,4),repeat=2):
        assert (i*i+j*j==0)==(i==0 and j==0)
        assert (abs(i+j)==abs(i)+abs(j))==(i*j>=0)
    assert 1+1==2 and all(i%2 for i in (1,1))
    assert all(i+j==8 or i!=2 or j!=6 for i,j in product(range(-6,10),repeat=2))
    assert 3+5==8 and 3!=2
    assert (70+40)/2-40==15
    equal(Q(3,4)*t+Q(3,4)*c,Q(3,4)*(t+c))
    assert (6-1)*180==900
    assert angle(136,226)==360-(180-44)-(180-46)
    assert angle(323,291)==69-37
    assert angle(44,316)==44+44
    assert angle(223,244)==(180-43)-(180-64)

    # 补充练习 1–8。用点线模型和精确角方程互证。
    assert [len({line_through(p,q) for p,q in combinations(points,2)}) for points in (
        ((0,0),(1,0),(2,0),(3,0)),((0,0),(1,0),(2,0),(1,1)),((0,0),(1,0),(1,1),(0,1))
    )]==[1,4,6]
    assert 6*5//2==15
    assert len(intersections([(i,1,0) for i in range(6)]))==1
    assert len(intersections(three_family_lines(2,3,2)))==16
    for directions in ((2,10,60,100,163),(0,36,72,108,144),(2,15,80,144,152)):
        closed=(*directions,directions[0]+180)
        assert min(j-i for i,j in zip(closed,closed[1:]))<=36
    u,v,z=sp.symbols("u v z", real=True)
    equal((180-u-v)+u+v,180)
    equal((u-v)-(z-v),u-z)
    equal((180-Q(1,2)*u)-Q(1,2)*u,180-u)
    assert 180-((180-120)-(180-150))==150
    assert 45-Q(45+30,2)==Q(15,2)
    assert (130-40,180-(100-40),80-(180-135),180-120+40,58-20)==(90,120,35,100,38)
    equal((v+2*u+z)-(z+u),v+u)
    assert 3*(180-120)==180
    equal((180-v)-(180-u),u-v)
    assert (60+36)/2-36==12
    assert sp.solve((2*(u+v)-192,u-v-24),(u,v))=={u:60,v:36}
    equal(2*(u+v).subs(v,90-u),180)


def check_01_workbook_angles():
    """用相交直线端点和角的两边枚举练习 9 的同位、内错与同旁内角。"""
    # 交点拓扑由原图读取；方向以每条线的端点字母为正向。
    order = {"AC":"AC", "AE":"ABE", "CD":"DBC", "DE":"DE"}
    angles = {
        1:("A",{"AC":1,"AE":1}),
        2:("C",{"AC":-1,"CD":-1}),
        3:("C",{"AC":1,"CD":-1}),
        4:("C",{"AC":1,"CD":1}),
        5:("C",{"AC":-1,"CD":1}),
        6:("B",{"AE":-1,"CD":1}),
        7:("B",{"AE":-1,"CD":-1}),
        8:("B",{"AE":1,"CD":-1}),
        9:("B",{"AE":1,"CD":1}),
        10:("D",{"CD":1,"DE":-1}),
        11:("D",{"CD":-1,"DE":-1}),
        12:("D",{"CD":-1,"DE":1}),
        13:("D",{"CD":1,"DE":1}),
        14:("E",{"AE":-1,"DE":-1}),
        15:("E",{"AE":1,"DE":-1}),
        16:("E",{"AE":1,"DE":1}),
        17:("E",{"AE":-1,"DE":1}),
    }
    direction = {
        "AC":(3,1), "AE":(4,-6), "CD":(2,6), "DE":(3,-1),
    }

    def side(transversal, arms):
        other=next(name for name in arms if name!=transversal)
        a,b=direction[transversal]
        c,d=direction[other]
        return (a*d-b*c)*arms[other]>0

    corresponding=set()
    alternate=set()
    same_side=set()
    for i,j in combinations(angles,2):
        first,arms=angles[i]
        second,legs=angles[j]
        shared=arms.keys() & legs.keys()
        if first==second or len(shared)!=1:
            continue
        transversal,=shared
        same=side(transversal,arms)==side(transversal,legs)
        if same and arms[transversal]==legs[transversal]:
            corresponding.add((i,j))
        toward_second=1 if order[transversal].index(first)<order[transversal].index(second) else -1
        if arms[transversal]==toward_second and legs[transversal]==-toward_second:
            (same_side if same else alternate).add((i,j))
    assert (1,9) in corresponding and (8,14) in same_side
    assert {j+i-16 for i,j in corresponding if 16 in (i,j)}=={1,9,12}
    assert alternate=={
        (1,5),(1,7),(1,14),(8,17),(9,14),(2,9),(3,6),
        (2,13),(3,10),(7,13),(8,10),(13,15),(12,14)
    }


def check_01_original():
    # 三个变式、三组专项及两道挑战。
    t,x=sp.symbols("t x", real=True)
    assert 0**2<1
    equal((12+t)/2-t/2,6)
    assert 360-138-124==98
    assert (-4)**2>9 and not -4>3
    assert sp.solve_univariate_inequality(sp.Abs(x)<2,x,relational=False)==sp.Interval.open(-2,2)
    assert sp.Interval.open(-sp.oo,1) & sp.Interval.open(4,sp.oo)==sp.EmptySet
    assert 360-127-115==118
    assert 3*180-120-150-140==130
    assert sp.solve((180-80)+(180-100)+(180-x)-(180-70)-180,x)==[70]
    assert sp.binomial(6,2)-sp.binomial(3,2)+1==13
    assert len(intersections(three_family_lines(4,3,0)))==12
    assert sp.binomial(7,2)-2==19
    assert len(intersections(three_family_lines(4,3,2)))==26
    for a,b,c in ((3,2,2),(2,3,1),(1,1,1)):
        lines=three_family_lines(a,b,c)
        options=sum(4*int(sp.binomial(sum(bool(i*l-j*k) for k,l,m in lines),2)) for i,j,n in lines)
        assert options==4*(a*sp.binomial(b+c,2)+b*sp.binomial(a+c,2)+c*sp.binomial(a+b,2))
    assert {r for r in range(-6,7) if r==4} < {r for r in range(-6,7) if r*r==16}
    assert (2*180)-(180-120)-(180-135)==255
    assert sp.binomial(4,2)-2==4


def check_02_handout():
    a,b,c,u,v,t=sp.symbols("a b c u v t", real=True)
    # 例 1–2：用路径方向验证星形，用三角形和多边形角和校核分割。
    five_point_sample=[(0,4),(-3,-3),(4,0),(-4,0),(3,-3)]
    assert pointing_sum(five_point_sample)==180
    assert 2*105==210
    assert 3*180-180==360
    assert (6-2)*180-(360-100)-(360-120)==220

    # 例 3–5：中点、对角线和同底的斜边差。
    P=sp.Point(1,4)
    B=sp.Point(-2,0)
    C=sp.Point(8,0)
    D=sp.Segment(B,C).midpoint
    assert 2*(P.distance(D)+B.distance(D))>P.distance(B)+P.distance(C)
    vertices=[sp.Point(*coords) for coords in ((0,0),(6,0),(5,5),(0,3))]
    A,B,C,D=vertices
    perimeter=sum(first.distance(second) for first,second in zip(vertices,vertices[1:]+vertices[:1]))
    assert A.distance(B)+C.distance(D)<A.distance(C)+B.distance(D)
    assert perimeter/2<A.distance(C)+B.distance(D)
    A,B,C=sp.Point(0,5),sp.Point(-2,0),sp.Point(3,0)
    for height in (0,1,2,4):
        point=sp.Point(0,height)
        assert A.distance(C)+point.distance(B)<A.distance(B)+point.distance(C)
    equal(A.distance(C)+A.distance(B),A.distance(B)+A.distance(C))

    # 例 6–8：内外角平分线和加权角度的对照。
    assert sp.solve(a-(90-a/2),a)==[60]
    assert Q(96,2**5)==3 and Q(96,2**2015)==Q(3,2**2010)
    assert sp.solve(2*(90+a/2)-3*(90-a/2),a)==[36]
    assert Q(34+40,2)==37
    equal((180+v)/2-(180-b+u)/2,(b+v-u)/2)
    equal(180-((u+v)+(a+b))/2,((180-u-a)+(180-v-b))/2)

    # 例 9–10：每个折叠分支采用不同的定向检验。
    for alpha,beta,operation in ((70,60,1),(40,110,-1),(110,40,0)):
        fold_d=angle(180,2*alpha)
        fold_e=angle(180,2*beta)
        combined={1:fold_d+fold_e,-1:fold_d-fold_e,0:fold_e-fold_d}[operation]
        assert combined==2*(180-alpha-beta)
    equal((45+t-c)+(45-t)+c,90)
    equal((270-t)+45,360-(45+t))

    # 拓展 1–3：坐标方向试算 8 尖角和 15 尖角，逐个核对其它填空。
    eight_point_sample=[(0,-4),(3,3),(-4,-2),(4,-2),(-1,4),(-3,-3),(4,2),(-4,2)]
    assert pointing_sum(eight_point_sample)==360
    assert 360-(180-80)==260
    assert 180-3*(180-130)==30
    assert (6-2)*180-(360-88)-(360-135)==223
    equal((180-(140-a)/2)-(a-(a-56)/2),82)
    assert 133+83==216
    fifteen_point_sample=[
        (10,23),(0,18),(9,16),(7,20),(-1,13),(9,12),(6,16),
        (1,7),(12,7),(5,11),(2,0),(10,2),(6,4),(6,-3),(18,2),
    ]
    assert pointing_sum(fifteen_point_sample)==900

    # 拓展 4–5：可重现的三角形内部点和边上点。
    A,B,C=sp.Point(3,7),sp.Point(0,0),sp.Point(4,0)
    boundary=A.distance(B)+B.distance(C)+C.distance(A)
    for point in (sp.Point(3,2),sp.Point(3,3),sp.Point(3,6)):
        total=sum(point.distance(pt) for pt in (A,B,C))
        assert boundary/2<total<boundary
        assert total<A.distance(B)+A.distance(C)
    X=sp.Segment(A,sp.Point(2,0))
    candidate=sp.Point(2,0)
    assert candidate in X
    assert A.distance(candidate)+B.distance(C)<A.distance(B)+A.distance(C)


def check_02_original():
    a,x=sp.symbols("a x",real=True)
    assert [i for i in range(1,30) if abs(7-11)<i<7+11]==list(range(5,18))
    assert sp.solve(90+a/2-122,a)==[64]
    assert (6-2)*180-(360-72)-(360-108)==180
    assert {sum(sides) for sides in ((4,4,7),(4,7,7)) if sum(sides)>2*max(sides)}=={15,18}
    allowed=sp.Interval(5,13)&sp.Interval.open(8,sp.oo)
    assert allowed==sp.Interval.Lopen(8,13)
    assert {h for h in range(1,30) if Q(1,10)<Q(1,h)<Q(7,30) and h not in (6,15)}=={5,7,8,9}
    assert 90-Q(74,2)==53 and Q(48,2)==24
    assert sp.solve(3*(90+a/2)-5*(90-a/2),a)==[45]
    assert 3*180-(360-95)==275
    lowest,=sp.solve(x+(x+18)+(x+36)-180,x)
    assert (lowest,lowest+18,lowest+36)==(42,60,78)
    assert 8*180-1080-7*40==80
    sides=(sp.Point(0,0),sp.Point(7,0),sp.Point(4,3))
    boundary_sums=[sum(point.distance(other) for other in sides) for point in sides]
    maximum=max(boundary_sums)
    assert maximum==sides[0].distance(sides[1])+sides[0].distance(sides[2])
    for sample in (sp.Point(2,1),sp.Point(1,Q(1,2)),sp.Point(3,2)):
        assert sum(sample.distance(edge) for edge in sides)<maximum
    equal((90+a/2)+(90-a/2),180)
    assert sp.solve(90+a/2-3*(90-a/2),a)==[90]

    # 拓展示例。
    assert min(range(5,14))==5 and max(range(5,14))==13
    assert (90+80//2,90-80//2,80//2)==(130,50,40)
    assert 4*180-(360-110)==470


def check_reviewed(data, reviewed, expected):
    questions={row["id"]:row for row in data["questions"]}
    assert questions.keys()==reviewed.keys()
    inventory=Counter(row["origin_tag"] for row in questions.values())
    assert inventory==expected, (data["id"],inventory)
    for qid,card in questions.items():
        checked="\n".join(card[field] for field in ("stem","answer","level3_solution"))
        assert sha256(checked.encode()).hexdigest()==reviewed[qid], (
            f"{data['id']}/{qid} 题干、答案或解析有变更，请对照原图复核"
        )


def verify_lec01(data):
    check_reviewed(data, REVIEWED_LEC01, {
        "讲义原题":16,"练习册原题":33,"AI变式补充":3,"拓展专项练":9,"二试附加挑战":2,
    })
    check_01_handout()
    check_01_workbook()
    check_01_original()
    print("第 3 期第 1 讲：63 题。真值、角度、直线交点和拓展示例通过独立验算。")


def verify_lec02(data):
    from check_vol3_lec02_workbook import verify_workbook

    check_reviewed(data, REVIEWED_LEC02, {
        "讲义原题":15,"练习册原题":26,"AI变式补充":3,"拓展专项练":9,"二试附加挑战":2,
    })
    check_02_handout()
    checked = verify_workbook()
    by_id = {row["id"]:row["answer"] for row in data["questions"] if row["id"].startswith("w")}
    assert checked == by_id
    check_02_original()
    print("第 3 期第 2 讲：55 题。内外角、平分线、三角不等式、整数范围及拓展示例通过独立验算。")


# 对读原书、题干、分步推导和发布答案后的校验记录。
REVIEWED_LEC01 = {
    "h16": "73af96fc770fa0be22b8426c8cc9ff3a78e91a496303e4de3282560208996ea3",
    "h01": "c6ea9c699f8da6ee8daf4a60b2594d833c03ab93ba2f1ca5f2ff259e88da0909",
    "h02": "c90e753833b9e3916a2c5042845acddb80c86eadea16bc73ecaaa502284467ad",
    "h03": "7f75660ae2a73368294e2173b9ca8b15ee82e8900430d0dac2fbf6aa1e8370c5",
    "h04": "6747bd8031e23db6e10e9757149abc381107723cb2621f3850b6f115b71fbd3c",
    "h05": "4b4e952213389441262fa67884da4ef083d53cec8772ac17ba7c2f2e76f970bf",
    "h06": "22e467b90d2ee4f6cae8c5662d17db5a2e38d55a1fac0d3824a3b286aee3f6ca",
    "h07": "2e981760eb56fcd67d0e588bbc2f1b7630eacd3c9b5925a572e01806ad9e33ae",
    "h08": "973ede9852596b9f49328ede3b66694c199bb07430384192228792584d82e24b",
    "h09": "f405cab9c4e59682a390800e2d200177a32aee10973864ee3a7669f96a19dbbb",
    "h10": "cc6a959eb6e7104e510d8d2f5eb2b95098be79c065f61f9c6fc285ea1e3a05cd",
    "h11": "d14f451e3f049897f75e5a3bd9eec6011cf43ad910efb88bd89705ddb96c9740",
    "h12": "701adcfcccda2d8a1bc97332af1f5fd4706506730014aed3fff890486edf4197",
    "h13": "5fad4eefaeeeb64434e36932ecbd29f48d4d5bde972688c3ce3a53b23a14ac2a",
    "h14": "55ce850bc74c7076b488c2d4edf460407540f0006610e0a89d55a9afce24b7bf",
    "h15": "c74cfa1272e04508ee30e627342147b829de26b4a83589e72ed78462ca5c9919",
    "w01": "750a7b7a9a6ca494c50f61ccd92abff34ac063856e88dcee5bc279e4275c7868",
    "w02": "6e7b60c4c87757f5426335e95165162f45b2f33d35d18ab1ecd9baca988190e1",
    "w03": "da5a1695981c92ae13d0e95eaf5eba8f42b07133dd79a5fde917f7ecd56abed5",
    "w04": "141992dcf79e0921440f477e416270c516465d1a76bcd094f65a7b0b0ca21c53",
    "w05": "68b303c2d0ec555d22b360d8532aa80e5b6d19b1e0777326a8461cf080d180a7",
    "w06": "e24adf2c66831bd1f405989783983125b8eb196467980abbf9d27eb35a80f39a",
    "w07": "fdae4e062e4b6e42af6b1890a00a8664be223d717c7ad3a2559b43b93f4a1679",
    "w08": "40fa158669395d36ff05fb32fcc6652ff1864d937fcfb0021b0abea8f2df23de",
    "w09": "b0d7bbf58af60573937113516aa4ba2cc185df6d4b893276cf10d19f62373a47",
    "w10": "87ed90a08e314e24ac3d303f361534cc5bbcf2c0cfca8b84f9d37749264d3218",
    "w11": "e841f5e63b2032069a635444d5f2b4a5c6e1613218c281bf01e5d1a1ed6ce978",
    "w12": "9c39d97e68b9fe3fe84f70ebcaeb1af9b0f92c6a973f085c152bebc761263e9c",
    "w13": "3276b97a35dbc5840e2f16c2e852a0c92575c1beb89ce8c8fb7eeda64a8f53d0",
    "w14": "54bc159bee89e254318c687f0689bd9c8137f5babce2f0169dfcf60c105b4e6a",
    "w15": "f5d6725a88e57eded41f73a04d0dfc17b6db3092521a2500a3bb0105bf9e33a3",
    "w16": "1c752b955b3333245608d312a5ce288fdeeef86a7bcd2c296a2fc94bb2077efc",
    "w17": "12c84000da9401b662826b66a5aafbb6e6c79d7be67a658c97731aaa9aa24c94",
    "w18": "42386e24212038835b51e1fdc131f0cd076c509491b2c781214f2aa60116f040",
    "w19": "ca7d5f9ebc3453326df3ee7f79416dd9ee9b76972d394bfd3e3577c0719e4e0b",
    "w20": "59dbfd070e00435f305f05d508ba8a71fd99cab72dc1cf181806a17711dae932",
    "w21": "7b7dbb4d7f3c3fcf81a518e54f0d44090a26ef7f67fcbeef4cae0d83f1d33a99",
    "w22": "d5876e4b6dc8f7407fd401c2713bfb6da8860b6404db9088a9655e7f74447848",
    "w23": "0bfc0df88665a8b05e2ec0036e899683d885732a5c29be1f75939643171f6372",
    "w24": "6afcb927a75f7e72ea65371f0803519d64dd72996e09c52ec438f2431dc7a060",
    "w25": "733b14ad9c84869c41a70667846caba54667334f641cd1ce14bfc9d6e4ab888a",
    "w26": "060a70b0218fa49c73aa3b4b24b69b35c0b2160d4bbc61d002e85c75428d9e1f",
    "w27": "46e2ee4070323a799e98bbd4c53cdb621713e9cf7b344c454740091f277f1b6f",
    "w28": "68670fd7d993db3f17d8c09a33a55a88cba88185c13029667cd2d14325df53fc",
    "w29": "e1c823f437a90e965333a514000f85f13618d48e498ac090947aa8f10f790e77",
    "w30": "e73c8f74a9469149ba02721a60f7680fd78807eb943db259d05b4e8ef9307788",
    "w31": "7744b96c3a50f1f669ccb3f4a3625f127d4b944e2edcd27b784e5d6681ac08e0",
    "w32": "f97ebca498814165fc10daaf9bcae3be3a40563bf35814a3493608a8db525b14",
    "w33": "660b000e10031a99f9da0f61042d75b7ffa9930a16dcca771738fe39206e072a",
    "v01": "f1d1c26c0ebf4ac2b1e42a7026c6be38cf34d92d301a863923f946b5400173fd",
    "v02": "c2f3b8454370116dc6713968b3814d61674b81b67428834453b0fa8289cf4508",
    "v03": "07da6d82a30a94215d856bb8fae2027d23340e24b1cd70604c19ea38611986c3",
    "e11": "15455647a28794460ec61ffb1925d6b4f84bec03ebc4469f5bb30fdda8be0352",
    "e12": "7988d879fcf5a15e1e8b9b5d1c6bd1c9f9ff3c0020623cc2a5a668fb4e0cdcd7",
    "e13": "8aa5d882f05529c1a73c1514e6fa970cf0f6155c7c527c126cb50818ede78791",
    "e21": "7b3c533230d60b5243fafedc00a86fd946cc4ddbaa72294672409faf4b924978",
    "e22": "ed6c6bcf814da45aae4baf62f8e37dcb59a253cf7efb933ee93be2539bdb2b73",
    "e23": "09e2a7712c01600761784619054a62ae73452e16ca99dd43dd16bd6e8d8a83d1",
    "e31": "a04939a31ca84f16cc8441afee9123589b5cdddcf0cf311ff4c1d55db95e0f9e",
    "e32": "8e715df73ccc434491a76852d6f11964d68a4a48cb86b57b9be4e898349e8ee5",
    "e33": "37abd8668e74f2d3a5dc1931ebd93cbcb0fb4bc14f229cabded3d87a0124fc6b",
    "c01": "ce407faa158565a38d4758b6e10cb873b6d0a23b45d32c0be50a6fe61eb15c5d",
    "c02": "0e7b7f65d5823baf3fd72cec496dd4776a51eb1ddd5ff32e9927a9bf87ed0c24",
}
REVIEWED_LEC02 = {
    "h01": "4d99731a8fc8cc44e972a6e3c39ea7a5e13a41bd1601781a7229d43141c4855e",
    "h02": "6f55b40825a4b1419015c06d3d2e622d65d38d1b2312aebd071ff8eca7ba11d7",
    "h03": "b6c9050503e9806d80fe70f6d08c6c1e6d33981e75eecf80618382ceef4e77a9",
    "h04": "56d8f7b4825a0de6b2b988a980acc42ed558c451230c74104a8f59a63971a057",
    "h05": "6f177dc7f0e2ad02990fcbbd3912e957cfe1b12ed5a0f453534782f8d09492ab",
    "h06": "883d2bf78663a78f923aed1728c8d94b01e2976d839a9c459bdab3b65dbf0285",
    "h07": "7dd5f8e8199a84a453d857ff130992be0bd7ec1e45920df153a6bc82709fe567",
    "h08": "a6d8571f77ae166c08f1156d4db74b6bacc60dd53fd582ad0ec446908047f695",
    "h09": "ac0e10d3aaee985e6f90560a78edcaa085e88d9abaacf6067cc921086f79a561",
    "h10": "a3b479fefa8b0aa5914ad2dc47b34134691cc94c91c904bc781e5698f2313fcb",
    "h11": "f6f994ebb09ebe56b50697575f816d396f46436257685bb0f230bb44dc1acbef",
    "h12": "e18d4c94b74b0b3b72240e2d4a6dc8c215437f2432aa47c56ed0797c36761ef1",
    "h13": "67aebc8ffb8ff56b02d49032b37f497747bcecf1e9db80dc087dacbced7785b6",
    "h14": "1689cb1e7ea7cba1b89d40f815610ff3f26fe60c08e0cb9ca275acf1b5a66642",
    "h15": "09f8f6a625ad97d497238692df687b023d3e9c620c1becc2c6335345d77ad2eb",
    "w01": "39f86552dc7d3f4c27943de301ba6c08e8e7d4951be37183e8ccf60bf15596a3",
    "w02": "7a0b9b337ba8410e10fbf6ceccfff69d8daed73661eb7e2aeb5062b93b36c28d",
    "w03": "1247580c30364b47395f84797b87865c3cab8e7fba6e85ffb6b1c902899b1d97",
    "w04": "992f4f75695ef476fd98de279397e668a613ba68bcd92c4128c2f67b07f766e9",
    "w05": "682b3486e2c44518b06d6cb5ddd6857332d9bf61b47348da38abf2d08fcce26e",
    "w06": "e176047d0141418b9f045e8a81cc8b1dfafca870f3fc7905507732c4e9dc16c2",
    "w07": "fd94596df5f162cf860c0451aabd34134576dbedf0fd6e85802be6db6d145230",
    "w08": "4e191fda9464e2ca2a875fbf80be7a83f127c4ee50ff81779030adbbeab34dbe",
    "w09": "e34a1f0feb395b355aff63e0b8621ee81f72930b870cf5dde81c2fd947c6203c",
    "w10": "f9fe5dc0ef97212a3664340f3a66f770ded06e31ee120b01afc7273e49d9017e",
    "w11": "7d632a91402cb76c16db57b132a6adf14086b1c240c6f1e38498aad912a0596b",
    "w12": "8c68cf354bfc756286814337207d56a7d757854b6e5e95afb13862db8b22d50d",
    "w13": "189fbbb9b36393df40308963e59091acf5f0aab1f66bc3153a037f926280ca34",
    "w14": "b229bf22ca302a2c5d038883c2e1a22d3e07d5108a8176053645fb8e90d8edad",
    "w15": "e7ed0d725f89ac3cb11a68452eb45807f43c265568a8db46340350f9d82c903d",
    "w16": "879b1a801972e7203341252c55f34c1f38d3cdad4f7ceb235d2760ec50689249",
    "w17": "b3d6687fdd772ee2ba136f7cda34d696f8b66690d51db4e2edcafeec2cdf4aca",
    "w18": "d43705c5d722268eb301abb4b1c03de21d412c1e7677c3cd3952ea1709978314",
    "w19": "2cc97f5ee61aacb740ca59a69f48568af86184bd65e87ab6a8f03cb63d12fe06",
    "w20": "6f5ecd78664e0ee79db325bd56a545c9358edb773d3392ea83fb18bd71a54f06",
    "w21": "2508c99716d21be4f98ad553e7e21c5e574adacbc252f49d789367bc313f9dee",
    "w22": "c49627b6ed3742c441487cde825f0ddae51109ccded257bab3874c0c680f5b94",
    "w23": "9192e60d6ea628fe55c8124c9d1038a6ca610132c6ebf6e6402331e5a0660ccf",
    "w24": "aa3b6742a1143a16f3780bc8d0e1ff06a62cc1e1e8bd54dc6140429c8f05923c",
    "w25": "ea7f8afe2285de9ed1b0a55d9fdde844e1ff2c238d7d8e2a8b5734bd39b9e902",
    "w26": "c101c322d13a12632ebb404eb3dd007c8b3b41feea008589437cbcda63fb3e88",
    "v01": "5920a46ca101e79bae45411c9480632bfc26ba09c1f95da08568254e6481bfba",
    "v02": "f8cc178072916756a6bb1a952b05141f3d3cc25ff0350d4c7a2f84fec1346b93",
    "v03": "eaaebe88d22da2cb9bd36722e68a7d07a2a2879b744f58cb7fdfc4c509532a7a",
    "e11": "e8f26345ca3d5453b4633198cdfe2c7e20b9a14cdedf959df003957b115289f0",
    "e12": "8c998b1c20bec7ca3ccac2e15faeef11050cacf293512e012ab38b88298e7bd4",
    "e13": "95fe97c24b3a85a494010f1bfc959ae052bd55da22fd3d9c0b2911396befc128",
    "e21": "2c085c9747686d8e8f8d59412c57e11bef1b7f648d8f1a3437751f744273c8e5",
    "e22": "6ad6025242ed7524f8a370b7fcec525e7db3d15e33055871abddc353e9be066a",
    "e23": "099d389af680dbb10ef64f2afe12038c6cb13b9f0fb49af44586e7929689e457",
    "e31": "9e11fa1ca19c747667784f6345adc7a4bc0f4ca17df37711e9754e083efaa970",
    "e32": "4c699823ade5018fc64ced95e002a2847d049d96dc775964150a43be4538b3eb",
    "e33": "67016c0c4092f75700b5021b403a683e306d4735581b51a169d69dde72b4cb32",
    "c01": "36b25f83c7760344e62f18ebb81eed6bc5459aedaa5b8eb8f8ecd27cb488d94b",
    "c02": "a2f0fb5fc33fc2b33a31e285d71395b8bec50ce7afdb9cfc64c0264dec5a6c30",
}
