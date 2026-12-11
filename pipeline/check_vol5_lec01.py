"""独立重算比例线段、相似判定和面积极值，并锁定逐题复核版本。"""

from collections import Counter
from hashlib import sha256
from itertools import combinations, permutations, product
from math import acos, comb, degrees, hypot, radians, tan

import sympy as sp


Q=sp.Rational


def equal(obtained,expected=0):
    assert sp.simplify(obtained-expected)==0,(obtained,expected)


def p(x,y):
    return sp.Matrix([x,y])


def cross(u,v):
    return u[0]*v[1]-u[1]*v[0]


def intersect(A,B,C,D):
    t=cross(C-A,D-C)/cross(B-A,D-C)
    return sp.simplify(A+t*(B-A))


def dist2(A,B):
    return sp.expand((A-B).dot(A-B))


def area(A,B,C):
    return abs(cross(B-A,C-A))/2


O=p(0,0)
X=p(1,0)
Y=p(0,1)


def handout_checks():
    # h01：直接比较两条斜截线上的向量比例及同底面积。
    A,B,C=p(0,7),p(1,4),p(Q(7,3),0)
    D,E,F=p(9,7),p(7,4),p(Q(13,3),0)
    equal(dist2(A,B)*dist2(E,F),dist2(D,E)*dist2(B,C))
    equal(area(A,B,E),area(D,B,E))
    equal(area(C,B,E),area(F,B,E))

    # h02：以普通直角坐标重算各交点，保留非直角的四边形。
    A,B,C,D=O,p(6,0),p(8,9),p(2,9)
    M=(A+B)/2
    P=intersect(D,M,A,C)
    R=intersect(D,B,A,C)
    assert P==C/3 and R==C/2
    ratios=[Q(1,3),Q(1,2)-Q(1,3),1-Q(1,2)]
    assert [6*r for r in ratios]==[2,1,3]
    D=(B+C)/2
    E=3*D/2
    assert intersect(C,E,A,B)==3*B
    D=p(2,9)
    E,F=B/3,D/2
    P=intersect(E,F,A,C)
    assert P==C/5
    a,b,c=sp.symbols("a b c",positive=True)
    D=p(0,b)
    B=p(a,0)
    C=B+D
    P=intersect((A+C)/2,p(a+c,0),B,C)
    equal(P[1],b*c/(a+2*c))

    # h03：符号参数验证两个恒等式，包含中位线两个端点。
    t=sp.symbols("t",positive=True)
    B,C,D=X,X+Y,Y
    P=B+t*Y
    R=intersect(D,P,O,X)
    qb=R[0]-1
    equal(1/t-1/qb,1)
    midpoint=(X+t*(Y-X))/2
    D=intersect(B,midpoint,O,Y)
    E=intersect(Y,midpoint,O,X)
    equal(D[1]/(1-D[1])+E[0]/(1-E[0]),1)
    for endpoint in (0,1):
        assert 0<=D[1].subs(t,endpoint)<1 and 0<=E[0].subs(t,endpoint)<1

    # h04：用面积行列式重算面积比和三个部件的比例。
    A,D,B,C=p(2,4),p(4,4),p(7,0),p(1,0)
    R=intersect(A,C,B,D)
    equal(area(A,R,D)/area(C,R,B),Q(1,9))
    equal(area(B,R,C)/area(D,R,C),3)
    ratios=[sp.sqrt(Q(k,3)) for k in (1,2,3)]
    assert [sp.simplify(x/ratios[0]) for x in ratios]==[1,sp.sqrt(2),sp.sqrt(3)]
    X0,Y0=sp.symbols("x y", positive=True)
    center=p(X0,Y0)
    assert sp.factor(cross(p(0,Y0)-center,p(0,X0+Y0)-center))==-X0**2
    assert sp.factor(cross(p(X0,0)-center,p(X0+Y0,0)-center))==Y0**2
    equal(sum(sp.sqrt(s) for s in (4,9,49))**2,144)

    # h05–h07：取近似的内点布局反算原角，通过确切长度恒等式核对。
    equal(sp.sqrt(8*6),4*sp.sqrt(3))
    A,B,C=p(0,1),p(-1,0),p(1,0)
    for left in (Q(1,2),1,3):
        D,E=p(-1-left,0),p(1+Q(2)/left,0)
        equal(dist2(A,C)*dist2(A,B),dist2(D,B)*dist2(E,C))
        equal(dist2(E,A)/dist2(D,A),dist2(A,C)/dist2(D,B))
    equal((1-Q(1,3))/(1+Q(1,3)),Q(1,2))
    t,L=sp.symbols("t L",positive=True)
    tangent1,tangent2=t/(L-t),(L-2*t)/L
    equal((tangent1+tangent2)/(1-tangent1*tangent2),1)
    equal((Q(1,3)+Q(1,2))/(1-Q(1,3)*Q(1,2)),1)

    # h08–h09：角平分线长度和截线约束，直接解符号坐标。
    L,b,c=sp.symbols("L b c",positive=True)
    h=sp.symbols("h",real=True)
    m=L*b/(b+c)
    n=L*c/(b+c)
    horizontal=(b*b-c*c-m*m+n*n)/(2*L)
    height2=b*b-(horizontal+m)**2
    equal(horizontal**2+height2,(b+m)*(c-n))
    equal(sp.sqrt((25)*(4)),10)
    D,B,C=sp.symbols("D B C")
    solution=sp.solve([4+D,3*B+2*D,2+3*C,B+4*C],(D,B,C))
    equal((solution[B]-1)/(solution[C]-solution[D]),Q(1,2))

    # h10–h12：周长、九次中点面积以及交叉面积表达式。
    a,b,c=sp.symbols("a b c",positive=True)
    equal((a+b+c)/((a+b)+(a+c)+(b+c)),Q(1,2))
    triangle=(O,X,p(Q(1,2),sp.sqrt(3)/2))
    for _ in range(9):
        triangle=tuple((u+v)/2 for u,v in zip(triangle,triangle[1:]+triangle[:1]))
    equal(area(*triangle),sp.sqrt(3)/(2**20))
    r,H=sp.symbols("r H",positive=True)
    e,d=p(0,H),p(r,H)
    crossing=intersect(O,d,X,e)
    equal(crossing[1],H/(1+r))
    m,n=sp.symbols("m n",positive=True)
    equal((n+m)**2*m**2/(n**2-m**2),m**2*(n+m)/(n-m))


def side_squares(triple):
    return tuple(sorted(sum((a-b)**2 for a,b in zip(U,V)) for U,V in combinations(triple,2)))


def grid_similarity():
    original=((0,0),(1,1),(1,3))
    wanted=side_squares(original)
    assert wanted==(2,4,10)
    obtainable=[]
    for triangle in combinations(product(range(6),repeat=2),3):
        sides=side_squares(triangle)
        if all(cur*wanted[-1]==sides[-1]*base for cur,base in zip(sides,wanted)):
            obtainable.append(sides[-1])
    assert max(obtainable)==50
    assert side_squares(((0,0),(3,1),(5,5)))==(10,20,50)


def similar_cut_example():
    # 用仿射的两边方向计算截点是否确实不同且都在边内。
    sides=(Q(6),Q(5),Q(4))
    assert all(side**2<sum(other**2 for other in sides if other!=side) for side in sides)
    for distance,edge in ((Q(7,2),Q(5)),(Q(5,2),Q(4))):
        found={distance*edge/6,distance*6/edge}
        assert len(found)==2 and all(0<x<edge for x in found)


def workbook_early_checks():
    # w01–w04：比例式分类、黄金分割实根与平行截线。
    a,b,c,d=2,4,1,2
    assert Q(a+c,c)==Q(b+d,d)
    assert Q(a+b,c)!=Q(c+d,c) and Q(a-c,c)!=Q(b-d,b) and Q(a-c,a)!=Q(b-d,d)
    equal(Q(2-3+3*4,3*2-3),Q(11,3))
    assert -1 not in (2,) and all(Q(sum((1,1,-2))-x,x)==-1 for x in (1,1,-2))
    assert 25*5000//100==1250
    assert sp.sqrt(4*16)==8
    x=sp.symbols("x")
    assert sp.solve(x*x-3*27,x)==[-9,9]
    choose=40*(sp.sqrt(5)-1)
    equal(choose**2,80*(80-choose))
    equal(2*choose-80,80*(sp.sqrt(5)-2))
    assert (Q(3,8)*12,Q(5,8)*12)==(Q(9,2),Q(15,2))

    # w05：逐一核对网格边序列，黄金矩形的方程和面积缩放。
    original=[(0,0),(2,0),(1,2),(0,1)]
    examples=(
        [(0,0),(0,4),(-4,2),(-2,0)],
        [(0,0),(4,0),(4,2),(2,3)],
        [(0,0),(2,0),(2,2),(1,3)],
        [(0,0),(4,0),(4,-2),(2,-3)],
    )
    def edges(points):
        return [sum((a-b)**2 for a,b in zip(u,v)) for u,v in zip(points,points[1:]+points[:1])]
    base=edges(original)
    matches=[]
    for index,polygon in enumerate(examples):
        sides=edges(polygon)
        for i in range(len(sides)):
            order=sides[i:]+sides[:i]
            valid=any(all(s*base[0]==seq[0]*v for s,v in zip(seq,base)) for seq in (order,order[::-1]))
            if valid:
                matches.append(index)
                break
    assert matches==[0]
    golden=(sp.sqrt(5)-1)/2
    equal(golden**2+golden-1)
    assert 0<golden<1 and Q(1,3)**2==Q(1,9)

    # w06–w07：从实际顶点取得边平方及格点定位，直角对应两分支。
    assert Q(6,9)*3==2
    base=side_squares(((3,1),(5,2),(0,2)))
    small=side_squares(((3,3),(4,4),(1,3)))
    assert {Q(x,y) for x,y in zip(base,small)}=={Q(5,2)}
    corner_cos = (p(-2,0).dot(p(1,1)))/(2*sp.sqrt(2))
    equal(corner_cos,sp.cos(3*sp.pi/4))
    B,C,A=(p(3,8),p(6,8),p(4,5))
    P,Q0=p(0,1),p(0,7)
    candidates=[p(6,2),p(6,3),p(6,4),p(7,3)]
    found=[i for i,R in enumerate(candidates) if dist2(R,P)==4*dist2(A,B) and dist2(R,Q0)==4*dist2(A,C)]
    assert 4*dist2(B,C)==dist2(P,Q0) and found==[1]
    assert sp.solve(x*(10-x)-16,x)==[2,8]

    # w08：已知边长、四条切线达到证明、两等价类数量和网格最大值。
    equal(Q(3,6)*(3+5),4)
    similar_cut_example()
    equal((1/sp.sqrt(5))**2+(2/sp.sqrt(5))**2,1)
    for angles,expected in (((52,48,80),4),((60,30,90),10)):
        a,b,c=angles
        types=Counter([tuple(sorted((a,b,c)))]*3+[tuple(sorted((a+b,b,c-b)))]*2)
        assert sum(comb(freq,2) for freq in types.values())==expected
    grid_similarity()

    # w09：求两条已知截线的真实交点。
    A,B,C,D=Y,p(-2,0),O,X
    F=A+Q(2,5)*(B-A)
    E=intersect(D,F,C,A)
    assert E==p(0,Q(1,3))


def geometric_triangle_counts(alpha, delta):
    # 五条直线由真实方向和截点确定，独立枚举三个非共点交点。
    chosen=p(Q(3,8),0)
    def direction(deg):
        if deg==90:
            return Y
        return p(1,tan(radians(deg)))
    lines=(
        (O,X),
        (O,direction(alpha)),
        (X,X+direction(-alpha)),
        (chosen,chosen+direction(alpha+delta)),
        (chosen,chosen+direction(delta)),
    )

    def angle_at(A,B,C):
        u,v=A-B,C-B
        up=tuple(float(x) for x in u)
        vp=tuple(float(x) for x in v)
        cosine=sum(a*b for a,b in zip(up,vp))/(hypot(*up)*hypot(*vp))
        return round(degrees(acos(max(-1,min(1,cosine)))),6)

    types=Counter()
    for triple in combinations(lines,3):
        vertices=[intersect(*left,*right) for left,right in combinations(triple,2)]
        A,B,C=vertices
        if abs(float(cross(B-A,C-A)))>1e-10:
            key=tuple(sorted((angle_at(A,B,C),angle_at(B,C,A),angle_at(C,A,B))))
            types[key]+=1
    assert types.total()==9
    return sum(comb(freq,2) for freq in types.values())


def workbook_late_checks():
    # w10–w14：各交点直接使用二维行列式求得。
    t=sp.symbols("t",positive=True)
    A,B,C=O,p(7,0),p(2,9)
    E=t*B
    G=intersect(E,E+C-B,A,C)
    D=intersect(G,G+C-E,A,B)
    assert G==t*C and D==t*t*B
    E,F=p(-2,1),p(10,0)
    A,B,C=p(2,1),O,p(8,0)
    # 选 A 的顶部高度为 1，构造两底边和 D 的共线关系。
    D=(A+C)/2
    F=p(12,0)
    G=intersect(D,F,A,B)
    assert G==3*A/4 and intersect(D,F,A,A+X)==E
    A,B,C=O,p(2,5),p(17,3)
    D=(B+C)/2
    E=D/3
    assert intersect(B,E,A,C)==C/5
    A,B,C=p(3,9),O,p(12,1)
    M=(A+C)/2
    G=intersect(A,C/3,B,M)
    H=intersect(A,2*C/3,B,M)
    assert G==M/2 and H==4*M/5
    assert intersect(O,p(t,1),X,Y)[0]*2==intersect(p(t,0),p(2*t,1),X,Y)[0]

    # w15：直角比例、两组梯形分点、角谱位置和边角边。
    equal(sp.sqrt(3**2+4**2)*Q(2,3),Q(10,3))
    C=p(8,0)
    A=2*p(1,sp.sqrt(3))
    D=p(A[0],0)
    E=A*(C.dot(A)/A.dot(A))
    equal(area(O,D,E)*4,area(O,A,C))
    equal(dist2(D,E)*4,dist2(A,C))
    assert geometric_triangle_counts(25,41)==3
    assert geometric_triangle_counts(30,60)==13
    x=sp.symbols("x")
    solutions=sp.solve(3*x-2*(7-x),x)+sp.solve(x*(7-x)-6,x)
    assert set(solutions)=={1,Q(14,5),6} and all(0<sol<7 for sol in solutions)
    B,C,D=p(10,0),p(3,4),p(Q(5,2),0)
    equal(dist2(O,C),sp.sqrt(dist2(O,B)*dist2(O,D)))
    assert side_squares(((0,0),(3,4),(Q(5,2),0)))==tuple(Q(q,4) for q in side_squares(((0,0),(10,0),(3,4))))

    # w16–w17：长度与角度条件的精确参数例。
    A,B,C,D=p(Q(3,2),3),O,2*X,X
    E=intersect(B,A,D,D+Y)
    F=intersect(E,C,A,D)
    equal(dist2(E,C),dist2(E,B))
    equal(dist2(A,D),dist2(A,C))
    assert {sp.simplify(u/v) for u,v in ((dist2(A,B),dist2(F,C)),(dist2(B,C),dist2(C,D)),(dist2(A,C),dist2(F,D)))}=={4}
    A=p(5,5)
    for d0 in (1,2,3,4):
        e0=Q(50,10-d0)
        AD,AE=p(d0,0)-A,p(e0,0)-A
        equal(cross(AD,AE),AD.dot(AE))
        equal(e0*(10-d0),50)
    A,B,C=O,X,p(Q(1,2),sp.sqrt(3)/2)
    D,E=C/3,B/2
    equal(dist2(B,D),4*dist2(E,D))

    # w18–w23：面积的直接计算和两个相似比的根。
    A,B,C=O,p(8,10),p(1,12)
    E,F=Q(3,7)*B,Q(3,7)*C
    equal(area(A,E,F)/area(A,B,C),dist2(E,F)/dist2(B,C))
    equal(area(E,B,C),area(F,B,C))
    E,C,G=p(-10,0),p(5,0),p(10,Q(20,3))
    assert (E+G)/2==p(0,Q(10,3))
    assert ((E+G)/2+G)/2==p(5,5)
    equal(area(E,C,G),50)
    golden=(sp.sqrt(5)-1)/2
    equal(golden*golden+golden,1)
    equal((1+golden)**2,(3+sp.sqrt(5))/2)
    assert sp.solve(6*x*x-13*x+6,x)==[Q(2,3),Q(3,2)]
    area_ratio=Q(1,3)**2
    assert area_ratio==Q(1,9)
    equal(4/sp.sqrt(2),2*sp.sqrt(2))
    assert sp.solve(7*x-7*(1-x)-5,x)==[Q(6,7)]
    equal(4*Q(6,7),Q(24,7))
    A,B,C,D=p(4,4),O,8*X,p(8,4)
    # 取余角构造两个相似直角三角形的数值核对。
    equal(dist2(A,B)/dist2(C,D), (C-B)[0]/(D-A)[0])


def additional_checks():
    # 变式、比例中项及平行截线的结果。
    assert [Q(k,11)*33 for k in (4,7)]==[12,21]
    assert {(2*(sum(row)-row[0])/row[0]) for row in ((1,1,-2),(1,1,1))}=={-2,4}
    assert side_squares(((0,0),(2,0),(1,3)))==(4,10,10)
    assert side_squares(((1,0),(1,4),(-5,2)))==(16,40,40)
    assert Q(6+5-14,7-3)==-Q(3,4)
    assert sp.sqrt(6*24)==12
    q=25*(sp.sqrt(5)-1)
    equal(q*q,50*(50-q))
    equal(2*q-50,50*(sp.sqrt(5)-2))
    assert 8/Q(2,5)==20
    assert 28*Q(6,21)==8 and 28*Q(15,21)==20
    assert Q(2,3)**2==Q(4,9)
    assert 20*Q(3,5)==12 and 1-Q(3,5)**2==Q(16,25)
    assert Q(192,4**4)==Q(3,4)
    assert sp.sqrt(9*49)==21 and 9+2*21+49==100

    # c01：由六块的真实顶点计算面积。c02：独立穷尽两边对应并去重。
    A,B,C=p(0,0),p(12,0),p(0,12)
    P=p(2,4)
    def quadrilateral(points):
        return abs(sum(cross(*edge) for edge in zip(points,points[1:]+points[:1])))/2
    shapes=(
        [O,p(2,0),P,p(0,4)],
        [p(0,6),p(0,12),p(2,10),P],
        [p(6,0),p(12,0),p(8,4),P],
    )
    assert sorted(quadrilateral(shape) for shape in shapes)==[8,12,24]
    equal(area(A,B,C),72)
    x=sp.symbols("x")
    for h,k,L,expected in ((2,3,3,1),(2,2,4,1),(1,4,4,2),(2,3,5,2),(2,2,5,3),(2,3,7,3)):
        compared=set()
        candidate={Q(h*L,h+k),*sp.solve(x*(L-x)-h*k,x)}
        for root in candidate:
            if root.is_real and 0<root<L:
                h2=[h,root]
                k2=[k,L-root]
                if any(sp.simplify(h2[0]*u[1]-h2[1]*u[0])==0 for u in permutations(k2)):
                    compared.add(root)
        assert len(compared)==expected


def verify_lec01(data):
    handout_checks()
    workbook_early_checks()
    workbook_late_checks()
    additional_checks()
    questions={row["id"]:row for row in data["questions"]}
    assert questions.keys()==EXPECTED.keys()
    for qid,row in questions.items():
        signature=sha256("\n".join(row[key] for key in ("stem","answer","level3_solution")).encode()).hexdigest()
        assert signature==EXPECTED[qid],f"lec01/{qid} 的题干、答案或解析与已复核版本不同"


EXPECTED = {
    "h01": "cda61193e6b0b7e7013901786bd4fc97f59f207ca9115aca381f552d8f038fa9",
    "h02": "8d3d33b505dba5ffab5cc801bab3f6fe87af28571b35ef672db9705aeb8b3b39",
    "h03": "67f4c036f913f0db528c5f9eb2bb753e25f83b629f233cb21931c624821b2b1c",
    "h04": "a3c69dfca3ef474dcba7bab2c96db3e2c85a5ffc191ff20330e3e0d8fb87bddd",
    "h05": "2a843e8c9f7d6810800e9232c0142b858ae1b3cda871259f483a832c7deaa791",
    "h06": "4e81f1a1ecce71c7c5e3bd789166f8d6ad929a6e25766dc47206a9a370039e17",
    "h07": "1e4dd3b68b4bb7489e1a76073a73474ffa779975ecb9dc10025b7718cdb48a88",
    "h08": "963f1ba0f374e2d6f7d5e254cf779c30b4b90102465f4112bef97860b64b7791",
    "h09": "232572bf4c281207c4c3d70fa052816651e0652f9a62dfbe9eae12ac7121c727",
    "h10": "da0537098eab15d9ce1c2d28a51287c9d3b87c740b942a94c0dab5b34c316d9b",
    "h11": "a4e56246342b195762d9f92edf2d95591e41657e84fa27d229cd8877aca217ce",
    "h12": "d0aeb8c5f04baa150e9ebbf4ef2476d008217afcfc32cb907b268111895e89fa",
    "w01": "d9700165348e53af345d093318cc44c74c4dab7e5d407282532a694ab71bb188",
    "w02": "468669e427fdbf1a5edb23ce6f1c254447f8366c76643a5c7149069d49ffd111",
    "w03": "12bfb1e4c0d3e26a5febcacf0d8a0077756c647c7fd045b435bed9a9e2ffe1d8",
    "w04": "1fd2a7bca5cec01ad1fa5900a4cb5b0d49405271e0676012b78f00247e5c44d2",
    "w05": "a69afe7161de211fabd1dcbdeb7113064d3ff5170782fa28a2836644b4092fdd",
    "w06": "235ba23d2b40e745b9ca89383537f43349ae82de3de6804556249251aaa39304",
    "w07": "b2c06eb8dbb65611d00b0c040c9fbd16c5151076640a6cb79443b410ade14d94",
    "w08": "d008780e3626814a8e4ea2d94b103218fd2e795efacfbe5828789621845831ca",
    "w09": "36d60ee428fb6592ec5780ef01f38880755c96c35090a62029277e2edba8c18a",
    "w10": "c05e0bdbfdd2fbd41acc3daa2fba54562b68b28d77c5560faf38668c6f25b4b7",
    "w11": "bc87382bf8e65163b7973dd9fb9c52ab345397aad93289e0eaa9f38ceb46ec87",
    "w12": "b261507af5d7585906dc853afc1ceb70cc75717b053565f57297d2ddd6630304",
    "w13": "3a7c3930b9fbe08143582eee4a0a8811b93da305572a4c894d1d4ace968461ee",
    "w14": "f7441f385902514d5747946e7e7c447333ccf1a6966b5c699843544ace5a0302",
    "w15": "57faf3ac19c2bc25d8c1df226c182806fb9ef1118f4bdd8e76f798e24391e545",
    "w16": "72ecd5088483df70ae6c37d8fa85fd0a3823e06bf7d5cc10ddfebe1d2e397480",
    "w17": "db3c4eb10443c13b79594e22d23ca846c2f977acb6f925a3e31f4edfd0b4a543",
    "w18": "b334ef38c15a09a54eea50e2c3cd525389bb53ba362cbaf2f9a7557de17f6629",
    "w19": "4c10a88a9888a8fae7c1dffd2bd3a107a9b55888bfc5e5658b71c6932940bdc9",
    "w20": "24e022d090390bd63d392f4a5822446f456257218d7ad5792f332a52e598d9e2",
    "w21": "428c9ca78ea569430c6d074b42964270920281d259d9cdff488d71f008b0789a",
    "w22": "583ad192614082cbcacd8503929d463a62fd00629e2c0d7aefdcfe386a6e88da",
    "w23": "237e10ee3842c1affc76e85421c06dc3c9e0c8fd395c69b2d393ed7df75dbdd8",
    "v01": "95fc50962dcde593fcbe5167265eac872302883dda536dba247709eabb3a4e4a",
    "v02": "b274ffee869bafd4ca0f37a1e8f920b2d439ed6d1d4f66710e9d5db022b655ea",
    "v03": "f6386b2d56206c36a97569c5bd6ddf7ff5e5e35be529e248de3eaeb18bc502ea",
    "e11": "38d72818e74d8b0777d2ef6c9ba1ddadcaf803f94bed0a5cb0b9621bff128470",
    "e12": "60b0e7f1cf613a1894d771437098171bb28b6f53b605957743aeae597737efbf",
    "e13": "30f9d89bc2ede81189c79ccd78005d456823f01d9b429243b87630e76b9c101e",
    "e21": "caf65f0e249a6581b163134bbd63f115a0f53ac9288e325b525f831bbb38b61b",
    "e22": "2c22723092dc9868e3817adbd270562c3952a660b7637c2c1929e9b8948a3f23",
    "e23": "a6d7081672dd564753fce490b1042b077f76289b8781058f30824585c8fd275e",
    "e31": "4903f9e9a07b223c131fad97089068f4bc45b1a8c7703e86db60f69793812c07",
    "e32": "5ebd190a958fbc6878b93793cfc383c6c6d7f9950f5d71648ae466ecdd6e9b42",
    "e33": "12a772e26935c3cacc94afe6d1c297f1832fe13c706b562c3d3fed5fd1560fbd",
    "c01": "a50f833abf542ccc5a0b1287ed2ddd7f15c0c509df6a29fe3c3e2ed1629e0723",
    "c02": "df4a0235439ca52450e459e2f997854a0f2db41276b841cfb9c245d9cd8b5575",
}
