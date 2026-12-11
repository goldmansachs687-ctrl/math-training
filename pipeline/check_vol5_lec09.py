"""验算两圆位置、公共弦、公切线和夹圆的独立坐标程序。"""

from hashlib import sha256
from itertools import combinations, product
from math import acos, degrees, hypot

import sympy as sp


Q = sp.Rational


def equal(left, right=0):
    assert sp.simplify(left-right)==0,(left,right)


def p(x,y):
    return sp.Matrix((x,y))


def squared(vector):
    return sp.expand(vector.dot(vector))


def normal(vector):
    return p(-vector[1],vector[0])


def cross(a,b):
    return a[0]*b[1]-a[1]*b[0]


def intersection(A,B,C,D):
    return sp.simplify(A+cross(C-A,D-C)/cross(B-A,D-C)*(B-A))


def other_crossing(P,ray,center):
    """P 已在圆上，返回沿 ray 所在直线的另一交点。"""
    return sp.simplify(P-2*(P-center).dot(ray)/squared(ray)*ray)


def disc_intersections(distance, radius1, radius2):
    """用将连心线作为横轴的坐标式，计算圆的交点个数。"""
    if distance == 0:
        return sp.oo if radius1==radius2 else 0
    x = (distance**2+radius1**2-radius2**2)/(2*distance)
    y2=radius1**2-x*x
    return 2 if y2>0 else 1 if y2==0 else 0


def tangent_candidates(radius):
    radius=sp.sympify(radius)
    distances={radius+1,abs(radius-1)}-{0}
    return sum(disc_intersections(2,a,b) for a,b in product(distances,repeat=2))


def angle(a,b):
    A,B=tuple(map(float,a)),tuple(map(float,b))
    cosine=sum(u*v for u,v in zip(A,B))/(hypot(*A)*hypot(*B))
    return degrees(acos(max(-1,min(1,cosine))))


O=p(0,0)
X=p(1,0)
Y=p(0,1)


def handout_checks():
    # h01：解析交点计算，分辨和、差两个相切端点。
    for distance,radius1,radius2,expected in ((4,1,3,1),(2,3,1,1),(6,2,3,0),(3,1,3,2)):
        assert disc_intersections(Q(distance),radius1,radius2)==expected
    assert disc_intersections(Q(6),10,4)==disc_intersections(Q(14),10,4)==1
    assert sp.solve(sp.Symbol("x")**2-4*sp.Symbol("x")+3)==[1,3]
    assert squared(p(-sp.sqrt(3),1))==4

    # h02：旋转圆心的余弦方程和两单位圆的相切中心计数。
    c=sp.symbols("c",real=True)
    assert sp.solve(34+30*c-4**2,c)==[-Q(3,5)]
    assert sp.solve(34+30*c-2**2,c)==[-1]
    assert disc_intersections(3,Q(5),4)+disc_intersections(3,Q(5),2)==3
    assert tangent_candidates(3)==6

    # h03：直接建模两垂杆与对角线相交坐标。
    a,b=sp.symbols("a b",positive=True)
    A,B,C,D=O,p(a+b,0),p(0,a),p(a+b,b)
    P=intersection(A,D,B,C)
    equal(squared(P-B/2),((a+b)/2-P[1])**2)
    assert P==p(a,a*b/(a+b))

    # h04–h05：在具有精确共同弦的圆组上计算所有割线交点。
    O1,O2=O,5*X
    A,B=p(Q(18,5),Q(24,5)),p(Q(18,5),-Q(24,5))
    equal(squared(A-O1),36)
    equal(squared(A-O2),25)
    equal(squared(O1-O2),25)
    for C in (p(0,6),p(-6,0),p(Q(18,5),Q(24,5))*-1):
        D=other_crossing(A,C-A,O2)
        equal((D-O1).dot(C-B))
        for E in (p(0,-6),p(-6,0),p(6,0)):
            if C==E:
                continue
            F=other_crossing(B,E-B,O2)
            equal(cross(E-C,F-D))
    E=p(-6,0)
    D,F=other_crossing(A,E-A,O2),other_crossing(B,E-B,O2)
    equal((F-D).dot(E-O1))

    # h06：独立用两圆各自的二次式解出割线与公共弦的同幂点。
    t=sp.symbols("t",real=True)
    P=p(Q(18,5),Q(1))
    ray=p(3,4)
    C,D=sorted(sp.solve(squared(P+t*ray-O1)-36,t),key=float)
    E,F=sorted(sp.solve(squared(P+t*ray-O2)-25,t),key=float)
    assert C<0<D and E<0<F
    equal((C-E)/E,(F-D)/D)
    equal(C*D,E*F)

    # h07：在精确圆上取交点，验证圆幂两等式与垂线等长。
    A,B=p(3,4),p(-5,0)
    O2=(A+B)/2
    P=intersection(A,A+normal(A),O,X)
    assert P==p(Q(25,3),0)
    C=other_crossing(B,X,O)
    D=other_crossing(B,X,O2)
    E=other_crossing(A,P-A,O2)
    equal(squared(A-P)*squared(D-P),squared(E-P)*squared(C-P))
    equal(squared(A-D),squared(A-E))

    # h08–h09：直接由圆心到弦的垂距和投影求长。
    r1,r2=sp.sqrt(6**2-2**2),sp.sqrt(4**2-2**2)
    assert {r1+r2,r1-r2}=={4*sp.sqrt(2)+2*sp.sqrt(3),4*sp.sqrt(2)-2*sp.sqrt(3)}
    R,r=sp.symbols("R r",positive=True)
    assert sp.solve((R+r-2,R-r-2*sp.sin(sp.pi/6)),(R,r))=={R:Q(3,2),r:Q(1,2)}
    equal(2*sp.cos(sp.pi/6),sp.sqrt(3))
    equal(sp.sqrt(10**2-(2+3)**2),5*sp.sqrt(3))
    equal(2*sp.asin(Q(5,10)),sp.pi/3)

    # h10–h11：对切点 P 的割线任取方向，求两圆的对应切点。
    for slope in (Q(1,2),-Q(3,4),Q(7,3)):
        ray=p(1,slope)
        first,second=p(-7,0),p(3,0)
        A=other_crossing(O,ray,first)
        C=other_crossing(O,ray,second)
        equal(cross(A-first,C-second))
    B,C=O,12*X
    first,second=p(0,4),p(12,9)
    A=first+Q(4,13)*(second-first)
    assert squared(A-first)==16 and squared(A-second)==81
    equal((B-A).dot(C-A))
    for ray in (p(1,-1),p(2,3),p(3,-2)):
        E,F=other_crossing(A,ray,first),other_crossing(A,ray,second)
        equal((B-E).dot(C-F))

    # h12–h15：小圆的排列、圆心位置和相切时刻。
    row_top=[p(1+2*i,sp.sqrt(3)+1) for i in range(4)]
    row_bottom=[p(2+2*i,1) for i in range(4)]
    assert squared(row_top[0]-row_bottom[0])==4
    equal((row_bottom[-1][0]+1)*(row_top[0][1]+1),9*(2+sp.sqrt(3)))
    radius=sp.symbols("s",positive=True)
    assert sp.solve((12-radius)**2+36-(6+radius)**2,radius)==[4]
    equal(sp.pi*4**2,16*sp.pi)
    tops,bottoms=sp.symbols("t b",positive=True)
    equal((tops+bottoms)/2,tops/2+bottoms/2)
    t=sp.symbols("t",nonnegative=True)
    for border,times in ((t+2,[3,13]),(t,[Q(11,3),11])):
        assert sp.solve((11-2*t)**2-border**2,t)==times
        assert all(abs(11-2*value)==border.subs(t,value) for value in times)

    # h16–h17：直接求外接圆圆心以及外切点的纵坐标。
    A,B,C=p(5,7),O,8*X
    H=intersection(A,A+Y,B,B+normal(C-A))
    mid=(A+B)/2
    axis=mid+normal(B-A)
    centers=[]
    for Q0 in (C,H):
        half=(B+Q0)/2
        centers.append(intersection(mid,axis,half,half+normal(Q0-B)))
    equal(squared(A-centers[0]),squared(A-centers[1]))
    u,v=sp.symbols("u v",positive=True)
    first=p(0,u)
    second=p(2*sp.sqrt(u*v),v)
    T=(v*first+u*second)/(u+v)
    equal(squared(T-first),u*u)
    equal(squared(T-second),v*v)
    equal(2/T[1],1/u+1/v)


def workbook_checks():
    # w01：选择能实现图示五种关系的一组位置，用交点方程分类。
    assert [disc_intersections(d,5,2) for d in (Q(2),Q(3),Q(5),Q(7),Q(8))]==[0,1,2,1,0]

    # w02：直接求两个圆的四个割线交点。
    first,second=O,5*X
    A,B=p(Q(18,5),Q(24,5)),p(Q(18,5),-Q(24,5))
    C=other_crossing(B,p(1,2),first)
    E=other_crossing(B,p(1,2),second)
    D=other_crossing(A,p(3,1),first)
    F=other_crossing(A,p(3,1),second)
    assert E!=F and C!=D
    equal(cross(D-C,F-E))

    # w03：取有相同相交结构的圆方程，通过实际角向量计算。
    x=Q(25,14)
    y=sp.sqrt(25-x*x)
    P,Q0=p(x,-y),p(x,y)
    cut=Q(24,5)
    B,C=p(-Q(7,5),cut),p(Q(7,5),cut)
    D,A=p(7-sp.sqrt(49-cut*cut),cut),p(7+sp.sqrt(49-cut*cut),cut)
    assert B[0]<C[0]<D[0]<A[0]
    assert abs(angle(A-P,B-P)+angle(C-Q0,D-Q0)-180)<1e-9

    # w04–w06：两侧圆心距、切点中点与外切公切线平方关系。
    dist1,dist2=sp.sqrt(30**2-24**2),sp.sqrt(40**2-24**2)
    assert {24*(dist2+dist1)/2,24*(dist2-dist1)/2}=={600,168}
    t=sp.symbols("t",positive=True)
    assert sp.solve(t*(t+9)-6**2,t)==[3]
    assert sp.solve((5*t)**2-(3*t-2*t)**2-(4*sp.sqrt(6))**2,t)==[2]

    # w07–w08：内切割线的位似比例和钢球的极值尺寸。
    first,second=p(-9,0),p(-6,0)
    A=other_crossing(O,p(-1,2),first)
    B=other_crossing(O,p(-2,1),first)
    C=other_crossing(O,p(-1,2),second)
    D=other_crossing(O,p(-2,1),second)
    equal(squared(A-B)/squared(C-D),Q(9,4))
    equal(2*5+sp.sqrt(10**2-(16-2*5)**2),18)

    # w09–w11：圆心可行域的极值与相切分类。
    t=sp.symbols("t",real=True)
    assert sp.solve((16-t)**2+(9-t)**2-(9+t)**2,t)==[4,64]
    big=p(9,9)
    small=(p(21,4),p(21,14))
    assert all(squared(x-big)==13**2 for x in small)
    assert squared(small[0]-small[1])>8**2
    assert all(disc_intersections(Q(d),5,2)==1 for d in (3,7))
    assert all(disc_intersections(Q(5),6,r)==1 for r in (1,11))

    # w12：求两条内公切线与外公切线的真实交点，再镜像得到 K。
    first,second=p(0,4),p(20,9)
    axis=second-first
    length2=squared(axis)
    straight=normal(axis)
    crossings=[]
    for sign in (-1,1):
        n=(13*axis+sign*sp.sqrt(length2-13**2)*straight)/length2
        equal(squared(n),1)
        equal(n.dot(axis),13)
        crossings.append(p((4+n.dot(first))/n[0],0))
    I,J=sorted(crossings,key=lambda point:float(point[0]))
    K=sp.simplify(first+2*(I-first).dot(axis)/length2*axis-(I-first))
    equal(squared(J-K),20**2)

    # w13–w15：圆心菱形与覆盖圆的具体可行上界。
    diameter=sp.symbols("a",positive=True)
    first,second=p(-diameter/4,0),p(diameter/4,0)
    upper,lower=p(0,diameter/3),p(0,-diameter/3)
    for side,touch in product((first,second),(upper,lower)):
        equal(squared(side-touch),(diameter/4+diameter/6)**2)
    equal(abs(cross(second-first,upper-lower))/2,diameter**2/6)
    assert sp.solve(25+t*t-(15-t)**2,t)==[Q(20,3)]
    cover=p(0,Q(20,3))
    for point,r in ((5*X,5),(-5*X,5),(12*Y,8)):
        equal(sp.sqrt(squared(cover-point))+r,Q(40,3))
    small=Q(36,25)
    centers=(p(0,4),p(12,9),p(Q(24,5),small))
    for (u,r),(v,s) in combinations(zip(centers,(4,9,small)),2):
        equal(squared(u-v),(r+s)**2)


def additional_checks():
    # 变式与拓展的接触位置、数字与单位。
    assert [disc_intersections(Q(d),8,3) for d in (4,5,7,11,12)]==[0,1,2,1,0]
    v=p(5,12)
    assert squared(v)==13**2 and squared(v-14*X)==15**2
    equal(sp.sqrt(15**2-(12-3)**2),12)
    t=sp.symbols("t",real=True)
    assert sorted(sp.solve((12-t)**2-7**2,t)+sp.solve((12-t)**2-3**2,t))==[5,9,15,19]
    assert [disc_intersections(Q(t),4,4) for t in (0,2,8,9)]==[sp.oo,2,1,0]
    assert sp.sqrt(13**2-12**2)==5 and sp.sqrt(13**2-5**2)==12
    for dist in (2*sp.sqrt(21)+3,2*sp.sqrt(21)-3):
        line=(dist**2+5**2-10**2)/(2*dist)
        equal(2*sp.sqrt(sp.simplify(25-line**2)),8)
    assert sp.solve(t*(t+21)-100,t)==[-25,4]
    equal(18*(1+Q(5,12)),Q(51,2))
    equal((4*4+2+4)*(4+sp.sqrt(4**2-2**2)),44*(2+sp.sqrt(3)))
    assert sp.solve((9-t)**2+Q(81,4)-(Q(9,2)+t)**2,t)==[3]
    equal(1/sp.sqrt(Q(36,25)),1/sp.sqrt(4)+1/sp.sqrt(9))

    # 二试 1：逐个求圆心交点数，覆盖两处临界值及两侧。
    for radius,count in ((Q(1,2),4),(1,2),(Q(7,4),4),(2,5),(4,6)):
        assert tangent_candidates(radius)==count

    # 二试 2：精确验证切触与最优半径公式；整数网格再检查必要下界。
    for r,R in ((1,1),(2,4),(5,8),(6,17)):
        height=sp.sqrt(R**2+2*R*r)
        K=R+height-r
        y=sp.simplify((K**2-r**2)/(2*K))
        limit=sp.simplify(R+height-y)
        assert 0<y<height
        equal((limit-r)**2-y*y,r*r)
        equal((limit-R)**2,(height-y)**2)
        H=float(height)
        numeric_limit=float(limit)
        for x0,y0 in product(range(-r,r+1),range(0,int(H)+2)):
            assert max(r+hypot(x0-r,y0),r+hypot(x0+r,y0),R+hypot(x0,y0-H))>=numeric_limit-1e-11


def check_reading():
    """复算趣味阅读所涉面额方案的最少张数平均。"""
    for cap,denominations,total in ((99,(1,5,16,23,33),329),(499,(1,5,10,25,100,200),2950),
                                     (499,(1,5,10,25,83,100,200),2289)):
        minimum=[0]
        for amount in range(1,cap+1):
            minimum.append(1+min(minimum[amount-value] for value in denominations if value<=amount))
        assert sum(minimum)==total


def verify_lec09(data):
    handout_checks()
    workbook_checks()
    additional_checks()
    check_reading()
    questions={q["id"]:q for q in data["questions"]}
    assert questions.keys()==EXPECTED.keys(), "lec09 题号集合与已复核清单不符"
    for id_,q in questions.items():
        digest=sha256("\n".join(q[field] for field in ("stem","answer","level3_solution")).encode()).hexdigest()
        assert digest==EXPECTED[id_],f"lec09/{id_} 的题干、答案或解析与已复核版本不同"


EXPECTED = {
    "h01": "52f51e8b103f4cd337bd7c49505e8a759fe41f688d7d85b33c07d9339bbfdbf9",
    "h02": "7fd26823c4dcb1a302283500cc055fa0764e9be0cc0c9226b411fc935fd318fa",
    "h03": "fd3c3a7be567420432e94ce8996448b114054b3e8b3ae80955bfff59381f963b",
    "h04": "23cdc9422720bf68e83459eec8837504d9debafb34538a8b55b5d34a98b46318",
    "h05": "6fcf4aeff10ab30ee6295c23f63b05016169398d4fb2933237fa768200b726d4",
    "h06": "cc1f548b2546c580dcac1db77759407dd2666e5bbcea1f0624e222417f2b5960",
    "h07": "e23c0e4770fd686f6f12a57920d41ab07f87ffbce940e2dd7022d5281263218d",
    "h08": "503d0418a1d8b33a504de09802b7f8ab5d80f6fcb4cfa3b9e47224eb1d039c4d",
    "h09": "bbf0c5a6a5f41ad2951624ac53cafee24c3fd95ec94a1fab543f39ee69650619",
    "h10": "0c0ea6c988005580013db65714ce27bb52e79350132bf789497339b53cd6af8c",
    "h11": "58933e8a90a8f8ac84bda86724b9dd7b9a95e09e071689691cecbd6e67c67c65",
    "h12": "21e90ce1edf6acb2b3fc964b63b1a8155a61c3385c4bd50c4c3c10c4bd1cfaca",
    "h13": "b02664033d2dd9df46d1c707934c4b5a2819a01b1e18453ac61c0881d359faac",
    "h14": "bf7ec326073644a9db9fa3a620cff6c6824e8e7020fa1bcb8f177261eba03551",
    "h15": "d2a74a13bce13d07e62e6902df11b1d0dc720fb1a030daad84e61478fc260e33",
    "h16": "2b5a84360d2d4b1de0f475e21629ecbc498d96198a391b3cb4ffaf7d717b2239",
    "h17": "f102c7b3ca31e48a4895a3291a9046dea57b8e92baff3f6ffffcf89bfcb088e2",
    "w01": "057e6be659e45c43337e0fea24bc610905ca13436bc438282bc500b7482e1f6e",
    "w02": "c20e567d342f94edbf6870d2d8605b2cebe5d19fb23d28811a3a98395eee83f4",
    "w03": "807c3b343f275253affcfad0ed8efb21ff727c4983e5fdd8078f6b5a94dcd6a8",
    "w04": "2b52d27a4155c7336921d48b9ffa539c416161278ee8bf9220b479b6f0ca5d00",
    "w05": "5ee6eaffff62a50a122406b61c06cd5a114ab35a8e9184e2ed64d888a9d0685e",
    "w06": "6e2fce027fdda72e4cadfcde1a3b2f4186acbd67436a1e874ddbf61c5cbb16d1",
    "w07": "b8d93f7ec02c010d19a268e1b362827ec2b48b9e1e3ccaeb089a6367fa37ed05",
    "w08": "7cd0c6f271eefa8f985b3e0a934f0e389bddbb976378c0c477b9d6dd53b8b914",
    "w09": "09fa6ef6314f006a8b5f2c295cde0d2995020afb8a48bfc2cd6ba1677a5db7e5",
    "w10": "577a602a84d71140ead9e946d465df51b0f0d5ea853ec8964cf08d64d6084986",
    "w11": "f5cb96983f35d84cb144d796c8fa93cf2a13ffa6a098822b5f03c539da7c6225",
    "w12": "2956170acc9800fc0eb32a9ef3240faf79dd80d490ad2786a93a40590802e4bc",
    "w13": "d0ebd0bc758387a548a96b3b4479402b78a0f34e28a4cc1f9eb03d202a72d5ef",
    "w14": "67e2f887f08322ac9a1e4a3dc35aa5083a6e733b7fbb1f7abb08ce69c091bb48",
    "w15": "a9718680953f2f1c699c6ab18379b33e825f6c0c9ec418d3081150f7b9292fd8",
    "v01": "bfe41ac6c0a9f433abd93ee3b70280fd60a6dd22a186b4f77e8035b256d782f9",
    "v02": "93943fd6ecced8d24e7eed650ab3f273524c9114b4e531038aaefc80ad069945",
    "v03": "75a3698ecaa5c22b84936cc1c88ca8b7841a13ecb8d6c66ede617c16402e7d00",
    "e11": "a68faefe3519f1637667532497a2b8d632841af1274b2c1e6f9f3fdf5ca07d45",
    "e12": "0f51d4f52eb2f4c150152b0963dc18a9381900cadec10b4afc9f93f102fda4ba",
    "e13": "53a6f0dcac7151752e865f32f150a88e4ab45c924bd587cf4bc5a42f45ed2d46",
    "e21": "3aee2f79dcd3cd3f76bb52e45ef1dfa42053181e98726330a38df086fd98bfd7",
    "e22": "1ee60fa83fb7bdb6324f603496df681779106870fc095b03fbfe786b45496886",
    "e23": "16052bbc1d87f6729b7f2534a567a04b279c9acf390adc143591546e1ec81d00",
    "e31": "87dba303911ba160bfa9a52d3f08ef57f01ceec03c84e67109adcf02bbe0324c",
    "e32": "6fad8ffe3beb76163831ef879fbd81708078b275c508159be14d8ef3b43c05e3",
    "e33": "348ce9133580a45a612834b945940b9b416282d51e16ef2441dbea760fc011dd",
    "c01": "8957eba86f57fcd74a239ad1569899629e5a7bea4389b3a9e060dd626d0af6b6",
    "c02": "aef69f6cf9732773a64a89c5994334806f598037a98080adbec9b8d3e869915f",
}
