"""独立验算第 4 期上册等腰三角形和勾股定理两讲。"""

from collections import Counter
from hashlib import sha256
from itertools import combinations, product

import sympy as sp


Q = sp.Rational
ROOT3 = sp.sqrt(3)


def equal(left, right=0):
    assert sp.simplify(left-right)==0, (left,right)


def distance2(first, second):
    return sp.expand(sum((u-v)**2 for u,v in zip(first,second)))


def area2(first, second, third):
    vectors=sp.Matrix([[second[i]-first[i],third[i]-first[i]] for i in range(2)])
    return abs(vectors.det())


def right(sides):
    a,b,c=sorted(sides)
    return a+b>c and a*a+b*b==c*c


def isosceles(sides):
    a,b,c=sorted(sides)
    return a+b>c and (a==b or b==c)


def apex_angles(angles):
    a,b,c=angles
    return next((entry for entry in angles if angles.count(entry)==1),None) if len(set(angles))<=2 else None


def split_angles(top,left,right):
    """分割线从一个顶点出发时，枚举两边至少一对等角的分割。"""
    answers=set()
    left,right,top=map(sp.sympify,(left,right,top))
    for t in {left,(180-left)/2,180-2*left}:
        s=top-t
        if not 0<t<top or not s in {right,(180-right)/2,180-2*right}:
            continue
        parts=((t,left,180-t-left),(s,right,180-s-right))
        if all(min(part)>0 for part in parts):
            answers.add((t,*(apex_angles(part) for part in parts)))
    return answers


def check_01_handout():
    a,b,x,t=sp.symbols("a b x t", real=True)
    # 例 1：从两个底角、夹角和与夹角差分别重算。
    equal((180-a)/2+a/2,90)
    equal(180-b-(130-2*b)-(180-(130-2*b))/2,25)
    equal(((180-a)/2-(180-a-50)/2),25)

    # 例 2：全枚举每个原三角形顶点及两边的三种等角方式。
    all_valid=set()
    for left_base,right_base in product((b,(180-b)/2),repeat=2):
        for beta in sp.solve(left_base+right_base-180+2*b,b):
            if 0<beta<90:
                all_valid.add(beta)
    for u,v in product((180-2*b,4*b-180),(3*b-180,(3*b-180)/2)):
        for beta in sp.solve(u-v,b):
            if 0<u.subs(b,beta)<beta<90:
                all_valid.add(beta)
    assert all_valid=={36,45,72,Q(540,7)}
    for beta in all_valid:
        angles=(180-2*beta,beta,beta)
        assert any(split_angles(angles[i],*(v for j,v in enumerate(angles) if j!=i)) for i in range(3))

    # 例 3–4：两次正弦关系和外心坐标的精确角验证。
    equal(2*sp.sin(2*sp.pi/3),ROOT3)
    sin40,cos40=sp.sin(2*sp.pi/9),sp.cos(2*sp.pi/9)
    A=(0,0)
    B=(-sin40,cos40)
    C=(sin40,cos40)
    O=(0,1/(2*cos40))
    d=2*sp.cos(4*sp.pi/9)
    D=(-d*sin40,d*cos40)
    assert abs(float(sp.N(distance2(A,O)-distance2(B,O))))<1e-12
    assert abs(float(sp.N(distance2(C,D)-1)))<1e-12
    assert abs(float(sp.N((O[1]-D[1])**2-3*D[0]**2)))<1e-12
    assert O[1].evalf()>D[1].evalf()

    # 例 5–7：实际旋转矩阵、反射合成与角参数。
    rot60=sp.Matrix([[Q(1,2),-ROOT3/2],[ROOT3/2,Q(1,2)]])
    equilateral=tuple(sp.Matrix(p) for p in ((1,ROOT3),(0,0),(2,0)))
    A,B,C=equilateral
    centroid=(A+B+C)/3
    rotate=lambda point: centroid+rot60**2*(point-centroid)
    assert all(sp.simplify(rotate(old)-new)==sp.zeros(2,1)
               for old,new in ((C,A),(A,B),(B,C)))
    D=C+t*(B-C)
    E=A+t*(C-A)
    assert sp.simplify(rotate(D)-E)==sp.zeros(2,1)
    assert sp.cos(sp.pi/3)==Q(1,2)
    start=sp.Matrix([0,-2])
    assert sp.simplify(rot60**2*start)==sp.Matrix([ROOT3,1])
    assert 3+1==4
    equal(sum((190-x,x-60,50)),180)
    assert (190-150,150-60,50)==(40,90,50)
    isocandidates=set(sp.solve(190-x-50,x)+sp.solve(x-60-50,x)+sp.solve(190-x-(x-60),x))
    assert isocandidates=={110,125,140}

    # 例 8–9：检验图示符号分支、反例与等边构造。
    rot_minus=rot60.T
    A,B,C=sp.Matrix([0,3]),sp.Matrix([-1,0]),sp.Matrix([1,0])
    u,v=sp.symbols("u v", real=True)
    match=sp.solve(B+u*rot_minus*(A-B)-C-v*rot_minus*(A-C),(u,v))
    equal(match[u]+match[v],1)
    A,B,C,D=(0,1/ROOT3),(-1,0),(1,0),(0,-1/ROOT3)
    equal(distance2(A,B),distance2(D,B))
    equal(distance2(A,B),distance2(D,C))
    R=(-1,ROOT3)
    Q0=(1+2*t,ROOT3)
    P=(t,-ROOT3*t)
    equal(distance2(P,R),distance2(P,Q0))
    equal(distance2(P,R),distance2(R,Q0))

    # 拓展 1–3：等长链、网格计数和平面点的完全有限候选。
    radii=[sp.sin(i*sp.pi/18)/sp.sin(sp.pi/18) for i in range(1,11)]
    assert all(float(radii[i].evalf())>float(radii[i-2].evalf()) for i in range(2,9))
    equal(radii[9],radii[7])
    assert 180-5*10==130
    assert sp.binomial(5,3)==10
    grid=[point for point in product(range(3),repeat=2) if point!=(1,1)]
    assert sum(1 for p,q,r in combinations(grid,3)
               if len({distance2(p,q),distance2(q,r),distance2(p,r)})<3 and area2(p,q,r)>0)==20
    equilateral=[(0,0),(1,0),(Q(1,2),ROOT3/2)]
    square=[(0,0),(1,0),(1,1),(0,1)]
    for fixed,expected in ((equilateral,10),(square,9)):
        assert len(solve_equidistant_points(fixed))==expected

    # 拓展 4：四类分割逐块验证等腰且铺满。
    check_dissections()

    # 拓展 5–8：轴反射、面积归一、中线差与半角公式。
    central,offset,h,height=sp.symbols("central offset h height", real=True)
    equal(distance2((0,height),(-offset,0)),distance2((0,height),(offset,0)))
    equal(distance2((0,height),(-central,h)),distance2((0,height),(central,h)))
    equal(a*b/2-b*a/2)
    equal((2*a*a+2*x*x-b*b)-(2*b*b+2*x*x-a*a),3*(a*a-b*b))
    z=sp.symbols("z",positive=True)
    equal((b/(z+b)-a/(z+a))*(z+b)*(z+a),z*(b-a))


def solve_equidistant_points(vertices):
    # 每一边所对应的三个候选轨迹分别是中垂线与两端点的单位圆。
    x,y=sp.symbols("x y", real=True)
    vertex_distances=[distance2((x,y),point) for point in vertices]
    loci=[(first-second,first-1,second-1)
          for first,second in zip(vertex_distances,vertex_distances[1:]+vertex_distances[:1])]
    matches=set()
    for branch in product(range(3),repeat=len(loci)):
        algebra=[choices[i] for choices,i in zip(loci,branch)]
        for solved in sp.solve(algebra,(x,y),dict=True):
            if x not in solved or y not in solved:
                continue
            solution=(solved[x],solved[y])
            if any(v.is_real is not True for v in solution):
                continue
            if any(area2(solution,a,b)==0 for a,b in zip(vertices,vertices[1:]+vertices[:1])):
                continue
            matches.add(tuple(sp.simplify(value) for value in solution))
    return matches


def check_dissections():
    A=(Q(1,2),ROOT3/2)
    B=(0,0)
    C=(1,0)
    M=(Q(1,2),0)
    X=(Q(1,4),ROOT3/4)
    Y=(Q(3,4),ROOT3/4)
    D=(Q(1,3),ROOT3/3)
    E=(Q(2,3),0)
    F=(Q(1,2),ROOT3/6)
    standard=(((A,X,Y),(B,X,M),(C,Y,M),(X,Y,M)),
              ((A,X,M),(A,Y,M),(B,X,M),(C,Y,M)),
              ((B,D,E),(A,D,F),(C,E,F),(A,C,F)))
    for split in standard:
        equal(sum(area2(*piece) for piece in split),area2(A,B,C))
        for p,q,r in split:
            assert area2(p,q,r)>0
            assert len({distance2(p,q),distance2(q,r),distance2(r,p)})<=2
    x=20
    slices=((x,x,180-2*x),(60-x,180-x-60,2*x),
            (60-x,2*x,180-(60-x)-2*x),(x,60+x,180-x-(60+x)))
    assert all(len(set(piece))==2 and sum(piece)==180 for piece in slices)
    assert slices==((20,20,140),(40,100,40),(40,40,100),(20,80,80))


def check_01_workbook():
    # 预习测试 1–5：等角变换、中线三线合一和逐空结果。
    z,a,b,c,x,t=sp.symbols("z a b c x t", real=True)
    equal(180-2*z,180-z-z)
    equal(distance2((0,t),(-z,0)),distance2((0,t),(z,0)))
    assert 180-70-35==75
    assert {sum(row) for row in ((3,3,7),(3,7,7)) if isosceles(row)}=={17}
    assert {row[1] for row in ((1,4,4),(Q(5,2),Q(5,2),4)) if sum(row)==9 and isosceles(row)}=={4,Q(5,2)}
    assert {180//9,4*180//6}=={20,120}
    assert sp.reduce_inequalities([z>0,24-2*z>0,2*z>24-2*z],z).as_set()==sp.Interval.open(6,12)
    assert 20-24//2==8
    assert {i for i in (2,8) if isosceles((5,i,i))}=={8}
    assert 180/3==60 and sp.simplify((a/2)/(b/2)-a/b)==0
    assert sp.cos(sp.pi/3)==Q(1,2)
    equal((a+b)*sp.sin(sp.pi/3)-(7+4)*sp.sin(sp.pi/3),ROOT3*(a+b-11)/2)

    # 预习测试 6–12：以精确平方筛选，检验投影与面积。
    assert [i for i,sides in enumerate(((2,3,4),(3,4,5),(6,8,12),(ROOT3,2,sp.sqrt(5))),1)
            if right(sides)]==[2]
    assert {tuple(sorted(sides)) for sides in combinations((7,15,20,24,25),3) if right(sides)}=={
        (7,24,25),(15,20,25)
    }
    assert sum(right(sides) for sides in ((9,80,81),(8,15,17),(3,4,5),(13,60,61)))==2
    assert {i for i,sides in enumerate(((60,60,60),(30,60,90),(120,30,30),(40,80,60)),1)
            if 90 in sides}=={2}
    assert Q(9*12,15)==Q(36,5)
    assert Q(14**2-10**2,20)==Q(24,5)
    xp,yp=sp.symbols("xp yp",real=True)
    A,B,C=sp.Matrix([a/2,a*ROOT3/2]),sp.Matrix([0,0]),sp.Matrix([a,0])
    P=sp.Matrix([xp,yp])
    equal((P-A).dot((C-A)/a)+(P-B).dot((A-B)/a)+(P-C).dot((B-C)/a),3*a/2)

    # 复习巩固 1–7：两类外角、折线角和与等腰分割分类。
    angles={Q(180-i,2) for i in (90+25,90-25)}
    assert angles=={Q(65,2),Q(115,2)}
    assert {180-40,80}=={80,140}
    assert sp.solve(a+(2*a-180)-150,a)==[110]
    assert sp.solve(3*x-(90-x/2),x)==[Q(180,7)]
    assert split_angles(72,24,84)=={(24,132,84)}
    assert not any(split_angles(top,left,right) for top,left,right in ((24,52,104),(52,24,104),(104,24,52)))
    equal(180-(90-a)-(45+a/2),45+a/2)
    b0=1
    D=(b,0)
    C=(b0,0)
    E=((b0+b)/2,ROOT3*(b0+b)/2)
    equal(distance2(D,E),distance2(C,E))
    assert 90-60==(180-120)/2

    # 补充练习 1–6：等腰臂、参数三边、折距与外作面积。
    equal(180-b-(45-b),135)
    assert sp.sin(sp.pi/4)==sp.cos(sp.pi/4)
    choices=[4*x-2,x+1,15-6*x]
    candidates={root for i,j in combinations(choices,2) for root in sp.solve(i-j,x)}
    assert {sum(length.subs(x,k) for length in choices) for k in candidates
            if isosceles([length.subs(x,k) for length in choices])}=={Q(123,10)}
    equal((180-a)/2+(180-c)/2-(180-a-c),(a+c)/2)
    A=sp.Matrix([Q(1,2),ROOT3/2])
    C=sp.Matrix([1,0])
    P=(1-t)*A
    Q0=sp.Matrix([1+t,0])
    assert sp.simplify((P+Q0)/2-(A+(1+t)/2*(C-A)))==sp.zeros(2,1)
    equal((1+t)/2-((P-A).dot(C-A)),Q(1,2))
    assert [i for i in product((60,120),repeat=3) if sum(i)==180]==[(60,60,60)]
    A,B,C,D=(a,0),(b/2,ROOT3*b/2),(0,0),(b,0)
    B0,C0=(a/2,-ROOT3*a/2),(a/2+b,ROOT3*a/2)
    for left,right_ in (((C0,B),(B0,D)),((B,D),(D,C)),((C0,D),(B0,C)),
                        ((A,C0),(D,B0)),((C0,D),(B0,A))):
        equal(distance2(*left),distance2(*right_))
    equal(a*a+b*b-distance2(A,B),a*b)


def check_01_original():
    x,a,b,c=sp.symbols("x a b c",real=True)
    assert (180-50)/2==65 and 180-100==80
    assert (34-10)/2==12
    assert 180-120==60
    assert sp.solve(3*x+30-180,x)==[50]
    assert {row[1] for row in ((6,6,12),(6,9,9)) if isosceles(row)}=={9}
    equal(Q(2,3)*6,4)
    assert 13**2-5**2==12**2
    assert 8**2+15**2==17**2
    equal(distance2((0,x),(-a,0)),distance2((0,x),(a,0)))
    assert sp.cos(sp.pi/3)==Q(1,2)
    equal(2*35-(-x)-x,70)
    # 将两条相应向量同比例旋转，比较距离平方。
    equal(distance2((1,ROOT3),(2-a,0)),distance2((0,0),(1+a/2,ROOT3*(1-a/2))))
    center=(1,1)
    P=(1,ROOT3)
    assert distance2(center,(0,0))==2
    equal(distance2(P,(0,0)),4)
    equal(distance2(P,(0,2)),8-4*ROOT3)
    assert 0<ROOT3<2
    equal((b/(a+b)-c/(a+c))*(a+b)*(a+c),a*(b-c))

    # 拓展示例。
    assert ((180-40)/2,180-2*40)==(70,100)
    assert 6**2+8**2==100
    assert 4**2+4**2-2*4*4*sp.cos(sp.pi/3)==4**2


def check_02_handout():
    a,b,c,d,m,n,h,x,y=sp.symbols("a b c d m n h x y", positive=True)
    # 例 1–2：两种拼图、两个基底矩形及斜边高。
    equal(4*a*b/2+(b-a)**2,a*a+b*b)
    equal((a+b)**2-4*a*b/2,a*a+b*b)
    assert sp.sqrt(3**2+4**2)==5 and sp.sqrt(4**2-3**2)==sp.sqrt(7)
    equal((a*b/2)*2,a*b)
    hypot=sp.sqrt(a*a+b*b)
    one_rect=hypot*(a*a/hypot)
    other_rect=hypot*(b*b/hypot)
    equal(one_rect+other_rect,hypot**2)

    # 例 3–5：垂足两侧、滑动、立体、折叠和连续自然数。
    first,second=sp.sqrt(13**2-12**2),sp.sqrt(15**2-12**2)
    assert {first+second,abs(first-second)}=={4,14}
    s=sp.symbols("s",positive=True)
    equal((s-x)**2+(s+y)**2-2*s**2,x*x+y*y-2*s*(x-y))
    assert 25-sp.sqrt(8**2+6**2+(10*ROOT3)**2)==5
    for i in range(1,6):
        equal(sp.sqrt(2*(sp.sqrt(2)**(i-1))**2),sp.sqrt(2)**i)
    assert sp.sqrt(10**2-8**2)==6
    assert sp.solve((8-x)**2-x*x-4**2,x)==[3]
    equal(sp.sqrt((2*a)**2+(2*b)**2),2*sp.sqrt(a*a+b*b))
    assert sp.solve(n*n+(n+1)**2-(n+2)**2,n)==[3]
    assert not right((7,8,9)) and right((12,9,15))
    equal((m*m-n*n)**2+(2*m*n)**2,(m*m+n*n)**2)
    assert sp.solve(x*x+(x+1)**2-(x+2)**2,x)==[3]

    # 例 6–7：对角线的逆判和倍长中线的坐标实例。
    diagonal=sp.sqrt(3**2+4**2)
    assert diagonal==5 and right((5,12,13))
    assert (3*4+diagonal*12)/2==36
    A,B,D,C=(0,0),(sp.sqrt(2),0),(0,sp.sqrt(6)),(-sp.sqrt(2),2*sp.sqrt(6))
    assert distance2(A,C)==26
    equal(sp.sqrt(distance2(A,B))/sp.sqrt(distance2(B,D)),sp.sin(sp.pi/6))

    # 例 8–10：折线取等，三边的面积以及严格比较。
    assert sp.sqrt(12**2+(2+3)**2)==13
    assert sp.solve((x+y-12,3*x-2*y),(x,y))=={x:Q(24,5),y:Q(36,5)}
    assert triangle_area_from_squared_sides(10,29,61)==Q(13,2)
    assert sp.sqrt(5)+2*sp.sqrt(10)+sp.sqrt(13)>8*sp.sqrt(2)
    equal(triangle_area_from_squared_sides(4,9,16),3*sp.sqrt(15)/4)
    equal(triangle_area_from_squared_sides(25,49,64),10*ROOT3)

    # 拓展 1–3：非负平方差、坐标面积及海伦因式分解。
    equal(2*(a*a+b*b)-(a+b)**2,(a-b)**2)
    O,P,R=(0,0),(a,b),(-a,2*b)
    equal(distance2(O,P),a*a+b*b)
    equal(distance2(O,R),a*a+4*b*b)
    equal(distance2(P,R),4*a*a+b*b)
    equal(area2(O,P,R),3*a*b)
    equal(4*a*a*c*c-(a*a+c*c-b*b)**2,
          (a+b+c)*(-a+b+c)*(a-b+c)*(a+b-c))

    # 拓展 4–6：用含参坐标独立核对四种线段公式。
    A,B,C=(0,0),(m+n,0),(m,sp.sqrt(m*n))
    assert distance2(A,C).expand()==(m*(m+n)).expand()
    assert distance2(B,C).expand()==(n*(m+n)).expand()
    equal(C[1]**2,m*n)
    horizontal=sp.symbols("horizontal", real=True)
    O,B,C,A=(0,0),(-m,0),(n,0),(horizontal,h)
    equal(n*distance2(A,B)+m*distance2(A,C),(m+n)*(distance2(A,O)+m*n))
    base_midpoint=(0,0)
    L,R=(-d,0),(d,0)
    equal((distance2(A,L)+distance2(A,R))/2-d*d,distance2(A,base_midpoint))
    equal((c*c*(n*b)+b*b*(n*c))/(n*(b+c)),b*c)
    equal(((m+n)*a*a)/(m+n)-m*n,a*a-m*n)


def triangle_area_from_squared_sides(a2,b2,c2):
    return sp.sqrt(4*a2*b2-(a2+b2-c2)**2)/4


def check_02_original():
    x,y,z=sp.symbols("x y z",positive=True)
    assert sp.sqrt(13**2-5**2)==12 and sp.sqrt(13**2+5**2)==sp.sqrt(194)
    assert sp.solve(x*x+(x+7)**2-(x+8)**2,x)==[5]
    assert Q(9*40,41)==Q(360,41)
    assert sp.sqrt(6**2+8**2+24**2)==26
    assert sp.solve((9-x)**2-x*x-(15-sp.sqrt(15**2-9**2))**2,x)==[4]
    equal(sp.sqrt(24**2+9**2),3*sp.sqrt(73))
    assert sp.solve((x+y+z-24,3*x-2*y,4*y-3*z),(x,y,z))=={
        x:Q(16,3),y:8,z:Q(32,3)
    }
    assert 6+7>10 and 6**2+7**2<10**2
    assert sp.solve(x*x+(x+2)**2-(x+4)**2,x)==[6]
    assert {sp.sqrt(24**2+7**2),sp.sqrt(24**2-7**2)}=={25,sp.sqrt(527)}
    assert triangle_area_from_squared_sides(5,10,17)==Q(7,2)
    assert sp.sqrt(4*9)==6
    equal(sp.sqrt(13*4),2*sp.sqrt(13))
    equal(sp.sqrt(13*9),3*sp.sqrt(13))
    assert sp.sqrt(Q(7**2+9**2,2)-4**2)==7
    objective=lambda p,q,r: sp.sqrt(p*p+1)+sp.sqrt(q*q+4)+sp.sqrt(r*r+16)
    trial={(p,q,14-p-q):objective(p,q,14-p-q) for p in range(1,13)
           for q in range(1,14-p)}
    best=min(value.evalf() for value in trial.values())
    assert [key for key,value in trial.items() if value.evalf()==best]==[(2,4,8)]
    equal(trial[2,4,8],7*sp.sqrt(5))
    equal(x*x+x*y+y*y+x*y,(x+y)**2)
    equal((x+y)**2-4*x*y,(x-y)**2)

    # 拓展示例。
    equal(sp.sqrt(9**2+3**2),3*sp.sqrt(10))
    assert right((6,8,10))
    assert (2+8)*sp.sqrt(2*8)/2==20


def check_reviewed(data, reviewed, source_counts):
    questions={question["id"]:question for question in data["questions"]}
    assert questions.keys()==reviewed.keys()
    totals=Counter(question["origin_tag"] for question in questions.values())
    assert totals=={
        "讲义原题":source_counts[0],"练习册原题":source_counts[1],
        "AI变式补充":3,"拓展专项练":9,"二试附加挑战":2,
    }
    for qid,card in questions.items():
        checked="\n".join(card[field] for field in ("stem","answer","level3_solution"))
        assert sha256(checked.encode("utf-8")).hexdigest()==reviewed[qid], (
            f"{data['id']}/{qid} 的题干、答案或解析有变更，请对照原书复核"
        )


def verify_lec01(data):
    check_reviewed(data, REVIEWED_LEC01, (17,25))
    check_01_handout()
    check_01_workbook()
    check_01_original()
    print("第 4 期上册第 1 讲：56 题。等边等角、旋转、构造、计数与拓展示例独立验算通过。")


def verify_lec02(data):
    from check_vol4a_lec02_workbook import verify_workbook

    check_reviewed(data, REVIEWED_LEC02, (16,15))
    check_02_handout()
    verify_workbook(data)
    check_02_original()
    print("第 4 期上册第 2 讲：45 题。勾股、面积、折叠、展开和拓展示例独立验算通过。")


# 对读原书题干、分步推导和发布答案后的校验记录。
REVIEWED_LEC01 = {
    "h01": "ba0c394867d6bc9754adc1357895782308c48e2ec3d11f75b77fbca1306abe45",
    "h02": "6c3a91586804540fe6e334d52e1d84d7598d880222780edef29d785798e7b4ac",
    "h03": "dbcc93e6390246b51f493febc401c0254344add49b3cdfc2c67c8c17eda07a33",
    "h04": "2515a04e11b198768197066f9cb7cedb8b8a598006fc9d0caf379a073689b81f",
    "h05": "196eb29650db21e0c9d7963a9ff174df2303631881577ad748af4b7f7b3b148f",
    "h06": "b3372aa6bd88b7ba9ed77c1be98a364c0b096d39e41a9ef93bf73434f3ef8bae",
    "h07": "aaaf32836193ae0d094c20c49d08179c3d1edce3dc89b5ce5444615b18ad9d67",
    "h08": "e3f4f21eb3323c763be4c587c5eea536e10f09987c7a69ebd84550175ab03d9d",
    "h09": "ea3402ecea8016ad605762f7af56682dbbde25b5df6124e035a41f2c8b2f782c",
    "h10": "82caffa6686942d08f6afd222c100dd8af8422fa6177c22190b300da9bd4c55e",
    "h11": "8980a5575b8acfd155a621a39fa3bd97afdd9e7c6347380e7a835ed216f0b1b2",
    "h12": "2480cbbfc0314c0b14c42d4eeffbb9454f13a96734f50c5d4782c31f4325842b",
    "h13": "a63bb6cb7d4c592f54d06c1e3f4b0eca782d92127174cd1632efdf0f3e62e6d0",
    "h14": "761bc1c7bb0a959d1dc4091e5b9e8de37014f461ed8edcbd509b554daaab8037",
    "h15": "6bf41cf5a620f9e685dfb8a54cfc46c2a7b84052b931750624f99bdfdacb31be",
    "h16": "b3ff612f0b34800de6b807b2a77f8a74f6e6eb12c6f4ffd1e3724d9b0bca4ab8",
    "h17": "150424941c3fcdd368815e50b587566b5f623349cbe32210d5ec821ffe57fa35",
    "w01": "e106911e940a87fc87d6af78151b7319a8319715a520e9b58ff8d1abd5cdc461",
    "w02": "990a456b6c24a299dec5aa81c3299cb64ea8565410b156e4239ba7923253b1ee",
    "w03": "66e6d8629a68bee207a36487514b0e0d2c3a696f183d77c0df27e19b7065f30f",
    "w04": "def02c35119338a6eb4addb4b8db49b6ab494eebf3f3b499dba31ec993530058",
    "w05": "5c9b4cf9768bde4323fb23933d9feb2f746f4ed295f6753bcf52b275fc8f963a",
    "w06": "1078455fc80c611b01699fe339dc8a9aa45946eac42224407bf5334f5c047b87",
    "w07": "687ab3d0ca1801fa98bd9166cc2f7d4c61bffd7e5c2b3ac1890a45f90ed604a0",
    "w08": "4b3efd93ea2dbf90be197e49dae33047e8b699364d2060aef7cd72f4b38fd492",
    "w09": "3328607b5c08b8e79a53c55f1f10bac75780108d31da63882ba98cab28bb230b",
    "w10": "20016d037b36da9be4e1d303b855ac341a9e412cd5e25fc304b15e598ae2ac70",
    "w11": "bc1a8c551d3a70a134611c83fa143555634db86364dab7d459d0a38a6b57bf8d",
    "w12": "a873b2ea1e60c04bde6a01e0c9eb5289f40c10c96310ab60f80db97857ede27c",
    "w13": "46d4506d4b627bc10e7f14c9a868400ffa8edea4d04b7e1f9356f5e375a2e45e",
    "w14": "5d9148ffe410f57c51df33637e4b821c930169bae477a5f87286bd309261d0d0",
    "w15": "02a010acd7870de361b9a5e47512b3d3b55e7d0f59af77fb55dda222e48f2701",
    "w16": "d1c683189a3ffd9460cbb08b2b034c403b1edae41a2ef5b48351341ef8dc6c1c",
    "w17": "f21aae9aa9f764cf914be2451c4ce079b313d64f0eb9cd8e5afa5fff73691af8",
    "w18": "b7303ca01606ce3efc41ad15be2ab269d9072a10435f8e56ef26e17c40d59ab8",
    "w19": "2d0ddd591692b94f07d9760af9768368895d669ba22036ea69afc7c9698084a7",
    "w20": "2510b392cec47aaf5e25148dfdb07e9fa4ddcc2a3a60425b5c3359e744777717",
    "w21": "5fe4dda7823fcf129923d2ab16d2d1b4032fa02ae679cf7e1b5c378e799ea202",
    "w22": "cf84ca00cd3fb611e671690fd243d51bda24320bf1ffb8b518669f2abaeee143",
    "w23": "2408d2242aa1da278cc6f2c7b1d2e12d149de29005093848160b6ebe02635aa0",
    "w24": "fe6e9d75be6b948dfb97e67fabc29b510801c52a229d78d0d2ca0f991e82dfc5",
    "w25": "a4f404c86537227d49770377a6b749eae00b42bca1e2ab0d9306065d9517d812",
    "v01": "256545a5200a35fba7ba69b3863c78a9904f3086666c131d4d84cbdc1d0cc6a3",
    "v02": "80d761f007e3b53b343aa8c7209875d377f2308af882bad21eb90b1cc3f50e51",
    "v03": "9c0ebf6ecc5589a3dd18c5adcf57aabde36cfdcfc2facbb5a88064133998fae0",
    "e11": "3c0689a85827115151910139c40d2b6045c0becf88eb295fcfb8ca08568c086a",
    "e12": "f26e3d6664e5a6fd213774016dc1afd77dc9672c0a14d33386394427ecad0b8f",
    "e13": "c6ba3e7b8e7d2bfe181aebac5292ae348b13ffe2297f51f2fd393e68bc2e91cd",
    "e21": "d24665bcd709c25af2d50e784bb8374f822111cd9504b2e7c32652a0b8a64372",
    "e22": "030def4d13801830dec4a6e6c3dce3f3d35375f544275286f9984a7fc5574b60",
    "e23": "367cbcd2e1bee50d824622df1e7dffba7b4186a162babb32ab141a5659764da9",
    "e31": "c9fc9397372d2d1f4fdb19a06470e3d7133f6149597315fda76b41805e60d30b",
    "e32": "c80594d4e9b051bdaef4730cd8cc91677cc341b5f09b72348aaa4c5421bb1676",
    "e33": "576961705f788aa0ccce53f8ceed88cd4454e3967ebc8527a2fa14b1943fc2d6",
    "c01": "b81dc4fec37b538d5409d5df695c788bcddc75e23391e489d9500578ebc70f24",
    "c02": "3388f20f4994064e672bcd86425687d718a9fb61e5ead37bf293cf4267eb4ad1",
}
REVIEWED_LEC02 = {
    "h01": "69528968a696ae410bac28fc766bbef3a6d740a0219424b7f311cf4f490ccf9d",
    "h02": "3048b35338e13d48ccc6a63ae7388ae897c49dbe265d07f8352450e6a0e40417",
    "h03": "06616bd55c2c7702acc8f6d48762c257fffda209fb929589d5fbcd196dd5a1e1",
    "h04": "413b00444dcab8fc8379085509d98b3b90c3cd30e397274e2fce7e43330bc289",
    "h05": "b0de890f96298d1bc3fc80eac3eb187b6b5446bc2b619bbf0ce2fe7380d48e6a",
    "h06": "ab9fe7a7e899f70177087368207a9ee96593557b9c36deeba00a433ef1cf0a71",
    "h07": "88d5759b05ec52cce657ba3c83ba3ca86f55370f3eb2e2c90eb9dda2aa1e79ba",
    "h08": "46463937cf7a409baae3f06bd48babbfb0261d7bcd398fe0cc4baa3386138cc4",
    "h09": "cbd1d4cd913f6ea8fe992291e0e45035d87d610d80f56018b8741659bbda1721",
    "h10": "6c39768f928f0035e7020bc56d288b1c2d356c4f17c46c3ce7f7412af6e45ee9",
    "h11": "267943821dfc8fda73304b1f29399faf08f08f322b4ea3087773fffaf959dfcc",
    "h12": "db0994a5932b3b0d327c9ec8c97681172beea752821cea8f7556aea3eda32a50",
    "h13": "cc9d1ad7054e661ab210a30491e962b89cffb7fb0ab282b9a77ea3cb8889eabb",
    "h14": "2f0c2822338136f31f16ac1e2681aa981db6f6954b47ad614501b336067975a2",
    "h15": "a662f82b60af9b31f2fc303fd4f6d6df78d38ac912280ef73b8bf854cf4cf287",
    "h16": "b57e8fb1ac4ca5a86482d3c73d5dbc162a5cd480408a03e5d38a34cf8bf96939",
    "w01": "b97e69037816b55168bf3d7465e65deb72f51e9c2d420e20dbe9a124e457b277",
    "w02": "7ebe22d523a3b6ddda15b14eddf46f5ff14ce501e3b1ea1ce65bd51dfe7b9edd",
    "w03": "91f462429eadb7f4d729a36eddb40a6fb1d5e9f5c83eae2b7b5041ad5aee9bd0",
    "w04": "7d24be14383da4ee1a8d5d0c4fc0883f26ac18731f8225ffa14ab89bc8c47756",
    "w05": "4fe1041e3390a589dfd1ba0edaf1035f1dd267fe9960198393cfd4a59e13a05f",
    "w06": "8aeaae6203295c18ea20f37173f3bb699b2d54ae97bd2f58e36cdb498276d707",
    "w07": "f2b8f9490d41d3c3d349ee648b3120b589935f651e1ed009605639b6e19d9f5a",
    "w08": "caf27457002813a87ba93033ba01fa4923fe6691b46dbab3cc0574f4b8b730d6",
    "w09": "eca5620ba701c1f76e962ddd7037cfcd07dc260324775e91bdcbbaebf5984260",
    "w10": "8e2bb584493476f2d115538c794367c48412fcd2e7d01fd1aba6733cd37a3b6a",
    "w11": "05816a0f1b009338b3bb90aa26176596f772e39063c2c08a93ce7b72fc93c477",
    "w12": "16b40dc44ca46e1b040f0e115628f3a23df415d0b2d1d548f4f67f7fd00487dd",
    "w13": "7a1587ec155033e25e3e54ce2fce1d49d8cdc922b37c45eb67f9d83609a4736f",
    "w14": "c61373b205900f91107bb0898bab21445fcd91af2de80f7e94316206f1c1d940",
    "w15": "7730c5901ee7e0ba59c3d0fa498a9401a90c5f989386d78cfccff6acaf58d1ff",
    "v01": "0c337e4803c988888176ad6f72c00c528921c275d69ce712b366e92082ef8931",
    "v02": "4a3a3d7448ed3fb4db420e043232008384f2d57598e54f008580e0648595e70e",
    "v03": "22e23132af3020fc60cb887c243a27c43e134b366740457137683a4fe33b6faf",
    "e11": "98baab771ee69621d5b8847a78f477baf2edaf9c3c77042be07680e7d31daa83",
    "e12": "e518cfc4f8ce299254f514f2d96b547acee7521b0118db5fbe15951cb73cc18f",
    "e13": "665a240b3af10fd3b02e329dbb683aaeb4c484e42c749b2285e2017f403c99ca",
    "e21": "67d2716015ab984ea41717b7a89676de620412d9f99cc7b5ca0c2649ceafe756",
    "e22": "54580edb11fbc0d52aa13938198b1bec1d6035440d4c6d3e3592b666262bc483",
    "e23": "a63ce235cd4b4d8a00856489de6032c1160dc82a740e3eb7f791cff5011356bd",
    "e31": "b3fa25b2231af672f16f0a99154543849ca49c88cdbab8e6b54c841f6475bb1c",
    "e32": "5e4c504fb21a465a7f889da089f669d0202c3b6716e7828bfec8d727da4ffee0",
    "e33": "16efc05b541d08b89af0016e5925678446b054a1134675c4c9e5dfb4ad4900a1",
    "c01": "0be3c7807ac68f1d99c97ffd5f06bfafdd104d73388e0760c526701f2a1ede2b",
    "c02": "2a4ff3135514b1aa18c9898d957ad76ee4394c017a4f1865ad9fdc225272052c",
}
