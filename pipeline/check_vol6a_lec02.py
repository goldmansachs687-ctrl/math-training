"""二次函数图象特征的代数、坐标、区间与整数值复算。"""

from itertools import combinations, product

import sympy as sp

from check_vol3_lec03_04 import det, equal, length2, point
from check_vol5_lec02_03 import at, check_reviewed, foot

R = sp.Rational
SQ = sp.sqrt
X = sp.symbols('x', real=True)


def test_handout():
    a,b,c,t,d=sp.symbols('a b c t d',real=True)
    assert [r for r in sp.solve(a*a-2,a) if r>0]==[SQ(2)]
    quad=-X**2-2*X+3
    assert sp.solve(sp.diff(quad,X),X)==[-1] and quad.subs(X,0)==3
    f=(X-t)**2/(1+t)**2-1
    equal(f.subs(X,-1))
    equal(f.subs(X,1),-4*t/(1+t)**2)
    assert sp.solve(f.subs(X,1)+1,t)==[1]
    # h02–h03：选择满足图上读数的抛物线，并验算每个系数和目标式。
    f=(X+R(1,2))*(X-R(5,4))
    coeffs=sp.Poly(f,X)
    p,q,r=coeffs.all_coeffs()
    assert [sp.sign(i) for i in (p,q,r,sp.discriminant(f,X),2*p+q,f.subs(X,1),f.subs(X,-1))]==[1,-1,-1,1,1,-1,1]
    for rate in (R(1,5),R(1,2),R(9,10)):
        f=rate*X**2+(rate-1)*X-1
        assert sp.solve(f,X)==[-1,1/rate]
        assert 0<rate*(-1)*(rate-1)<=R(1,4)
    # h04：用原方程的韦达式独立求公差、首根及每种配对。
    terms=[t+i*d for i in range(4)]
    known=set()
    for j in range(1,4):
        u,v=terms[0],terms[j]
        w,z=[terms[i] for i in range(1,4) if i!=j]
        solutions=sp.solve((u*v+w+z,w*z+u+v),(t,d))
        for start,difference in solutions:
            if difference.is_positive:
                coefficients=tuple(sp.simplify(p.subs({t:start,d:difference})) for p in (-u-v,u*v))
                known.update((coefficients,coefficients[::-1]))
    assert known=={(0,-4),(-4,0)}
    # h05–h07：以坐标直接验算长度、直角以及两个等腰直角三角形。
    u=R(1,3)/SQ(3)
    p,q,r=point(u,0),point(3*u,0),point(0,R(1,9))
    equal(length2(p,q),3*length2(p,r))
    equal((r-p).dot(-p)/SQ(length2(r,p)*length2(p,point(0,0))),SQ(3)/2)
    equal(u*(3*u),R(1,9))
    for a0,c0 in ((2,-R(1,2)),(-4,R(1,4))):
        x1,x2=sp.solve(a0*X**2+c0,X)
        o=point(0,c0)
        equal((point(x1,0)-o).dot(point(x2,0)-o))
        assert a0*c0==-1
    p,q,r,s=point(1,0),point(3,0),point(0,3),point(2,-1)
    assert length2(p,s)==length2(q,s) and (p-s).dot(q-s)==0
    assert p[0]*q[0]==r[1]==q[0]
    assert -(p[0]+q[0])+2*r[1]==2
    # h08：有理采样覆盖靠近开端点的几种情况，符号式以正条件化简。
    u,v=sp.symbols('u v',positive=True)
    f=-2/(u*(1+v))*(X+1+u)*(X-v)
    a,b,c=sp.Poly(f,X).all_coeffs()
    equal(b*b+8*a-4*a*c,(2*a-b)**2)
    for i,j in product((R(1,100),R(1,2),R(99,100)),repeat=2):
        fixed={u:i,v:j}
        assert f.subs(X,-2).subs(fixed)<0
        assert (2*a-b).subs(fixed)<0 and b.subs(fixed)<-1
        assert (b*b+8*a-4*a*c).subs(fixed)>0
    equal(a*(X+2)**2+b*(X+2)+c-2*(a*(X+1)**2+b*(X+1)+c)+a*X**2+b*X+c,2*a)
    assert all(R(i*(i-1),2).is_integer for i in range(-24,25))
    # h10：直接构造外接圆，并由两组线的平行及垂直条件求 v。
    u,v=sp.symbols('u v',positive=True)
    f=-(X-u)*(X-v)/6
    a0,b0,c0=point(u,0),point(v,0),point(0,f.subs(X,0))
    m=point(0,-R(3,2))
    assert sp.solve(det(m-a0,c0-b0),u)==[3]
    p=point((u+v)/2,f.subs(X,(u+v)/2))
    tangent_check=(p-a0).dot(point((u+v)/2,-6)-a0)
    equal(tangent_check)
    assert sp.solve(length2(point((u+v)/2,-6),a0).subs(u,3)-
                    length2(point((u+v)/2,-6),c0).subs(u,3),v)==[12]
    q=sp.Poly(f.subs({u:3,v:12}),X)
    assert q.all_coeffs()==[-R(1,6),R(5,2),-6]


def test_workbook():
    a,b,c,m,t=sp.symbols('a b c m t',real=True)
    assert sp.solve((a+b+1,3*a-b-5),(a,b))=={a:1,b:-2}
    f=X**2+X-2
    x0=sp.solve(sp.diff(f,X),X)[0]
    assert x0==-R(1,2) and f.subs(X,x0)==-R(9,4)
    for x,y in [(-5,3),(-1,-1),(2,-4)]:
        assert y==-x-2
    f=(X-4)**2-11
    assert f.subs(X,0)>0
    # w02(3)：选满足一正一负的开口比例，验证另一系数均为负。
    f=R(1,2)*(X-4)**2-11
    assert sp.solve(f,X)[0]<0 and sp.solve(f,X)[1]>0
    assert sp.Poly(f,X).all_coeffs()==[R(1,2),-4,-3]
    # w03：直接统计端点、重根和两个交点之间的样本。
    values=(-2,-1,-R(3,4),-R(1,2),-R(12,25),3-2*SQ(3),0)
    assert [sum(bool(1<=r<=2) for r in sp.solve(X**2+(p-3)*X+3,X))
            for p in values if sp.discriminant(X**2+(p-3)*X+3,X)>=0]==[0,1,1,2,2,1]
    assert sp.solve(1/(m/2)-1/(3*m/2)-R(2,3),m)==[2]
    # w05：由面积反求 B，两种候选的首项系数分别为正、负。
    assert {r for s in (-1,1) for r in sp.solve(4/t-4*t-6*s,t) if r<0}=={-2,-R(1,2)}
    assert [sp.solve((a+b-4,a*v*v+b*v-4/v),(a,b))[a] for v in (-R(2),-R(1,2))]==[1,-8]
    assert sp.factor(X**3+3*X**2-4)==(X-1)*(X+2)**2
    a0,b0,c0=point(1,4),point(-2,-2),point(-4,4)
    rotation=sp.Matrix(((0,1),(-1,0)))
    reflection=sp.Matrix(((0,-1),(-1,0)))
    assert 2*rotation*b0==c0
    e=2*rotation*a0
    assert e==point(8,-2) and reflection*e==point(2,-8)
    # w06：用实际截弦点验证数量积和余切，避免将钝角误计为锐角。
    for k in (-1/SQ(3),1/SQ(3),2):
        u,v=sp.solve(R(2,3)*X**2-k*X-1,X)
        p,q,o=point(u,1+k*u),point(v,1+k*v),point(0,-1)
        equal(p[1]-o[1]+u/v*(q[1]-o[1]))
        if abs(k)==1/SQ(3):
            equal((p-o).dot(q-o)/SQ(length2(p,o)*length2(q,o)),R(1,2))
    # w07–w09：用交点、垂足和距离独立检查每组坐标和面积。
    a0,b0,c0=point(-1,0),point(1,0),point(0,-1)
    p=point(2,3)
    assert det(p-a0,b0-c0)==0 and (c0-a0).dot(p-a0)==0
    assert (abs(det(b0-a0,c0-a0))+abs(det(b0-a0,p-a0)))/2==4
    candidates=sp.solve((X**2-1)**2-9*(X+1)**2,X)+sp.solve(9*(X**2-1)**2-(X+1)**2,X)
    assert {r for r in candidates if abs(r)>1}=={-2,4,R(4,3)}
    assert sp.solve((2-t)**2-1-t*t,t)==[R(3,4)]
    f=-X**2/4-X/2+R(3,4)
    assert [f.subs(X,u) for u in (-3,0,-1)]==[0,R(3,4),1]
    assert sp.solve(f-R(3,4)*(X+1),X)==[-5,0]
    assert abs(det(point(-4,0),point(-4,-3)))/2/2==3
    f=X**2/2-X-R(3,2)
    assert [f.subs(X,u) for u in (-3,-1,3,1)]==[6,0,0,-2]
    a0,b0,c0,p=point(-3,6),point(-1,0),point(3,0),point(1,-2)
    d=point(R(5,3),0)
    assert abs(det(b0-a0,c0-a0)/(b0-a0).dot(c0-a0))==R(1,2)
    assert abs(det(d-p,c0-p)/(d-p).dot(c0-p))==R(1,2)
    for u in sp.solve(2*t*t-(t-3)**2,t):
        m=point(u,0)
        equal(length2(m,foot(m,a0,c0)),u*u)
        equal(length2(m,foot(m,p,c0)),u*u)
        assert u!=0


def test_training():
    t=sp.symbols('t',real=True)
    assert [r for r in sp.solve(t*t-9,t) if r<0]==[-3]
    assert sp.solve(sp.diff(-3*X**2-2*X,X),X)==[-R(1,3)]
    assert sp.Poly(2*(X+2)*(X-4),X).all_coeffs()==[2,-4,-16]
    f=R(3,2)*X*(X-1)+X+2
    assert [f.subs(X,i) for i in (0,1,2)]==[2,3,7]
    assert all(f.subs(X,i).is_integer for i in range(-12,13))
    assert [-2*a*h for a,h in ((2,3),(-3,2),(4,-1))]==[-12,12,8]
    assert [sum(l<=r<=u for r in {x,2*h-x}) for h,x,l,u in
            ((1,-2,-2,3),(3,2,2,4),(0,0,-1,1))]==[1,2,1]
    for d,p,c in ((1,2,3),(3,-2,-1),(-5,4,7)):
        f=R(d,2)*X*(X-1)+p*X+c
        assert f.subs(X,-1)==d-p+c
        assert all(f.subs(X,x).is_integer for x in range(-20,21))
    for rate,count in ((-5,2),(-2,2),(-1,1),(1,1),(R(3,2),1),(R(7,4),2),(R(15,8),2),(2,1),(3,0)):
        roots=sp.solveset((rate-1)*X**2-2*rate*X+rate+2,X,domain=sp.Interval(0,3))
        assert len(roots)==count
    pairs=[]
    for coeff in (R(1,2),R(1)):
        for u,v in combinations(range(1,7),2):
            if coeff*u*v==3:
                f=coeff*(X-u)*(X-v)
                assert all(f.subs(X,x).is_integer for x in range(-8,9))
                pairs.append((coeff,u,v))
    assert pairs==[(R(1,2),1,6),(R(1,2),2,3),(1,1,3)]
    assert min(-a*(v-u)**2/4 for a,u,v in pairs)==-R(25,8)


def verify_lec02(data):
    test_handout()
    test_workbook()
    test_training()
    check_reviewed(data, REVIEWED_02)
    print('第 6 期上册第 2 讲：33 题，根与轴、区间交点、整数值、相似和切线均通过复算。')


# 逐题复核的题干、短答案及分步解析的指纹。
REVIEWED_02 = {
    'h01': '959fc20b28dd67a3820c8fbc8c8c2451bff3e69aca1889e237c0779bc300c06c',
    'h02': '7923faf68b3b6a46fd80bc948932b262f98b7c4947b65543db19b00004c0aad5',
    'h03': 'b2148a17e8b30026384146d09f7524c7ef7797a3e8f45bdf589804fb2a7fd74d',
    'h04': '787ab53c3137e257ce0598e187dbfb6f50ec8ffc4a4b9b8a54706a07a7073340',
    'h05': 'ac719600b00284960dea9c5ea2652d47c618a8384ff015d548281af455fdda16',
    'h06': 'f00faf454345b4ffa40bf93545ae994607fe562dac066f5e61bac96223a5849b',
    'h07': '46d6dea08cc461ba0b9d173f1a4ed8c647a5aea1e510d3ce83e26c0278377db0',
    'h08': 'ef643699448573607ceef7c2aa7cab6793e6007ed4c71d7dc3374502ad5b2fb7',
    'h09': '947b4381e6afc853cb59be768a4ffce355a2670d4f40877328ea9e82ddd6974a',
    'h10': '415900781cf489b1d9b99847306f0aa7276072a92c040db308200a2e1eca29a9',
    'w01': '8b25cc7b392ada0cb4bb382a6170e01a447e420774eeca5e70e0afd603d3171c',
    'w02': '315548f5226d118b7b352d1eae074a3dbcb138681854be6ac478255b04c18980',
    'w03': 'b388f8ef0170fc441cba5f54de9011d45bc6ccbdfa44dd2ed1897cb3945e9961',
    'w04': '4d414ec87f64e5ff4ae268c5db015fb08647b91424c9927f7399054f0bded614',
    'w05': 'acac90c1bf0589c3e5ca9ff4abb726a06017f600a31b7a8b10ff42f836b858bb',
    'w06': 'cdde892abb238dfe57740aaaf31bf20048d746a092d1dc8d4ff59b0a8a28d00e',
    'w07': '51926df5f12f045403b754eef6d56e55359da0d778aed4f577b7366e3628ff25',
    'w08': '836063eee7d9f58d5259f5e64430c5e382b3e681552b687cfa32db283e6f3187',
    'w09': 'cf758d244b1af3d281d9ca04d5aa9ea4da964ea08debd7fd355c19cfb2e1fcd2',
    'v01': '95e91ea1852bb80de0c80da48a73e954f6d3a5b82bd92d197fb953c156f27e58',
    'v02': '2a2e8fdd01d6d1633495ef3dd1aa32f2585886bcc8a1ee01ad1415326a0abe58',
    'v03': 'c3b8ee70f76ab15b4f6178d5bc0103a6361bc5c5b1d2877aa62afd444897b551',
    'e11': 'bf84f76b3df010892799e5f1d5ef12dc2576ba1526495a344c8a581b22c708f0',
    'e12': '0326f71c2181d24471833aa5b24116a7fad0968308e5c92954540809585dde6a',
    'e13': '4b3d03bb995e0c8be171e53d7c1003bc0d47118786b1b12f2a7896271a461f6c',
    'e21': 'ee1ba746fddb8d9d4869c70c8c6b5ee09e8dc33f75c55cee403401b2d06013af',
    'e22': '7f149b90775c15df849a50157845ec5e8ab460e00b9e9c19432175661fb0e37f',
    'e23': 'ab6c4c6f126c20388a1db1cb1ba223ed19fd605bc8787dca048a9ada169e0f68',
    'e31': '7f70c4458956337df740c1567ca48c81bef79b84d7db25b9dd153917570e8d79',
    'e32': '5d19fe86c5025c2bb94090429127de3533485edf3bb46692bdd1e05bf8750113',
    'e33': '4624f11aebb7b3b38072e92f8e3f2f4478f7698cb54f5c434d2d57cef4c54577',
    'c01': 'd0e555cd728532cdbc8bfefcfdc5cef3fa6d29098ec930198f9789b1ea846061',
    'c02': '48c376203da09e7741f9fea3738a6baff4449547e85d0f4ebddb1571c17ca887',
}
