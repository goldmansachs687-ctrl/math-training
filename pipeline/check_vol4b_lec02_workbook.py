"""第 4 期下册第 2 讲练习册的独立角度、折叠、长度验算。"""

import sympy as sp

from check_vol3_lec07 import area, cross, equal, point


def sin(n):
    return sp.sin(sp.pi*n/180)


def cos(n):
    return sp.cos(sp.pi*n/180)


def tan(n):
    return sp.tan(sp.pi*n/180)


def close(a,b):
    assert abs(sp.N(a-b,70)) < sp.Float("1e-60"), (a,b)


def reflected(p,direction,center):
    local = p-center
    return center+2*direction*(local.dot(direction)/direction.dot(direction))-local


def verify_workbook(data):
    answers = {q["id"]:q["answer"] for q in data["questions"] if q["id"].startswith("w")}
    assert set(answers) == {f"w{i:02}" for i in range(1,14)}

    # w01: 角平分线定理与二倍角在边长中的独立方程。
    # sin(2B)/sin(B)=2cos(B)，而 AD/AB=AC/(AC+BC)。
    # 余弦定理和 AD=8 导出 AB=(BC+16)/2，AB^2=BC^2+16^2−2*BC*16*cos C。
    # C=180−3B；以 u=cos B 消元，只保留非退化三角形分支。
    u = sp.Symbol("u",real=True)
    AB=(2*16*u+16)/2
    BC=2*16*u
    residual = AB**2-BC**2-16**2-2*BC*16*(4*u**3-3*u)
    candidates=[v for v in sp.solve(residual,u) if sp.Rational(1,2)<v<1]
    assert candidates == [sp.Rational(3,4)]
    equal(BC.subs(u,candidates[0]),24)

    # w02: 从三个顶点加边长权重得到内心，用向量直接验 AB=IC。
    A,B,C = point(0,0),point(sin(40),0),sin(60)*point(cos(80),sin(80))
    I=(sin(80)*A+sin(60)*B+sin(40)*C)/(sin(80)+sin(60)+sin(40))
    close((I-C).dot(I-C),(B-A).dot(B-A))

    # w03、w04: 直接联立射线，验余弦和有向夹角。
    B,C=point(sp.Rational(1,2),tan(44)/2),point(1,0)
    x=tan(30)/(tan(30)+tan(16))
    M=point(x,x*tan(16))
    U,V=B-M,C-M
    close(U.dot(V)/(U.norm()*V.norm()),cos(150))
    for s in (33,40,51,59):
        B,C,P=point(2*sin(s),0),point(0,0),point(cos(s-30),sin(s-30))
        close((P-B).dot(C-B)/((P-B).norm()*(C-B).norm()),cos(30))

    # w05: 分别用两角一边与坐标余弦判断两个三角形，验鞋带面积。
    A,B=point(0,0),point(15,0)
    D=B+15*(sp.sqrt(3)-1)*point(cos(150),sin(150))
    C=D+15*point(cos(30),sin(30))
    close((C-B).dot(D-B)/((C-B).norm()*(D-B).norm()),cos(75))
    equal(abs(area(A,B,D))+abs(area(D,B,C)),sp.Rational(225,2))

    # w06、w07: 验两反射轴构造，以及等边三角形的两种位置。
    A,D=point(-3,1),point(4,2)
    O,B,C=point(0,0),point(-1,0),point(1,0)
    P,Q=reflected(B,A,O),reflected(C,D,O)
    equal(A.dot(D)/(A.norm()*D.norm()),cos(135))
    equal(P.dot(Q))
    equal((P-Q).norm(),sp.sqrt(2))
    equal((A-P).norm(),(A-B).norm())
    equal((D-Q).norm(),(D-C).norm())
    for beta in (-20,20):
        rhs = point(cos(beta),sin(beta))
        lhs = point(cos(80),sin(80))
        if beta<0:
            lhs=reflected(lhs,point(1,0),O)
        close((lhs-rhs).norm(),1)

    # w08、w09: 按题给角度重建角平分线和两处可能的对称中心。
    A,B,C=point(0,0),point(1,0),sin(40)/sin(20)*point(cos(120),sin(120))
    D=(B*C.norm()+C*B.norm())/(B.norm()+C.norm())
    close((B-D).norm()+(A-B).norm(),(A-C).norm())
    for theta in (35,40,45,50):
        B0,B=point(0,0),point(1,0)
        x=sin(theta)/sin(3*theta)
        A=B+x*point(cos(180-2*theta),sin(180-2*theta))
        for sign,target in [(-1,60-theta),(1,60+theta)]:
            O=A+x*point(-sp.Rational(1,2),sign*sp.sqrt(3)/2)
            close(O[0],sp.Rational(1,2))
            close((O-A).dot(B0-A)/((O-A).norm()*(B0-A).norm()),cos(target))

    # w10、w11: 直接反射并枚举三个边长相等方程。
    A,B,C,D=point(0,2*sp.sqrt(15)),point(0,0),point(5,0),point(3,2*sp.sqrt(15))
    E=(A+B)/2
    F=reflected(A,D-E,E)
    assert reflected(B,C-E,E)==F
    equal(cross(C-D,F-D))
    equal((E-F).norm(),sp.sqrt(15))
    t=sp.Symbol("t",real=True)
    A,B,C,D=point(0,sp.sqrt(2)),point(0,0),point(2,0),point(2,sp.sqrt(2))
    v=point(t,-sp.sqrt(2))
    F=A+v*((D-A).dot(v)/v.dot(v))
    sides=[sp.factor((P-Q).dot(P-Q)) for P,Q in ((C,D),(C,F),(D,F))]
    roots={r for i,j in ((0,1),(0,2),(1,2)) for r in sp.solve(sides[i]-sides[j],t) if 0<=r<=2}
    assert roots == {1,sp.sqrt(2),2-sp.sqrt(2)}
    assert all(F[0].subs(t,r)<2 for r in roots)

    # w12、w13: 直接构造两幅图后按内积和面积核验。
    A,B,C=point(0,0),point(1,0),point(cos(28),sin(28))
    D=B+sin(44)/sin(76)*point(cos(120),sin(120))
    close((B-D).dot(C-D)/((B-D).norm()*(C-D).norm()),cos(28))
    assert cross(D-B,A-B)*cross(D-B,C-B) < 0
    B,C,D=point(4*sin(60)/sin(100),0),point(0,0),point(2*sin(60)/sin(100),0)
    A=4*point(cos(20),sin(20))
    E=(D.norm()/4)*A
    close(abs(area(A,B,C))+2*abs(area(C,D,E)),2*sp.sqrt(3))

    expected={
        "w01":"$24$", "w02":"AB=IC", "w03":"150", "w04":"30", "w05":"225",
        "w06":r"\ge AD", "w07":r"\ge AB", "w08":"40", "w09":"3\\angle B'AO",
        "w10":r"\sqrt{15}", "w11":r"2-\sqrt2", "w12":"16", "w13":"$4$",
    }
    for qid,token in expected.items():
        assert token in answers[qid], (qid,answers[qid])
