"""用精确坐标、旋转、面积和方程复算第 4 期上册第 7 讲。"""

import sympy as sp

from check_vol3_lec07 import area, cross, equal, point


HALF = sp.Rational(1, 2)
R3 = sp.sqrt(3)
OMEGA = HALF * (1 + sp.I * R3)


def norm_squared(z):
    return sp.simplify(sp.expand_complex(z * sp.conjugate(z)))


def check_classical():
    # h01：在交叉构形中直接联立交点，并验证原图 3 的直角。
    e, f = point(1, 0), point(-HALF, R3/2)
    O, A, B, C, D = point(0, 0), -e, 3*e, f, -3*f
    E, F = (B+C)/2, (A+D)/2
    u, v = sp.symbols("u v")
    on, = sp.solve(cross(F-E, u*e-E), u)
    om, = sp.solve(cross(F-E, -v*f-E), v)
    equal(on, om)
    G, A, D = point(-1, 0), O, 2*f
    equal((A-G).dot(D-G))

    # h02–h04：从原条件求交点、比较有向系数，并验钝角情形。
    tau, offset = sp.symbols("tau offset", positive=True)
    B, C, D, G = 4*e, 6*f, (4-tau)*e, (6-tau)*f
    M, N = (B+G)/2, (C+D)/2
    p, = sp.solve(cross(N-M, u*e-M), u)
    q, = sp.solve(cross(N-M, v*f-M), v)
    equal(p, q)
    x, y = sp.symbols("x y", positive=True)
    equal(cross(x*e+y*f, offset*(e+f)), offset*(x-y)*cross(e, f))
    for cotangent in (R3, sp.Integer(1), sp.Rational(2,3)):
        bx = (cotangent**2-1)/(cotangent**2+1)
        by = 2*cotangent/(cotangent**2+1)
        cx = bx + by*cotangent
        equal(cx/2-bx, HALF)

    # h05–h06：检查边长平方和投影距离，而非直接重用解析的等式。
    a, c = sp.symbols("a c", positive=True)
    D, C, B, A = c*(e/2+R3*point(0,1)/2), c*e, -a*(e/2+R3*point(0,1)/2), -a*e
    P, Q, S = A/2, (B+C)/2, D/2
    sides = [(U-V).dot(U-V) for U,V in ((P,Q),(Q,S),(S,P))]
    equal(sides[0], sides[1])
    equal(sides[1], sides[2])
    C, D = 9*OMEGA, 7*OMEGA**2
    B, E = 9*R3/2 * sp.exp(sp.I*sp.pi/6), 7*R3/2 * sp.exp(5*sp.I*sp.pi/6)
    F = (C+D)/2
    equal(norm_squared(B-F), norm_squared(E-F))
    equal(sp.re(sp.expand_complex((C-B)*sp.conjugate(B))))
    equal(sp.re(sp.expand_complex((D-E)*sp.conjugate(E))))

    # h07：直接展开四等分构型的范数恒等式。
    bx, by, cx, cy = sp.symbols("bx by cx cy", real=True)
    B, C = bx+sp.I*by, cx+sp.I*cy
    P, N, M = sp.conjugate(OMEGA)*B/2, (1+OMEGA)*C/2, (B+3*C)/4
    equal(norm_squared(P-N), 4*norm_squared(M-N))

    # h08–h11：独立求垂心，验证中点四边形和两个重心构造。
    E, F = point(5,-12), point(5,12)
    # 在同圆上取弦端点与不重合的另一直径端点。
    A, C = point(13,0), point(-13,0)
    mx, my = sp.symbols("mx my")
    T = point(mx,my)
    sol = sp.solve(((T-E).dot(A-F),(T-F).dot(A-E)),(mx,my))
    equal((T-A).dot(T-A).subs(sol), 100)
    a, b = sp.symbols("a b", positive=True)
    A, B, D, C = 0, a+b, OMEGA*a, a+OMEGA*b
    equal(norm_squared(C-A), norm_squared(D-B))
    A, B, C, D, E = [point(*v) for v in ((0,0),(3,-1),(5,3),(2,4),(1,7))]
    M, N = (A+B+C+D)/4, (B+C+D+E)/4
    equal((M-N).dot(M-N),(E-A).dot(E-A)/16)
    midpoint = (A+B+C+D)/4
    for (P,Q),(R,S) in (((A,B),(C,D)),((A,D),(B,C)),((A,C),(B,D))):
        assert ((P+Q)/2+(R+S)/2)/2 == midpoint
    g1, g2 = (A+B+C)/3, (A+C+D)/3
    equal((area(A,g1,C)+area(A,C,g2))/(area(A,B,C)+area(A,C,D)), sp.Rational(1,3))


def check_extensions():
    # h12–h15：符号检查两种定向、等号、两组角平分线与投影。
    for sign, expected in ((-1,17),(1,5)):
        edge = point(1,sign-3)
        equal(edge.dot(edge), expected)
    x, y, z, w = sp.symbols("x y z w", real=True)
    A, B, C, D = point(0,0),point(2,0),point(x,y),point(z,w)
    U, V = (A+B)/2,(C+D)/2
    assert sp.simplify(2*(V-U)-(D-A+C-B)) == point(0,0)
    equal((2*(V-U)).dot(2*(V-U)).subs(w,y), (x+z-2)**2+4*y*y)

    k = sp.Symbol("k")
    for a,b,c in [(3,4,5),(5,12,13),(8,15,17)]:
        A, B = point(b,0),point(0,a)
        H = A+sp.Rational(b*b,c*c)*(B-A)
        M, N = point(0,sp.Rational(a*b,b+c)),point(sp.Rational(a*b,a+c),0)
        u, = sp.solve(cross(H*k-A,M-A),k)
        v, = sp.solve(cross(H*k-B,N-B),k)
        E, F = (M+u*H)/2, (N+v*H)/2
        equal(cross(E-F,B-A))
        assert E != F

    O, E, D, B, C = point(0,0),point(-3,4),point(3,4),point(-4,3),point(4,-3)
    F, G = point(B[0],4),point(C[0],4)
    equal((E-F).dot(E-F), (D-G).dot(D-G))
    assert len({U.dot(U) for U in (E,D,B,C)}) == 1

    # h16–h18：代入精确取等比、非对称等边例及两条切线的方程。
    ratio = (2+sp.sqrt(13))/3
    A, B = point(0,ratio),point(1,0)
    K, C = (A+B)/2, A+sp.Rational(3,4)*point(ratio,1)
    equal(cross(K,C-K))
    assert sp.simplify(K.dot(C-K)) > 0
    P, M, N = (OMEGA*(4+3*sp.I)+sp.conjugate(OMEGA)*(3+7*sp.I))/2,(4+3*sp.I)/2,(3+7*sp.I)/2
    equal(norm_squared(P-M), norm_squared(N-M))
    equal(norm_squared(P-N), norm_squared(N-M))
    for x,y,b in ((2,5,3),(-3,5,4),(1,1,3)):
        A, B, C, D = point(x,y),point(-b,0),point(b,0),point(x,y)/2
        P = B+((A-B).dot(-B)/(A-B).dot(A-B))*(A-B)
        Q = C+((A-C).dot(-C)/(A-C).dot(A-C))*(A-C)
        X = point(*sp.symbols("nx ny"))
        values = sp.solve(((X-P).dot(D-P),(X-Q).dot(D-Q)), list(X))
        X = X.subs(values)
        equal(X[0])
        equal((X-P).dot(X-P),(X-Q).dot(X-Q))

    # h19–h20：建模不同边形，直接求前两条线交点并校验第三条。
    A,B,C,D = point(-5,0),point(4,0),point(2,0),point(1,3)
    Q,P,R = (A+B+C+D)/4,(B+D)/2,(A+C)/2
    equal(cross(Q-P,R-P))
    J = sp.Matrix([[0,-1],[1,0]])
    for x,y in [(0,-2),(3,-1),(sp.Rational(1,2),-R3/2)]:
        P,R,T = point(0,0),point(1,0),point(x,y)
        A,C,B = ((U+V+J*(V-U))/2 for U,V in ((P,R),(R,T),(T,P)))
        origins = [(P+R)/2,(T+P)/2,(R+T)/2]
        targets = [(B+C)/2,(C+A)/2,(A+B)/2]
        G = point(*sp.symbols("gx gy"))
        residuals = [cross(G-U,V-U) for U,V in zip(origins,targets)]
        sol = sp.solve(residuals[:2],list(G))
        assert len(sol)==2
        equal(residuals[2].subs(sol))


def check_workbook_and_training():
    # w01–w04
    A,B,C,D = point(1,3),point(0,0),point(5,0),point(4,4)
    E,F = (A+B)/2,(C+D)/2
    assert (F-E).norm() < ((C-A).norm()+(D-B).norm())/2
    A,B,C = point(0,0), point(2,0), point(2,2*R3)
    E = C-(C-A)/2
    equal(cross((B+C)/2-(A+E)/2,(B-A)/2+(C-A)/4))
    theta = sp.pi/3
    D = point(sp.Rational(7,2)+2*sp.cos(theta),2*sp.sin(theta))
    E = point(D[0]+D[1]*sp.tan(theta/2),0)
    equal(E[0],sp.Rational(11,2))
    A,B,C,D = point(2,2*R3),point(0,0),point(4,0),point(4,2*R3)
    equal((C-D).norm(),2*R3)
    equal(((A+C)/2-(B+D)/2).norm(),1)

    # w05–w07
    A,B,C = point(0,3),point(-4,0),point(4,0)
    D,E = (5*C+8*A)/13,(5*B+8*A)/13
    P = (D+E)/2
    equal(P[1],cross(B-A,P-A)/5+cross(A-C,P-C)/5)
    beta = -sp.exp(sp.I*sp.pi/3)
    b,c = 2+3*sp.I, 1-4*sp.I
    D,E = (1+beta)*b/2,(1+sp.conjugate(beta))*c/2
    M = (b+c)/2
    equal(norm_squared(D-M),norm_squared(E-M))
    for A,B,C,D in [(point(1,1),point(0,0),point(5,0),point(0,5)),
                    (point(1,4),point(-2,0),point(3,-1),point(6,0))]:
        corners = [A,B,C,D]
        mids = [(U+V)/2 for U,V in zip(corners,corners[1:]+corners[:1])]
        double_area = lambda p: sum(cross(U,V) for U,V in zip(p,p[1:]+p[:1]))
        equal(double_area(mids),double_area(corners)/2)

    # w08–w13 与补充题的精确数值及判定。
    equal(sp.sqrt(6**2+6**2-2*6*6*sp.cos(sp.pi/3))+12,18)
    equal(sp.sqrt(4**2+3**2)+6,11)
    A,B,C,D = point(0,6),point(-4,0),point(9,0),point(0,0)
    M = ((B+C)/2+D)/2
    equal((M-(A+B)/2).dot(M-(A+B)/2),(M-(A+C)/2).dot(M-(A+C)/2))
    side = 2*R3
    A,B = point(0,2*sp.sqrt(2)),point(2*sp.sqrt(2),0)
    K = (A+B)/2
    C = K+side*K/K.norm()
    equal((A-B).norm(),4)
    equal((C-A).norm(),4)
    equal(C.norm(),2+2*R3)
    A,B,C,D = point(0,4),point(5,0),point(0,0),point(4,4)
    E,F,G,H = (A+B)/2,(B+C)/2,(C+D)/2,(D+A)/2
    assert E+G == F+H and cross(F-E,G-F)!=0
    equal(sp.sqrt(13**2-5**2),12)
    equal(point(1,R3).dot(point(R3,-1)))

    equal(sp.sqrt((sp.Rational(3,2)*sp.cos(sp.pi/3)-sp.Rational(3,2))**2+(3*R3/4)**2),HALF*3)
    equal(sp.sqrt(50)+10,10+5*sp.sqrt(2))
    equal(sp.sqrt(17**2-8**2)+sp.sqrt(17**2-15**2),23)
    equal(sp.Rational(10*24,4),60)
    equal(sp.sqrt(50),5*sp.sqrt(2))
    assert ((3+7)/2,(3+3*7)/4)==(5,6)
    assert (28/4,84/3,15/3)==(7,28,5)
    equal(sp.sqrt(10**2-6**2),8)
    equal(sp.sqrt(25**2-7**2),24)
    equal(sp.sqrt(6**2-sp.Rational(18,5)**2),sp.Rational(24,5))

    # c01 的正根、c02 的两次中点系数。
    a,d = sp.symbols("a d", positive=True)
    ratio = (a+sp.sqrt(a*a+d*d))/d
    equal(d*(ratio*ratio-1),2*a*ratio)
    A,B,C,D = point(0,0),point(7,0),point(8,4),point(1,4)
    center = (A+C)/2
    I,J,K,L = [(U+2*V+W)/4 for U,V,W in ((A,B,C),(B,C,D),(C,D,A),(D,A,B))]
    assert (I,J,K,L)==tuple((center+U)/2 for U in (B,C,D,A))


def verify_lec07(data):
    questions = {row["id"]:row for row in data["questions"]}
    expected_ids = (
        {f"h{i:02}" for i in range(1,21)}
        | {f"w{i:02}" for i in range(1,14)}
        | {f"v{i:02}" for i in range(1,7)}
        | {f"e{i}{j}" for i in (1,2) for j in (1,2,3)}
        | {"c01","c02"}
    )
    assert set(questions) == expected_ids
    check_classical()
    check_extensions()
    check_workbook_and_training()
    for key, literal in {
        "h07":"$PN=2MN$", "h08":"$10$", "h11":r"\tfrac14a", "h12":r"\sqrt{17}",
        "h16":r"2+\sqrt{13}", "w03":r"\tfrac{11}2", "w07":r"\tfrac S{2^n}",
        "w08":"$18$", "w09":"$11$", "w11":r"2+2\sqrt3", "w13":r"$90^\circ$",
        "v01":r"\tfrac32", "v03":"$23$", "v04":"$60$", "e11":"$7$",
        "e12":"$28$", "e13":"$PQ=5$", "e21":"$8$", "e22":"$TP=TQ=24$",
        "e23":r"\tfrac{48}5", "c02":"$1/4$",
    }.items():
        assert literal in questions[key]["answer"], key
    for qid in sorted(questions):
        print(f"  PASS  {qid}  {questions[qid]['title']}")
