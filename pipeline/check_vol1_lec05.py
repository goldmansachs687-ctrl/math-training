"""第 5 讲逐题核算，含原题小问、余式边界及三道拓展示范。"""
from hashlib import sha256
from itertools import accumulate

import sympy as sp

Q = sp.Rational
x, y, z, a, b, c, k, m, n, p, q, u, v = sp.symbols("x y z a b c k m n p q u v", real=True)


def eq(actual, expected):
    return sp.simplify(actual - expected) == 0


def division(dividend, divisor, quotient, remainder):
    calculated_q, calculated_r = sp.div(dividend, divisor, x)
    return (eq(calculated_q, quotient) and eq(calculated_r, remainder)
            and eq(quotient*divisor+remainder, dividend)
            and sp.degree(remainder,x) < sp.degree(divisor,x))


def handout_checks():
    first = 9*a**3*b**2-5*b**3-1
    second = -7*a**2*b**3+8*b**3+2
    yield "h01", (
        eq(2*first+second,18*a**3*b**2-7*a**2*b**3-2*b**3),
        eq(3*second-first,-9*a**3*b**2-21*a**2*b**3+29*b**3+7),
    )

    A, C = x**2-4*x*y+3*y**2, 3*x**2-2*x*y-y**2
    B = (C-A)/2
    E = B-2*C
    D, F = sp.symbols("D F")
    # 展开图中央 C 折为底，正反面分别为 A/C、B/D、E/F。
    folded = sp.solve((B+D-A-C,E+F-A-C),(D,F))
    yield "h02", (
        eq(folded[D],3*x**2-7*x*y+4*y**2),
        eq(folded[F],9*x**2-11*x*y+2*y**2),
    )

    values = sp.solve((2*n+m-5,n-2*m-5),(n,m))
    expression = 2*(n**3*m**5)**2/(n**5*m/2)*(n*m**3)
    yield "h03", values == {m:-1,n:3} and expression.subs(values) == 36

    # 例 4 分别由目标指数、同底指数的线性关系、倒指数建立等式。
    yield "h04", (
        2**3*3**2 == 72,
        sp.powsimp(4**x*32**y,force=True).subs(x,(3-5*y)/2).simplify() == 8,
        eq(sp.expand_log(sp.log(25)+sp.log(80)-sp.log(2000),force=True),0),
        25*80 == 2000,
    )

    yield "h05", (
        64**41 < 256**31 < 1024**25,
        2**55 < 6**22 < 3**44 < 5**33,
    )

    yield "h06", (
        eq(12*x**2*y*(-Q(2,3)*x**2-Q(5,6)*x*y+Q(3,4)*y**2),-8*x**4*y-10*x**3*y**2+9*x**2*y**3),
        eq((x**2*y**3-x**3*y**2)*(x**2-y**2)*(x+y),-x**6*y**2+2*x**4*y**4-x**2*y**6),
        eq((Q(2,3)*a**4*b**7-Q(1,9)*a**2*b**6)/(-a*b**3/3)**2,6*a**2*b-1),
        eq((4*x**2*y**2)**2/(8*y**2)-(6*x**6*y**4-2*x**2*y**2)/(2*x**2*y**2),1-x**4*y**2),
    )

    yield "h07", division(2*x**4+3*x**2-x+2, x**2-2*x+3, 2*x**2+4*x+5, -3*x-13)
    remainder = sp.rem(x**4+p*x**2+q,x**2+2*x+5,x)
    solution = sp.solve(sp.Poly(remainder,x).all_coeffs(),(p,q))
    yield "h08", solution == {p:6,q:25} and (p*q).subs(solution) == 150

    A, B = 2*x**2-3*x*y+2*y**2, 2*x**2+x*y-3*y**2
    yield "h09", eq(A-(B-2*A),4*x**2-10*x*y+9*y**2)
    yield "h10", eq((9**x*27**y).subs(x,(4-3*y)/2),81)
    yield "h11", (2**3)**4 == (2**4)**3 == (4**3)**2 == (4**2)**3 < (3**2)**4
    yield "h12", (
        eq((x+y)*(x-2*y),x**2-x*y-2*y**2),
        eq((-x**3+2*x**2-5)*(2*x**2-3*x+1),-2*x**5+7*x**4-7*x**3-8*x**2+15*x-5),
        eq((Q(3,5)*a**8*b**2-Q(6,5)*a**3*b**4-Q(9,5)*a**2*b**3)/(Q(3,5)*a*b**2),a**7-2*a**2*b**2-3*a*b),
    )
    yield "h13", division(x**3-3*x**2-x-1,3*x**2-2*x+1,x/3-Q(7,9),-Q(26,9)*x-Q(2,9))


def workbook_checks():
    candidates = [
        2*x+1, 3*a*b**2, sp.Integer(10), a*10**n,
        sp.Eq(a+b,b+a,evaluate=False), sp.Gt(3,2,evaluate=False),
        sp.Eq(k,sp.pi*a**2,evaluate=False), sp.Eq(3+4,7,evaluate=False), sp.pi,
    ]
    yield "w01", [i for i,t in enumerate(candidates,1) if isinstance(t,sp.Expr)] == [1,2,3,4,9]

    expressions = [x,-Q(1,3),-x*y**2/5,(a+b)/9,2*x*y/(x+y),2*a*b+1/c,x**2/2+x/3+1,z**2-Q(1,9),2/z]
    counts = [len(sp.Poly(term,a,b,c,x,y,z).terms()) for term in expressions
              if term.is_polynomial(a,b,c,x,y,z)]
    yield "w02", counts.count(1) == counts.count(2)+counts.count(3) == 3

    terms = [-x**3*y**2/5,-3**4*a**2*b,-Q(9,10)*m*n,2*sp.pi*z**2,-x**2*y*z,x**3]
    polys = [sp.Poly(term,a,b,m,n,x,y,z) for term in terms]
    yield "w03", (
        [poly.LC() for poly in polys] == [-Q(1,5),-81,-Q(9,10),2*sp.pi,-1,1],
        [poly.total_degree() for poly in polys] == [5,3,2,2,4,3],
    )
    roots = sp.solveset(sp.Abs(n)-1,n,sp.S.Reals)
    yield "w04", set(roots) == {-1,1} and {sp.solve(m+1-3,m)[0]+i for i in roots} == {1,3}

    terms = [-x*y**3/3,-x**3*y/100,-x**4*y**2/10,x**2*y]
    poly = sp.Poly(sum(terms), x, y)
    yield "w05", (
        poly.total_degree() == 6, len(poly.terms()) == 4,
        [monomial for monomial,_ in poly.terms()] == [(4,2),(3,1),(2,1),(1,3)],
        poly.coeffs()[1] == -Q(1,100),
        poly.coeffs().index(min(poly.coeffs())) == 3,
    )

    left = 7*x*y**2-x**3*y**4/3+(m-5)*x**5*y**3+1
    fallback = sp.Poly(left.subs(m,5),x,y)
    coefficient_constraint = sp.Poly(left,x,y).coeff_monomial(x**5*y**3)+3
    mv = sp.solve(coefficient_constraint,m)[0]
    nv = sp.solve(n+4-sp.Poly(left.subs(m,mv),x,y).total_degree(),n)[0]
    yield "w06", (
        fallback.total_degree() == 7 and fallback.coeff_monomial(x**3*y**4) != -3,
        (mv,nv,3*mv+2*nv) == (2,4,14),
    )

    target = -x**2*y+6*x*y**2-x**3/5-7*y**3+4
    x_order = [4,-7*y**3,6*x*y**2,-x**2*y,-x**3/5]
    y_order = [-7*y**3,6*x*y**2,-x**2*y,-x**3/5,4]
    yield "w07", (
        eq(sum(x_order),target) and [sp.degree(term,x) for term in x_order] == [0,0,1,2,3],
        eq(sum(y_order),target) and [sp.degree(term,y) for term in y_order] == [3,2,1,0,0],
    )
    yield "w08", eq(-3*x+6*x**2+6-5*x**2-4*x-5,x**2-7*x+1)
    yield "w09", eq(a**2-b**4+2*a**2*b**2-a**4,a**2-(b**4-2*a**2*b**2+a**4))
    yield "w10", 6**39 < 15**26 < 3**65 < 4**52
    identity = (x+1)*(x**2+m*x+n)-(x**3-2*x**2-4*x-1)
    yield "w11", sp.solve(sp.Poly(identity,x).all_coeffs(),(m,n)) == {m:-3,n:-1}
    target = sp.Poly((x**2+p*x+8)*(x**2-3*x+q),x)
    yield "w12", sp.solve([target.nth(2),target.nth(3)],(p,q)) == {p:3,q:1}
    first_dividend = 2*x**3 + 3*x**2 - 5*x + 1
    second_dividend = 6*x**4 - 5*x**3 - 3*x**2 - x + 4
    first_row = tuple(accumulate(sp.Poly(first_dividend, x).all_coeffs(), lambda prev, coef: 2*prev + coef))
    second_row = tuple(accumulate(sp.Poly(second_dividend, x).all_coeffs(), lambda prev, coef: -prev/2 + coef))
    yield "w13", (
        first_row == (2, 7, 9, 19),
        second_row == (6, -8, 1, -Q(3, 2), Q(19, 4)),
        division(first_dividend, x-2, 2*x**2+7*x+9, 19),
        division(second_dividend, 2*x+1, 3*x**3-4*x**2+x/2-Q(3,4), Q(19,4)),
    )


def supplementary_checks():
    A, B = 3*x**2-x*y+2*y**2, -x**2+4*x*y-y**2
    yield "v01", eq(2*(A-B)-(A-3*B),2*x**2+3*x*y+y**2)
    pairs = [(i,j) for i in range(5) for j in range(5) if i+j == 4]
    yield "v02", (
        [(i,j) for i,j in pairs if sp.Poly(x**i*y**j,x,y).monoms() == [(3,1)]] == [(3,1)],
        pairs == [(0,4),(1,3),(2,2),(3,1),(4,0)],
    )
    yield "v03", 3**24 < 5**18 < 2**42
    yield "v04", sp.Poly((2*x**2-3*x+1)*(x**3+4*x**2-5*x+2),x).nth(3) == -21
    rem = sp.rem(x**4+m*x**2+x-10,x-2,x)
    yield "v05", sp.solve(rem,m) == [-2]
    yield "v06", division(x**4-3*x+2,x**2-x+2,x**2+x-1,-6*x+4)

    yield "e11", sp.Poly((x**2-2*x+4)*(3*x**2+x-5),x).nth(2) == 5
    poly = sp.Poly((k-2)*x**4+(k+1)*x**3-5*x+7,x)
    yield "e12", sp.solve(poly.nth(4),k) == [2] and poly.nth(3).subs(k,2) == 3
    poly = sp.Poly((x**2+a*x+5)*(x**2+b*x+2),x)
    yield "e13", set(sp.solve([poly.nth(2),poly.nth(3)],(a,b))) == {
        (sp.sqrt(7),-sp.sqrt(7)),(-sp.sqrt(7),sp.sqrt(7)),
    }
    yield "e21", eq((9**u*27**v).subs(u,(5-3*v)/2),243)
    yield "e22", 5**8 < 3**12 < 2**20
    xy = sp.solve((2*x+3*y-6,3*x+2*y-5),(x,y))
    yield "e23", (32**(x+y)).subs(xy) == 2048
    yield "e31", sp.rem(x**3-2*x+5,x+2,x) == 1
    yield "e32", division(3*x**3-x**2+2*x-4,3*x-1,x**2+Q(2,3),-Q(10,3))
    yield "e33", eq(sp.rem(x**7-2*x**3+5,(x-1)*(x+2),x),37*x-33)


def challenge_checks():
    even = x**4+(2*v-u**2)*x**2+v**2
    general_rem = sp.rem(x**4+p*x**2+q,x**2+u*x+v,x)
    yield "c01", (
        eq(general_rem, -u*(p-2*v+u**2)*x+q-v*(p-v+u**2)),
        eq(even,(x**2+u*x+v)*(x**2-u*x+v)),
        sp.solve(sp.Poly(general_rem.subs(u,2),x).all_coeffs(),(p,q)) == {p:2*v-4,q:v**2},
    )

    rem = x**2+x-1
    divisor = (x-1)*(x-2)*(x-3)
    coefficients = sp.Matrix([[root**2,root,1] for root in (1,2,3)])
    yield "c02", (
        [rem.subs(x,root) for root in (1,2,3)] == [1,5,11],
        coefficients.det() != 0,
        division(divisor*(x**2-5)+rem,divisor,x**2-5,rem),
    )

    divisor = x**2+x+1
    yield "c03", (
        eq(x**3-1,(x-1)*divisor),
        eq(sp.rem(x**2026+x**2025-2*x**2024,divisor,x),3*x+3),
    )

    # 降低指数这一步恒等；另覆盖所有小规模整除、非整除与 n<m 的余数。
    identity = eq(x**(m+n)-x**n,x**n*(x**m-1))
    small_cases = all(eq(sp.rem(x**j-1,x**i-1,x),x**(j%i)-1)
                      for i in range(1,9) for j in range(1,18))
    yield "c04", identity and small_cases

    poly = sp.Poly((x+a)*(x+b)*(x+c),x)
    complex_pair = [(-1+sp.sqrt(3)*sp.I)/2,(-1-sp.sqrt(3)*sp.I)/2]
    yield "c05", (
        eq(poly.nth(2)**2-2*poly.nth(1),a**2+b**2+c**2),
        eq(poly.as_expr().subs({a:1,b:complex_pair[0],c:complex_pair[1]}),x**3+1),
    )


def extension_checks():
    poly = sp.Poly((x**2+2*x-1)*(3*x**2-x+4),x)
    assert poly.nth(2) == -1
    assert eq((8**u*4**v).subs(u,(5-2*v)/3),32) and 2**15 < 3**10
    assert division(x**3+2*x-4,x-2,x**2+2*x+6,8)


def fingerprint(question):
    reviewed = "\n".join(question[field] for field in ("stem", "answer", "level3_solution"))
    return sha256(reviewed.encode()).hexdigest()


def verify(data):
    """校对发布的文字版本，并独立验证题设推导、答案和边界。"""
    questions = data["questions"]
    rows = {question["id"]:question for question in questions}
    cases = dict((*handout_checks(),*workbook_checks(),*supplementary_checks(),*challenge_checks()))
    if len(rows) != len(questions) or rows.keys() != cases.keys() or rows.keys() != REVIEWED.keys():
        raise ValueError("第 5 讲题号与独立验算表不一致")
    for qid, checks in cases.items():
        if not all(checks if isinstance(checks,tuple) else (checks,)):
            raise ValueError(f"{qid} 的某个数学结论未通过验算")
        if fingerprint(rows[qid]) != REVIEWED[qid]:
            raise ValueError(f"{qid} 的题干、答案或解析改动后需要重新对照算式")
        print(f'  PASS  {qid}  {rows[qid]["title"]}')
    extension_checks()
    print("  PASS  ext01–ext03 拓展示例与推导")


# 与原页或原创题设逐问对读后锁定的题干、答案和解答版本。
REVIEWED = {
    "h01": "9adf01992a5b8b4aa67ccd96bd759106b4e2554f4c559b2fd05073aee92fb65b",
    "h02": "8dd9d2991f8e409727f9cb2b77e1d560b80db3504149b7acc78aa1499295da1b",
    "h03": "c386b2e6bf3caf9aabc04592ba431cebab99ee9f3180ded845d2bb319165fa28",
    "h04": "5e2a15f8c0f4d5392d4262876704c8b963027070999089a971ab91d2bfddaeb7",
    "h05": "7360461289ff6aaf8640bec60757d81b67c1a255fe743e6bcb67841f70a40445",
    "h06": "06982c4134271bccdc84522c3718b9c6dc1ccdc71b878f31fe15646664f9132b",
    "h07": "65f19fcbd951a225af5748e4898c090781afa4593418652c53e19263010199cc",
    "h08": "24d1a4cc83f4e93c21f67e234aa12fd5da45bbb1747ed5cba47ce4e049060d7f",
    "h09": "2623772ac95d42ef6530ccb1c6ec316dcfb33b5dfbe8242be1f3b6e3a4af486d",
    "h10": "2122731ea6fc94653a2a31c089b2d1739828c9228a1295cbb0389db347495541",
    "h11": "a1d7284677f0819095e8504466857b1d6b991f09931b1383af0df21dd37e5435",
    "h12": "75bf289db6ac7b81cc986fc1f6338f8879243723ab232019670f55cab0d2b877",
    "h13": "915c81a80ac4eb6cbd7b1df42ec828c5de4e5fec1995e94ea602f53537e05271",
    "w01": "95159c3b89734395910c203f45ca1824690bfd516ff659a03e656bfdd2a349f7",
    "w02": "1f06fab92c18448347125914c04200dc02ef85dd47bf4bdc958c0fd695143b86",
    "w03": "97cb66a1c1a5cce25cc17cbb431cdd0b23b832f1e9a03a8c814cfaa63fc7988e",
    "w04": "cb04a120e9da0fc66202aefed9cbdd21fff0e93b3af977a5bf445a6a45d27f48",
    "w05": "a86c8d71438acf95bc12e6f9acba33f7d82705a40baeb5209e8b00dcb309a3f1",
    "w06": "8f84cbe2434729353fc1397feac425215a914e2130c7c0f62b7ae3ad9616b3d3",
    "w07": "95469f95458a8f04760f211b16a00b641d8f58ff3e0b5c050706809e5855d90a",
    "w08": "c43543a506f8dce31fe8059d94fa48ea4709876b1095eb56fa777fdcba2206a0",
    "w09": "4466eb14065c38c6e83ed9d68c12a7916ac05eb7aa81b1451e55f74eb252f5a3",
    "w10": "5c08cb8789f196be051b4c645eb7be5511937636b8dff9235f1810a21b18229c",
    "w11": "df01b79d9d366457254a33083155e481f784837ae196fa8829abff97f542f894",
    "w12": "be6c728ba946934ef1b65f075e42286b09466dca2418b269e2e326dd4f419c7a",
    "w13": "793b2d62b5620cf64fec558171d7fbf99ff4bfd50b6b876c51061ff62db411b8",
    "v01": "34eb9526ec8a29a27b80fc9f4406f4d399e289993b9edd6e051772a608260c1a",
    "v02": "72905cc60e47301ad9c520110fdd929eb355a1ff6553a7837c714e904d848801",
    "v03": "6ff30ca9154af0a307ce8bb1ff4c789b47b2f70b2d482e69ebf4209348746183",
    "v04": "9af346398cd3e4cfc7841f8991ad901bda5cd9b6a3f3b3d79948200225830f09",
    "v05": "177ba0e613e40a26f6bc6cac3d0e98eb31fbc8b36d4b2b58369a169a4daa38ea",
    "v06": "2beec8665b0d90b23559ce16acf826156ed6b5a317d0bb4e117a9a7a9c44009d",
    "e11": "1ea75f5fe346126f8d58508392650059d376f4912bc9f107a10e0f5f70379cda",
    "e12": "06548005c6edc7040ce974784e23cff34dbc0b4e984a7710217557f36df9e4ad",
    "e13": "fe9f1ec90dff1f19e013bf4c2ebb18a0611f0ad1c35c6a0b626755cbd3198877",
    "e21": "728c4dd8b2f8fa1f90fc064bb512c0594303bc52b51ecfaaf722a6fbb820bacf",
    "e22": "72bebb13a7b475cda544052e74aad1b3c5e225251cdba0fe84a1511308ee085f",
    "e23": "740846e6984d4fc963208deecd1289374263a0e128846d38ffb6b64bde074b78",
    "e31": "62806f2b33be617ac2a179af87a9af00015b385d71c8162801c16f4ee4603c01",
    "e32": "759e044f7c88504b50fe03befda455ed19251095bdca40f6fae7997acaa38417",
    "e33": "9582caff03b902d8aa250131b3c6b6a3ef63f54df53f32c22efa76c22cffd8fd",
    "c01": "e7520e1a76bb7d95563ed7e7d3c9ec1ea20427621fda610e83ce3eb667cc4ff5",
    "c02": "ecffc26433ec893d90df692ec1d0df4fe88544d4189d93db1d4b42a195e8cd93",
    "c03": "d5371a64513a8f507ebab141a5e456c34841836adf569f8d562f1dd4a0caef56",
    "c04": "82123ffc36161add5ec1795a103f40b9e170034294b5fa9c71500e5699fa13ff",
    "c05": "f865910534fe80202ef9795dc114b89b0ab10b6fc01107e9e4db8bd5632814e1",
}
