"""独立验算第 2 期第 9 讲练习册的 24 张题卡、38 道原题与小问。"""

from hashlib import sha256

import sympy as sp


x, t, a, b, c, m, n = sp.symbols("x t a b c m n", real=True)
Q = sp.Rational
R = sp.S.Reals


def equal(left, right=0):
    assert sp.simplify(left - right) == 0, (left, right)


def roots(expr, expected, variable=x, domain=R, forbidden=()):
    numerator = sp.cancel(expr).as_numer_denom()[0]
    admissible = domain - sp.FiniteSet(*forbidden)
    actual = sp.solveset(numerator, variable, domain=admissible)
    assert actual == sp.FiniteSet(*expected), (expr, actual, expected)
    for point in expected:
        equal(expr.subs(variable, point))


def check_workbook_math():
    # 基础练习 1–5：定义、二次项退化、指数及已知根。
    options = (a*x**2+b*x+c, 1/x**2+1/x-2,
               x*x+2*x-(x*x-1), 3*(x+1)**2-2*(x+1))
    assert sp.Poly(options[0].subs(a, 0), x).degree() == 1
    assert not options[1].is_polynomial(x)
    assert sp.Poly(options[2].expand(), x).degree() == 1
    assert sp.Poly(options[3].expand(), x).LC() == 3

    quadratic = (a-1)*x*x+5*x-6
    assert sp.solve(sp.Poly(quadratic, x).LC(), a) == [1]
    assert sp.Poly(quadratic.subs(a, 1), x).degree() == 1
    roots(m*m-4, (-2, 2), m)
    roots(m*m-4, (-2,), m, forbidden=(2,))
    indexed = (m-2)*x**(m*m-2)+x-3
    assert sp.Poly(indexed.subs(m, -2), x).degree() == 2
    assert sp.Poly(indexed.subs(m, 2), x).degree() == 1
    roots((x*x-4*x+m/2).subs(x, 1), (6,), m)
    monic = x*x+m*x-6
    roots(monic.subs(x, -2), (-1,), m)
    roots(monic.subs(m, -1), (-2, 3))

    # 基础练习 6–10：三式的完整根集、复合方程及配方的正负分支。
    roots((x-6)**2-2*(6-x), (4, 6))
    roots(x*x-4*x-5, (-1, 5))
    roots(7*x*x-11*x-6, (-Q(3, 7), 2))
    u = 6*x*x-7*x
    roots(u*u-2*u-3, (-Q(1, 3), Q(1, 6), 1, Q(3, 2)))
    roots((x-3)**2-8, (3-2*sp.sqrt(2), 3+2*sp.sqrt(2)))
    roots(x*x-6*x+9-(5-2*x)**2, (2, Q(8, 3)))
    discriminant = b*b-4*a*c
    general = a*x*x+b*x+c
    equal(4*a*general, (2*a*x+b)**2-discriminant)
    assert sp.solve(discriminant, c) == [b*b/(4*a)]
    for sign in (-1, 1):
        equal(general.subs(x, (-b+sign*sp.sqrt(discriminant))/(2*a)))
    roots(general.subs({a: -2, b: 0, c: 8}), (-2, 2))
    roots(general.subs(c, b*b/(4*a)).subs({a: 2, b: 4}), (-1,))
    roots(general.subs({a: 1, b: 0, c: 1}), ())
    roots(x*x+4*x+2, (-2-sp.sqrt(2), -2+sp.sqrt(2)))
    roots(x*x+x/6-Q(1, 3), (-Q(2, 3), Q(1, 2)))
    roots(3*x*x+1-2*sp.sqrt(3)*x, (sp.sqrt(3)/3,))
    equal(sp.diff(3*x*x+1-2*sp.sqrt(3)*x, x).subs(x, sp.sqrt(3)/3))

    # 复习巩固 1–3：参数等根、不可达的换元值、绝对值分段。
    poly = m*x*x-(3*m*m+2)*x+6*m
    assert set(sp.solve(poly, x)) == {2/m, 3*m}
    roots(poly.subs(m, 0), (0,))
    roots(3*m*m-2, (-sp.sqrt(Q(2, 3)), sp.sqrt(Q(2, 3))), m)
    u = 2*x*x+x
    roots(u*u-2*u-3, (-Q(3, 2), 1))
    roots(u+1, ())
    roots(x*x-2*x-5*(x-1)+7, (3, 4), domain=sp.Interval(1, sp.oo))
    roots(x*x-2*x+5*(x-1)+7, (-2, -1),
          domain=sp.Interval.open(-sp.oo, 1))
    roots(x*x-3*x+2, (1, 2), domain=sp.Interval(0, sp.oo))
    roots(-x*x+3*x+2, ((3-sp.sqrt(17))/2,), domain=sp.Interval.open(-sp.oo, 0))

    # 复习巩固 4–5：保留原始分母的禁取值，枚举无解的全部参数。
    roots(x/(x+1)-1-3/((x+1)*(x-2)), (), forbidden=(-1, 2))
    roots((x-4)/(x-5)+(x-8)/(x-9)-(x-7)/(x-8)-(x-5)/(x-6),
          (7,), forbidden=(5, 6, 8, 9))
    denominators = (x*x+x, x*x+3*x+2, x*x+5*x+6, x*x+7*x+12)
    roots(sum(1/d for d in denominators)-Q(4, 21), (-7, 3),
          forbidden=(0, -1, -2, -3, -4))
    left = (x+1)/(x+2)-x/(x-1)-(a*x+2)/((x-1)*(x+2))
    equal(left*(x-1)*(x+2), -(a+2)*x-3)
    roots(left.subs(a, -2), (), forbidden=(1, -2))
    root = sp.solve(-(a+2)*x-3, x)[0]
    roots(root-1, (-5,), a, forbidden=(-2,))
    roots(root+2, (-Q(1, 2),), a, forbidden=(-2,))

    # 复习巩固 6：精确计算平方后的候选根，并代回未经平方的原式。
    roots(4*(2*x+1)*(x-3)-(x+2)**2, (4,), domain=sp.Interval(3, sp.oo))
    equal((sp.sqrt(2*x+1)+sp.sqrt(x-3)-2*sp.sqrt(x)).subs(x, 4))
    roots(t*t-15-2*t, (5,), t, sp.Interval(0, sp.oo))
    for point in (-9-sp.sqrt(61), -9+sp.sqrt(61)):
        equal((x*x+18*x+30-2*sp.sqrt(x*x+18*x+45)).subs(x, point))
    roots(16*x*x-36-(18-4*x)**2, (Q(5, 2),),
          domain=sp.Interval(Q(3, 2), Q(9, 2)))
    equal((sp.sqrt(4*x+6)+sp.sqrt(4*x-6)).subs(x, Q(5, 2)), 6)

    # 补充练习 1–3：符号参数解、二次降为一次/恒等式及边界重根。
    assert set(sp.solve(x*x-2*m*x+m*m-n*n, x)) == {m-n, m+n}
    assert set(sp.solve(x*x+3*a*a-4*a*x+2*a-1, x)) == {a+1, 3*a-1}
    roots(x*x+3-4*x+2-1, (2,))
    poly = (a-b+c)*x*x+2*a*x+a+b-c
    assert set(sp.solve(poly, x)) == {-1, -(a+b-c)/(a-b+c)}
    equal(poly.subs(c, b-a), 2*a*(x+1))
    equal(poly.subs({a: 0, c: b}))
    equal(poly.subs(c, b), a*(x+1)**2)
    poly = (m-1)*x*x+(2*m-1)*x+m-3
    equal(sp.discriminant(poly, x), 12*m-11)
    roots(poly.subs(m, 1), (2,))
    roots(poly.subs(m, Q(11, 12)), (5,))
    roots(poly.subs(m, 0), ())
    for sign in (-1, 1):
        equal(poly.subs(x, (1-2*m+sign*sp.sqrt(12*m-11))/(2*(m-1))))
    u = x*x-x
    roots(u*u-4*u-12, (-2, 3))
    assert sp.minimum(u, x) == -Q(1, 4)

    # 补充练习 4–6：相异实根、绝对值两层分段和连续裂项的首末项。
    poly = (x**3-3*x*x+x-2)*(x**3-x*x-4*x+7)+6*x*x-15*x+18
    roots(poly, (-2, 1-sp.sqrt(2), 1, 2, 1+sp.sqrt(2)))
    equal(sp.diff(poly, x).subs(x, 1))
    for lower, higher, body, expected in (
        (-sp.oo, -Q(1, 2), -2*x-1-x*x, (-3,)),
        (-Q(1, 2), sp.oo, 2*x+1-x*x, (1+sp.sqrt(6),)),
    ):
        domain = sp.Interval(lower, higher, left_open=(lower == -sp.oo),
                             right_open=True)
        roots(body-4, (), domain=domain)
        roots(body+4, expected, domain=domain)
    roots((x+1)/(x+2)+(x+8)/(x+9)-(x+2)/(x+3)-(x+7)/(x+8),
          (-Q(11, 2),), forbidden=(-2, -3, -8, -9))
    equal(1/((x-t)*(x-t-1)), 1/(x-t-1)-1/(x-t))
    equal(sum(Q(1, (2014-k)*(2013-k)) for k in range(2013)), 1-Q(1, 2014))
    roots(1/(x-2013)-1, (2014,), forbidden=(0, 2013))

    # 补充练习 7–8：区分平方前符号、实立方根和原式的分母限制。
    radical = 3*x*x+x
    domain = sp.solveset(radical >= 0, x, domain=R)
    roots(radical-(3-x)**2, (-Q(9, 2), 1),
          domain=domain & sp.Interval(-sp.oo, 3))
    roots(radical-(-3-x)**2, (), domain=domain & sp.Interval(-sp.oo, -3))
    for point in (-Q(9, 2), 1):
        equal((4*x*x+x+2*x*sp.sqrt(radical)).subs(x, point), 9)
    expr = (t**4-1)/(t*t-1)-(t*t-1)/(t+1)-4
    roots(expr, (2,), t, forbidden=(-1, 1))
    assert 2**3 == 8
    equal(t**3+(1-t)**3, 1-3*t*(1-t))
    possible_first_roots = sp.solveset(t**3+(1-t)**3-61, t, domain=R)
    original_roots = {value**3-45 for value in possible_first_roots}
    assert original_roots == {-109, 80}
    for point in original_roots:
        equal(sp.real_root(45+point, 3)+sp.real_root(16-point, 3), 1)


# 对照两册原题及已独立验算的答案。文案修订时应同步复核对应题目。
CHECKED_TEXT = {
    "w01": "4f9ab15b69880eb9cb1468beb8ec9cae5e3dbe81f93df47468bc4af7221e7ce3",
    "w02": "972c04ce1e2da6e4f6cfcc945db3abc60835aa9e9109f99a32d7578243e3af27",
    "w03": "835c66e6a92ebf9b24e8d0681e990c83815be8b9e2c65f6d913d1fbd178b8490",
    "w04": "89427816cda433e1afd33468fe65aa7a0a021a84e7ce5284d701de09d10a8097",
    "w05": "f74baa18572812f51474318606cdfd972bd5265fbda6719ed814829dd8153bcf",
    "w06": "c96e338037b24486a249fcfe30db60c54e1c08dbc18ab40cfae329ba0c4e25b3",
    "w07": "f5989b6ad9aceec5b824f484a730ae4b8741601dbbe83539ac713ec0bc9435e4",
    "w08": "3ebbc540fa46fbaa7a3b7d9986462475ea2a31f8d80beb25224057a7481de841",
    "w09": "7a506adefd4e7ec2b9765c628e1277380c07ae2b6c3c725d26102657f683871a",
    "w10": "d06353790889c432dca97f95c9dcaefc71dfc92fd6ee4321b16b6685b13f574d",
    "w11": "bf7b72d647967b536d904406e4bdcf5b11c89e4d62819f4461a41c5d030fa4c4",
    "w12": "3f14a31ccec28a9d826b29a2498f87d3480cff292f90fd6df67032eda0e2447c",
    "w13": "3071500fdeb106c97320a66384b5f0b38a1b880010f359924660b7dd004db0ce",
    "w14": "a5970eb3caa6be8a78127536aa88de781cbd2ae349da96e47bbf6983dd610734",
    "w15": "3222946c3d3a0206637d4320d4803475074b5ae51f4e23c4e2d86c3a23a56ef2",
    "w16": "31d05aa371269259f86cd3c7cb4bcf6c55b1a788cfa86303f7498699bb127239",
    "w17": "24bebbe42b8a542d47322cba0058e4ca5c1abb867976b070b9120ec39a7976fe",
    "w18": "4932b8c5bb02f6195b4e1812719092439a072d8b11e8a6488e52c35d6213c964",
    "w19": "e66cfb96125ae514d93ce61cdadcfa7107e737ba1de2e864fab2b727f827646e",
    "w20": "00f1226ae383b4868587a14b1c7bfff980a5bcaa70e8d421ce30fef59a9b867c",
    "w21": "30615beba202f4d53e31233ab343c09e436b34211da7ed772c32536ba6c66bd7",
    "w22": "e8d02ae30e247102a3911158265036a12f33ddcdf5a64024546e1c6c0c574ec9",
    "w23": "8285b7d0b7c482560601a1559897814e1f1bdb4d54ec292fb5a2b51621614a4d",
    "w24": "d69d1c90684c97e74331525d971edd5da53db94c0c3d9ce457e17f995849a6fb",
}


def verify(data):
    workbook = {q["id"]: q for q in data["questions"] if q["id"].startswith("w")}
    assert workbook.keys() == CHECKED_TEXT.keys()
    check_workbook_math()
    for qid, digest in CHECKED_TEXT.items():
        question = workbook[qid]
        text = question["stem"] + "\n" + question["answer"]
        assert sha256(text.encode("utf-8")).hexdigest() == digest, qid
