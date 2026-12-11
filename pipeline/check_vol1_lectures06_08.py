"""第 6 至 8 讲的逐题复核，使用精确式、余式和符号恒等式。"""
from hashlib import sha256
from math import comb, prod

import sympy as sp

Q = sp.Rational
a, b, c, d, x, y, z, m, n, p, k, t, u, v = sp.symbols("a b c d x y z m n p k t u v", real=True)


def equal(actual, expected):
    return sp.simplify(actual - expected) == 0


def compiled_checks(data, checks, extensions, reviewed):
    questions = data["questions"]
    if len(questions) != len(checks) or {q["id"] for q in questions} != checks.keys():
        raise ValueError(f'{data["id"]} 题号与验算清单不符')
    for question in questions:
        result = checks[question["id"]]
        if not all(result if isinstance(result, tuple) else (result,)):
            raise ValueError(f'{data["id"]}/{question["id"]} 数学验算失败')
    if len(data["extensions"]) != 3 or not all(extensions):
        raise ValueError(f'{data["id"]} 拓展示例验算失败')
    # 题干、答案和解答已与原页及独立算式逐题对读。改动这些字段时须重新对读。
    text = "\x1e".join(
        "\x1f".join(question[key] for key in ("id", "stem", "answer", "level3_solution"))
        for question in questions
    )
    if sha256(text.encode()).hexdigest() != reviewed:
        raise ValueError(f'{data["id"]} 的题干、答案或解答有未经复核的改动')
    print(f'{data["id"]}：{len(questions)} 题及 3 个拓展示例验算通过。')


def verify_06(data):
    expr = (Q(3, 4)*x**4*y**7 + x**3*y**8/2 - x**2*y**6/9)/(-x*y**3/3)**2
    second = a*a*b - (a*a*b - (2*a*b*c - a*a*c - 3*a*a*b) - 4*a*a*c) - a*b*c
    ab = {a: -3, b: 2}
    vc = sp.solve((2-a+1+b+c-7).subs(ab), c)[0]
    cubic = x**3+a*x**2+b*x+c
    conditions = sp.solve((cubic.subs(x, 1)-1, cubic.subs(x, 2)-2), (b, c))
    prices = sp.solve((3*a+7*b+c-Q(315, 100), 4*a+10*b+c-Q(420, 100)), (a, c))
    sixth = sp.Poly((2*x-1)**5, x)
    seventh = sp.Poly((x*x-x+1)**6, x)
    thirteenth = sp.Poly((2*x-1)**6, x)
    first_work = sp.solve((a-2*b+3*c-7, 4*a+3*b-2*c-3), (a, b))
    second_work = sp.solve((a+2*b+3*c+4*d-3, a-2*b+4*c+5*d-2), (a, b))
    next_work = sp.solve((3*a+b+2*c-3, a+3*b+2*c-1), (a, b))
    polynomial = a*x**7+b*x**5+c*x**3+d*x+n
    odd_test = a*x**7+b*x**6+c*x**3+d*x*x+t*x+u
    roots = sp.solve(x*x-x-2, x)
    checks = {
        "h01": (expr.subs({x: Q(1, 2), y: -4}) == Q(113, 4), vc == -1,
                second.subs({**ab, c: vc}) == -75),
        "h02": (sp.rem(3*x*x+9*x-2, x*x+3*x-2, x) == 4,
                (8*a+2*b+1).subs(b, sp.solve(-8*a-2*b-5, b)[0]).expand() == -4),
        "h03": equal((cubic.subs(x, 8)-cubic.subs(x, -5)).subs(conditions), 559),
        "h04": (equal((a+b+c).subs(prices), Q(105, 100)),
                equal((3*a*a+4*b*b-5*p).subs({a*a: 14-p, b*b: 2*p-6}), 18)),
        "h05": sp.rem(-x**3+2*x+2002, x*x-x-1, x) == 2001,
        "h06": (sixth.eval(-1) == -243, sum(sixth.nth(i) for i in range(1, 6)) == 2,
                sum(sixth.nth(i) for i in (0, 2, 4)) == -121),
        "h07": sum(seventh.nth(i) for i in range(0, 13, 2)) == 365,
        "h08": (5*a*a*b-(2*a*a*b-(a*b*b-2*a*a*b)-4)-2*a*b*b).subs({a: -2, b: Q(1, 4)}) == Q(41, 8),
        "h09": (2*(a*a-3*a*b-3*b)-3*(-a*a-2*a*b+2*b)).subs({a: 2, b: -2}) ==
               (2*(a*a-3*a*b-3*b)-3*(-a*a-2*a*b+2*b)).subs({a: -2, b: -2}) == 44,
        "h10": (equal((-27*a-3*b-5).subs(b, sp.solve(27*a+3*b-4, b)[0]), -9),
                equal((-a+b-3).subs(a, b+3), -6),
                equal((-27*a-3*b+2).subs(b, sp.solve(27*a+3*b+1, b)[0]), 3)),
        "h11": sp.rem(m**3+2*m*m-1997, m*m+m-1, m) == -1996,
        "h12": sp.rem(9*x**4+12*x**3-3*x*x-7*x+1999, 3*x**3-x-1, x) == 2003,
        "h13": (sum(thirteenth.all_coeffs()) == 1, sum(thirteenth.nth(i) for i in (0, 2, 4, 6)) == 365),
        "w01": (equal((5*a+12*b-13*c).subs(first_work), -15),
                equal((a+10*b+c+2*d).subs(second_work), 5)),
        "w02": equal((2*a+c).subs(next_work), 2),
        "w03": sp.solve((polynomial.subs(x, 2)-23, polynomial.subs(x, -2)+35), (d, n))[n] == -6,
        "w04": sp.rem(6*x**4+11*x**3-7*x*x-3*x-7, 3*x*x+4*x-7, x) == 0,
        "w05": sum(abs(sp.Poly((1-3*x)**5, x).nth(i)) for i in range(1, 6)) == 1023,
        "e11": (2*x).subs(sp.solve((x+y-8, x-y-2), (x, y))) == 10,
        "e12": equal((3*a-b+3*c).subs(sp.solve((a+b+c-6, a-b+c-2), (a, b))), 10),
        "e13": (4*a+b-2*c).subs(sp.solve((a+b+c-6, a-b-1, b-c-2), (a, b, c))) == 15,
        "e21": sp.rem(x**3-3*x, x*x-x-2, x) == 2,
        "e22": {r**3 for r in roots} == {-1, 8},
        "e23": (sp.solve((roots[0]**4-k*roots[0])-(roots[1]**4-k*roots[1]), k) == [5],
                {r**4-5*r for r in roots} == {6}),
        "e31": sum(sp.Poly((1+x)**5, x).nth(i) for i in (1, 3, 5)) == 16,
        "e32": sum(2**i*sp.Poly((2+x)**4, x).nth(i) for i in (0, 2, 4)) == 128,
        "e33": sum(abs(sp.Poly((2-3*x)**4, x).nth(i)) for i in (1, 3)) == 312,
        "v01": (2*(x*x-x*y+3*y)-(2*x*x-2*x*y+y)).subs({x: -3, y: 2}) == 10,
        "v02": sp.rem(x**4-3*x, x*x-x-1, x) == 2,
        "c01": equal(odd_test-odd_test.subs(x, -x), 2*(a*x**7+c*x**3+t*x)),
        "c02": equal((u*x+v).subs(x, a)-(u*x+v).subs(x, b), u*(a-b)),
    }
    extensions = (
        (3*u+v).subs(sp.solve((u+v-5, u-v-1), (u, v))) == 11,
        sp.rem(x**3-7*x, x*x-x-6, x) == 6,
        sum(sp.Poly((1+2*x)**4, x).nth(i) for i in (0, 2, 4)) == 41,
        sum(sp.Poly((1+2*x)**4, x).nth(i) for i in (1, 3)) == 40,
    )
    compiled_checks(data, checks, extensions, REVIEWED[6])


def verify_07(data):
    fill_coefficients = {}
    for degree, root_degree in ((0, 1), (1, 1), (2, 1), (4, 2)):
        polynomial = 9*x*x + m*x**degree + 4
        square = (u*x**root_degree + v)**2
        coefficients = sp.Poly(square - polynomial, x).all_coeffs()
        fill_coefficients[degree] = {
            coefficient for _, _, coefficient in sp.solve(coefficients, (u, v, m))
        }
    diff = (a+b)**2-(a-b)**2
    checks = {
        "h01": (equal((a+b)*(a-b), a*a-b*b), equal((a+b)**2, a*a+2*a*b+b*b)),
        "h02": (equal((7*x/2-3*y/4)*(7*x/2+3*y/4), 49*x*x/4-9*y*y/16),
                equal((2*a+3*b)*(3*b-2*a), 9*b*b-4*a*a),
                equal((x**n-2*y)*(x**n+2*y), (x**n)**2-4*y*y),
                equal((-3*x-5*y)*(-3*x+5*y), 9*x*x-25*y*y),
                equal((x+3)*(x-3)*(x*x+9), x**4-81)),
        "h03": (equal((3*a*a*b+a*b*b/2)**2, 9*a**4*b*b+3*a**3*b**3+a*a*b**4/4),
                equal((11*a**m-13*b**n)**2, 121*(a**m)**2-286*a**m*b**n+169*(b**n)**2),
                equal((-8*a+11*b)**2, 64*a*a-176*a*b+121*b*b),
                equal((-2*x-3*y)**2, 4*x*x+12*x*y+9*y*y)),
        "h04": (equal((x+2)**2*(x-2)**2, x**4-8*x*x+16),
                equal((x+5*y-9)*(x-5*y+9), x*x-25*y*y+90*y-81),
                equal((a+b+c)*(a-b-c), a*a-b*b-2*b*c-c*c),
                ((3*x+2)*(3*x-2)-5*x*(x-1)-(2*x-1)**2).subs(x, -Q(1, 3)) == -8),
        "h05": (Q(16, 15)*Q(14, 15) == Q(224, 225),
                Q(92, 3)*Q(88, 3) == Q(8096, 9), 199**2 == 39601, 754**2-246**2+98**2 == 517604),
        "h06": (equal((u-1)*(u+1), u*u-1),
                all(prod(2**(2**i)+1 for i in range(j)) == 2**(2**j)-1 for j in range(1, 7))),
        "h07": (set(sp.solve(k*k-4*Q(1, 9), k)) == {-Q(2, 3), Q(2, 3)},
                set(sp.solve(9*(a-2)**2-400, a)) == {-Q(14, 3), Q(26, 3)},
                equal(4*x*x+4*x+1, (2*x+1)**2)),
        "h08": (equal((a+b)**2-2*a*b, a*a+b*b), equal((a-b)**2+2*a*b, a*a+b*b),
                equal(((a+b)**2+(a-b)**2)/2, a*a+b*b), equal((a+b)**2-4*a*b, (a-b)**2),
                equal(diff/4, a*b), equal(((a+b)**2-a*a-b*b)/2, a*b),
                equal((a*a+b*b-(a-b)**2)/2, a*b)),
        "h09": ((13+5)/2 == 9, (13-5)/4 == 2, (3**2-3*p+11).subs(p, -10) == 50),
        "h10": equal((2*a+2*b)*(a-b)/2, a*a-b*b),
        "h11": (equal((a-b)**2, a*a-2*a*b+b*b),
                equal((a-b)**2+2*b*(a-b)+b*b, a*a)),
        "h12": (equal((x-y)**2-(x+y)*(x-y), 2*y*y-2*x*y),
                equal((2*x-3*y/5-z/3)*(3*y/5-z/3+2*x), 4*x*x-4*x*z/3+z*z/9-9*y*y/25),
                equal((a*a+a*b+b*b)*(a*a-a*b+b*b), a**4+a*a*b*b+b**4),
                equal((2*x-y+2)*(y-2*x+2), 4-4*x*x+4*x*y-y*y)),
        "h13": prod(2**(2**i)+1 for i in range(6))+1 == 2**64,
        "h14": fill_coefficients == {0: {-4}, 1: {-12, 12}, 2: {-9}, 4: {Q(81, 16)}},
        "h15": (1+25)/2+(1-25)/4 == 7,
        "h16": sp.sqrt(2*24-6**2) == 2*sp.sqrt(3),
        "w01": Q('1.2345')**2+Q('0.7655')**2+Q('2.469')*Q('0.7655') == 4,
        "w02": sum((i*i-(i-1)**2)**2 for i in range(3, 7)) == 276,
        "w03": (499*500 == 249500, 500**2-499**2 == 999),
        "w04": (set(sp.solve((x-y-2, x*x+y*y-4), (x, y))) == {(2, 0), (0, -2)},
                2**1992 == (-2)**1992),
        "w05": (sp.sqrt(2*25-7**2) == 1, (5**2-1**2)/4 == 6, 3**2+2*(-1) == 7, 7+2*(-1) == 5),
        "e11": 96*104 == 9984,
        "e12": (20+Q(3, 5))*(20-Q(3, 5)) == Q(9991, 25),
        "e13": 98*102 < 99*101,
        "e21": (9**2-3**2)/4 == 18,
        "e22": -sp.sqrt(7**2-4*10) == -3,
        "e23": (16+4)**2/4-2*((16-4)/4)**2 == 82,
        "e31": 3*5*17 == 255,
        "e32": 5*17*257 == 21845,
        "e33": (equal((t+1)*(t*t+1)*(t**4+1), sum(t**i for i in range(8))), 2**3 == 8),
        "v01": equal((5*x-2*y)**2, 25*x*x-20*x*y+4*y*y),
        "v02": sp.sqrt(2*65-11**2) == 3,
        "c01": equal((x+y)**2-4*x*y, (x-y)**2),
        "c02": all(prod(2**(2**i)+1 for i in range(j))+1 == (2**(2**(j-1)))**2 for j in range(1, 7)),
    }
    extensions = (97*103 == 9991, (8**2-2**2)/4 == 15, 4*10*82 == 3280)
    compiled_checks(data, checks, extensions, REVIEWED[7])


def verify_08(data):
    expression = a*a+b*b+c*c-a*b-b*c-c*a
    square4 = a*a+b*b+c*c+d*d+2*(a*b+a*c+a*d+b*c+b*d+c*d)
    checks = {
        "h01": (equal((b-2*a)*(4*a*a+2*a*b+b*b), b**3-8*a**3),
                equal((x+3*y)*(x*x-3*x*y+9*y*y), x**3+27*y**3),
                equal((m+2*n)*(m*m-2*m*n+4*n*n), m**3+8*n**3),
                equal((2*m+n*n)*(4*m*m-2*m*n*n+n**4), 8*m**3+n**6),
                equal((x-2*y)**2*(x*x+2*x*y+4*y*y)**2, (x**3-8*y**3)**2)),
        "h02": (equal((a+3*b)**3, a**3+9*a*a*b+27*a*b*b+27*b**3),
                equal((a+3*b)**3, a**3+27*b**3+9*a*b*(a+3*b)),
                equal((x*x/2-4*y)**3, x**6/8-3*x**4*y+24*x*x*y*y-64*y**3),
                equal((-3*m**3-2*n*n)**3, -27*m**9-54*m**6*n*n-36*m**3*n**4-8*n**6)),
        "h03": (equal((a**3+b**3+15*a*b).subs(a, 5-b), 125),
                equal((m**3-n**3-9*m*n).subs(m, 3+n), 27)),
        "h04": (equal((a+b)**4, a**4+4*a**3*b+6*a*a*b*b+4*a*b**3+b**4),
                equal((a+b)**5, a**5+5*a**4*b+10*a**3*b*b+10*a*a*b**3+5*a*b**4+b**5)),
        "h05": (equal((a+b+c)**2, a*a+b*b+c*c+2*(a*b+b*c+c*a)), equal((a+b+c+d)**2, square4)),
        "h06": (equal((3*x-y+5*z)**2, 9*x*x+y*y+25*z*z-6*x*y+30*x*z-10*y*z),
                equal((x-5*y-9)**2, x*x+25*y*y+81-10*x*y-18*x+90*y),
                equal((a/3+b/4+c/2)**2, a*a/9+b*b/16+c*c/4+a*b/6+b*c/4+c*a/3),
                equal((2*m-n+4*p)**2, 4*m*m+n*n+16*p*p-4*m*n-8*n*p+16*p*m)),
        "h07": (equal((a+b+c)**2, b*b+2*a*c+c*c+2*a*b+a*a+2*b*c),
                tuple(sum(sub) for sub in ((1,2,5),(-1,-2,-5))) == (8,-8),
                all((B*B+2*A*C,C*C+2*A*B,A*A+2*B*C) == (14,29,21)
                    for A,B,C in ((1,2,5),(-1,-2,-5)))),
        "h08": (equal(expression.subs({a:x/20+20,b:x/20+19,c:x/20+21}), 3),
                equal(expression.subs({a:b+Q(3,5),c:b-Q(3,5)}), Q(27,25)), 1-Q(27,25) == -Q(2,25)),
        "h09": (equal((b+3*a)*(9*a*a-3*a*b+b*b), 27*a**3+b**3),
                equal((2*a+b)**2*(4*a*a-(2*a-b)*b)**2, (8*a**3+b**3)**2),
                equal((a-Q(1,3))*(a+Q(1,3))*(a*a-a/3+Q(1,9))*(a*a+a/3+Q(1,9)), a**6-Q(1,729))),
        "h10": equal((m**3-n**3-9*m*n).subs(m, 3+n), 27),
        "h11": (equal((a+b)**6, sum(comb(6,i)*a**(6-i)*b**i for i in range(7))),
                equal((a-b)**6, sum(comb(6,i)*a**(6-i)*(-b)**i for i in range(7)))),
        "h12": equal(expression.subs({a:b+3,c:b-1}), 13),
        "h13": (equal(expression.subs({a:c-2,b:c+2}), 12), 5+12 == 17),
        "h14": (equal(expression, ((a-b)**2+(b-c)**2+(c-a)**2)/2),
                (a**3+b*b+c).subs({a:4,b:4,c:4}) == 84, (3*a+2*b+c).subs({a:4,b:4,c:4}) == 24),
        "w01": (equal((a+b)**2*(a-b)**2*(a*a-a*b+b*b)**2*(a*a+a*b+b*b)**2, (a**6-b**6)**2),
                equal((a**3-1)*(a**9+1)*(a**6+a**3+1), a**18-1)),
        "w02": (equal((x+2*y)*(x-2*y)*(x**4-8*x*x*y*y+16*y**4), (x*x-4*y*y)**3),
                equal((a-b+c-d)*(c-a-d-b), (c-b-d)**2-a*a)),
        "w03": (equal((x+Q(1,2))*(x-Q(1,2))*(x**4-x*x/2+Q(1,16)), (x*x-Q(1,4))**3),
                equal((x+1)**2*(x**4+x*x+1)**2*(x-1)**2, (x**6-1)**2),
                equal((x+y-z)*((x+y)**2+(x+y)*z+z*z), (x+y)**3-z**3)),
        "w04": (equal((a+b+c-d)**2, square4.subs(d,-d)),
                equal((a+b-c-d)**2, square4.subs({c:-c,d:-d})),
                equal((a+b+c+d+t)**2, square4+t*t+2*t*(a+b+c+d))),
        "w05": equal(a**4+b**4+c**4-a*a*b*b-b*b*c*c-c*c*a*a,
                     ((a*a-b*b)**2+(b*b-c*c)**2+(c*c-a*a)**2)/2),
        "e11": 2**3+4**3 == 72,
        "e12": 5**3-1**3 == 124,
        "e13": sp.solve(5**3-3*p*5-35,p) == [6],
        "e21": sp.Poly((a+b)**7,a,b).coeff_monomial(a**5*b*b) == 21,
        "e22": sp.Poly((x-2)**5,x).nth(2) == -80,
        "e23": sp.Poly((2*x-3)**6,x).nth(4) == 2160,
        "e31": equal(expression.subs({a:b+2,c:b-4}), 28),
        "e32": (equal(expression.subs({a:b+1,c:b-2}), 7), 12-7 == 5),
        "e33": 12/3 == 4,
        "v01": equal((2*x-y)**3, 8*x**3-12*x*x*y+6*x*y*y-y**3),
        "v02": ((1+1+1)**2 == 3+3+3, all(value**2+2*value**2 == 3 for value in (-1,1))),
        "c01": equal(3*(a*a+b*b+c*c)-(a+b+c)**2, (a-b)**2+(b-c)**2+(c-a)**2),
        "c02": equal((a**3+b**3-2).subs(b,2-a), (3*(a-b)**2/2).subs(b,2-a)),
    }
    extensions = (1**3+3**3 == 28, sp.Poly((x+2)**6,x).nth(4) == 60,
                  expression.subs({a:1,b:2,c:4}) == 7)
    compiled_checks(data, checks, extensions, REVIEWED[8])


REVIEWED = {
    6: "79450fa0fe65f0bfb4293cfc814b38571d8c174b4e1248dd51b82cecac227b2e",
    7: "001d5bc4340c01b9c5d777ab0b1d9c1532be41f1af5ddcf3bb356605da1651f8",
    8: "78c6200570e81f7a702129a42ebdda0e77257b57e4303d42c4d7b3cea3a62298",
}
