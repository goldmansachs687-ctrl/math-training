"""独立验算第 12–14 讲的不等式、方程及含参的边界。"""
from hashlib import sha256
from itertools import product

import sympy as sp

Q = sp.Rational
R = sp.S.Reals
O = sp.oo
I = sp.Interval
E = sp.S.EmptySet
x, y, z, a, b, c, k, m, n, p, t = sp.symbols("x y z a b c k m n p t", real=True)


def region(*relations, variable=x):
    real_sets = [sp.solve_univariate_inequality(sp.sympify(relation), variable, relational=False)
                 for relation in relations]
    return sp.Intersection(R, *real_sets)


def ints(rng, *, low=-100, high=100):
    return [number for number in range(low, high + 1) if rng.contains(number)]


def roots(expression, variable=x):
    return sp.solveset(expression, variable, domain=R)


def equal(left, right):
    return sp.simplify(left - right) == 0


def lecture12():
    balance_options = (region(m > 1, m < 2, variable=m),
                       region(m < 1, m > 2, variable=m),
                       region(m > 1, m > 2, variable=m),
                       region(m < 1, m < 2, variable=m))
    balance_target = region(m > 1, m < 2, variable=m)
    yield "h01", (
        bool((3*x > -1).subs(x, 2)),
        region(x > -2) == I.open(-2, O),
        region(x <= Q(3, 2)) == I(-O, Q(3, 2)),
        region(x > -1, x < 2) == I.open(-1, 2),
        sum(ints(region(x > -3, x <= 2))) == 0,
        balance_target == I.open(1, 2),
        [i for i, option in enumerate(balance_options) if option == balance_target] == [0],
    )
    yield "h02", (
        region(3*x + 2 >= 5) == I(1, O),
        region(5*x - 12 <= 2*(4*x - 3)) == I(-2, O),
        region((2*x - 1)/3 - (5*x - 4)/6 <= 1) == I(-4, O),
    )
    third = region(x - (3*x - 2)/4 >= 2*(1 + x)/3 - 1)
    yield "h03", (
        ints(region(3*x - 5 < 3 + x), low=1) == [1, 2, 3],
        third == I(-O, 2), ints(third, low=1) == [1, 2],
    )
    yield "h04", (
        region(-2*x - 3 <= x - 15) == I(4, O),
        region((2*x + 1)/3 - 1 >= (3 + 5*x)/4) == I(-O, -Q(17, 7)),
        ints(region((2*x - 3)/4 <= (x + 4)/3 - 1), low=1) == [1, 2, 3, 4, 5, 6],
    )
    line_options = (region(x > 3, x >= 4), region(x < 3, x <= 4),
                    region(x > 3, x <= 4), region(x < 3, x >= 4))
    line_target = region(x + 8 < 4*x - 1, x/2 <= 8 - 3*x/2)
    yield "h05", (
        region(2*x > -1, x - 1 <= 0) == I.Lopen(-Q(1, 2), 1),
        line_target == I.Lopen(3, 4),
        [i for i, option in enumerate(line_options) if option == line_target] == [2],
        region(3*x - 2 <= x + 6, (5*x + 3)/2 > x) == I.Lopen(-1, 4),
        region(5*x - 2 > 3*(x + 1), x/2 - 1 <= 7 - 3*x/2) == I.Lopen(Q(5, 2), 4),
    )
    yield "h06", (
        ints(region(2*x - 7 < 5 - 2*x, x + 1 > (3 + x)/2)) == [2],
        region((x + 1)/3 >= x - (x - 1)/2, 3*(x - 2) + 8 > 2*x) == I.Lopen(-2, -1),
        region(3*x + 2 >= 3 - (1 - x), 1 - (x - 1)/2 > (x + 2)/3 - x) == I(0, O),
        region(2*(20 - x) + 20 >= 3*(3*x - 4) + 25*x, (2*x - 1)/2 < (x + 6)/3) == I(-O, 2),
        region((7 - x)/2 - 3 >= (3 + 4*x)/5 - 4, 5*x/3 + 5*(4 - x) <= 2*(4 - x)) == E,
    )
    yield "h07", (
        region((x - 1)/2 - x/3 + 1 > 0, 4*x - 3 <= 5 + 2*x,
               2 - (5 + x)/7 > 1 - (1 - x)/14) == I.open(-3, Q(5, 3)),
        region((2*x - 5)/3 > 1, (2*x - 5)/3 < 3, (1 - x)/2 < 4*(2*x - 3),
               4*(2*x - 3) < 11*x/2, x + 5 - Q(2, 3) >= 2*x - Q(3, 2)) == I.open(4, Q(24, 5)),
    )
    yield "h08", (
        region(x > -2) == I.open(-2, O), region(x < 6) == I.open(-O, 6),
        region(x >= 3) == I(3, O), region(x <= 4) == I(-O, 4),
    )
    yield "h09", (
        ints(region(x > -Q(7, 3), x <= 1)) == list(range(-2, 2)),
        ints(region(x >= -Q(5, 2), x < Q(1, 2))) == [-2, -1, 0],
        ints(region(x > -5, x < 1)) == list(range(-4, 1)),
    )
    yield "h10", (
        region(3 - 7*x < 12 - 5*(x - 1)) == I.open(-7, O),
        region(x/2 + 2*(1 - 3*x/10) > 4*x/10 - Q(6, 10)) == I.open(-O, Q(26, 5)),
    )
    yield "h11", (
        region((5*x - 6)/3 + (6 - 3*x)/2 > 8) == I.open(42, O),
        region((2*x + 1)/3 >= (x - 3)/2 + 1) == I(-5, O),
        region((x + 1)/3 < x - 1) == I.open(2, O),
    )
    yield "h12", (
        max(ints(region(x - 5 > 4*x - 1))) == -2,
        sum(ints(region(5*x - 2 <= 8), low=1)) == 3,
    )
    yield "h13", (
        region(x - 3 < 0, x + 1 >= 0) == I.Ropen(-1, 3),
        region(2 - x > 0, (5*x + 1)/2 + 1 >= (2*x - 1)/3) == I.Ropen(-1, 2),
    )
    yield "h14", (
        region(3*(x - 1) + 2 >= 2*(x + 1) + 1, x - 5 < 2*(3*x - 1)) == I(4, O),
        region(x - 3*(x - 2) >= 4, (1 + 2*x)/3 > x - 1) == I(-O, 1),
        region(2*x - 3 <= x + 2, x/4 - (3*x - 1)/2 <= 2 - x/3) == I(-Q(18, 11), 5),
        region((3*x - 5)/2 - (2*x + 1)/3 > x, (x - 2*(x + 3))/2 < 1) == E,
    )
    checks = [(a > 0, a, 0, I.open(0, O)), (a >= 0, a, 0, I(0, O)),
              (a <= 0, a, 0, I(-O, 0)), (x - y < 0, x, 0, I.open(-O, 0)),
              (-a <= 1, a, 0, I(-1, O)), (-k - k/2 <= 0, k, 0, I(0, O))]
    yield "w01", tuple(
        region(relation.subs(y, shift), variable=variable) == expected
        for relation, variable, shift, expected in checks
    )
    positive = sp.Symbol("positive", positive=True)
    negative = sp.Symbol("negative", negative=True)
    yield "w02", (
        (2*(b + positive) - 1 - (2*b - 1)).is_positive,
        (-4*(b + positive) + 3 - (-4*b + 3)).is_negative,
        region(-3*x/2 > 6) == I.open(-O, -4),
        sp.expand(positive*(b + positive) + positive - (positive*b + positive)).is_positive,
        ((negative - positive)*negative).is_positive,
    )
    yield "w03", (
        region(x**2 > 2*x, x > 2) == I.open(2, O),
        not bool((x*y > 2*y).subs({x: 3, y: 0})),
        region(2*x > x, x > 2) == I.open(2, O),
        region(1/x < Q(1, 2), x > 2) == I.open(2, O),
    )
    yield "w04", 2*positive > 0 and 2/negative < 0 and 2*0 == 0
    yield "w05", (
        (b - (b + positive)).is_negative, not bool((a*c < b*c).subs({a: 2, b: 1, c: 1})),
        not bool((a/b > 1).subs({a: -1, b: -2})), not bool((-b < -a).subs({a: 2, b: 1})),
    )
    yield "w06", (
        sp.simplify((b + positive + c**2) - (b + c**2)).is_positive,
        sp.simplify((b + positive - c**2) - (b - c**2)).is_positive,
        not bool((a*c**2 > b*c**2).subs(c, 0)),
        sp.simplify((b + positive)/(c**2 + 1) - b/(c**2 + 1)).is_positive,
    )
    yield "w07", max(sum(i < 0 for i in values) for values in product(range(-2, 3), repeat=4)
                     if sp.prod(values) > 0 and sum(values) > 0) == 2
    yield "w08", (
        equal(1/a - 1/b, (b-a)/(a*b)),
        (1/a - 1/b).subs({a: -2, b: -1}) > 0,
        (1/a - 1/b).subs({a: 1, b: 2}) > 0,
        (1/a - 1/b).subs({a: -1, b: 2}) < 0,
    )
    yield "w09", region(1 - Q(3, 7)*(2*x - 1) >= (1 - 2*x)/2 + 2*x) == I(-O, Q(1, 2))
    first = region(4*x/5 >= -x/5 - 3)
    yield "w10", (
        first == I(-3, O), ints(first, high=-1) == [-3, -2, -1],
        ints(region((4*x - 5)/12 < 1), low=1) == [1, 2, 3, 4],
        ints(region((3*x - 2)/3 - (9 - 2*x)/4 <= (x - 1)/2), low=0) == [0, 1, 2],
    )
    yield "w11", ints(region(6*x + Q(6, 7) > 4*x + 7, 8*x + 3 < 4*x + 50)) == list(range(4, 12))
    yield "w12", (
        region((x + 3)/(x - 4) < 0) == I.open(-3, 4),
        region((2*x - 3)*(x - 1) > 0) == sp.Union(I.open(-O, 1), I.open(Q(3, 2), O)),
        region(2*x < x, x < 1 - x) == I.open(-O, 0),
    )
    yield "w13", (
        region((x - 1)/(x - 2) > 0) == sp.Union(I.open(-O, 1), I.open(2, O)),
        region((8*x + 1)/(5*x + 3) > 1) == sp.Union(I.open(-O, -Q(3, 5)), I.open(Q(2, 3), O)),
    )
    # 正系数相加作证，消去中间变量。相加后的线性式仍严格为正。
    yield "w14", (
        equal(30*(x + y - 11*z/6) + 12*(x + z - 5*y/2), 42*x - 43*z),
        equal(2*(2*z - x - y) + 2*(x + z - 5*y/2), 6*z - 7*y),
        Q(43, 42) > 1, Q(6, 7) < 1,
    )
    yield "v01", region(9 - 4*x < 2*x - 3) == I.open(2, O)
    yield "e11", len(ints(region(x > -3, x <= 2))) == 5
    yield "e12", ints(region(2*x + 1 > 0, 3*x < 13, x <= 3)) == [0, 1, 2, 3]
    yield "e13", sum(i for i in ints(region(4*x + 1 > 3*x - 5, 5*x + 1 <= 3*x + 8)) if i % 2 == 0) == -4
    eps = sp.Symbol("epsilon", positive=True)
    values = {x: Q(5, 3), y: Q(4, 3) - eps, z: 1}
    yield "c01", (
        equal(3*z - x - y + x + z - 2*y, 4*z - 3*y),
        (3*z - x - y).subs(values).is_positive,
        (x + z - 2*y).subs(values).is_positive,
        sp.limit(y.subs(values)/z.subs(values), eps, 0) == Q(4, 3),
    )
    yield "ext01", ints(region(x > -Q(4, 3), x <= 2)) == [-1, 0, 1, 2]


def lecture13():
    first = m*(x - n)/3 - (x - m)/4
    yield "h01", (
        equal(sp.solve(first, x)[0], m*(4*n - 3)/(4*m - 3)),
        roots(first.subs({m: Q(3, 4), n: Q(3, 4)})) == R,
        roots(first.subs({m: Q(3, 4), n: 0})) == E,
    )
    second = m*n*x - n**2 - (m*n - m**2*x)
    yield "h02", (
        equal(second, (m+n)*(m*x - n)), equal(second.subs(m, -n), 0),
        roots(second.subs(m, 0), n) == sp.FiniteSet(0),
        equal(sp.solve(second, x)[0], n/m),
    )
    no_x = (a - 2)*x + b + 3
    values = sp.solve(sp.Poly(no_x, x).all_coeffs(), (a, b))
    first = (a+b)**2011*x - a*b*x/(a+b) - a + b - 5
    second = (2*k*x + a)/3 - (x - b*k)/6 - 2
    constants = sp.solve(sp.Poly(second.subs(x, 1), k).all_coeffs(), (a, b))
    degenerate = second.subs(k, Q(1, 4))
    yield "h03", (
        values == {a: 2, b: -3}, roots(first.subs(values)) == sp.FiniteSet(-Q(10, 7)),
        x not in degenerate.free_symbols,
        roots(degenerate.subs({a: 0, b: 0})) == E,
        roots(degenerate.subs(constants)) == R,
        (2*a + 3*b).subs(constants) == 1,
        equal(second.subs(constants), (4*k - 1)*(x - 1)/6),
    )
    first = k*x + b - ((3*k - 1)*x + 2)
    yield "h04", (
        roots(sp.Poly(first, x).LC(), k) == sp.FiniteSet(Q(1, 2)),
        roots(first.subs({k: Q(1, 2), b: 1})) == E,
        roots(first.subs({k: Q(1, 2), b: 2})) == R,
    )
    yield "h05", (
        roots(x - 2 + 1) == sp.FiniteSet(1),
        roots((x - 2) + (x - 1) - (-1 + (x - 1))) == sp.FiniteSet(1),
        roots(x) == sp.FiniteSet(0),
        roots(x - 2 + 1/(x - 1) + 1 - 1/(x - 1)) - roots(x - 1) == E,
    )
    common = sp.solve(3*x - (5*x/2 - 4), x)[0]
    other = x/2 - 2*a*x - a*x/4 - 5
    coupled = sp.solve(-4/(k+m) - 1/(2*k-m), m)
    yield "h06", (
        sp.solve(other.subs(x, common), a) == [Q(1, 2)],
        roots(other.subs(a, Q(1, 2))) == sp.FiniteSet(-8),
        coupled == [3*k], equal((k/m - 2).subs(m, coupled[0]), -Q(5, 3)),
        sp.solve((k+m, 2*k-m), (k, m)) == {k: 0, m: 0},
        roots(((k+m)*x+4).subs({k: 0, m: 0})) == E,
        roots(((2*k-m)*x-1).subs({k: 0, m: 0})) == E,
        equal((k+m).subs(k,m/3), 4*m/3), equal((2*k-m).subs(k,m/3), -m/3),
    )
    yield "h07", sp.solve((3*x - 5*y - 2*a, 2*x + 7*y - a + 18, x + y), (x, y, a)) == {x: 2, y: -2, a: 8}
    yield "h08", (
        roots(sp.Abs(sp.Abs(3*x - 5) + 4) - 8) == sp.FiniteSet(Q(1, 3), 3),
        roots(sp.Abs(x - sp.Abs((3*x - 5)/2) - 1) - 6) == sp.FiniteSet(-1, 15),
    )
    candidates = set()
    for s, sx, sy in product((-1, 1), repeat=3):
        pair = sp.solve((x + y - s, sx*x + 2*sy*y - 3), (x, y))
        if sx*pair[x] >= 0 and sy*pair[y] >= 0:
            candidates.add((pair[x], pair[y]))
    yield "h09", candidates == {(-Q(1, 3), Q(4, 3)), (Q(5, 3), -Q(2, 3)),
                                   (Q(1, 3), -Q(4, 3)), (-Q(5, 3), Q(2, 3))}
    yield "h10", sp.solve((5*x + 4 - 4*x + 3, 2*(x+1) - m - 2*(m-2)), (x, m)) == {x: -7, m: -Q(8, 3)}
    first = m*(x+n+3) - ((m-3)*(n+3) + 4*n + 9)
    yield "h11", (
        equal(first, m*x - n), sp.solve(first, x) == [n/m],
        roots(first.subs({m: 0, n: 0})) == R, roots(first.subs({m: 0, n: 1})) == E,
    )
    first = x/3 + a - (x/2 - (x - 12)/6)
    yield "h12", equal(first, a-2) and roots(first, a) == sp.FiniteSet(2)
    rows = sp.Matrix([[a, 2], [2, 2*(a-1)]])
    aug = rows.row_join(sp.Matrix([1+a, 3]))
    yield "h13", (
        roots(rows.det(), a) == sp.FiniteSet(-1, 2),
        rows.subs(a, -1).rank() == 1 and aug.subs(a, -1).rank() == 2,
        rows.subs(a, 2).rank() == aug.subs(a, 2).rank() == 1,
    )
    values = sp.solve((n + 3 - 1, 2 - m - 1), (m, n))
    first = (3*x + m - n - 3*p).subs(values)
    second = (x - 3*m + 2*n*p + 1).subs(values)
    pv = sp.solve(sp.solve(first, x)[0] + sp.solve(second, x)[0], p)[0]
    yield "h14", (
        values == {m: 1, n: -2}, pv == -Q(1, 5),
        roots(sp.Abs(x - 1)/5 + pv - 1) == sp.FiniteSet(-5, 7),
    )
    yield "h15", (
        roots(sp.Abs(2*x - 1) - sp.Abs(x + 3) - 4) == sp.FiniteSet(-2, 8),
        roots(sp.Abs(x - sp.Abs(3*x + 1)) - 4) == sp.FiniteSet(-Q(5, 4), Q(3, 2)),
    )
    pairs = set()
    for sx, sy in product((-1, 1), repeat=2):
        pair = sp.solve(((sx + 1)*x + y - 10, x + (sy - 1)*y - 12), (x, y))
        if sx*pair[x] >= 0 and sy*pair[y] >= 0:
            pairs.add((pair[x], pair[y]))
    yield "h16", pairs == {(Q(32, 5), -Q(14, 5))} and {sum(pair) for pair in pairs} == {Q(18, 5)}
    yield "w01", sp.solve((3*(x - 2*(x - a/2)) - 4*x, (3*x + a)/12 - (1 - 5*x)/8 - 1),
                           (x, a)) == {x: Q(81, 77), a: Q(27, 11)}
    yield "w02", sp.solve(((1 - x)/2 - (1-k), (3*x + k)/4 - (5*x - 1)/8 - 1),
                           (x, k)) == {x: 3, k: 2}
    expression = 2*a*(x - 1) - ((5-a)*x + 3*b)
    yield "w03", (
        roots(sp.Poly(expression, x).LC(), a) == sp.FiniteSet(Q(5, 3)),
        roots(expression.subs(a, Q(5, 3)), b) == sp.FiniteSet(-Q(10, 9)),
        roots(sp.Poly(2*(k*x + 3)/3 + Q(1, 2) - 5*(2*x + 3)/6, x).LC(), k) == sp.FiniteSet(Q(5, 2)),
    )
    equations = (x + (1+k)*y, (1-k)*x + k*y - 1 - k, (1+k)*x + (12-k)*y + 1 + k)
    answer = sp.solve(equations, (x, y, k))
    yield "w04", set(answer) == {(0, 0, -1), (-Q(36, 29), Q(6, 29), 5)}
    yield "w05", (
        region(-1/(a+1) < 0, variable=a) == I.open(-1, O),
        region(1/(1-a) > 0, variable=a) == I.open(-O, 1),
        region(-1/(a+1) < 0, variable=a) - region(1/(1-a) > 0, variable=a) == I(1, O),
    )
    yield "w06", all(
        sum(abs(abs(i-2) - 1) == value for i in range(-8, 9)) == expected
        for value, expected in [(-1, 0), (0, 2), (1, 3), (2, 2), (3, 2), (Q(1, 2), 0)]
    )
    first = t*(t-1)*x - 2*(t-1)
    yield "v01", (
        equal(sp.solve(first, x)[0], 2/t), roots(first.subs(t, 0)) == E,
        roots(first.subs(t, 1)) == R,
    )
    yield "e11", (
        equal(sp.solve((t-1)*x-4, x)[0], 4/(t-1)),
        roots(((t-1)*x-4).subs(t, 1)) == E,
    )
    yield "e12", (
        sp.solve((t+3)*x - t - 3, x) == [1], roots(((t+3)*x - t - 3).subs(t, -3)) == R,
    )
    first = (k**2 - 1)*x - (k+1)
    yield "e13", (
        roots(sp.Poly(first, x).LC(), k) == sp.FiniteSet(-1, 1),
        roots(first.subs(k, -1)) == R, roots(first.subs(k, 1)) == E,
    )
    r, s = sp.symbols("r s", positive=True)
    yield "c01", (
        roots(sp.Abs(x)-2*s).union(roots(sp.Abs(x))) == sp.FiniteSet(-2*s, 0, 2*s),
        sum(abs(abs(i)-3) == 0 for i in range(-8, 9)) == 2,
        sum(abs(abs(i)-3) == 2 for i in range(-8, 9)) == 4,
        sum(abs(abs(i)-3) == 4 for i in range(-8, 9)) == 2,
    )
    yield "ext01", (
        equal(sp.solve((m-2)*x - m**2 + 4, x)[0], m+2),
        roots(((m-2)*x - m**2 + 4).subs(m, 2)) == R,
    )


def lecture14():
    q = Q
    u = sp.symbols("u", real=True)
    first = k*x + 1 > 3
    second = k*x + 1 > 3*x-2
    third = m*x + 3 < -6-n*x
    yield "h01", (
        region(first.subs(k, 2)) == I.open(1, O), region(first.subs(k, -2)) == I.open(-O, -1),
        region(first.subs(k, 0)) == E,
        region(second.subs(k, 4)) == I.open(-3, O), region(second.subs(k, 2)) == I.open(-O, 3),
        region(second.subs(k, 3)) == R,
        region(third.subs({m: 1, n: 2})) == I.open(-O, -3),
        region(third.subs({m: -1, n: -2})) == I.open(3, O),
        region(third.subs(n, -m)) == E,
        (m*m+1).is_positive, equal(sp.solve((m*m+1)*x-2, x)[0], 2/(m*m+1)),
    )
    yield "h02", (
        region(3*u - 6 < 5-u, 3*u > 8, variable=u) == I.open(q(8, 3), q(11, 4)),
        equal(m*x + x - (1-2*m)*x, 3*m*x),
        region(-3*x - 6 < 5+x, -3*x > 8) == I.open(-q(11, 4), -q(8, 3)),
        region(0*x - 6 < 5-0*x, 0*x > 8) == E,
    )
    yield "h03", (
        region(x > 1, x < 2) == I.open(1, 2), region(x > 2, x < 2) == E,
        region(x >= 1, x <= 2) == I(1, 2), region(x >= 2, x <= 2) == sp.FiniteSet(2),
        region(x >= 2, x <= 1) == E, region(x > 2, x < 1) == E,
        region(x < 2, x > -1, x > 2) == E,
        region(x < 2, x > -1, x > 1) == I.open(1, 2),
    )
    first = (m-1)*x - (a*a + 1)
    yield "h04", (
        region(a+2 >= 3*a-2, variable=a) == I(-O, 2),
        region(a >= 2, variable=a) == I(2, O),
        roots(sp.Poly(first, x).LC(), m) == sp.FiniteSet(1),
        (a*a + 1).is_positive,
        equal(first.subs(x, (a*a+1)/(m-1)), 0),
    )
    yield "h05", (
        region(a <= -2, a > -3, variable=a) == I.Lopen(-3, -2),
        region(5*4 - m <= 0, 5*5 - m > 0, variable=m) == I.Ropen(20, 25),
    )
    middle = sp.Abs(2*x+3) - sp.Abs(x-5)
    # 按绝对值内部表达式符号分段求交集。
    def absolute_piece(piece, bounds):
        return region(piece >= -4, piece <= 4).intersect(bounds)
    literal = [
        (-x-8, I.open(-O, -q(3, 2)), -2),
        (3*x-2, I(-q(3, 2), 5), 0),
        (x+8, I.open(5, O), 6),
    ]
    sets = sp.Union(*(absolute_piece(piece, bounds) for piece, bounds, _ in literal))
    yield "h06", (
        region(sp.Abs(2*x - 1) > 3*x) == I.open(-O, q(1, 5)),
        sets == sp.Union(I(-12, -4), I(-q(2, 3), 2)),
        all(middle.subs(x, s) == piece.subs(x, s) for piece, _, s in literal),
    )
    yield "h07", region(sp.Abs(3*x-5) >= 1, sp.Abs(3*x-5) <= 2) == sp.Union(I(1, q(4, 3)), I(2, q(7, 3)))
    yield "h08", region(2*m + 1 < 0, variable=m) == I.open(-O, -q(1, 2))
    first = -a*x + 5 - (b*x/3 - 1)
    yield "h09", (
        equal(first, (18 - (3*a + b)*x)/3),
        equal(first.subs(b, -3*a), 6),
        region(first.subs({a: 1, b: 0}) > 0) == I.open(-O, 6),
        region(first.subs({a: -1, b: 0}) > 0) == I.open(-6, O),
    )
    yield "h10", (
        region(u > 5, u/2 - (u-6)/3 < 3, variable=u) == I.open(5, 6),
        region(-2*x > 5, -x - (-2*x-6)/3 < 3) == I.open(-3, -q(5, 2)),
        region(0*x > 5, 0 - (0-6)/3 < 3) == E,
    )
    equation = (2*m+x)/3 - (4*m*x-1)/2
    mv = sp.solve(equation.subs(x, q(3, 4)), m)[0]
    yield "h11", mv == q(9, 10) and region(equation.subs(m, mv) <= 0) == I(q(3, 4), O)
    yield "h12", region(18-a < 0, 20-a >= 0, variable=a) == I.Lopen(18, 20)
    yield "h13", (
        region(sp.Abs(3*x+1) > 2*x) == R,
        region(sp.Abs(2*x-3)-3*x > 1) == I.open(-O, q(2, 5)),
        region(sp.Abs(5-3*x) >= 2, sp.Abs(5-3*x) < 9) == sp.Union(I.Lopen(-q(4, 3), 1), I.Ropen(q(7, 3), q(14, 3))),
    )
    yield "w01", (
        region((x+15)/2 > x-3) == I.open(-O, 21),
        region(q(2*17+2, 3) < 17+a, q(2*16+2, 3) >= 16+a, variable=a) == I.Lopen(-5, -q(14, 3)),
        all(ints(region((5*x+20)/2 > 5*v, (3*x-2*v)/2 < 2*v)) ==
            ints(I.open(2*v-4, 2*v)) for v in (-1, 0, q(1, 4), q(3, 2))),
        tuple(len(ints(I.open(2*v-4, 2*v))) for v in (0, q(1, 4))) == (3, 4),
        region(a <= -3, a > -4, variable=a) == I.Lopen(-4, -3),
    )
    expression = 3*a/2-(x+1)/2 - ((a-x)/2 + (2*x-1)/2)
    yield "w02", (
        ints(region(a/9 > 0, a/9 <= 1, variable=a)) == list(range(1, 10)),
        ints(region(b/8 > 3, b/8 <= 4, variable=b)) == list(range(25, 33)),
        equal(expression, a-x), region(x + (x+1)/4 > 1) == I.open(q(3, 5), O),
        region(a > 1, a <= 2, variable=a) == I.Lopen(1, 2),
    )
    yield "w03", (
        equal(3*(x-2)+5 - (x-k+6), 2*x+k-7),
        region(3*(-2-2)+5 > -2-k+6, 3*(-3-2)+5 <= -3-k+6, variable=k) == I.Lopen(11, 13),
    )
    good = sp.solve((3*m+3-n, 5*(m+1)+2-2*n), (m,n))
    reversed_bounds = sp.solve((5*m+3-n, 3*(m+1)+2-2*n), (m,n))
    yield "w04", (
        good == {m:1, n:6}, reversed_bounds[m] == -q(1, 7) > -1,
        region((m*x+3 > n).subs(good), ((m+1)*x+2 < 2*n).subs(good)) == I.open(3, 5),
    )
    yield "w05", (
        region(4*(x+1) > 3) == I.open(-q(1, 4), O),
        region(1-2 >= a+1, variable=a) == I(-O, -2),
        region(3-2 < 3*a+1, 4-2 >= 4*a+1, variable=a) == I.Lopen(0, q(1, 4)),
    )
    param_sections = [
        region(a > i, a < 2*i-2, a >= 2*i-4, a <= i+1, variable=a)
        for i in (3, 4, 5)
    ]
    yield "w06", (
        param_sections == [I.open(3, 4), I.Lopen(4, 5), sp.FiniteSet(6)],
        ints(region(2*n-2 > n, 2*n-4 <= n+1, variable=n)) == [3, 4, 5],
        all((len(ints(I.open(v/2+1, v+1))) == 2) == sp.Union(*param_sections).contains(v)
            for v in map(lambda i: q(i, 4), range(-8, 33))),
    )
    yield "v01", all(
        region(2*v*x < 8, 3*v*x > 6) == result
        for v, result in ((2, I.open(1, 2)), (-2, I.open(-2, -1)), (0, E))
    )
    yield "e11", region(t >= 8, t < 9, variable=t) == I.Ropen(8, 9)
    yield "e12", region(t > 4, t <= 5, variable=t) == I.Lopen(4, 5)
    yield "e13", region(t <= 2, 3 < t+2, t > 1, 4 >= t+2, variable=t) == I.Lopen(1, 2)
    param_sections = [
        region(a <= i, a >= q(i+1, 2), a > i-1, a < q(i+2, 2), variable=a)
        for i in (1, 2, 3)
    ]
    yield "c01", (
        param_sections == [sp.FiniteSet(1), I.Ropen(q(3, 2), 2), I.open(2, q(5, 2))],
        ints(region((n+1)/2 <= n, n-1 < (n+2)/2, variable=n)) == [1, 2, 3],
        all((len(ints(I(v, 2*v))) == 2) == sp.Union(*param_sections).contains(v)
            for v in map(lambda i: q(i, 4), range(-4, 17))),
    )
    yield "ext01", region(a > 4, a <= 5, variable=a) == I.Lopen(4, 5)


def verify_rows(data, rows, signatures):
    pending = {q["id"]:q for q in data["questions"]}
    for id, result in rows:
        statuses = result if isinstance(result, tuple) else (result,)
        if not all(statuses):
            failed_parts = [n for n, passed in enumerate(statuses, 1) if not passed]
            raise ValueError(f'{data["id"]}/{id} 独立验算失败，小问：{failed_parts}')
        if id.startswith("ext"):
            if not any(extension["id"] == id for extension in data["extensions"]):
                raise ValueError(f'{data["id"]}/{id} 缺拓展示范')
            continue
        row = pending.pop(id)
        published = "\n".join(row[key] for key in ("stem", "answer", "level3_solution"))
        if sha256(published.encode()).hexdigest() != signatures[id]:
            raise ValueError(f'{data["id"]}/{id} 题干、答案或解析改动后请重新核对原题与独立验算')
    if pending:
        raise ValueError(f'{data["id"]} 未验算：{", ".join(pending)}')


def verify_vol1_lec12(data):
    verify_rows(data, lecture12(), SIGNATURES["lec12"])


def verify_vol1_lec13(data):
    verify_rows(data, lecture13(), SIGNATURES["lec13"])


def verify_vol1_lec14(data):
    verify_rows(data, lecture14(), SIGNATURES["lec14"])


SIGNATURES = {'lec12': {'h01': '4e679864341e230476bdaf685c8f56095272f84f51c5af79047d6503004c2f9c',
           'h02': '5f77a1ed4c454a0783327c3740fc98a0b816edeacad16b4b5204d18c309c42df',
           'h03': '87a6d543c40f28a3f4d16bd98d4bc6d9051825366b760867b21dc87e22762b22',
           'h04': '0edf9a048112034522fadd7955ee92ff0662ef985e407fc862424144c326710b',
           'h05': '2ed9b2c2dc0adaa1582f411f185aeb7ba72c29cb257b2d57a9a6349d44cee608',
           'h06': 'e7a16b82cb63f87e4107fb1e44790a31d17abbc71495e4f5fbc4aa0f95ef13e2',
           'h07': '343410a0859e2b94a0a72447300aab8360de9396607e30ae049eea2f28238bf1',
           'h08': 'd54395ab4f6203790fa8b24ee4addb1017bc168894bd658bc6ff3413d6ba1adf',
           'h09': '54250dfefc0bf6573d5fa307d82b0c1054eb42b6399d0af2dc35e5540600af5d',
           'h10': '5de8e73e1aefb2598d168b3d7b994632efb995d79ab1bfd8a5e0a74c3ee40d8e',
           'h11': '04bffbeeda6cb6cc7a1612c7a0cca253d296b8205737dc1063871a956431e48d',
           'h12': 'c3c95ab083c61a13dcad6354c764400f633701433ce8648434a362a3a771200e',
           'h13': '37f5417c9227b743c7001985044eef619c6cb8cce0b7ee376fbf7685271479dd',
           'h14': '132fb529e4329c533a26ff18066f538cc279af93d42ce3fa5d4d8faf8d4fbc0b',
           'w01': '750af02f0bbd86dcb33cb5e00ad22fab3b240a10a2898599bc95b0e8a436e981',
           'w02': 'a6dd4e0cba9883da2db84f7428cd2bedc343cccd52af653165690943a0536704',
           'w03': '2c1527e6c150395c386c4edf17173d63d901a15d3925a9e1b1d76f8d90070a93',
           'w04': '11be832ab582cf487e024542309e4c797e10881c2facf1f13ce1e851c26417a3',
           'w05': '88c0af28437358523c9e68287a402795a22e6cd91eab0697615dcd1acce8b727',
           'w06': '93fa84cca4ae249cd2caafcad19589ba3ca9e3208f0f3cfa000e604e783465a9',
           'w07': 'dd21a7d2b1c1aebd14cdeb8ed7d2bff44c9b360d49ff12e40fd69bca616dd0e0',
           'w08': '8a00be080073f70ceddbc85fb8aa19676f87782ba8f6fb61d9516fab70e656f3',
           'w09': '123609802747996a4902b68f873ac74439cd8a540ab493a5e17e1df181347392',
           'w10': '029d1f88d84fd2e253187dad3f28c517ba5ce01b9667e239de1c2877eae653ef',
           'w11': 'bc0eec2b3a4692cb2c86ff15d45fb526e4e40531b1cadcdc789c4d9d55957b76',
           'w12': '8e6d71a82e5319ce6acaa8247b25869d3d82b69d0ef5d86190ee19c307a06927',
           'w13': '799fbb3fd5d76e42903da8d6c9d6788624e7c1ec0411bc95d011763d34a2a395',
           'w14': '0215c22e3d8ade820479e8822a3cb5d25970944b12d1718e5d5396a03d1e1944',
           'v01': 'b98ef06e1dbc503a75fc6df2962e356c48ef61db7577b4f8c8045c9fdfc4619e',
           'e11': 'a5543296e128098e08d546f2ef038914852471eda30049c8e588138548545a88',
           'e12': '6585b2f0f44372c8341a028f5c99cb4ab208cd3a745f6a95d9a45ab7409a0726',
           'e13': 'aaf6390137553abfd9cc1800a4a5f7f03a93cd55410ee17c17f184b76e312906',
           'c01': 'fc8db556d6a9e731e00b28bb086b7de2bd57b873176004c6d39391311ed4ed34'},
 'lec13': {'h01': '1a63fffdad54a42b5325abe47629172c008d478204fe624f59be4b85d97488dc',
           'h02': 'e7159a71ece20402360fe197115bdeb4b6f74906c19d072ed221cde1d8b6697b',
           'h03': '1a54c29bd05d997598bd0b29f71ae114f07ff4574deb6fd6e6e8257797095867',
           'h04': '3b55d99876b1ee4549b796ab682e7ac503d174df6ee844996534bc820a40e0fa',
           'h05': 'd2b5d0dfe53c47b509da79ac6c5984dd36092742451495279e7b74586d519ad8',
           'h06': '8834b37097b10ec1292f9df3295bda08a3c630b9f385f1e94bcbfcbdaed834e8',
           'h07': 'b7dd416b84fe9ba7fd6883caba2a599f43f7810c74735508bd298b573a7a7392',
           'h08': 'ae8a2f3d74b2f63ceec6b31c69a51b6195d7791490e25fc0273ceaa8295e5047',
           'h09': '2587ed8ae51d3cfcf2ba380b1a2f190265a1e1868b9584167a34cb02873a1044',
           'h10': '875fddb1d530e69965b692e5e933acbe5fdb1d6770ca27cfa81b6f97d98b5966',
           'h11': 'c095f0fce31eacd65a0d3387d6356996695ae93d00a984a70191372cebfa50da',
           'h12': '3e9c8f62d2b0afba089ec8551122d5cf90c307701152315e33553dea0cbf50f6',
           'h13': 'e1b5cc612aba417a2f4e2a40668b1bb735a6872b754b148d67022cffcceb6021',
           'h14': '90c77be64eb7240286553d2baf4fbbf38377b0cccbfcf0e85d3fc7946316b264',
           'h15': '04b9909f04f4f6a7c5b163dfe311333fd86ce4ada962490507174e5706a0c006',
           'h16': '3b56da84ab4408298d18b14868a70f3bbfce9ef635001eea5dd6f77c8d944dd7',
           'w01': '4ba057a07a196a9518e1b3067833b704389c4a123490a865ca304e23da428026',
           'w02': 'a18e16bd744cb46e4bb8b549b2f562f3c3735f4e8c3eea92d3f7e1885f67a91f',
           'w03': 'f84996da67f9dd0b2090eb04064c2b8d1c403fa2aac4ad03acf4153d6c348be8',
           'w04': '2e1edb58d655a591a046e352f76b2cdf6bdc11644c188809dff0f64f16b23633',
           'w05': 'be1903b2c0a897baa5349e3ed732fa21621edbf55f1cba0c7501d8afb2dcbaaf',
           'w06': '2a83c3789bf42197aae64a1611268623345366747b11b7d795e1784fc92d0f9f',
           'v01': 'dbc105350d5a735b478d0cc9f1c670d2f2d209435da50cdb7adde8998e0fab5d',
           'e11': 'e2052ce1b5a7f0b56f5ce07c50e330a15e0f6c5969f580a4a6b1c7e2a3c503d7',
           'e12': 'b35e4a289e909038a43a645f6481605bdbb66e9c780b624a644854cbe17b7bb3',
           'e13': 'f2563aa96fe7a681081aa560882c54e4c78d1cc115729a74c4fa6d1a4edebcdf',
           'c01': 'f2a668625e7efaee6768a17f9348dfc439033c1639975dd9bf38a7ec4cdb4a8c'},
 'lec14': {'h01': '4119331eb56ca8fc787df30f1d67c00ff9aa880600835d6700736d770d9ed99d',
           'h02': '923f25662cdbfc47977970f64c978cbefcbe0f3b37ac552e4eb4584ca58b2810',
           'h03': 'cffe13216ba44083e08500c8b9bd6aae4b0f755344c4652e382fbf26670cf5d0',
           'h04': 'cf419936cdbbec1ac277cb194741e98022102ceb211da157aacb60422b425788',
           'h05': '403db49aefd3d512d0d1e62014af76aaafa7b9535ac11b44fc20b59e5c1df72e',
           'h06': '299e28ed1186b850f1ea3969424246d87c7e5734e23ccb4b0cb5534ccb7dfbde',
           'h07': '098494ce2b66e1b6c2738b750e9b988d762cdeda92becd1f312f4317d7f51804',
           'h08': 'aca67d91f563623dc90ac8395d1c5135fa27abe244a7a69b3f403c3f1187e31d',
           'h09': '4f97ca44831dd10de6b89f33ab03e49b9986589942dfad0ad763ff6ea74981a1',
           'h10': '924eeb6fc66e40c926bd98bf4fe22196500ceb222df7347a34ab76dc8dc3a61f',
           'h11': 'ab83d2311c2481ba0750a5c363ef7475952427c947bccb0b3e686c6169195d19',
           'h12': 'cde01d779df066ea757f1c3f9c2ed988e6161d14af8b36d4697ab7240f1c24d1',
           'h13': '9248a2112e13cc3485be08bdd19e36d5c9a5c91baa6690f9193130223aa49082',
           'w01': '80c7da0ce291f8caaeb8357e829257bc7b32fe697a25a6e8dc22412be8f7dfae',
           'w02': '43b1c186ba40a7523edfe8eff384c660a3928dbf0fb9d19b030912e57ecc285d',
           'w03': 'c1a47570ce543bb57922bc250631b7797d0b5c2af05e2eb68e29eed568d02533',
           'w04': '612d673772505ccc186a638790859cc369d7df1a51eed1d037199d8030bf8c6f',
           'w05': '8e5f16ca40de8b2230fb2f77b306dc9c04477599cee864ef9b8771b09ba54912',
           'w06': '67b29d91d062df11711259bc781f5286853df930a10140ef0f6eb9920cfdfd51',
           'v01': '0d2c2dd11a04b248d1c222a43bdf9dc88177a34b6eee0d7073c34f9f177bd316',
           'e11': 'fe9f2eeaa53b10f0dd94598e127c757cc5353cf172047a722a0bf18e3395bd97',
           'e12': '9ba27dc4dc0f834259353c222e4bce74c5c9d17a2dbb0811bce5e481841f4f7d',
           'e13': 'a483ba6cc580af5d2cba07395c2ad318a2cc6210a79719074b3c4173792c98bb',
           'c01': '618143a8257a67fc1f6a08c2c0f6534c77ff75ebfb7958b1cd3d03d48f857fac'}}
