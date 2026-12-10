"""独立验算第 6 期上册第 3 讲的极值、取值条件与端点分类。"""

from itertools import product

import sympy as sp

from check_vol3_lec05_06 import verify_answers

X = sp.Symbol("x", real=True)
A = sp.Symbol("a", real=True)
Y = sp.Symbol("y", real=True)
R = sp.Rational


def extrema(expr, lo, hi):
    """有限闭区间上检查驻点与端点，也接受一次式和常数。"""
    inside = [root for root in sp.solve(sp.diff(expr, X), X) if lo <= root <= hi]
    values = [sp.simplify(expr.subs(X, p)) for p in (lo, *inside, hi)]
    return min(values), max(values)


def candidate_roots(branches, target, predicate):
    return {
        value for expression, valid in branches
        for value in sp.solve(expression - target, A)
        if value.is_real and valid(value) and predicate(value)
    }


def domain_ends(expr, lower, upper):
    """枚举闭区间极小值对应左、右端点与极大值对应左、右端点或顶点。"""
    a, b = sp.symbols("a b", real=True)
    vertex, = sp.solve(sp.diff(expr, X), X)
    low = (expr.subs(X, a), expr.subs(X, b))
    high = (*low, expr.subs(X, vertex))
    candidates = set()
    for min_value, max_value in product(low, high):
        equations = (min_value - lower * a, max_value - upper * b)
        for pair in sp.solve(equations, (a, b)):
            x0, x1 = pair
            if (x0.is_real and x1.is_real and x0 <= x1
                    and extrema(expr, x0, x1) == (lower * x0, upper * x1)):
                candidates.add(pair)
    return candidates


def verify_handout():
    f = -2 * X**2 + 3 * X + 1
    v, = sp.solve(sp.diff(f, X), X)
    assert (v, f.subs(X, v), sp.limit(f, X, sp.oo)) == (R(3, 4), R(17, 8), -sp.oo)
    assert [extrema(f, u, w) for u, w in ((-2, 0), (1, 3), (-1, 2))] == [
        (-13, 1), (-8, 2), (-4, R(17, 8))
    ]

    for a, b in product((R(n, 4) for n in range(-12, 9)), (-3, 2)):
        f = X**2 + a * X + b
        nearest = a + b + 1 if a < -2 else b - a**2 / 4 if a <= 0 else b
        farthest = b if a <= -1 else a + b + 1
        assert extrema(f, 0, 1) == (nearest, farthest)

    crossover = 2 * sp.sqrt(2) - 2
    assert [r for r in sp.solve(A**2 / 4 + A - 1, A) if 0 < r < 1] == [crossover]
    assert sp.expand(crossover**2 / 4) == 3 - 2 * sp.sqrt(2)
    for a in (*[R(n, 8) for n in range(-8, 25)], crossover):
        values = []
        if a >= 0:
            values.append(extrema(X * (a - X), 0, min(a, 1))[1])
        if a <= 1:
            values.append(extrema(X * (X - a), max(a, 0), 1)[1])
        expected = 1 - a if a <= crossover else a**2 / 4 if a <= 2 else a - 1
        assert sp.simplify(max(values) - expected) == 0

    f = A * X**2 + (2 * A - 1) * X - 3
    lo, hi = -R(3, 2), 2
    x0, = sp.solve(sp.diff(f, X), X)
    candidates = candidate_roots(
        ((f.subs(X, lo), lambda a: True),
         (f.subs(X, hi), lambda a: True),
         (sp.cancel(f.subs(X, x0)), lambda a: a < 0 and lo <= x0.subs(A, a) <= hi)),
        1, lambda a: a != 0 and extrema(f.subs(A, a), lo, hi)[1] == 1)
    assert candidates == {R(3, 4), (-3 - 2 * sp.sqrt(2)) / 2}

    f = X**2 - 2 * X + 2
    for t in (R(n, 4) for n in range(-12, 13)):
        expected = t**2 + 1 if t < 0 else 1 if t <= 1 else (t - 1)**2 + 1
        assert extrema(f, t, t + 1)[0] == expected
    negative_end = -2 - sp.sqrt(17)
    assert domain_ends((13 - X**2) / 2, 2, 2) == {
        (1, 3), (negative_end, R(13, 4)), (negative_end, negative_end),
        (-2 + sp.sqrt(17), -2 + sp.sqrt(17)),
    }

    f = X**2 + A * X
    hi = -A - 1
    assert sp.reduce_inequalities((X**2 - X / 2 <= 0,), X).as_set() == sp.Interval(0, R(1, 2))
    candidates = candidate_roots(
        ((f.subs(X, 0), lambda a: a < -1),
         (f.subs(X, hi), lambda a: a < -1),
         (f.subs(X, -A / 2), lambda a: a <= -2)),
        -R(1, 2), lambda a: extrema(f.subs(A, a), 0, hi.subs(A, a))[0] == -R(1, 2))
    assert candidates == {-R(3, 2)}

    f = (X - 3)**2 + 4 * A * (X - A)
    v, = sp.solve(sp.diff(f, X), X)
    candidates = candidate_roots(
        ((f.subs(X, A), lambda a: a > 0), (f.subs(X, v), lambda a: 0 < a <= 1)),
        4, lambda a: sp.simplify(f.subs(X, max(a, v.subs(A, a))).subs(A, a)) == 4)
    assert candidates == {R(1, 2), 1, 5}

    f = (X + 1) * (X + 2) * (X + 3) * (X + 4) + 5
    assert extrema(f, -3, 3) == (4, 845)
    for a in range(1, 12):
        for b in range(-16 * a + 1, -15 * a):
            assert b < 0 and b % a
            results = {n: a * n**2 + b * n for n in range(-5, 21)}
            assert [n for n, value in results.items() if value == min(results.values())] == [8]

    ellipse = 2 * X**2 + 2 * X * Y + Y**2 + 6 * X - 4 * Y + 27
    projected = sp.solve_univariate_inequality(sp.discriminant(ellipse, X) >= 0, Y, relational=False)
    assert projected == sp.Interval(5, 9)
    s = X**2 - 5 * X
    assert extrema(s, projected.start, projected.end) == (0, 36)
    numerator, denominator = X**2 + 2 * X + 7, X**2 + 4 * X + 7
    assert sp.solve_univariate_inequality(denominator > 0, X, relational=False) == sp.S.Reals
    f = numerator / denominator
    stationary = sp.solve(sp.together(sp.diff(f, X)).as_numer_denom()[0], X)
    bounds = [sp.simplify(f.subs(X, x)) for x in stationary]
    assert sorted(bounds) == [(5 - sp.sqrt(7)) / 3, (5 + sp.sqrt(7)) / 3]
    assert (min(bounds) < sp.limit(f, X, sp.oo) < max(bounds)
            and sp.solveset(denominator - numerator, X) == sp.FiniteSet(0))
    assert extrema(s, min(bounds), max(bounds)) == (-R(25, 4), (-43 + 5 * sp.sqrt(7)) / 9)

    f = A * X**2 - 3 * (A - 1) * X + 2 * A - 3
    assert sp.solve(f.subs(A, 0), X) == [1]
    assert sp.factor(sp.discriminant(f, X)) == (A - 3)**2
    assert sp.solve(f.subs(A, 3), X) == [1]
    y1, y2 = f.subs(A, 1), 2 * X - 2
    a, b, c = sp.symbols("a b c", real=True)
    y3 = a * X**2 + b * X + c
    coefficients = sp.solve(((y3 - y2).subs(X, 1), sp.diff(y3 - y2, X).subs(X, 1),
                             y3.subs(X, -5)), (a, b, c))
    assert sp.factor(y1 - y2) == (X - 1)**2
    assert sp.expand(y3.subs(coefficients)) == X**2 / 3 + 4 * X / 3 - R(5, 3)
    assert sp.factor(y3.subs(coefficients) - y2) == (X - 1)**2 / 3

    for a in (R(n, 4) for n in range(-12, 13)):
        left, right = 2 * X**2 - (X - a)**2, 2 * X**2 + (X - a)**2
        at_zero = (right if a <= 0 else left).subs(X, 0)
        assert bool(at_zero >= 1) == bool(a <= -1)
        left_values = [left.subs(X, p) for p in (-a, a) if p <= a]
        right_values = [right.subs(X, p) for p in (a / 3, a) if p >= a]
        assert min(left_values + right_values) == (-2 * a**2 if a >= 0 else 2 * a**2 / 3)
        d = 3 - 2 * a**2
        acceptable = sp.Interval.open(a, sp.oo)
        if d > 0:
            low, high = ((a - sp.sqrt(d)) / 3, (a + sp.sqrt(d)) / 3)
            acceptable &= sp.Union(sp.Interval(-sp.oo, low), sp.Interval(high, sp.oo))
        assert sp.reduce_inequalities((X > a, right >= 1), X).as_set() == acceptable


def verify_workbook():
    f = 2 * X**2 - X + 1
    root, = sp.solve(sp.diff(f, X), X)
    assert (root, f.subs(X, root)) == (R(1, 4), R(7, 8))
    assert [extrema(f, a, b) for a, b in ((1, 2), (0, 1), (-2, 0))] == [
        (2, 7), (R(7, 8), 2), (1, 11)
    ]
    f = -9 * X**2 - 6 * A * X - A**2 + 2 * A
    lo, hi = -R(1, 3), R(1, 3)
    v, = sp.solve(sp.diff(f, X), X)
    branches = ((f.subs(X, lo), lambda a: True), (f.subs(X, hi), lambda a: True),
                (f.subs(X, v), lambda a: -1 <= a <= 1))
    assert candidate_roots(branches, -3, lambda a: extrema(f.subs(A, a), lo, hi)[1] == -3) == {
        -sp.sqrt(2), 2 + sp.sqrt(6)
    }

    f = X**2 + A * X + 3
    assert sp.diff(f, X).subs(X, -1) == A - 2
    for a in (2, R(9, 4), 3, 9):
        assert extrema(f.subs(A, a), -1, 1) == (4 - a, 4 + a)
    f -= A
    low, = sp.solve(sp.diff(f, X), X)
    global_condition = sp.reduce_inequalities((f.subs(X, low) >= 0,), A).as_set()
    assert global_condition == sp.Interval(-6, 2)
    for a in (R(n, 4) for n in range(-32, 29)):
        assert bool(extrema(f.subs(A, a), -2, 2)[0] >= 0) == bool(-7 <= a <= 2)

    for t in (R(n, 4) for n in range(-8, 13)):
        assert extrema((X - 1)**2 + 1, t, t + 1)[0] == (
            t**2 + 1 if t < 0 else 1 if t <= 1 else (t - 1)**2 + 1)
    assert domain_ends(-X**2 / 2 + X, 3, 3) == {(-4, 0), (-4, -4), (0, 0)}
    f = X * (3 * X - 8) / 3
    lo, hi = extrema(f, 0, 5)
    assert (lo, hi) == (-R(16, 9), R(35, 3))
    assert len(range(sp.ceiling(lo), sp.floor(hi) + 1)) == 13

    f = -X**2 + 2 * A * X + 1 - A
    v, = sp.solve(sp.diff(f, X), X)
    assert candidate_roots(
        ((f.subs(X, 0), lambda a: True), (f.subs(X, 1), lambda a: True),
         (f.subs(X, v), lambda a: 0 <= a <= 1)), 2,
        lambda a: extrema(f.subs(A, a), 0, 1)[1] == 2
    ) == {-1, 2}

    for a in (R(n, 4) for n in range(-16, 17)):
        assert extrema(X**2 + 2 * a * X + 1, -1, 2)[1] == (
            2 - 2 * a if a <= -R(1, 2) else 5 + 4 * a)
        assert extrema(-X * (X - a), -1, 1)[1] == (
            -1 - a if a < -2 else a**2 / 4 if a <= 2 else a - 1)

    f = A * X**2 + 2 * A * X + 1
    assert extrema(f.subs(A, 0), -3, 2) == (1, 1)
    assert candidate_roots(
        tuple((f.subs(X, xx), lambda a: True) for xx in (-3, -1, 2)), 4,
        lambda a: extrema(f.subs(A, a), -3, 2)[1] == 4
    ) == {-3, R(3, 8)}
    for t in (R(n, 4) for n in range(-8, 13)):
        assert extrema(X**2 - 2 * X + 3, t, t + 1)[1] == (
            (t - 1)**2 + 2 if t <= R(1, 2) else t**2 + 2)


def verify_original():
    for a in (R(n, 4) for n in range(-4, 17)):
        low = 5 - 2 * a if a < 1 else 4 - a**2 if a <= 3 else 13 - 6 * a
        high = 13 - 6 * a if a <= 2 else 5 - 2 * a
        assert extrema(X**2 - 2 * a * X + 4, 1, 3) == (low, high)
    for t in (R(n, 4) for n in range(-20, 13)):
        assert extrema(-(X + 2)**2 + 5, t, t + 2)[1] == (
            5 - (t + 4)**2 if t < -4 else 5 if t <= -2 else 5 - (t + 2)**2)
    f = A * (X - 2)**2 + 2 - A
    assert extrema(f.subs(A, 0), 0, 5) == (2, 2)
    assert candidate_roots(
        tuple((f.subs(X, xx), lambda a: True) for xx in (0, 2, 5)), 10,
        lambda a: extrema(f.subs(A, a), 0, 5)[1] == 10
    ) == {-8, 1}

    maximums = {}
    f = (X - 2)**2 + 3
    for t in (R(n, 4) for n in range(-12, 13)):
        nearest = (t + 1)**2 + 3 if t < -1 else 3 if t <= 2 else (t - 2)**2 + 3
        farthest = (t - 2)**2 + 3 if t <= R(1, 2) else (t + 1)**2 + 3
        assert extrema(f, t, t + 3) == (nearest, farthest)
        maximums[t] = farthest
    assert min(maximums.values()) == R(21, 4)
    assert [t for t, value in maximums.items() if value == R(21, 4)] == [R(1, 2)]

    halves = [extrema(X * (2 - X), 0, 2), extrema(X * (X - 2), 2, 3)]
    assert halves == [(0, 1), (0, 3)]
    assert extrema(X**4 - 6 * X**2 + 10, -1, 2) == (1, 10)
    f = (X**2 + 2 * X + 2) / (X**2 + 2)
    stationary = sp.solve(sp.together(sp.diff(f, X)).as_numer_denom()[0], X)
    assert sorted(sp.simplify(f.subs(X, x)) for x in stationary) == [
        1 - sp.sqrt(2) / 2, 1 + sp.sqrt(2) / 2
    ]
    assert sp.limit(f, X, sp.oo) == 1 and f.subs(X, 0) == 1

    f = (X - A)**2
    candidates = candidate_roots(
        ((f.subs(X, 4) - f.subs(X, 0), lambda a: a < 0),
         (f.subs(X, 0) - f.subs(X, 4), lambda a: a > 4),
         (f.subs(X, 4), lambda a: 0 <= a <= 2),
         (f.subs(X, 0), lambda a: 2 <= a <= 4)), 12,
        lambda a: sp.simplify(extrema(f.subs(A, a), 0, 4)[1]) == 12
    )
    assert candidates == {4 - 2 * sp.sqrt(3), 2 * sp.sqrt(3)}
    f = X * (2 - X)
    assert extrema(f, 0, 2) == (0, 1)
    # 把误差的上界当作一个参数，解同时约束两个端点得到的区间。
    half = R(1, 2)
    assert sp.reduce_inequalities((A <= half, A >= -half, 1 - A <= half, 1 - A >= -half),
                                  A).as_set() == sp.FiniteSet(half)
    assert set(sp.solve(f, X) + sp.solve(f - 1, X)) == {0, 1, 2}


def verify_lec03(data):
    verify_handout()
    verify_workbook()
    verify_original()
    expected = {
        'h01': '（1）最大值 $\\frac{17}{8}$，无最小值。\n（2）最大值 $1$，最小值 $-13$。\n（3）最大值 $2$，最小值 $-8$。\n（4）最大值 $\\frac{17}{8}$，最小值 $-4$。',
        'h02': '最大值为 $b$（$a\\le-1$）或 $a+b+1$（$a>-1$）；最小值为 $a+b+1$（$a<-2$）、$b-\\frac{a^2}{4}$（$-2\\le a\\le0$）或 $b$（$a>0$）。',
        'h03': '设 $\\alpha=2\\sqrt2-2$，则 $g(a)=\\begin{cases}1-a,&a\\le\\alpha,\\\\a^2/4,&\\alpha<a\\le2,\\\\a-1,&a>2.\\end{cases}$ 最小值 $3-2\\sqrt2$，在 $a=\\alpha$ 时取得。',
        'h04': '$a=\\frac34$ 或 $a=\\frac{-3-2\\sqrt2}{2}$。',
        'h05': '$s=\\begin{cases}t^2+1,&t<0,\\\\1,&0\\le t\\le1,\\\\(t-1)^2+1,&t>1.\\end{cases}$ 值域 $[1,\\infty)$。',
        'h06': '当 $a<b$ 时，$(a,b)=(1,3)$ 或 $\\left(-2-\\sqrt{17},\\frac{13}{4}\\right)$。允许 $a=b$ 时另有 $a=b=-2\\pm\\sqrt{17}$。',
        'h07': '$b=-\\frac32$。',
        'h08': '$a=\\frac12,1,5$。',
        'h09': '最小值 $4$，最大值 $845$。',
        'h10': '（1）$-16a<b<-15a$，故 $a\\nmid b$ 且 $b$ 是负整数。\n（2）$n=8$。',
        'h11': '（1）最小值 $0$，最大值 $36$。\n（2）最小值 $-\\frac{25}{4}$，最大值 $\\frac{-43+5\\sqrt7}{9}$。',
        'h12': '（1）$m=0$ 时有一个实根；$m=3$ 时有两个相等实根；其余 $m$ 有两个不同实根。\n（2）① $y_1=x^2-1$。② $y_1-y_2=(x-1)^2\\ge0$。\n（3）$y_3=\\frac{x^2+4x-5}{3}$。',
        'h13': '（1）$a\\le-1$。\n（2）$a\\ge0$ 时最小值为 $-2a^2$，$a<0$ 时为 $\\frac23a^2$。\n（3）令 $D=3-2a^2$。若 $D\\le0$，解集为 $(a,\\infty)$。若 $D>0$，令 $r_\\pm=\\frac{a\\pm\\sqrt D}{3}$，解集为 $(a,\\infty)\\cap\\bigl((-\\infty,r_-]\\cup[r_+,\\infty)\\bigr)$。',
        'w01': '（1）最小值 $\\frac78$。\n（2）最大值 $7$，最小值 $2$。\n（3）最大值 $2$，最小值 $\\frac78$。\n（4）最大值 $11$，最小值 $1$。',
        'w02': '$a=-\\sqrt2$ 或 $a=2+\\sqrt6$。',
        'w03': '最大值 $4+a$，最小值 $4-a$。',
        'w04': '（1）$-6\\le a\\le2$。\n（2）$-7\\le a\\le2$。',
        'w05': '最小值为 $t^2+1$（$t<0$）、$1$（$0\\le t\\le1$）、$(t-1)^2+1$（$t>1$）。',
        'w06': '当 $m<n$ 时，$(m,n)=(-4,0)$。若允许 $m=n$，另有 $(-4,-4),(0,0)$。',
        'w07': '$13$ 个。',
        'w08': '$a=-1$ 或 $a=2$。',
        'w09': '（1）$2-2a$（$a\\le-\\frac12$）或 $5+4a$（$a>-\\frac12$）。\n（2）$-1-a$（$a<-2$）、$\\frac{a^2}{4}$（$-2\\le a\\le2$）或 $a-1$（$a>2$）。',
        'w10': '$a=-3$ 或 $a=\\frac38$。',
        'w11': '最大值为 $(t-1)^2+2$（$t\\le\\frac12$）或 $t^2+2$（$t>\\frac12$）。',
        'v01': '最大值为 $13-6a$（$a\\le2$）或 $5-2a$（$a>2$）。最小值为 $5-2a$（$a<1$）、$4-a^2$（$1\\le a\\le3$）或 $13-6a$（$a>3$）。',
        'v02': '最大值为 $5-(t+4)^2$（$t<-4$）、$5$（$-4\\le t\\le-2$）或 $5-(t+2)^2$（$t>-2$）。值域 $(-\\infty,5]$。',
        'v03': '$a=1$ 或 $a=-8$。',
        'e11': '$s(t)=\\begin{cases}(t+1)^2+3,&t<-1,\\\\3,&-1\\le t\\le2,\\\\(t-2)^2+3,&t>2.\\end{cases}$',
        'e12': '最大值为 $(t-2)^2+3$（$t\\le\\frac12$）或 $(t+1)^2+3$（$t>\\frac12$）。',
        'e13': '最小值 $\\frac{21}{4}$，仅当 $t=\\frac12$ 时取得。',
        'e21': '最大值 $3$，最小值 $0$。',
        'e22': '最小值 $1$，最大值 $10$。',
        'e23': '最大值 $1+\\frac{\\sqrt2}{2}$，最小值 $1-\\frac{\\sqrt2}{2}$。',
        'c01': '$a=4-2\\sqrt3$ 或 $a=2\\sqrt3$。',
        'c02': '$G(a)$ 的最小值为 $\\frac12$，仅在 $a=\\frac12$ 时取得。此时使绝对值达最大值的 $x$ 为 $0,1,2$。',
    }
    verify_answers(data, expected, 'vol6a lec03')
    return "35 题：闭区间驻点、含参退化、判别式与最值界均已核对"


if __name__ == "__main__":
    import json
    from pathlib import Path

    source = Path(__file__).resolve().parents[1] / "data/vol6a/lec03.json"
    print(verify_lec03(json.loads(source.read_text())))
