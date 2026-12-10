"""独立验算第 5 期第 13 讲的方程组、直线区域和整数条件。"""

from itertools import combinations, product
from math import isqrt

import sympy as sp

from check_vol3_lec05_06 import verify_answers


R = sp.Rational
X, Y = sp.symbols("x y", real=True)


def line(points):
    return sp.interpolate(points, X)


def intersection(first, second):
    answer = sp.solve((first, second), (X, Y))
    return answer[X], answer[Y]


def interval(*relations, var=X):
    return sp.reduce_inequalities(relations, var).as_set()


def strict_triangle_test(p, triangle):
    a, b, c = map(sp.Point, triangle)
    point = sp.Point(*p)
    signs = [
        (v.x - u.x) * (point.y - u.y) - (v.y - u.y) * (point.x - u.x)
        for u, v in ((a, b), (b, c), (c, a))
    ]
    return min(signs) >= 0 or max(signs) <= 0


def integer_prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))


def signed_divisors(n):
    return {sign * d for sign in (-1, 1) for d in sp.divisors(n)}


def check_handout():
    m, k, a, c = sp.symbols("m k a c", real=True)

    # 例 1：先从原题给点重建两条直线，再以精确几何坐标求面积。
    first = line([(0, 0), (-2, -4)])
    second = line([(8, -2), (1, 5)])
    assert (first, second) == (2 * X, 6 - X)
    meeting = intersection(Y - first, Y - second)
    intercept, = sp.solve(second, X)
    assert meeting == (2, 4) and intercept == 6
    assert abs(sp.Triangle((0, 0), meeting, (intercept, 0)).area) == 12

    # 例 2：以一般参数解交点，精确区分第四象限的两个严格端点。
    left = Y - (2 * m + 1 - 5 * X) / 4
    right = Y + 2 * X / 3 - m / 3
    hx, hy = map(sp.expand, intersection(left, right))
    allowed = interval(hx > 0, hy < 0, var=m)
    assert allowed == sp.Interval.open(-R(3, 2), 2)
    assert list(allowed.intersect(sp.S.Integers)) == [-1, 0, 1]

    family = (m - 2) * X + 2 * m - 3
    anchor = intersection(Y - family.subs(m, 0), Y - family.subs(m, 1))
    assert anchor == (-2, 1) and family.subs(X, anchor[0]) == anchor[1]
    ends = [family.subs(X, point) for point in (1, 2)]
    assert interval(*(test for endpoint in ends for test in (endpoint >= 4, endpoint <= 5)), var=m) == sp.FiniteSet(3)
    assert [val.subs(m, 3) for val in ends] == [4, 5]

    # 整点题保留分母正负两支，并明确核对退化的平行参数。
    assert sp.solve((Y - X + 3, (Y - k * X - k).subs(k, 1)), (X, Y)) == []
    point_x, point_y = intersection(Y - X + 3, Y - k * X - k)
    possible = {1 - d for d in signed_divisors(4)}
    assert possible == {-3, -1, 0, 2, 3, 5}
    assert all(point_x.subs(k, n).is_Integer and point_y.subs(k, n).is_Integer for n in possible)
    assert not any(point_x.subs(k, n).is_Integer for n in range(-20, 21) if n not in possible | {1})
    intercepts = {98 - 19 // slope for slope in signed_divisors(19) if slope < 0}
    assert intercepts == {99, 117}
    assert sum(integer_prime(val) for val in intercepts) == 0

    l1, l2 = -X - 1, X + 2
    assert intersection(Y - l1, Y - l2) == (-R(3, 2), R(1, 2))
    assert interval(l1 >= 0) == sp.Interval(-sp.oo, -1)
    assert interval(l2 < 0) == sp.Interval.open(-sp.oo, -2)
    assert interval(l1 > l2) == sp.Interval.open(-sp.oo, -R(3, 2))
    assert interval(l1 > -1, l1 < l2) == sp.Interval.open(-R(3, 2), 0)
    seventh = line([(-2, -1), (-3, 0)])
    assert interval(X / 2 < seventh, seventh < 0) == sp.Interval.open(-3, -2)

    # 由独立的方程和半平面交点重建两个阴影区域。
    assert intersection(X + 1, Y + 2 * X - 2) == (-1, 4)
    boundary = (X + 2, Y, Y + 2 * X - 2)
    triangle = [intersection(*pair) for pair in combinations(boundary, 2)]
    assert set(triangle) == {(-2, 0), (-2, 6), (1, 0)}
    assert abs(sp.Triangle(*triangle).area) == 9
    falling = line([(0, 3), (2, 0)])
    assert falling == 3 - 3 * X / 2
    third_border = (X, Y - 2 * X - 1, Y - falling)
    smaller = [intersection(*pair) for pair in combinations(third_border, 2)]
    assert set(smaller) == {(0, 1), (0, 3), (R(4, 7), R(15, 7))}
    for i, j in product(range(-12, 14), range(-3, 22)):
        px, py = R(i, 3), R(j, 3)
        assert strict_triangle_test((px, py), triangle) == (px >= -2 and 0 <= py <= 2 - 2 * px)
        assert strict_triangle_test((px, py), smaller) == (px >= 0 and 2 * px + 1 <= py <= 3 - 3 * px / 2)

    function = (a - 2) * X - 3 * a - 1
    assert function.subs(X, 3) == -7
    assert interval(function.subs(X, 5) > 5, var=a) == sp.Interval.open(8, sp.oo)
    lines = (X + 1, 2 - X, 2 * X - 1)
    breaks = {sp.solve(p - q, X)[0] for p, q in combinations(lines, 2)}
    minimum_at_break = {point: min(expr.subs(X, point) for expr in lines) for point in breaks}
    assert max(minimum_at_break.values()) == 1
    assert [point for point in breaks if minimum_at_break[point] == 1] == [1]

    # 直接用两个端点之间的线段参数判定交点，而不先以端点符号为结论。
    t = sp.Symbol("t", real=True)
    parameter, = sp.solve((4 - 2 * t) - (k * (-2 + 6 * t) - 2), t)
    hit = interval(parameter >= 0, parameter <= 1, var=k)
    assert hit == sp.Union(sp.Interval(-sp.oo, -3), sp.Interval(1, sp.oo))
    assert parameter.subs(k, -3) == 0 and parameter.subs(k, 1) == 1
    assert (-2 + 6 * t) * (-R(1, 3)) - 2 != 4 - 2 * t

    u, v = sp.symbols("u v", real=True)
    fitted = sp.solve((a - c - u, 4 * a - c - v), (a, c))
    third = sp.expand((9 * a - c).subs(fitted))
    vertices = [third.subs({u: uu, v: vv}) for uu, vv in product((-4, -1), (-1, 5))]
    assert (min(vertices), max(vertices)) == (-1, 20)
    y_value, = sp.solve(4 * X + 3 * Y - 12, Y)
    distance_squared = sp.expand(X**2 + y_value**2)
    near_x, = sp.solve(sp.diff(distance_squared, X), X)
    assert near_x == R(48, 25)
    assert distance_squared.subs(X, near_x) == R(144, 25)
    assert sp.expand(distance_squared - R(144, 25) - R(25, 9) * (X - near_x)**2) == 0


def check_workbook():
    # 读图给出的格点重新插值，直接求交点和轴对称。
    rising = line(((0, 1), (3, 4)))
    falling = line(((3, 4), (5, 0)))
    assert sp.Point(*intersection(Y - rising, Y - falling)).reflect(
        sp.Line((0, 0), (1, 0))
    ) == sp.Point(3, -4)
    rising = line(((0, -1), (1, 1)))
    falling = line(((0, 2), (2, 0)))
    assert (rising, falling) == (2 * X - 1, 2 - X)
    assert intersection(Y - rising, Y - falling) == (1, 1)

    k = sp.Symbol("k", real=True)
    x_value, y_value = intersection(X + 2 * Y + k + 1, 2 * X + Y + 2 * k)
    assert interval(x_value < 0, y_value < 0, var=k) == sp.Interval.open(R(1, 3), sp.oo)

    pencil = (2 * k - 1) * X - (k + 3) * Y - (k - 11)
    fixed = intersection(pencil.subs(k, 0), pencil.subs(k, 1))
    assert fixed == (2, 3)
    assert sp.expand(pencil.subs(dict(zip((X, Y), fixed)))) == 0
    assert pencil.subs(k, -3) == 14 - 7 * X
    assert pencil.subs(k, R(1, 2)) == R(21, 2) - R(7, 2) * Y
    assert sum(0 < yy < 2 * xx for xx in range(1, 100) for yy in range(1, 200)) == 9801

    rising = line(((-1, 0), (2, 3)))
    falling = line(((0, -2), (2, 3)))
    assert rising == X + 1
    assert interval(rising > 0, falling > 0) == sp.Interval.open(R(4, 5), sp.oo)
    up, down = sp.symbols("up down", positive=True)
    rising = -2 + up * (X - 1)
    falling = -2 - down * (X - 1)
    assert sp.factor(rising - falling) == (up + down) * (X - 1)
    assert interval((rising - falling).subs({up: R(2, 3), down: R(5, 4)}) < 0) == sp.Interval.open(
        -sp.oo, 1
    )

    intercept = sp.Symbol("d", positive=True)
    rising = X - intercept
    falling = 1 - intercept - down * (X - 1)
    assert [sp.diff(falling, X).is_negative, (-intercept).is_positive,
            (-sp.diff(rising, X)).is_positive] == [True, False, False]
    assert sp.expand(falling - rising + (1 + down) * (X - 1)) == 0
    assert interval((falling - rising).subs(down, 2) < 0) == sp.Interval.open(1, sp.oo)

    vertex_offsets = [yy - 2 * xx for xx, yy in product((1, 2), repeat=2)]
    assert (min(vertex_offsets), max(vertex_offsets)) == (-3, 0)
    f = (2 * k - 3) * X + k + 2
    positive = interval(f.subs(X, -2) > 0, f.subs(X, 1) > 0, var=k)
    assert positive == sp.Interval.open(R(1, 3), R(8, 3))
    assert sp.solveset(sp.diff(f, X), k) == sp.FiniteSet(R(3, 2))
    assert f.subs(k, R(3, 2)) == R(7, 2)

    assert intersection(X - Y - 3, 2 * X - Y + 2) == (-5, -8)
    m, a, b = sp.symbols("m a b", real=True)
    fitted = sp.solve((8 + m - a, 8 - m - b), (a, b))
    assert sp.expand((a + b).subs(fitted)) == 16

    pencil = (k + 2) * Y - (2 * k - 1) * X + k - 10
    fixed = intersection(pencil.subs(k, 0), pencil.subs(k, 1))
    assert fixed == (R(12, 5), R(19, 5))
    assert sp.factor(pencil.subs(dict(zip((X, Y), fixed)))) == 0
    assert sp.solveset(k + 2, k) == sp.FiniteSet(-2)
    assert sp.diff(pencil.subs(k, R(1, 2)), X) == 0

    f = line(((-1, -25), (3, -20)))
    assert sp.diff(f, X) == R(5, 4)
    assert (sp.solve(f, X), f.subs(X, 0)) == ([19], -R(95, 4))
    points = [(xx, f.subs(X, xx)) for xx in range(20) if f.subs(X, xx).is_Integer]
    assert points == [(3, -20), (7, -15), (11, -10), (15, -5), (19, 0)]
    assert prime_intercepts(10, 13) == [(11, 143), (23, 23)]
    f = (2 - k) * X - 3 * k + 7
    assert interval(f.subs(X, 0) > 0, f.subs(X, 2) > 0, var=k) == sp.Interval.open(
        -sp.oo, R(11, 5)
    )
    assert f.subs(k, 2) == 1 and f.subs({k: R(11, 5), X: 2}) == 0


def prime_intercepts(x0, y0):
    # 从三点共线的行列式解出截距，并用有限因数列表穷举。
    p, q = sp.symbols("p q", positive=True)
    determinant = sp.Matrix(((p, 0, 1), (0, q, 1), (x0, y0, 1))).det()
    q_value, = sp.solve(determinant, q)
    # 独立确认 0 < p <= x0 无正纵截距，p > x0 时要求余项整除。
    assert q_value.subs(p, x0) is sp.zoo
    assert all(q_value.subs(p, pp) < 0 for pp in range(1, x0))
    remainder = sp.cancel(q_value - y0)
    assert sp.cancel(remainder * (p - x0)) == x0 * y0
    accepted = []
    for offset in sp.divisors(x0 * y0):
        pp = x0 + offset
        if integer_prime(pp):
            qq = q_value.subs(p, pp)
            assert qq.is_Integer and qq > 0
            assert line(((0, qq), (pp, 0))).subs(X, x0) == y0
            accepted.append((pp, qq))
    return accepted


def check_original_questions():
    k, p = sp.symbols("k p", real=True)
    family = -Y + (p - 1) * X + 3 * p + 2
    fixed = intersection(family.subs(p, 0), family.subs(p, 1))
    assert fixed == (-3, 5)
    assert sp.expand(family.subs(dict(zip((X, Y), fixed)))) == 0
    x_value, _ = intersection(Y - X + 1, Y - k * X - 2 * k)
    assert sp.cancel(x_value + 2 - 3 / (1 - k)) == 0
    possible = {1 - divisor for divisor in signed_divisors(3)}
    assert possible == {-2, 0, 2, 4}
    assert all(x_value.subs(k, kk).is_Integer for kk in possible)
    f = (k - 1) * X + k + 2
    assert f.subs(X, -1) == 3
    assert interval(f.subs(X, -1) > 0, f.subs(X, 2) > 0, var=k) == sp.Interval.open(0, sp.oo)

    assert interval(2 * X - 3 > 0, 5 - X > 0) == sp.Interval.open(R(3, 2), 5)
    edges = (X + 1, Y, X + Y - 3)
    vertices = {intersection(p, q) for p, q in combinations(edges, 2)}
    assert vertices == {(-1, 0), (-1, 4), (3, 0)}
    assert abs(sp.Triangle(*vertices).area) == 8
    offsets = [yy + 2 * xx for xx, yy in product((-1, 3), (2, 5))]
    assert (min(offsets), max(offsets)) == (0, 11)

    assert sum(0 < yy < 3 * xx for xx in range(1, 20) for yy in range(1, 60)) == 551
    f = R(2, 3) * (X - 5)
    assert (f.subs(X, 0), sp.solve(f, X)) == (-R(10, 3), [5])
    assert [(xx, f.subs(X, xx)) for xx in range(6) if f.subs(X, xx).is_Integer] == [
        (2, -2), (5, 0)
    ]
    assert prime_intercepts(6, 7) == [(7, 49), (13, 13)]

    a, b, c = map(sp.Point, ((-2, 4), (4, 2), (0, 0)))
    edges = {name: sp.Segment(first, second)
             for name, first, second in (("AB", a, b), ("AC", a, c), ("BC", b, c))}
    for slope, edge_names, count in (
        (-10, {"AB", "AC"}, 2),
        (-R(13, 4), {"AB", "AC"}, 2),
        (-3, {"AB", "AC"}, 1),
        (-R(11, 4), set(), 0),
        (0, set(), 0),
        (R(3, 4), set(), 0),
        (1, {"AB", "BC"}, 1),
        (R(5, 4), {"AB", "BC"}, 2),
        (10, {"AB", "BC"}, 2),
    ):
        moving = sp.Line((0, -2), (1, slope - 2))
        hits = {name: edge.intersection(moving) for name, edge in edges.items()}
        assert {name for name, points in hits.items() if points} == edge_names
        assert len({point for points in hits.values() for point in points}) == count
    assert {sp.Line((0, -2), vertex).slope for vertex in (a, b)} == {-3, 1}
    assert sp.Line((0, -2), c).slope == sp.oo

    assert intersection(Y - 2 * X - 1, Y + X - 7) == (2, 5)
    for top in (-18, 0, R(24, 5), 5, 6):
        maximum = min(5, top)
        attained = interval(2 * X + 1 >= maximum, 7 - X >= maximum)
        assert attained == sp.Interval((R(maximum) - 1) / 2, 7 - maximum)
        assert interval(2 * X + 1 > 5, 7 - X > 5) is sp.S.EmptySet
        assert min(2 * 2 + 1, 7 - 2, top) == maximum


def verify_lec13(data):
    check_handout()
    check_workbook()
    check_original_questions()
    expected = {
        'h01': '（1）$y_1=2x,y_2=-x+6$，作图见解析。（2）$M=(2,4)$。（3）$12$。',
        'h02': '$m=-1,0,1$。',
        'h03': '（1）定点 $(-2,1)$。（2）$m=3$。',
        'h04': '$k\\in\\{-3,-1,0,2,3,5\\}$。',
        'h05': '$0$。',
        'h06': '（1）第一空 $\\begin{cases}x=-\\frac32\\\\y=\\frac12\\end{cases}$，第二空 $(-\\frac32,\\frac12)$。\n（2）① $x\\le-1$，$x<-2$。② $x<-\\frac32$，$-\\frac32<x<0$。',
        'h07': '$-3<x<-2$。',
        'h08': '（1）$(-1,4)$。\n（2）顶点为 $(-2,0),(-2,6),(1,0)$ 的闭三角形。\n（3）$\\begin{cases}x\\ge0\\\\y\\ge2x+1\\\\y\\le-\\frac32x+3\\end{cases}$。',
        'h09': '$a>8$。',
        'h10': '$1$。',
        'h11': '$k\\le-3$ 或 $k\\ge1$。',
        'h12': '$-1\\le y(3)\\le20$。',
        'h13': '$\\left[\\frac{144}{25},\\infty\\right)$。',
        'w01': '$(3,-4)$。',
        'w02': '例如 $\\begin{cases}x+y=2\\\\2x-y=1\\end{cases}$。',
        'w03': '$k>\\frac13$。',
        'w04': '所有直线恒过 $(2,3)$。',
        'w05': '$9801$。',
        'w06': '（1）$l_1:y=x+1$。（2）$x>\\frac45$。',
        'w07': 'B，$x<1$。',
        'w08': 'C。① 对，② 错，③ 错，④ 对。',
        'w09': '$-3\\le b\\le0$。',
        'w10': '$\\left(\\frac13,\\frac83\\right)\\setminus\\left\\{\\frac32\\right\\}$。若允许常函数，则为 $\\left(\\frac13,\\frac83\\right)$。',
        'w11': '$\\begin{cases}x=-5\\\\y=-8\\end{cases}$。',
        'w12': '$16$。',
        'w13': '定点 $\\left(\\frac{12}{5},\\frac{19}{5}\\right)$。',
        'w14': '$5$ 个。',
        'w15': '$2$ 个。',
        'w16': '$k<\\frac{11}{5}$。',
        'v01': '定点 $(-3,5)$。',
        'v02': '$k\\in\\{-2,0,2,4\\}$。',
        'v03': '$k>0$。',
        'e11': '$\\frac32<x<5$。',
        'e12': '顶点为 $(-1,0),(-1,4),(3,0)$，面积为 $8$。',
        'e13': '$0\\le b\\le11$。',
        'e21': '$551$ 个。',
        'e22': '$(2,-2),(5,0)$。',
        'e23': '$(p,q)=(7,49)$ 或 $(13,13)$。',
        'c01': '$-3<k<1$ 时无交；$k=-3$ 时只交 $A$，$k=1$ 时只交 $B$；$k<-3$ 时得到连接 $AB,AC$ 两边的线段，$k>1$ 时得到连接 $AB,BC$ 两边的线段。',
        'c02': '若 $a<5$，最大值为 $a$，取等点为 $\\frac{a-1}{2}\\le x\\le7-a$；若 $a\\ge5$，最大值为 $5$，仅在 $x=2$ 时取得。',
    }
    verify_answers(data, expected, 'vol5 lec13')
    return "40 题逐题核对直线方程、开闭区间、区域交点及整数枚举"


if __name__ == "__main__":
    import json
    from pathlib import Path

    source = Path(__file__).resolve().parents[1] / "data/vol5/lec13.json"
    print(verify_lec13(json.loads(source.read_text())))
