"""独立复算第 5 期第 12 讲的一次函数、分段解和最短折线。"""

from hashlib import sha256
from itertools import product

import sympy as sp


Q = sp.Rational
x, a, b, k, t = sp.symbols("x a b k t", real=True)


def equal(left, right):
    assert sp.simplify(left - right) == 0, (left, right)


def point(x_value, y_value):
    return sp.Point(x_value, y_value)


def line_through(first, second):
    slope = (second.y - first.y) / (second.x - first.x)
    return sp.expand(first.y + slope * (x - first.x))


def quadrants(slope, intercept):
    """在横截点与纵轴分隔出的各开区间内取精确样本。"""
    cuts = sorted({0, -intercept / slope}) if slope else [0]
    samples = [cuts[0] - 1, cuts[-1] + 1]
    samples.extend((left + right) / 2 for left, right in zip(cuts, cuts[1:]))
    indices = {(1, 1): 1, (-1, 1): 2, (-1, -1): 3, (1, -1): 4}
    return {indices[sp.sign(z), sp.sign(slope * z + intercept)]
            for z in samples if slope * z + intercept != 0}


def parameter_samples():
    return [Q(v, 6) for v in range(-36, 37)]


def handout_checks():
    # h01–h03：逐象限计算，另验水平线边界以及教材候选斜率。
    slopes = (sp.sqrt(2) - sp.sqrt(3), Q(314, 100) - sp.pi, -1 - x**2, sp.sqrt(2) - 1)
    assert [sp.sign(item) for item in slopes] == [-1, -1, -1, 1]
    assert line_through(point(0, 0), point(1, -5)).coeff(x) == -5
    assert quadrants(-2, Q(1)) == {1, 2, 4}
    assert quadrants(Q(1, 2), -1) == {1, 3, 4}
    for slope, intercept in product((-2, -1, 1, 2), repeat=2):
        zones = quadrants(Q(slope), intercept)
        if 1 in zones and intercept < 0:
            assert slope > 0
        if slope * intercept > 0:
            assert {2, 3} <= zones
    assert sp.reduce_inequalities([5 - a > 0, a - 1 > 0], a).as_set() == sp.Interval.open(1, 5)
    for value in parameter_samples():
        slope, intercept = 2 * (1 - value), value / 2 - 1
        assert (1 not in quadrants(slope, intercept)) == (1 <= value <= 2)
    allowed = {(u, v, v, u) for u, v in product((-1, 1), repeat=2)}
    plots = [(1, 1, -1, 1), (-1, -1, 1, -1), (1, 1, 1, -1), (1, -1, -1, 1)]
    assert [option for option, signs in zip("ABCD", plots) if signs in allowed] == ["D"]
    for r, s, z in ((1, 1, -1), (-1, -1, 1)):
        assert quadrants(-Q(r, s), Q(r, z)) == {2, 3, 4}
    assert [point(0, 1).distance(point(1, 1 + slope))**2
            for slope in (-1, 3, 2)] == [2, 10, 5]

    # h04–h07：定义域、交点代入、根式精确算术与值域。
    p, c = sp.symbols("p c", real=True)
    coefficient = sp.Matrix([[-p, 1, 1], [1, -p, 1], [1, 1, -p]])
    assert set(sp.solve(coefficient.det(), p)) == {-1, 2}
    for roots in ((1, 1, -2), (1, 1, 1)):
        assert sp.prod(roots) != 0
    assert quadrants(Q(-1), -1) & quadrants(Q(2), 2) == {2, 3}
    assert line_through(point(-2, 3), point(2, 4)) == x / 4 + Q(7, 2)
    line = line_through(point(2, 2), point(-1, Q(7, 2)))
    assert line.subs(x, 12) == -3
    root = sp.sqrt(3)
    line = line_through(point(0, 2 - root), point(1, 4 - root))
    c_value, = sp.solve(line.subs(x, c) - (c + 4), c)
    assert c_value == 2 + root
    terms = (line.coeff(x), line.subs(x, 0), c_value)
    equal(sum(v**2 for v in terms) - sum(terms[i] * terms[j] for i, j in ((0, 1), (0, 2), (1, 2))), 9)
    assert {line_through(point(-2, lo), point(5, hi)) for lo, hi in ((0, 7), (7, 0))} == {x + 2, 5 - x}

    # h08–h11：平移、变换逆式、截距面积、反射线段。
    original = -2 * x + 4
    assert (original + 2, original - 4, original.subs(x, x - 2), original.subs(x, x + 3)) == (
        6 - 2 * x, -2 * x, 8 - 2 * x, -2 * x - 2)
    assert (-(3 * x), (2 - x).subs(x, -x), -(2 * x - 3).subs(x, -x)) == (-3 * x, x + 2, 2 * x + 3)
    for value in (Q(1), Q(3), Q(8), Q(10)):
        vertices = (point(0, 6), point(3, 0), point(value / 2, 0))
        twice_area = sp.Matrix([list(vertices[1] - vertices[0]), list(vertices[2] - vertices[0])]).det()
        equal(abs(twice_area) / 2, 3 * abs(value - 6) / 2)
    reflected_paths = [
        (point(1, -3), point(3, 1), "x", point(Q(5, 2), 0), 2 * sp.sqrt(5)),
        (point(-1, 3), point(3, -1), "y", point(0, 2), 4 * sp.sqrt(2)),
        (point(-1, 3), point(3, -1), "x", point(2, 0), 4 * sp.sqrt(2)),
        (point(0, 3), point(4, 0), "vertical", point(3, Q(3, 4)), 5),
    ]
    for first, last, axis, target, distance in reflected_paths:
        boundary = {"x": sp.Line(point(0, 0), point(1, 0)),
                    "y": sp.Line(point(0, 0), point(0, 1)),
                    "vertical": sp.Line(point(3, 0), point(3, 1))}[axis]
        assert sp.Segment(first, last).intersection(boundary) == [target]
        equal(first.distance(last), distance)
    equal(point(1, 3).distance(point(3, 1)), 2 * sp.sqrt(2))
    equal(point(0, 3).distance(point(2, 0)), sp.sqrt(13))

    # h12–h14：分段函数样本与边界，正方形面积由垂直截面独立积分。
    for z in parameter_samples():
        expected = 4 - 2 * z if z < 1 else 2 if z <= 3 else 2 * z - 4
        assert abs(3 - z) + abs(z - 1) == expected
    u = sp.Symbol("u", real=True)
    area = sp.integrate(1 - (2 * a - u), (u, 2 * a - 1, a)) + sp.integrate(1 - u, (u, a, 1))
    equal(area, (1 - a)**2)
    equal(sp.integrate(1 - u, (u, -1, 1)), 2)
    for value in (-6, -3, -2, -1, 0, Q(1, 2), 1, Q(3, 2), 2, 3):
        samples = set(parameter_samples())
        samples.update(1 / Q(cut) for cut in (value, value + 2, 2 - value) if cut)
        for z in samples:
            if value < -2:
                result = z > 1 / Q(value + 2)
            elif value < 1:
                result = True
            elif value == 1:
                result = z != 1
            elif value < 2:
                result = z < 1 / Q(value) or z > 1 / Q(2 - value)
            else:
                result = z < 1 / Q(value)
            assert (abs(z) + abs(z - 1) > value * z) == result

    # h15–h17：交换坐标、截距和共线条件。
    y = sp.Symbol("y", real=True)
    assert sp.solve(y - (3 * x - b), x) == [b / 3 + y / 3]
    line = line_through(point(1, 3), point(2, 5))
    assert (line, sp.solve(line, x), line.subs(x, 0), sp.solve(line - 2, x)) == (2 * x + 1, [-Q(1, 2)], 1, [Q(1, 2)])
    assert sp.Triangle(point(0, 0), point(-Q(1, 2), 0), point(0, 1)).area == -Q(1, 4)
    determinant = sp.Matrix([[a, b, 1], [b, a, 1], [a - b, b - a, 1]]).det()
    equal(determinant, (a - b) * (a + b))
    assert quadrants(Q(-1), 0) == {2, 4}


def workbook_checks():
    # w01–w05：象限、含参数两条线、轴平移和交点。
    assert quadrants(Q(2), 1) == {1, 2, 3}
    assert quadrants(Q(-1), 1) == {1, 2, 4}
    assert quadrants(Q(1), -1) == {1, 3, 4}
    for slope, intercept in product(range(-3, 4), repeat=2):
        assert (1 not in quadrants(Q(slope), intercept)) == (slope <= 0 and intercept <= 0)
    for value in parameter_samples():
        slope, intercept = 2 * value - 1, -value
        assert (slope < 0 and 1 not in quadrants(slope, intercept)) == (0 <= value < Q(1, 2))
    assert {(sp.sign(v), sp.sign(3 - v)) for v in (-1, 1, 4)} == {(-1, 1), (1, 1), (1, -1)}
    for option, signs in zip("ABCD", [(1, 1, 1, 1), (1, 1, -1, 1), (1, 1, 1, -1), (1, 1, -1, -1)]):
        s1, i1, s2, i2 = signs
        assert (s2 == i1 and i2 == -s1) == (option == "C")
    assert sp.solve(2 * k + 3 - 7, k) == [2]
    assert (sp.tan(sp.pi / 4), (x - 1).subs(x, x + 2), (x - 1).subs(x, x - 2)) == (1, x + 1, x - 3)
    lines = [-x - 1, x + 1, -x + 1, -2 * (x + 1)]
    assert [i for i, line in enumerate(lines, 1) if line.subs(x, -1) == 0] == [1, 2, 4]
    assert [i for i, line in enumerate(lines, 1) if sp.expand(line).coeff(x) == -1] == [1, 3]
    assert (2 * x - 9).subs(x, 5) == (6 - x).subs(x, 5) == 1

    # w06–w09：独立交点、值域配对与绝对值顶点。
    horizontal = sp.Line(point(0, 0), point(1, 0))
    vertical = sp.Line(point(0, 0), point(0, 1))
    assert sp.Segment(point(5, 5), point(2, -1)).intersection(horizontal) == [point(Q(5, 2), 0)]
    absolute = abs(x / 2 - 2)
    assert [absolute.subs(x, v) for v in (0, 4, 8)] == [2, 0, 2]
    lines = [line_through(point(-3, rise), point(1, fall)) for rise, fall in ((1, 9), (9, 1))]
    assert {f.coeff(x) * f.subs(x, 0) for f in lines} == {14, -6}
    assert sp.Segment(point(-3, -4), point(2, 1)).intersection(vertical) == [point(0, -1)]

    # w10–w11：分别核对两轴交点顺序、严格下界和非退化极限。
    wrong_order = sp.Segment(point(-3, 1), point(1, -3))
    assert wrong_order.intersection(horizontal) == [point(-2, 0)]
    assert wrong_order.intersection(vertical) == [point(0, -2)]
    check_origin_minimum(3, 1)
    path = sp.Segment(point(4, 5), point(-8, -3))
    c_point, = path.intersection(vertical)
    d_point, = path.intersection(horizontal)
    assert c_point.distance(point(4, 5)) < d_point.distance(point(4, 5))
    assert d_point.x / c_point.y == -Q(3, 2)

    # w12–w13：从三段计算最小值集，菱形用坐标公差复算。
    assert {z for z in parameter_samples() if abs(z - 1) + abs(z + 1) == 2} == {
        z for z in parameter_samples() if -1 <= z <= 1}
    square = sp.Polygon(point(-3, 0), point(0, -3), point(3, 0), point(0, 3))
    assert square.area == 18


def check_origin_minimum(horizontal_offset, vertical_offset):
    r, s = horizontal_offset, vertical_offset
    m, n = sp.symbols("m n", real=True)
    radial = sp.sqrt(r**2 + s**2)
    middle_projection = sp.Matrix([s, -s]) / radial
    assert middle_projection.norm() < 1
    first = sp.Matrix([r, n - s])
    last = sp.Matrix([s - m, -r])
    projections = first.dot(sp.Matrix([r, -s]) / radial) + sp.Matrix([m, -n]).dot(middle_projection) + last.dot(sp.Matrix([s, -r]) / radial)
    equal(projections, 2 * radial)
    length = first.norm() + sp.Matrix([m, -n]).norm() + last.norm()
    equal(length.subs({m: 0, n: 0}), 2 * radial)
    u = sp.Symbol("u", positive=True)
    equal(sp.limit(length.subs({m: -u, n: -u}), u, 0, dir="+"), 2 * radial)


def original_checks():
    # 直接计算每道原创题的量、定义域或最小值。
    for value in parameter_samples():
        assert (2 not in quadrants(Q(3), value - 2)) == (value <= 2)
        assert (3 not in quadrants(value - 2, value + 1) and value != 2) == (-1 <= value < 2)
        assert (quadrants(value - 1, value * (value + 2)) == {1, 2, 3}) == (value > 1)
        assert (abs(value - 2) + abs(value - 7) == 5) == (2 <= value <= 7)
        assert (abs(value - 1) + abs(value - 4) <= 5) == (0 <= value <= 5)
        assert 2 * abs(value - 1) + abs(value - 4) >= 3
        assert (2 * abs(value - 1) + abs(value - 4) == 3) == (value == 1)
    assert line_through(point(4, -3), point(5, -1)) == 2 * x - 11
    assert {line_through(point(1, lo), point(4, hi)) for lo, hi in ((-1, 8), (8, -1))} == {3 * x - 4, 11 - 3 * x}
    path = sp.Segment(point(1, -2), point(7, 4))
    assert path.length == 6 * sp.sqrt(2)
    assert path.intersection(sp.Line(point(0, 0), point(1, 0))) == [point(3, 0)]
    assert (-3 * x + 2).subs(x, 2 - x) + 1 == 3 * x - 3
    assert sp.Segment(point(-3, -1), point(-1, 2)).intersection(sp.Line(point(0, 0), point(1, 0))) == [point(-Q(7, 3), 0)]
    assert sp.sqrt((x + 3)**2 + 1).subs(x, 0) + sp.sqrt((x + 1)**2 + 4).subs(x, 0) == sp.sqrt(10) + sp.sqrt(5)
    assert sp.Polygon(point(-2, 1), point(0, -3), point(2, 1), point(0, 5)).area == 16
    pieces = [(6 - 2 * x, sp.Interval.open(-sp.oo, 1)), (4, sp.Interval(1, 5)),
              (2 * x - 6, sp.Interval.open(5, sp.oo))]
    for value in (-6, -3, -2, -1, 0, Q(1, 2), 1, 2, 3, 6):
        solutions = sp.Union(*(sp.solveset(f - value * x - 4, x, domain=domain) for f, domain in pieces))
        if value == 0:
            expected = sp.Interval(1, 5)
        elif -2 <= value < 0:
            expected = sp.EmptySet
        elif 0 < value < 2:
            expected = sp.FiniteSet(2 / Q(value + 2), 10 / Q(2 - value))
        else:
            expected = sp.FiniteSet(2 / Q(value + 2))
        assert solutions == expected
    check_origin_minimum(6, 2)


def verify_lec12(data):
    assert data["id"] == "lec12"
    assert [q["id"] for q in data["questions"]] == (
        [f"h{i:02}" for i in range(1, 18)] + [f"w{i:02}" for i in range(1, 14)] +
        ["v01", "v02", "v03", "e11", "e12", "e13", "e21", "e22", "e23", "e31", "e32", "e33", "c01", "c02"])
    handout_checks()
    workbook_checks()
    original_checks()
    reviewed = "\n".join(q[field] for q in data["questions"] for field in ("stem", "answer", "level3_solution"))
    assert sha256(reviewed.encode()).hexdigest() == "ad8c29bb9af0eebd5c7d7bbd11760d4ba059593eb082308dcb668dc9e9de6890", "第 12 讲的题干、答案或证明已变更，请复核"
