"""第 6 期上第 7 讲的独立坐标构型、角度和圆幂验算。"""

from cmath import rect
from math import acos, degrees, isclose, radians, sqrt

import sympy as sp

from check_vol3_lec05_06 import verify_answers


TOLERANCE = 1e-8


def close(first, second=0):
    return isclose(abs(first - second), 0, abs_tol=TOLERANCE)


def unit(deg):
    return rect(1, radians(deg))


def dot(first, second):
    return (first.conjugate() * second).real


def cross(first, second):
    return (first.conjugate() * second).imag


def cosine(first, vertex, last):
    ray1, ray2 = first - vertex, last - vertex
    return dot(ray1, ray2) / (abs(ray1) * abs(ray2))


def angle(first, vertex, last):
    return degrees(acos(max(-1, min(1, cosine(first, vertex, last)))))


def projection(point, first, second):
    direction = second - first
    return first + dot(point - first, direction) / abs(direction)**2 * direction


def intersection(first, second, third, fourth):
    direction1, direction2 = second - first, fourth - third
    return first + cross(third - first, direction2) / cross(direction1, direction2) * direction1


def center(a, b, c):
    mid1, mid2 = (a + b) / 2, (a + c) / 2
    return intersection(mid1, mid1 + 1j * (b - a), mid2, mid2 + 1j * (c - a))


def cyclic(a, b, c, *rest):
    o = center(a, b, c)
    return all(close(abs(point - o), abs(a - o)) for point in rest)


def other_on_line(on_circle, line_point, circle_center):
    return 2 * projection(circle_center, on_circle, line_point) - on_circle


def other_between_circles(on_both, center1, center2):
    return 2 * projection(on_both, center1, center2) - on_both


def angle_ray_circle(ray, circle_center, radius):
    length_at_foot = dot(ray, circle_center)
    foot = length_at_foot * ray
    discriminant = radius**2 - abs(foot - circle_center)**2
    if discriminant < -TOLERANCE:
        return ()
    displacement = sqrt(max(0, discriminant))
    return (length_at_foot - displacement) * ray, (length_at_foot + displacement) * ray


def miquel_points(a, b, c, d):
    vertices = (a, b, c, d)
    circles = tuple(
        (p + q) / 2 + offset * 1j * (q - p)
        for p, q, offset in zip(vertices, (b, c, d, a), (.21, -.37, .16, .42))
    )
    o1, o2, o3, o4 = circles
    return (
        other_between_circles(b, o1, o2),
        other_between_circles(c, o2, o3),
        other_between_circles(d, o3, o4),
        other_between_circles(a, o4, o1),
    )


def verify_handout():
    # 用处于不同角度处的弦直接计算余弦，并核对垂心、外心关系。
    a, b = 0j, 2 + 0j
    for theta in (24, 45, 70):
        c = 2 * unit(theta)
        d = -c.conjugate()
        length_bc = abs(c - b)
        assert close(cosine(d, b, a), sqrt(16 - length_bc**2) / 4)
    b, c = 0j, 7 + 0j
    for a in (2 + 5j, -2 + 3j, 9 + 4j, 4 + 7j):
        d, o = projection(a, b, c), center(a, b, c)
        assert close(angle(b, a, d), angle(o, a, c))

    # 先求 CD 的两个定角圆，再从两圆与 AB 的交点反查角度。
    b, a, c = 0j, 2 + 0j, 1 + sqrt(3) * 1j
    d = (a + c) / 2
    positions = []
    for sign in (-1, 1):
        o = (c + d) / 2 + sign * 1j * (d - c) * sqrt(3) / 2
        xs = angle_ray_circle(1 + 0j, o, abs(d - c))
        positions.extend(p.real for p in xs if close(angle(c, p, d), 30)
                         and not close(p, a) and not close(p, b))
    assert len(positions) == 1 and close(positions[0], 1)

    a, b, c, d, e = 5j, -5j, -4 - 3j, 4 - 3j, -5 + 0j
    f = intersection(a, e, c, d)
    k = intersection(a, b, c, d)
    assert cyclic(e, f, b, k)

    a, b, c, d = (unit(n) for n in (151, 230, 308, 36))
    p, q, r = (a + b) / 2, (b + c) / 2, (a + d) / 2
    s, t = intersection(p, q, d, a), intersection(p, r, c, b)
    assert cyclic(s, t, q, r)
    for b_length, c_length in ((7, 5), (4, 9)):
        a, b, c = 0j, b_length * unit(24), c_length * unit(-24)
        d, k = b.real + 0j, c.real + 0j
        m, h = (b + c) / 2, projection(a, b, c)
        assert cyclic(d, m, k, h)

    a, b, c, e, h = -3 + 0j, 4j, 0j, 1 + 0j, 3 + 0j
    for e in (1 + 0j, -1 + 0j):
        d = projection(e, a, b)
        g = intersection(b, c, d, e)
        assert cyclic(b, g, e, h)
    a, b, c = 3 + 5j, 0j, 7 + 0j
    d, e, f = (b + c) / 2, c + .63 * (a - c), b + .61 * (a - b)
    p = other_between_circles(e, center(d, c, e), center(e, a, f))
    assert cyclic(b, d, p, f)

    a, b, c, d = 1 + 4j, 0j, -4 + 0j, 3 + 0j
    o, o_prime, p = center(a, b, c), center(a, b, d), center(a, c, d)
    assert cyclic(a, o, p, o_prime)

    o, b, c = 0j, 1 + 0j, unit(140)
    cases = []
    for turn in (-10, 10):
        p = intersection(c, c - c * unit(turn), o, b)
        d = other_between_circles(c, o, center(o, c, p))
        assert -1 < p.real < 1 and d.imag > 0
        assert close(angle(o, c, p), 10) and close(angle(o, d, p), 10)
        cases.append((p.real > 0, round(angle(b, o, d), 8)))
    assert set(cases) == {(True, 20), (False, 60)}

    a, b, d, e = 0j, -2 + 3j, 2 + 3j, 3 + 1j
    c = b * e / d
    assert close(angle(a, b, c), angle(a, d, e))
    assert close(angle(a, e, c), angle(a, d, b))
    assert close(angle(b, a, c), angle(d, a, e))
    a, b, c, d, e = 0j, 1 + 0j, -1 - 2j, -1 + 1j, 1j
    assert close(angle(a, b, c), 45) and close(angle(a, d, e), 45)
    assert close(angle(a, e, c), angle(a, d, b))
    assert cross(a - e, c - e) < 0 < cross(a - d, b - d)
    assert angle(b, a, c) > 90 and close(angle(d, a, e), 45)
    a, b, c = 2 + 5j, 0j, 7 + 0j
    d, e = projection(b, a, c), projection(c, a, b)
    f, g = projection(e, b, d), projection(d, c, e)
    assert close(cross(g - f, c - b))

    for angles in ((120, 205, 268, 323), (94, 175, 251, 325)):
        a, b, c, d = (unit(n) for n in angles)
        e, f = intersection(a, b, d, c), intersection(a, d, b, c)
        g = (e + f) / 2
        k = other_on_line(a, g, 0j)
        assert cyclic(c, e, f, k)
    a, b, c, d = 2j, -.6 + .2j, 0j, .6 + .2j
    o = center(a, b, c)
    assert close(o, 1j) and cyclic(a, b, c, d)
    e, f = intersection(a, b, d, c), intersection(a, d, b, c)
    assert close(e, -.75 - .25j) and close(f, .75 - .25j)
    assert close(other_on_line(a, (e + f) / 2, o), c)

    for chosen, expected in ((60, 30), (108, 126)):
        p, a, c, b = 0j, 1 + 0j, 1j, unit(chosen)
        o = intersection(a, a + 1j * a, b, b + 1j * b)
        assert close(abs(a - o), abs(b - o))
        assert close(dot(a - p, a - o)) and close(dot(b - p, b - o))
        assert close(dot(a - p, c - p))
        assert close(angle(p, a, b), 2 * angle(b, p, c))
        assert close(angle(a, c, b), expected)

    a, c, d, b = 0j, -3 + 0j, 4 + 0j, 1 + 2j
    o, o_prime = center(a, b, c), center(a, b, d)
    e = intersection(c, o, d, o_prime)
    f = intersection(e, e + 1j, a, b)
    assert cyclic(c, e, b, d, f)
    a, c, d, b = 0j, -1 + 0j, 2 + 0j, 1 + 1j
    o, o_prime = center(a, b, c), center(a, b, d)
    e = intersection(c, o, d, o_prime)
    f = intersection(e, e + 1j, a, b)
    assert close(e, c) and close(f, -1 - 1j)
    assert cyclic(c, b, d, e, f)

    for turn in (1j, -1j):
        a, b, b1 = 0j, 2 + 3j, 5 - 2j
        d, d1 = b * turn, b1 * turn
        c, c1 = b + d, b1 + d1
        x = intersection(b, b1, d, d1)
        assert close(cross(c1 - c, x - c))


def verify_workbook():
    a, b, c, d = 0j, unit(-30), unit(5), unit(30)
    assert close(angle(b, c, d), 150) and close(angle(b, a, d), 60)
    a, b, c, d = 5j, -4 + 0j, 4 + 0j, 1 + 0j
    e = other_on_line(c, a, d)
    assert close(abs(d - c), abs(d - e))
    assert cyclic(a, b, d, e)

    a, b, c, d = 0j, 8 + 0j, 6 + 5j, 2 + 5j
    for o in (4 - 1j, 4 + 6j):
        e, f = other_on_line(a, d, o), other_on_line(b, c, o)
        assert cyclic(c, d, e, f)
    o, m, c, d = 0j, .3j, -.8 - .6j, .8 - .6j
    e = other_on_line(d, m, o)
    assert cyclic(o, m, e, c)

    # 两套作图分别检查原书的两道重复题，且第二圆交点由对称求得。
    for choices in ((75, 148, 211, 339), (94, 156, 225, 325)):
        vertices = tuple(unit(n) for n in choices)
        points = miquel_points(*vertices)
        assert cyclic(*points)
    a, b, c, d = -1 + 1j, 1 + 1j, 1 + 2j, -1 + 2j
    assert cyclic(a, b, c, d)
    centers = (-1j, 2.5 + 1.5j, -1j, -2.5 + 1.5j)
    for shared, current, following, expected in zip(
        (b, c, d, a), centers, centers[1:] + centers[:1], (2, 3, -3, -2)
    ):
        assert close(other_between_circles(shared, current, following), expected)

    b = 0j
    for a_len, c_len, half_angle in ((5, 9, 28), (7, 10, 35)):
        a, c = a_len * unit(half_angle), c_len * unit(-half_angle)
        q, p = a.real + 0j, c.real + 0j
        m, e = (a + c) / 2, (b + c) / 2
        o = center(p, q, m)
        h = other_on_line(m, a, o)
        assert cyclic(o, h, e, m)

    scale = sqrt(1989)
    a, b, o = 0j, scale + 0j, scale * (.5 + .5j)
    p = scale * (25 + 70j) / 221
    assert 0 < p.real < scale and 0 < p.imag < scale
    assert close(abs(a - p) / abs(b - p), 5 / 14)
    assert close(angle(o, p, b), 45) and close(abs(b - p), 42)

    # 选取两单位法向量后，用圆方程与给定的距离 4、9 直接方程求点。
    radius = sp.Symbol("R", real=True)
    x = (radius - sp.Rational(13, 2)) * sp.Rational(5, 4)
    y = sp.Rational(25, 6)
    radii = sp.solve(x**2 + y**2 - radius**2, radius)
    assert len(radii) == 2
    for r in radii:
        xx = x.subs(radius, r)
        assert 0 < r and r - (4 * xx + 3 * y) / 5 == 4 and r - (4 * xx - 3 * y) / 5 == 9
        assert abs(xx - 4 * r / 5) == 6

    a, b, c, d = 0j, 1 + sqrt(2) * 1j, 1 - sqrt(2) * 1j, 1 + 0j
    assert close(abs(b - a), sqrt(3)) and close(abs(c - a), sqrt(3))
    assert close(abs(b - d) * abs(c - d), 2)

    a, b, c, d = 3j, -4 + 0j, -6j, 5 + 0j
    assert cyclic((a + b) / 2, (b + c) / 2, (c + d) / 2, (d + a) / 2)
    a, b, e, f = 3j, -3j, 2 - 3j, 7 - 3j
    c, d = other_on_line(a, e, 0j), other_on_line(a, f, 0j)
    assert cyclic(c, d, f, e)

    a, b, o1, o2 = 0j, 3j, -1 + 1.5j, 2 + 1.5j
    c, d = other_on_line(a, 1 + .25j, o1), other_on_line(a, 1 + .25j, o2)
    p, q = other_on_line(a, 1 - .5j, o1), other_on_line(a, 1 - .5j, o2)
    r = intersection(c, p, d, q)
    assert cyclic(b, c, r, d)

    ox, oy = unit(20), unit(-20)
    a, b = angle_ray_circle(ox, 3 + .15j, 1.45)
    e, f = angle_ray_circle(oy, 3 + .15j, 1.45)
    c, d = angle_ray_circle(ox, 8 - .2j, 3.4)
    g, h = angle_ray_circle(oy, 8 - .2j, 3.4)
    k, l = intersection(f, b, c, g), intersection(a, e, c, g)
    m, n = intersection(a, e, d, h), intersection(f, b, d, h)
    assert cyclic(k, l, m, n)

    left, right = unit(-120), unit(-55)
    a, d, b, c = 9 * left, 3 * left, 7 * right, 7 / 3 * right
    m, k = 5 * right, 35 / 9 * left
    assert close(cross(b - a, c - d)) and abs(b - a) > abs(c - d)
    assert close(angle(d, a, m), angle(c, b, k))
    assert close(angle(d, m, a), angle(c, k, b))


def verify_original():
    a, b, c = 0j, 6 + 0j, 8j
    m = (b + c) / 2
    d, e = projection(m, a, b), projection(m, a, c)
    assert cyclic(a, d, m, e) and close(abs(center(a, d, m) - a), 2.5)

    a, b, c = unit(56), unit(-56), -1 + 0j
    p = intersection(a, a + 1j * a, b, b + 1j * b)
    assert close(angle(p, a, b), 56) and close(angle(a, c, b), 56)
    assert cross(b - a, p - a) * cross(b - a, c - a) < 0

    # 用圆方程求指定割线的第二根，独立比较位置与距离。
    x, y = sp.symbols("x y", real=True)
    circle = x**2 + y**2 - 15 * x - 13 * y + 36
    assert sp.solve(circle.subs(y, 0), x) == [3, 12]
    assert sp.solve(circle.subs(x, 0), y) == [4, 9]

    b, a, c = 0j, 6 + 6j, 10 + 0j
    d, e = projection(b, a, c), projection(c, a, b)
    assert cyclic(b, c, d, e) and close(center(b, c, d), (b + c) / 2)
    assert close(abs(c - e), 5 * sqrt(2))
    assert close(abs(b - center(b, c, d)), 5)

    b, c, a = 0j, 8 + 0j, 4 + 4 * sqrt(3) * 1j
    d, e = projection(b, a, c), projection(c, a, b)
    h = intersection(b, d, c, e)
    assert cyclic(a, d, h, e) and cyclic(b, d, c, e)
    assert close(dot((a + h) / 2 - (b + c) / 2, e - d))
    assert close(angle(d, h, e), 120)

    circle = x**2 + y**2 - 26 * x + 144
    assert sp.solve(circle.subs(y, 0), x) == [8, 18]
    u = sp.Symbol("u", real=True)
    tangent = circle.subs({x: sp.Rational(12, 13) * u, y: sp.Rational(5, 13) * u})
    assert sp.solve(tangent, u) == [12]

    circle = x**2 + y**2 - 7 * x - 3 * y - 18
    assert sp.solve(circle.subs(y, 0), x) == [-2, 9]
    assert sp.solve(circle.subs(x, 0), y) == [-3, 6]
    assert 6 - 3 < 9 - 2
    circle = x**2 + y**2 - 5 * x + 2 * y - 24
    assert sp.solve(circle.subs(y, 0), x) == [-3, 8]
    assert sp.solve(circle.subs(x, 0), y) == [-6, 4]

    vertices = tuple(unit(n) for n in (40, 135, 228, 321))
    points = miquel_points(*vertices)
    assert cyclic(*vertices) and cyclic(*points)
    a, b, c, d = vertices
    changed = (a, b, 1.13 * c, d)
    assert not cyclic(*changed) and not cyclic(*miquel_points(*changed))

    a, b, c = 2 + 5j, 0j, 7 + 0j
    o = center(a, b, c)
    for radial in (1, 1.2):
        p = o + radial * abs(o - a) * unit(136)
        d, e, f = projection(p, b, c), projection(p, c, a), projection(p, a, b)
        assert cyclic(a, b, c, p) == close(cross(e - d, f - d))
        assert cyclic(a, b, c, p) == (radial == 1)


def verify_lec07(data):
    verify_handout()
    verify_workbook()
    verify_original()
    expected = {
        'h01': '$\\cos\\angle DBA=\\dfrac{\\sqrt{4a^2-b^2}}{2a}$。',
        'h02': '$\\angle BAD=\\angle OAC=\\left|90^\\circ-\\angle ABC\\right|$。',
        'h03': 'B，点 $P$ 是线段 $AB$ 的中点。',
        'h04': '$E,F,B,K$ 同在以 $BF$ 为直径的圆上。',
        'h05': '（1）$S,T,Q,R$ 四点共圆。\n（2）$D,M,K,H$ 四点共圆。',
        'h06': '（1）$B,G,E,H$ 四点共圆。\n（2）$B,D,P,F$ 四点共圆。',
        'h07': "$A,O,P,O'$ 四点共圆。",
        'h08': '（1）按图为 $20^\\circ$；若允许 $P$ 在 $OA$ 内，另有 $60^\\circ$。\n（2）原图的凸五边形中，$\\angle BAC=\\angle DAE$。若允许凹五边形，则结论一般不成立。\n（3）$FG\\parallel BC$。',
        'h09': '当 $K\\ne C$ 时，$C,E,F,K$ 四点共圆。若 $K=C$，则只有三个不同点 $C,E,F$，仍同在外接圆上。',
        'h10': '按原图为 $30^\\circ$。若不采用图中的射线顺序，还可为 $126^\\circ$。',
        'h11': '$C,E,B,D,F$ 同在过 $B,C,D$ 的圆上。',
        'h12': '$BB_1,CC_1,DD_1$ 交于同一点。',
        'w01': '$60^\\circ$。',
        'w02': '$A,B,D,E$ 四点共圆。',
        'w03': '$C,D,E,F$ 四点共圆。',
        'w04': '$O,M,E,C$ 四点共圆。',
        'w05': '$P,Q,R,S$ 共圆或共线。按原题图示的非共线构型，四点共圆。',
        'w06': '$P,Q,R,S$ 共圆或共线。按原题图示的非共线构型，四点共圆。',
        'w07': '$O,H,E,M$ 四点共圆。',
        'w08': '$PB=42\\mathrm{cm}$。',
        'w09': '$6$。',
        'w10': '$2$。',
        'w11': '$E,F,G,H$ 四点共圆。',
        'w12': '$C,D,F,E$ 四点共圆。',
        'w13': '$B,C,R,D$ 四点共圆。',
        'w14': '$K,L,M,N$ 四点共圆。',
        'w15': '$\\angle DMA=\\angle CKB$。',
        'v01': '四点共圆，半径为 $\\frac52$。',
        'v02': '$56^\\circ$。',
        'v03': '$PD=9$，所以 $C$ 在 $P,D$ 之间。',
        'e11': '四点共圆，圆心为 $BC$ 中点。',
        'e12': '半径 $5$，弦长 $CE=5\\sqrt2$。',
        'e13': '（1）分别在以 $AH,BC$ 为直径的圆上，两圆圆心连线垂直于 $DE$。\n（2）$120^\\circ$。',
        'e21': '$AB=10$。',
        'e22': '$PD=6$，弦 $CD$ 被分得更均匀。',
        'e23': '$C,D$ 必须分居 $T$ 两侧。',
        'c01': '两种共圆条件等价。',
        'c02': '$D,E,F$ 共线与 $A,B,C,P$ 共圆等价。',
    }
    verify_answers(data, expected, 'vol6a lec07')
    return "38 题：坐标构型、圆心、交点、点序及有向圆幂均已核对"


if __name__ == "__main__":
    import json
    from pathlib import Path

    source = Path(__file__).resolve().parents[1] / "data/vol6a/lec07.json"
    print(verify_lec07(json.loads(source.read_text())))
