"""复算第 4 期下册第 5–6 讲，使用向量、精确分数与独立穷举。"""

from cmath import rect
from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations, product
from math import comb, factorial, gcd, perm, pi, radians, sin, sqrt

import sympy as sp

from check_vol3_lec05_06 import angle, area, cross, equal, intersection, verify_answers


def polygon_area(points):
    return abs(sum(cross(a, b) for a, b in zip(points, points[1:] + points[:1]))) / 2


def direction(degrees):
    return rect(1, radians(degrees))


def vertices_from_edges(lengths):
    vertices = [0j]
    for i, length in enumerate(lengths):
        vertices.append(vertices[-1] + length * direction(60 * i))
    equal(vertices[0], vertices[-1])
    return vertices[:-1]


def rectangle_perpendiculars():
    a, b, c, d = 3j, 0j, 4 + 0j, 4 + 3j
    for p in (2 + 5j, -2 - 1j, 8 + 5j):
        q = intersection(b, b + (p - d) * 1j, c, c + (p - a) * 1j)
        equal((p - q).real, 0)


def check_translation_examples():
    # 平移后的四边形、共圆所给的两角、帕普斯面积。
    a, b, c, d, p = 0j, 4 + 0j, 5 + 3j, 1 + 3j, 4 + 2j
    shifted = p + a - b
    equal(abs(shifted - a), abs(p - b))
    equal(abs(shifted - d), abs(p - c))
    equal(abs(shifted - p), abs(a - b))
    equal(abs(a - d), abs(b - c))
    equal(angle(b - a, p - a), angle(b - c, p - c))
    equal(angle(a - b, p - b), angle(a - d, p - d))

    a, b, c, offset = 2 + 3j, 0j, 6 + 0j, 1 + 2j
    leg_left = abs(cross(a - b, offset))
    leg_right = abs(cross(c - a, offset))
    equal(leg_left + leg_right, polygon_area([b, b + offset, c + offset, c]))

    # 严格不等号、单位交叉线段及对称分点的等号。
    for t in (Fraction(1, 20), Fraction(1, 4), Fraction(1, 2), Fraction(7, 8)):
        d, e = b + float(t) * (c - b), c + float(t) * (b - c)
        assert abs(a - b) + abs(a - c) > abs(a - d) + abs(a - e)
        a_cross, b_cross = float(t), float(t) - 1
        c_cross, d_cross = (1 - float(t)) * direction(60), -float(t) * direction(60)
        assert abs(a_cross - c_cross) + abs(b_cross - d_cross) >= 1 - 1e-10

        a_iso, b_iso, c_iso = 3j, -2, 2
        d_iso = a_iso + float(t) * (b_iso - a_iso)
        e_iso = c_iso + float(t) * (a_iso - c_iso)
        assert 2 * abs(d_iso - e_iso) >= abs(b_iso - c_iso)
        assert (abs(2 * abs(d_iso - e_iso) - abs(b_iso - c_iso)) < 1e-9) == (t == Fraction(1, 2))

        # 外延等量的对应题，水平距离相同而高度差非零。
        e_outer = c_iso + (1 - float(t)) * (c_iso - a_iso)
        assert abs(d_iso - e_outer) > abs(b_iso - c_iso)

    for a_side, m_side in ((3, 1), (4, 3), (7, 2)):
        a, b, m, n = complex(0, a_side), a_side + m_side, m_side, complex(0, a_side - m_side)
        p = intersection(a, m, b, n)
        equal(angle(b - p, m - p), 45)
    for e_fraction, f_fraction in ((.2, .2), (.8, .8), (.2, .8)):
        a, b, c, d = 0j, 1, 1 + 1j, 1j
        e, f = e_fraction, f_fraction * 1j
        k = intersection(b, f, d, e)
        angle_b = angle(b - k, c - k)
        angle_d = angle(d - k, c - k)
        assert (abs(abs(b - f) - abs(d - e)) < 1e-8) == (abs(angle_b - angle_d) < 1e-8)

    # 既不中心对称也不等边的等角六边形，验证第 9、11 题。
    a, b, c, d, e, f = vertices_from_edges([2, 6, 3, 4, 4, 5])
    equal(abs(b - c) - abs(e - f), 2)
    equal(abs(d - e) - abs(a - b), 2)
    equal(abs(a - f) - abs(c - d), 2)
    for previous, joint, following in zip([f, a, b, c, d, e], [a, b, c, d, e, f], [b, c, d, e, f, a]):
        equal(angle(previous - joint, following - joint), 120)
    equal(area(a, c, e), area(b, d, f))

    # 双腰外延按图重建，并检查三个指定长度一致。
    a, b, c = 0j, 1, direction(100)
    length = abs(b - c)
    d, e = length, (1 - length) * c
    equal(abs(a - d), abs(c - e))
    equal(abs(d - e), length)
    equal(angle(b - a, c - a), 100)

    # 两三角形相交的六点，逐一直接求出相等线段及勾股关系。
    a, b, c = 0j, 1, direction(60)
    a3, b2 = .1, .8
    b3, c2 = b + .2 * (c - b), b + .9 * (c - b)
    c3, a2 = .95 * c, .25 * c
    equal(abs(a2 - c3), abs(c2 - b3))
    equal(abs(a2 - c3), abs(b2 - a3))
    equal(abs(c2 - c3)**2 + abs(b2 - b3)**2, abs(a2 - a3)**2)
    equal(angle(c2 - c3, b2 - b3), 90)

    points = vertices_from_edges([1, 3, 3, 2, 2, 4])
    equal(sum(abs(a - b) for a, b in zip(points, points[1:] + points[:1])), 15)
    # 在不规则等边六边形上直接以弦角量出三组对角。
    edges = [direction(degrees) for degrees in (10, 64, 148, 190, 244, 328)]
    interior = [angle(-edges[i - 1], edges[i]) for i in range(6)]
    equal(sum(interior[0::2]), sum(interior[1::2]))
    for i in range(3):
        equal(interior[i], interior[i + 3])

    a, m = 0j, direction(105)
    d = 2 * m
    for b in (1, 1.4):
        e = (d + b).real
        delta = angle(e - m, d - m) - 3 * angle(m - e, a - e)
        assert (abs(delta) < 1e-8) == (b == 1)
    rectangle_perpendiculars()


def check_translation_workbook():
    for x, y in product(range(1, 4), range(1, 3)):
        a, b, c, d, m = 3j, 0j, 4, 4 + 3j, complex(x, y)
        equal(abs(a - m)**2 + abs(c - m)**2, abs(b - m)**2 + abs(d - m)**2)

    a, b, c, o = 1 + 1j, 1 - 1j, -2 - .75j, 0j
    d, e = -1j * c, -c
    equal(abs(a - d), abs(b - e))
    equal(area(b, c, e), 2 * area(b, o, c))
    for a, b, c in ((0j, 3, 1 + 2j), (2j, 3 - 1j, 4 + 4j)):
        d = b - 1j * (b - a)
        e = a - 1j * (b - a)
        f = c + 1j * (c - a)
        g = a + 1j * (c - a)
        h = c - 1j * (c - b)
        i = b - 1j * (c - b)
        t = g + h - f
        equal(abs(e - t), abs(d - i))
        equal(area(e, g, t), 3 * area(a, b, c))

    u, v = 1, direction(60)
    for part_a, part_b in product((.1, .3, .5, .8), repeat=2):
        a, b, c, d = part_a * u, part_b * v, -(1 - part_a) * u, -(1 - part_b) * v
        assert abs(a - b) + abs(c - d) >= 1 - 1e-9
        assert (abs(abs(a - b) + abs(c - d) - 1) < 1e-8) == (part_a == part_b)
    rays = [direction(i * 60) for i in range(6)]
    for a, b, c in product((.1, .7, 1.3, 1.9), repeat=3):
        points = [length * ray for length, ray in zip((a, b, c, 2 - a, 2 - b, 2 - c), rays)]
        assert sum(area(0, points[i], points[i + 1]) for i in (0, 2, 4)) < sqrt(3)

    center = (18 + 24j) / 3
    b, d, f = 18 - center, -center, 24j - center
    # 以交替三角形重心为对称中心，直接重建凸六边形。
    points = [-d, b, -f, d, -b, f]
    equal(abs(d - b), 18)
    equal(abs(f - d), 24)
    equal(polygon_area(points), 432)

    vertex_angles = (35, 60, 95, 120)
    for b, c_length, theta in product((2, 4), (2, 5), vertex_angles):
        c = c_length * direction(theta)
        d, e = b + c_length, (b + c_length) * direction(theta)
        midpoint = (b + c) / 2
        assert abs(midpoint) < (abs(b) + abs(c)) / 2
        if theta == 60:
            equal(abs(b - e), 2 * abs(midpoint))
        assert abs(c - b) >= abs(e - d) / 2 - 1e-8

    a, d = 0j, 2
    b, c = 4.8 * direction(-135), d + 6.4 * direction(-45)
    equal(abs((b + c - a - d) / 2), 4)
    equal(pi * (abs(b - a)**2 + abs(c - d)**2) / 8, 8 * pi)
    for a_height, b_width in ((2, 5), (1, 2), (10, 7)):
        a, b = complex(0, a_height), b_width
        d, e = a_height + b_width, complex(0, 2 * a_height + b_width)
        p = intersection(a, d, b, e)
        equal(angle(a - p, e - p), 45)

    # 把所有分点写为同一分母的分数，直接检查共高三角形的面积重数。
    for d, e in combinations((Fraction(i, 60) for i in range(1, 60) if i != 30), 2):
        lengths = [d, e, 1, e - d, 1 - d, 1 - e]
        coincident = sum(comb(count, 2) for count in Counter(lengths).values())
        assert (coincident == 2) == (d + e == 1 and d != Fraction(1, 3))


def check_black_holes():
    def digit_count_step(value):
        even = sum(int(digit) % 2 == 0 for digit in value)
        return f"{even}{len(value) - even}{len(value)}"

    def kaprekar_steps(value):
        for steps in range(8):
            if value == "6174":
                return steps
            digits = sorted(value)
            value = f"{int(''.join(reversed(digits))) - int(''.join(digits)):04d}"
        raise AssertionError(value)

    assert digit_count_step("1234567890") == "5510"
    assert digit_count_step("5510") == "134"
    assert digit_count_step("134") == "123"
    for even, odd in product(range(60), repeat=2):
        if even + odd == 0:
            continue
        value = "0" * even + "1" * odd
        for _ in range(10):
            value = digit_count_step(value)
        assert value == "123"
    assert max(kaprekar_steps(f"{n:04d}") for n in range(10_000) if len(set(f"{n:04d}")) > 1) == 7


def verify_lec05(data):
    check_translation_examples()
    check_translation_workbook()
    check_black_holes()
    assert 3**2 + 6**2 - 4**2 == 29
    equal(abs(5 - 5 * direction(60)), 5)
    assert 10 * 8 == 80 and 84 // 12 == 7
    equal(9 * 14 * sin(radians(150)), 63)
    x, y = sp.symbols("x y", real=True)
    point = sp.solve([9 - 6*y - 3, 16 - 8*x + 8], (x, y))
    assert point == {x: 3, y: 1}
    assert (x**2 + (x - 4)**2 + 2*(y - 3)**2).subs(point) == 18
    a, b, c, d, e, f = vertices_from_edges([3, 5, 4, 4, 4, 5])
    equal(abs(f - e), 4)
    equal(abs(a - f), 5)
    equal(area(a, c, e), 13 * sqrt(3))

    expected = {
        "h01": r"构造$PAP'D$，其中$\overrightarrow{PP'}=\overrightarrow{BA}$。两条对角线分别长$AB,BC$。",
        "h02": r"$\angle7=\angle8$。",
        "h03": r"$S_{BKLC}=S_{ABEF}+S_{ACMN}$。",
        "h04": r"图示内点条件下，$AB+AC>AD+AE$。",
        "h05": r"$AC+BD\ge1$。",
        "h06": r"$45^\circ$。",
        "h07": r"$2DE\ge BC$，当$D,E$分别为两腰的中点时取等号。",
        "h08": r"$BF=DE\iff CK$平分$\angle BKD$。",
        "h09": r"各内角都为$120^\circ$。",
        "h10": r"$PQ\perp AD$。",
        "h11": r"$S_{\triangle ACE}=S_{\triangle BDF}$。",
        "h12": r"$\angle BAC=100^\circ$。",
        "h13": r"$A_1B_1\perp A_1C_1$。",
        "h14": "$15$。",
        "h15": r"$\angle A=\angle D, \angle B=\angle E, \angle C=\angle F$。",
        "h16": r"$\angle EMD=3\angle MEA\iff BC=2AB$。",
        "w01": "$AM^2+CM^2=BM^2+DM^2$。",
        "w02": "阅读填空：$2$。\n" + r"（1）作$\overrightarrow{GT}=\overrightarrow{FH}$，则$\triangle EGT$为所求。" + "\n（2）$3$。",
        "w03": "（1）矩形、等腰梯形。\n（2）锐角所对的两边之和不小于一条对角线的长。",
        "w04": r"$S_{\triangle OAB}+S_{\triangle OCD}+S_{\triangle OEF}<\sqrt3$。",
        "w05": "$DE>BC$。",
        "w06": "$432$平方厘米。",
        "w07": r"$PQ\perp AD$。",
        "w08": r"（1）$AP<\frac12(AB+AC)$。" + "\n" + r"（2）① $BE=2AP$。② $BC\ge\frac12DE$，当$AB=AC$时取等号。",
        "w09": r"$8\pi$。",
        "w10": r"按题设依次截取$BD=AC$及$AE=CD$并连接$AD,BE$，得$\angle APE=45^\circ$。",
        "w11": r"（1）取内部点$B,D,E,C$依次排列，$BD=CE$且$BD\ne BC/3$。$\triangle ABD$与$\triangle AEC$等面积，$\triangle ABE$与$\triangle ADC$等面积。" + "\n（2）$AB+AC>AD+AE$。",
        "v01": r"$\sqrt{29}$。",
        "v02": r"$AC+BD\ge5$。",
        "e11": "$80$。",
        "e12": "$7$。",
        "e13": "$63$。",
        "c01": "$M=(3,1)$，$AM^2+DM^2=18$。",
        "c02": r"$EF=4, FA=5, S_{\triangle ACE}=13\sqrt3$。",
    }
    verify_answers(data, expected, "vol4b/lec05")


def numbered(*parts):
    return "\n".join(f"（{i}）{part}" for i, part in enumerate(parts, 1))


def score_round_robin(team_count, matches, results):
    wins, scores = [0] * team_count, [0] * team_count
    for (a, b), result in zip(matches, results):
        if result == 0:
            scores[a] += 1
            scores[b] += 1
        else:
            winner = a if result == 1 else b
            wins[winner] += 1
            scores[winner] += 2
    champion = max(range(team_count), key=scores.__getitem__)
    if scores.count(scores[champion]) == 1 and wins[champion] == min(wins):
        return wins.count(wins[champion]) == 1
    return None


def check_round_robin():
    minima = {}
    for size in range(2, 6):
        matches = list(combinations(range(size), 2))
        for results in product((-1, 0, 1), repeat=len(matches)):
            outcome = score_round_robin(size, matches, results)
            if outcome is not None:
                minima.setdefault(outcome, size)
    assert minima == {False: 4}
    six = list(combinations(range(6), 2))
    results = [
        1 if (a == 0 and b == 1) or (a > 0 and b - a <= 2) else 0 if a == 0 else -1
        for a, b in six
    ]
    assert score_round_robin(6, six, results) is True
    return 6, minima[False]


def perpendicular_intersections():
    points = [(0, 0), (2, 13), (7, 29), (31, 5), (11, 73)]
    directions = [(x - u, y - v) for (u, v), (x, y) in combinations(points, 2)]
    assert all(a*d != b*c and a*c != -b*d for (a, b), (c, d) in combinations(directions, 2))
    lines = []
    for i, (x, y) in enumerate(points):
        other = [point for j, point in enumerate(points) if j != i]
        for (u, v), (p, q) in combinations(other, 2):
            a, b = p - u, q - v
            lines.append((a, b, a*x + b*y))
    pairs = Counter()
    for (a, b, c), (d, e, f) in combinations(lines, 2):
        determinant = a*e - b*d
        if determinant:
            x, y = Fraction(c*e - b*f, determinant), Fraction(a*f - c*d, determinant)
            pairs[x, y] += 1
    assert Counter(pairs.values()) == {15: 5, 3: 10, 1: 300}
    assert all(pairs.pop(point) == 15 for point in points)
    return len(pairs)


def random_graph_probability():
    edges = list(combinations(range(4), 2))
    connected = 0
    for enabled in product((False, True), repeat=len(edges)):
        reachable = {0}
        for _ in range(3):
            for (a, b), is_edge in zip(edges, enabled):
                if is_edge and (a in reachable or b in reachable):
                    reachable.update((a, b))
        connected += 1 in reachable
    return Fraction(connected, 2 ** len(edges))


def frog_paths(at, remaining):
    if at == 3 or remaining == 0:
        return 1
    return frog_paths((at + 1) % 6, remaining - 1) + frog_paths((at - 1) % 6, remaining - 1)


def counting_handout_answers():
    x = sp.Symbol("x", integer=True)
    equation = sp.prod(2*x - i for i in range(3)) - 100*x*(x - 1)
    roots = [value for value in sp.solve(equation, x) if value >= 2]
    allowed = [k for k in range(2, 9) if perm(8, k) < 6 * perm(8, k - 2)]
    assert len(roots) == len(allowed) == 1
    equation2 = 11*x*(x - 1)*(x - 2)/6 - 12*x*(x + 1)
    roots2 = [value for value in sp.solve(equation2, x) if value >= 3]
    assert len(roots2) == 1

    squads = list(permutations(range(6)))
    shoes = Counter(len(chosen) - len({shoe // 2 for shoe in chosen})
                    for chosen in combinations(range(10), 4))
    connected = random_graph_probability()
    choices = list(combinations(range(1, 21), 5))
    adjacent = sum(any(b - a == 1 for a, b in zip(group, group[1:])) for group in choices)
    hazard = Fraction(adjacent, len(choices))
    strict, tied = check_round_robin()
    crosspoints = perpendicular_intersections()
    multiples = sum("6" in str(n) for n in range(10_002, 100_000, 3))
    # 全奇数选择与独立的偶数选择互相组合，保留页面约定的等价幂式。
    assert 2**50 * (2**50 - 1) == 2**100 - 2**50

    boxes = Counter(4 - len(set(placement)) for placement in product(range(4), repeat=4))
    defective = sum(any(item < 6 for item in selection) for selection in combinations(range(100), 3))
    mixed = sum(selected[0] < 4 <= selected[-1] for selected in combinations(range(7), 4))
    face = sum(any(i < 4 for i in triple) and any(4 <= i < 9 for i in triple)
               for triple in combinations(range(10), 3))
    uses_all = sum(len(set(word)) == 3 for word in product((1, 2, 3), repeat=5))
    eligible = [
        frozenset((first, second))
        for first, second in combinations(product(range(4), repeat=2), 2)
        if first[0] != second[0] and first[1] != second[1]
    ]
    grids = sum(not (a & b) for a, b in product(eligible, repeat=2))
    triangles = sum(0 < base < 2 * side and 2 * side + base <= 10
                    for side, base in product(range(1, 11), repeat=2))
    seats = [(0, i) for i in range(11) if i not in (4, 5, 6)] + [(1, i) for i in range(12)]
    seatings = sum(r != s or abs(i - j) != 1 for (r, i), (s, j) in permutations(seats, 2))
    hops = frog_paths(0, 5)

    return {
        "h01": numbered(f"$x={roots[0]}$。", f"$x={allowed[0]}$。"),
        "h02": numbered(f"${comb(10, 3)},{comb(8, 6)}$。", f"$x={roots2[0]}$。", f"${comb(99,2) + comb(99,3)}$。"),
        "h03": numbered(f"${len(squads)}$种。", f"${sum(row[0] == 0 for row in squads)}$种。",
                         f"${sum(0 in row[1:-1] for row in squads)}$种。"),
        "h04": numbered(f"${sum(shoes.values())}$种。", f"${shoes[0]}$种。",
                         f"恰有一双为${shoes[1]}$种。若指至少一双，为${shoes[1] + shoes[2]}$种。"),
        "h05": f"$\\frac{connected.numerator}{connected.denominator}$。",
        "h06": rf"$\frac{{{hazard.numerator}}}{{{hazard.denominator}}}$。",
        "h07": f"胜场数严格最少时，至少${strict}$队。若允许并列最少，至少${tied}$队。",
        "h08": f"最多${crosspoints}$个。",
        "h09": numbered(f"${multiples}$个。", "$2^{100}-2^{50}$种。"),
        "h10": numbered(f"${sum(boxes.values())}$种。", f"${boxes[1]}$种。", f"${boxes[2]}$种。"),
        "h11": numbered(f"C，${defective}$种。", f"D，${mixed}$种。"),
        "h12": f"${face}$个。",
        "h13": f"${uses_all}$个。",
        "h14": f"${grids}$。",
        "h15": numbered(f"C，${triangles}$种。", f"B，${seatings}$种。"),
        "h16": f"${hops}$。",
    }


def cube_plane_count():
    planes = set()
    for p, q, r in combinations(product(range(2), repeat=3), 3):
        u = tuple(b - a for a, b in zip(p, q))
        v = tuple(b - a for a, b in zip(p, r))
        normal = tuple(u[(i + 1) % 3] * v[(i + 2) % 3] - u[(i + 2) % 3] * v[(i + 1) % 3]
                       for i in range(3))
        value = sum(a*b for a, b in zip(p, normal))
        divisor = gcd(*normal)
        sign = 1 if next(component for component in normal if component) > 0 else -1
        planes.add(tuple(v * sign // divisor for v in (*normal, value)))
    return len(planes)


def minimum_matches(size):
    # 验证均分构造的每一个三队组。用各可能最大度计算普适上界。
    split = size // 2
    plays = {(a, b) for a, b in combinations(range(size), 2) if (a < split) == (b < split)}
    for triple in combinations(range(size), 3):
        assert any(pair in plays for pair in combinations(triple, 2))
    expect = comb(size, 2) - max(degree * (size - degree) for degree in range(size))
    assert len(plays) == expect
    return expect


def score_threshold(allow_tied_third):
    low_scores = [score for score in range(30, 60) for _ in range(3)]
    high_scores = ([80, 80] if allow_tied_third else []) + [
        score for score in range(79, 59, -1) for _ in range(3)
    ]
    podium = [88, 85, 80]
    need = 8250 - sum(podium) - sum(low_scores)
    count = next(i for i in range(len(high_scores) + 1) if sum(high_scores[:i]) >= need)
    excess = sum(high_scores[:count]) - need
    low_scores.remove(excess)
    witness = podium + high_scores[:count] + low_scores
    assert min(witness) == 30 and sum(witness) == 8250
    assert all(value <= 3 for value in Counter(witness).values())
    return sum(score >= 60 for score in witness)


def digit_values(alphabet, length):
    return [int("".join(digits)) for digits in permutations(alphabet, length) if digits[0] != "0"]


def counting_workbook_answers():
    five_values = [
        perm(14, 3) - perm(14, 2), 3 * perm(6, 5) - perm(3, 3),
        comb(12, 3), comb(1000, 998), perm(8, 2) - comb(8, 2),
    ]
    stations = list(permutations(range(14), 2))
    fours = len(digit_values("12345678", 4))
    three_seats = len(list(permutations(range(6), 3)))
    right = sum(row.index(0) > row.index(1) for row in permutations(range(5)))
    parity = sum((a + b) % 2 == 0 for a, b in combinations(range(1, 101), 2))
    three_no_repeat = len(digit_values("012345", 3))
    three_repeat = sum(a != "0" for a, _, _ in product("012345", repeat=3))
    four_range = sum(3000 < n < 5421 for n in digit_values("012345", 4))
    even_ending = sum(n % 2 == 0 for n in digit_values("0123456", 4))
    exponent_values = [perm(7, 3), perm(10, 4), comb(7, 3), comb(50, 48), comb(19, 2) + comb(19, 3)]
    schedules = sum(
        j not in (i, i + 1) and k not in (i, i + 1)
        for i in range(6) for j, k in permutations(range(7), 2)
    )
    quotient = Fraction(2 * perm(8, 5) + 7 * perm(8, 4), perm(8, 8) - perm(9, 5))
    assert all(perm(n + 1, m) - perm(n, m) == m * perm(n, m - 1)
               for n in range(1, 20) for m in range(1, n + 1))
    assert next(n for n in range(10, 100) if comb(n, 2) >= 40 * comb(10, 2)) == 61

    book_pairs = sum(a != b for a, b in combinations([0] * 4 + [1] * 3 + [2] * 2, 2))
    class_choices = len({Fraction(a, b) for a, b in permutations((1, 2, 3, 5, 7, 11), 2)})
    points1 = sum(a + b <= 6 for a, b in product(range(1, 7), repeat=2))
    points2 = len(list(product(range(-6, 7), range(-7, 8))))
    paths = [[1] * 7 for _ in range(5)]
    for row in range(1, 5):
        for col in range(1, 7):
            paths[row][col] = paths[row - 1][col] + paths[row][col - 1]
    rectangles = sum(a < b and c < d for a, b, c, d in product(range(7), range(7), range(5), range(5)))
    ball_choices = {
        count: Counter(sum(ball < 4 for ball in picked) for picked in combinations(range(10), count))
        for count in (4, 5)
    }
    three_divisible = sum(number % 3 == 0 for number in digit_values("01234", 3))
    five_digits = sorted(digit_values("01234", 5))
    odd_five_digits = sum(number % 2 != 0 for number in five_digits)
    parking = list(permutations(range(4)))
    team = sum((0 in chosen) == (1 in chosen) for chosen in combinations(range(10), 4))
    doctors = sum(chosen[0] < 5 <= chosen[-1] for chosen in combinations(range(9), 3))

    return {
        "w01": numbered(*(f"${value}$。" for value in five_values)),
        "w02": f"${len(stations)}$种。",
        "w03": f"${fours}$个。",
        "w04": f"${three_seats}$种。",
        "w05": f"${factorial(9)}$种。",
        "w06": f"${right}$。",
        "w07": f"${comb(6, 2)}$次。",
        "w08": f"${comb(24, 2)}$场。",
        "w09": f"${parity}$种。",
        "w10": numbered(f"${comb(10, 2)}$条。", f"${comb(10, 3)}$个。", f"${comb(10, 4)}$个。"),
        "w11": numbered(f"${three_no_repeat}$。", f"${three_repeat}$。", f"${four_range}$。"),
        "w12": f"C，${cube_plane_count()}$个。",
        "w13": f"${even_ending}$个。",
        "w14": "依次为$" + ",".join(map(str, exponent_values)) + "$。",
        "w15": f"${schedules}$。",
        "w16": numbered(f"${quotient}$。", "$A_{n+1}^m-A_n^m=mA_n^{m-1}$。"),
        "w17": "该委员会成员一定多于$60$。",
        "w18": f"至少${minimum_matches(20)}$场。",
        "w19": f"前三名单列时至少${score_threshold(False)}$人。若允许第三名之后另有80分者，至少${score_threshold(True)}$人。",
        "w20": numbered(f"① ${4 + 3 + 2}$种。② ${4 * 3 * 2}$种。③ ${book_pairs}$种。",
                         f"① ${3**5}$种。② ${5**3}$种。"),
        "w21": f"${class_choices}$。",
        "w22": numbered(f"① ${points1}$个。② ${points2}$个。", f"① ${3**6}$种。② ${6**3}$种。"),
        "w23": f"${len(digit_values('0123456789', 3))}$个。",
        "w24": numbered(f"${rectangles}$个。", f"${paths[-1][-1]}$种。"),
        "w25": numbered(*(f"${sum(count for red, count in ball_choices[i].items() if red >= 2)}$种。" for i in (4, 5))),
        "w26": numbered(f"${len(five_digits)}$个。", f"${three_divisible}$个。", f"${odd_five_digits}$个。",
                         f"42130排第${five_digits.index(42130) + 1}$。第$61$个数是${five_digits[60]}$。"),
        "w27": numbered(f"任意停有${len(parking)}$种。指定车停两端有${sum(p[0] == 0 or p[-1] == 0 for p in parking)}$种。",
                         f"${team}$种。"),
        "w28": f"A，${doctors}$种。",
    }


def interval_choices(n, k, gap, circular=False):
    count = 0
    for selection in combinations(range(n), k):
        distances = [b - a for a, b in zip(selection, selection[1:])]
        if circular:
            distances.append(n - selection[-1] + selection[0])
        count += min(distances) >= gap
    return count


def verify_lec06(data):
    expected = counting_handout_answers()
    expected.update(counting_workbook_answers())
    team = sum(0 in group and 1 in group for group in combinations(range(8), 4))
    multiples = sum((a + b) % 3 == 0 for a, b in combinations(range(1, 13), 2))
    selections = [(a, b, c) for a, b, c in product(range(1, 6), repeat=3) if a + b + c == 8]
    full = sum((a, b, c).count(5) == 1 for a, b, c in selections)
    expected.update({
        "v01": f"${team}$种。",
        "v02": f"${multiples}$种。",
        "e11": f"${interval_choices(10, 3, 2)}$种。",
        "e12": f"${interval_choices(16, 4, 3)}$种。",
        "e13": f"${interval_choices(12, 4, 2, circular=True)}$种。",
        "c01": f"至少${minimum_matches(15)}$场。",
        "c02": f"共有${len(selections)}$种，恰有一盒取满的有${full}$种。",
    })
    verify_answers(data, expected, "vol4b/lec06")


if __name__ == "__main__":
    import json
    from pathlib import Path

    data_dir = Path(__file__).resolve().parents[1] / "data" / "vol4b"
    for lecture, verify in (("lec05", verify_lec05), ("lec06", verify_lec06)):
        with (data_dir / f"{lecture}.json").open(encoding="utf-8") as source:
            verify(json.load(source))
        print(f"vol4b/{lecture} 数学验算通过")
