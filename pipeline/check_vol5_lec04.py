"""独立复算第 5 期第 4 讲的比例、垂足、面积及选做题。"""

from cmath import phase, rect
from fractions import Fraction
from itertools import product
from math import pi, sqrt

import sympy as sp

from check_vol3_lec05_06 import angle, area, cross, equal, intersection, verify_answers


def projection(point, a, b):
    direction = b - a
    return a + direction * ((point - a) / direction).real


def perpendicular(u, v):
    equal((u.conjugate() * v).real, 0)


def polygon_area(vertices):
    return abs(sum(cross(a, b) for a, b in zip(vertices, vertices[1:] + vertices[:1]))) / 2


def same_angles(first, second):
    for i in range(3):
        equal(angle(first[i - 1] - first[i], first[i - 2] - first[i]),
              angle(second[i - 1] - second[i], second[i - 2] - second[i]))


def check_angle_examples():
    # 例 1：在 AP 中点作垂线，直接交两腰并比较实测长度。
    a, b, c = 1 + sqrt(3)*1j, 0j, 2
    for t in (0, 0.12, 0.5, 0.87, 1):
        p = b + t * (c - b)
        center = (a + p) / 2
        normal = center + (p - a) * 1j
        m, n = intersection(a, b, center, normal), intersection(a, c, center, normal)
        equal(abs(b - p) * abs(p - c), abs(b - m) * abs(c - n))

    # 例 2：从已知角与 AF 重建 F、D、E、G，各对相似按顶点对应检查。
    a, m, b = -2*sqrt(2), 0j, 2*sqrt(2)
    first_side, second_side = a + rect(1, -pi/4), b + rect(1, -3*pi/4)
    f = a + rect(3, -pi/4)
    d = intersection(m, f, b, second_side)
    e_ray = m + (d - m) * rect(1, pi/4)
    e = intersection(m, e_ray, a, first_side)
    g = intersection(m, e, b, second_side)
    equal(angle(d - m, e - m), 45)
    same_angles((a, m, f), (b, g, m))
    same_angles((a, m, e), (m, f, e))
    same_angles((b, m, d), (m, g, d))
    equal(abs(f - g), 5/3)

    # 例 3：任取梯形及 M，按已知角反构 N。
    a, b, o = 0j, 8, 3 + 6j
    c, d = o + .4 * (b - o), o + .4 * (a - o)
    for value in (.45, .55, .72):
        m = o + value * (b - o)
        theta = angle(d - a, m - a)
        n = intersection(a, d, b, b + (o - b) * rect(1, theta*pi/180))
        assert 0 <= ((n-a)/(d-a)).real <= 1
        equal(angle(d - m, a - m), angle(c - n, b - n))

    # 例 5：从三个等边三角形的图形位置逐条求交。
    slope = rect(1, pi/3)
    for a_side, b_side, c_side in ((5, 3, 2), (7, 4, 1), (3, 3, 3)):
        a, b, c, d, g = 0j, a_side, a_side*slope, b_side*slope, -c_side
        e = b_side * rect(1, 2*pi/3)
        n = intersection(g, d, a, e)
        point = intersection(b, n, a, c)
        expect = a_side*b_side*c_side/(a_side*b_side + a_side*c_side + b_side*c_side)
        equal(abs(point - a), expect)

    # 例 6：构造平移及旋转后的三角形，以两组边的实际有限交点得到交叠六边形。
    triangle = [rect(5, pi/2 + i*2*pi/3) for i in range(3)]
    for turn, offset in ((17, .19 + .24j), (29, -.33 + .15j), (41, .2 - .25j)):
        other = [offset + point*rect(1, turn*pi/180) for point in triangle]
        vertices = []
        for i, j in product(range(3), repeat=2):
            p, q = triangle[i], triangle[(i + 1) % 3]
            r, s = other[j], other[(j + 1) % 3]
            candidate = intersection(p, q, r, s)
            if 0 < ((candidate-p)/(q-p)).real < 1 and 0 < ((candidate-r)/(s-r)).real < 1:
                vertices.append(candidate)
        assert len(vertices) == 6
        vertices.sort(key=phase)
        edge_squares = [abs(p-q)**2 for p, q in zip(vertices, vertices[1:] + vertices[:1])]
        equal(sum(edge_squares[::2]), sum(edge_squares[1::2]))

    # 例 7：从给出的两个角重建 G，不使用待证的 DG 方向。
    b, c, d = -1, 1, 0j
    for a in (-.3 + 2j, .4 + 3j, .65 + 2j):
        angle_b = angle(c - a, d - a) * pi/180
        angle_c = angle(b - a, d - a) * pi/180
        b_ray, c_ray = b + rect(1, angle_b), c + rect(1, pi - angle_c)
        g = intersection(b, b_ray, c, c_ray)
        e, f = intersection(b, g, a, c), intersection(c, g, a, b)
        assert 0 < ((e-a)/(c-a)).real < 1
        assert 0 < ((f-a)/(b-a)).real < 1
        equal(angle(a - d, c - d), angle(g - d, b - d))


def check_projection_examples():
    # 例 4、练习册习题 2、3：独立求垂足坐标，分别检查两方向。
    for b_length, c_length, height in ((2, 2, 3), (1, 4, 2), (5, 3, 6)):
        a, b, c, d = height*1j, -b_length, c_length, 0j
        e = a * b_length / (b_length + c_length)
        f = projection(d, b, e)
        perpendicular(a - f, c - f)
        e = projection(d, a, c)
        f = e * c_length / (b_length + c_length)
        perpendicular(a - f, e - b)

    # 拓展 3：按图用等边旋转构造顶点，直接测量 H 处角。
    b, c, d, a = 0j, 3, 1, 3 * rect(1, pi/3)
    h = projection(c, a, d)
    equal(angle(b - h, d - h), 60)


def trapezoid_sample(m, n):
    b, c = 0j, 2*m
    a = m + m*(m+n)/(m-n)*1j
    d, e = a + (b-a)*n/m, a + (c-a)*n/m
    o = intersection(b, e, c, d)
    return area(o, d, e), area(b, o, d), polygon_area([b, c, e, d]), area(a, d, e)


def intercept_point(p, q, s, b, c):
    return intersection(p*b, q*c, 0j, (1-s)*b + s*c)


def check_area_examples():
    # 拓展 1：用非矩形平行四边形直接求交点并核对实际面积。
    a, b, c, d = 2 + 5j, 0j, 12, 14 + 5j
    e, f = (a + b)/2, (b + c)/2
    g, h = intersection(a, f, d, e), intersection(a, f, d, b)
    equal(polygon_area([a, b, c, d]), 60)
    equal(polygon_area([e, b, h, g]), 7)

    for m, n in ((3, 1), (5, 2), (7, 6)):
        small, flank, trapezoid, top = trapezoid_sample(m, n)
        equal(small, n**2)
        equal(flank, m*n)
        equal(trapezoid, (m+n)**2)
        equal(top, n**2 * (m+n)/(m-n))

    for p, q in ((.4, .6), (.15, .85), (.5, .5)):
        b, c = 6, 2 + 3j
        m = (b + c)/2
        n = intercept_point(p, q, .5, b, c)
        equal(1/p + 1/q, 2*abs(m)/abs(n))


def check_workbook():
    # 习题 1：依据给定两角对应的相似比构造 E。
    a, b, c = -1, 0j, 1
    for d in (-.6 + .8j, -.3 + .7j, -.8 + .7j):
        alpha = angle(d-a, b-a)
        e = c + rect(1/abs(d-a), pi-alpha*pi/180)
        equal(angle(a-d,b-d), angle(c-b,e-b))
        equal(angle(a-d,b-d), angle(b-d,e-d))

    # 习题 4：直接通过垂足构造两三角形，核对三个对应角。
    for a, b, c in ((4j, -3, 2), (5j, -1, 1), (6j, -3, 7)):
        d = 0j
        e, f = projection(b, a, c), projection(c, a, b)
        m, n = projection(d, b, e), projection(d, c, f)
        same_angles((d, m, n), (a, b, c))

    # 习题 5、6：由角平分线的方向与三角形边直接求交，不使用拟核验的长度公式。
    a, b, c = 1j, 2, 0j
    a_ray = a + (b-a)/abs(b-a) + (c-a)/abs(c-a)
    d = intersection(a, a_ray, b, c)
    equal(abs(a-b) + 2*abs(b-d), 5*abs(a-c))
    for a, b in product((1j, 2j, 7j), (1, 2, 3)):
        ray = b + (a-b)/abs(a-b) + (c-b)/abs(c-b)
        d = intersection(b, ray, a, c)
        e = projection(c, b, d)
        equal(abs(a-b)/abs(a-c), abs(b-d)/(2*abs(c-e)))
        equal(abs(b-c)/abs(a-b), (abs(b-e)**2 - abs(d-e)**2)/abs(b-d)**2)

    # 补充 1：取与 DA 夹角 60° 的射线，直接在 AC 上求交，逐空核对。
    a, b, c, d = rect(1, pi/3), 0j, 1, 1/3
    e = intersection(d, d + (a-d)*rect(1, -pi/3), a, c)
    equal(abs(e-c), 2/9)
    equal(area(a, d, e), 7*sqrt(3)/54)

    for value in (.2, .5, .7, 1):
        a, b, c, e, f = 0j, 1, 1 + 1j, value*1j, value
        g = projection(a, b, e)
        perpendicular(c-g, f-g)

    # 补充 3、4、5：先由实际旋转重建等边三角形或正方形，再比较边角。
    half = rect(1.4, -.28)
    a, a1, c, c1 = sqrt(3)*2j, sqrt(3)*half*1j, 2, half
    perpendicular(a1-a, c1-c)
    b, c, d, e = 3, 3 + 3j, 3j, 1.8 - .6j
    g, f = e*1j, e + e*1j
    equal(abs(d-g)/abs(b-e), 1)
    equal(abs(c-f)/abs(b-e), sqrt(2))
    for c in (2 - 2j, 4 - 1j, .5 - 3j):
        a, b = 2, -2
        e = a + (c-a)*rect(1, pi/3)
        f = b + (c-b)*rect(1, -pi/3)
        o1, o2 = (a + c + e)/3, (b + c + f)/3
        equal(angle(e, o1), angle(f, o2))

    # 补充 6：D、B 用两向量生成，M、N 通过真正的点投影求出。
    for b, d in ((3, -1+2j), (5, -1+3j), (7, -2+5j), (3, -3+4j)):
        a, c = 0j, b + d
        m, n = projection(c, a, d), projection(c, a, b)
        p = intersection(n, m, b, d)
        perpendicular(p - c, a - c)

    a, b, c = 2, 1j, 0j
    d = projection(c, a, b)
    e, f = projection(d, b, c), projection(d, a, c)
    equal(area(b, e, f) / area(a, e, f), 1/16)


def check_extensions_and_challenges():
    b, c = 9, 1 + 5j
    for p, q, s, expected in (
        (1/2, 3/4, .5, 3/5),
        (1/3, 2/3, .5, 4/9),
        (1/2, 1/4, 1/3, 3/8),
        (1/2, 1/3, 1/3, 3/7),
    ):
        foot = intercept_point(p, q, s, b, c)
        equal(abs(foot)/abs((1-s)*b + s*c), expected)
    equal(area(0, b/2, c/3)/area(0, b, c), 1/6)
    equal(abs(3 + 3j), 3*sqrt(2))
    equal(angle(3 + 3j, 1), 45)

    small, flank, trapezoid, top = trapezoid_sample(5, 3)
    scale = 24/flank
    equal(trapezoid*scale + top*scale, 160)
    equal(top*scale, 288/5)
    assert abs(top*scale - 27) > 1

    p, q = sp.symbols("p q", positive=True)
    x, y = sp.symbols("x y")
    # 分别由截距式的交点和行列式面积得出双变量方程。
    midpoint_cut = sp.solve([x-y, x/p+y/q-1], (x, y))[x]
    double_relative_area = sp.det(sp.Matrix([[p, 0], [0, q]]))
    pairs = sp.solve([midpoint_cut-sp.Rational(1, 5), double_relative_area-sp.Rational(3, 16)], (p, q))
    r, s = (15-sp.sqrt(33))/32, (15+sp.sqrt(33))/32
    assert {tuple(map(sp.simplify, pair)) for pair in pairs} == {(r, s), (s, r)}
    for left, right in pairs:
        assert 0 < left < 1 and 0 < right < 1
        a, b, c = 0j, 4, 1 + 5j
        x_point, y_point = float(left)*b, float(right)*c
        n = intersection(x_point, y_point, a, (b+c)/2)
        equal(abs(n-x_point)/abs(n-y_point), float(left/right))


def check_reading():
    rates = [Fraction(4, 5), Fraction(3, 5), Fraction(2, 5)]
    states = {frozenset(range(3)): Fraction(1)}
    for _ in range(2):
        following = {}
        for state, state_probability in states.items():
            if len(state) <= 1:
                following[state] = following.get(state, 0) + state_probability
                continue
            active = sorted(state)
            for outcomes in product((0, 1), repeat=len(active)):
                removed, weight = set(), state_probability
                for player, success in zip(active, outcomes):
                    other = min(state - {player})
                    weight *= rates[player] if success else 1-rates[player]
                    if success:
                        removed.add(other)
                remainder = state - removed
                following[remainder] = following.get(remainder, 0) + weight
        states = following
        assert sum(states.values()) == 1
    retained = [sum(weight for survivors, weight in states.items() if player in survivors) for player in range(3)]
    assert retained == [Fraction(12672, 100000), Fraction(1008, 10000), Fraction(7552, 10000)]


def verify_lec04(data):
    check_angle_examples()
    check_projection_examples()
    check_area_examples()
    check_workbook()
    check_extensions_and_challenges()
    check_reading()
    expected = {
        "h01": r"$BP\cdot PC=BM\cdot CN$。",
        "h02": r"（1）$\triangle AMF\sim\triangle BGM,\ \triangle AME\sim\triangle MFE,\ \triangle BMD\sim\triangle MGD$，证明见解析。" + "\n" + r"（2）$FG=\frac53$。",
        "h03": r"$\angle DMA=\angle CNB$。",
        "h04": r"（1）$AF\perp FC$。" + "\n" + r"（2）$AF\perp BE$。",
        "h05": r"$AL=\frac{abc}{ab+ac+bc}$。",
        "h06": "$a_1^2+a_2^2+a_3^2=b_1^2+b_2^2+b_3^2$。",
        "h07": r"$\angle ADC=\angle GDB$。",
        "h08": "$7$。",
        "h09": r"$S_{BCED}=(m+n)^2$，$S_{\triangle ADE}=\frac{n^2(m+n)}{m-n}$。",
        "h10": r"$\angle BHD=60^\circ$。",
        "h11": r"$\frac{AB}{AP}+\frac{AC}{AQ}=\frac{2AM}{AN}$。",
        "w01": r"$\angle ADB=\angle BDE$。",
        "w02": r"$AF\perp FC$。",
        "w03": r"$AF\perp BE$。",
        "w04": r"$\triangle DMN\sim\triangle ABC$。",
        "w05": "$AB+2BD=5AC$。",
        "w06": r"（1）$\frac{AB}{AC}=\frac{BD}{2CE}$。" + "\n" + r"（2）$\frac{BC}{AB}=\frac{BE^2-DE^2}{BD^2}$。",
        "w07": r"$EC=\frac29$，$S_{\triangle ADE}=\frac{7\sqrt3}{54}$。",
        "w08": r"$CG\perp FG$。",
        "w09": r"$AA_1\perp CC_1$。",
        "w10": r"$BE:CF:DG=1:\sqrt2:1$。",
        "w11": r"$\angle EDO_1=\angle FDO_2$。",
        "w12": r"$PC\perp AC$。",
        "w13": "$1:16$。",
        "v01": r"$BC:DE=2:1$，$S_{\triangle BOD}=18$。",
        "v02": r"$|\mathbf u|=3\sqrt2$，夹角为$45^\circ$。",
        "e11": r"$\frac49$。",
        "e12": r"$\frac38$。",
        "e13": r"$AQ/AC=\frac13$，$S_{\triangle APQ}/S_{\triangle ABC}=\frac16$。",
        "c01": r"三项数据不相容。应改为$S_{\triangle ADE}=\frac{288}{5}$，此时$S_{\triangle ABC}=160$。",
        "c02": r"令$r=(15-\sqrt{33})/32,\ s=(15+\sqrt{33})/32$。$(AP/AB,AQ/AC)$为$(r,s)$或$(s,r)$，相应的$PN:NQ$为$r:s$或$s:r$。",
    }
    verify_answers(data, expected, "vol5/lec04")


if __name__ == "__main__":
    import json
    from pathlib import Path

    path = Path(__file__).resolve().parents[1] / "data" / "vol5" / "lec04.json"
    with path.open(encoding="utf-8") as source:
        verify_lec04(json.load(source))
    print("vol5/lec04 数学验算通过")
