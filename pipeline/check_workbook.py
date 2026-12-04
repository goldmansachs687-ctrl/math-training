"""第 1 期第 1 讲练习册原题。用独立的精确运算核验关键变形与答案。"""
from hashlib import sha256

import sympy as sp

from workbook_advanced import verify as verify_advanced

# 题干与完整解析已逐题对照原图。版本指纹防止文字改变后仍误用旧题的算式。
# 修改题目时重新对照原图、更新下方对应验算，再更新这一行。
REVIEWED = {
    "w01": "e5c83fb362244abf0db6cf2c32c26aa00018931cf167ce2e570c69a50ca515d6",
    "w02": "9884eb58ff0ea48470de35513a714f6900d9e0f92c6d9cb86bcd9c8a834f695d",
    "w03": "1a4e2e6ce39684772e85689c4400979fc587a9ec18ca8ddf4b3ccdd8420a9d9a",
    "w04": "220c22ff5b7d31d70ba681b8f557ab8545f7302780c94986233b99d79b21ed19",
    "w05": "69fc7aa1ba54d027bfccc7236a8cccca5f881d4ff3194f31008bdf363dbc6aa1",
    "w06": "aad46b172ff69a643c679e41929ef3c09514300bafd84b45cc887de96abb67f2",
    "w07": "fc9485bcc0d6fd84edf4bf19605a2b24791b383cae54676930f1263626d8cb0c",
    "w08": "fcd76fa49164560467b5a6774ba7f0243571ba3ada43cb9f9d502331886b7233",
    "w09": "0e10f2eea55914f6ddbb681a45d37ed5b2043ab29c118868ccdc9617643945c3",
    "w10": "faf8ec158b7404f7799152358899b149b129c88dfc2d281f34d59c3710f6face",
    "w11": "132033200632cef1ea9732149c26e469a635c9a899e4c46822a9a72c17493305",
    "w12": "a1cd67d1fd883d48ff6608f04b4a28a18827ac1992689621f03c70c32ab41e65",
    "w13": "01ed28005e8729d4e1f580d45415c78086bfdc826bcfa9d5f4c69d7f7d8e6f47",
}

Q = sp.Rational


def altitude():
    a, b = sp.Integer(200), sp.Integer(-150)
    climb = a - b
    assert climb == (0 - b) + (a - 0) == 350
    return f"D，${climb}$ 米"


def fractions():
    first = Q(7, 6) + Q(-53, 6)
    second = Q(2, 3) - Q(1, 8) - Q(-1, 3) + Q(-3, 8)
    third = -(5 + Q(17, 37)) - (Q("-9.5") + 4 + Q(3, 74)) + Q("7.5")
    assert first == Q(7 - 53, 6) == Q(-23, 3)
    assert second == Q(2 + 1, 3) - Q(1 + 3, 8) == Q(1, 2)
    assert -Q(17, 37) - Q(3, 74) == Q(-37, 74)
    assert third == 8 - Q(1, 2) == Q(15, 2)
    signed_first = "-" + sp.latex(-first)
    return f"（1）${signed_first}$；（2）${sp.latex(second)}$；（3）$7.5$"


def triangular_reciprocals():
    k, j = sp.symbols("k j", positive=True, integer=True)
    denominator = sp.summation(j, (j, 1, k))
    assert sp.simplify(2 * denominator - k * (k + 1)) == 0
    assert sp.simplify(1 / denominator - 2 * (1/k - 1/(k+1))) == 0
    total = sp.summation(1 / denominator, (k, 2, 100))
    assert total == 2 * (Q(1, 2) - Q(1, 101)) == Q(99, 101)
    return f"${sp.latex(total)}$"


def interval_range():
    # b-a 关于两个变量都单调，因此在矩形四个顶点达到上下界。
    a, b = sp.symbols("a b", real=True)
    delta = b - a
    assert delta.diff(b) == 1 and delta.diff(a) == -1
    edges = [delta.subs({a: x, b: y}) for x in [-3, -2] for y in [-1, 0]]
    low, high = min(edges), max(edges)
    assert (low, high) == (1, 3)
    upper_bounds = [high, 1 / low, high ** 2]
    assert all(bound <= 2014 for bound in upper_bounds)
    witness = {a: -2, b: -Q(1, 2015)}
    assert -3 <= witness[a] <= -2 and -1 <= witness[b] < 0
    value = (1/a - 1/b).subs(witness)
    assert value == Q("2014.5") and value > 2014
    return "C"


def product_order():
    a, b, c, x, y, z = sp.symbols("a b c x y z", real=True)
    m, n = a*x + b*y + c*z, a*z + b*y + c*x
    p, q = a*y + b*z + c*x, a*z + b*x + c*y
    factored = [
        (p - n, (a-b)*(y-z)),
        (q - n, (b-c)*(x-y)),
        (m - n, (a-c)*(x-z)),
        (m - p, (a-c)*(x-y) + (b-c)*(y-z)),
        (m - q, (a-b)*(x-y) + (a-c)*(y-z)),
    ]
    ab, bc, xy, yz = sp.symbols("ab bc xy yz", positive=True)
    offsets = {a: c+bc+ab, b: c+bc, x: z+yz+xy, y: z+yz}
    for difference, formula in factored:
        assert sp.expand(difference - formula) == 0
        assert sp.expand(formula.subs(offsets, simultaneous=True)).is_positive
    return "A，$M>P>N$ 且 $M>Q>N$"


def rolling_circle():
    # 从 0 开始依次行进至 1、3、6、7。弯道转过的角由相邻方向矢量独立计算。
    points = [(0,1), (0,0), (2,0), (2,3), (1,3)]
    legs = [sp.Matrix(b) - sp.Matrix(a) for a, b in zip(points, points[1:])]
    distances = [d.norm() for d in legs]
    assert distances == [1, 2, 3, 1]
    angle = sum(distances) / 4 * 2 * sp.pi
    for d, e in zip(legs, legs[1:]):
        cross = d[0]*e[1] - d[1]*e[0]
        turn = sp.atan2(cross, d.dot(e))
        assert turn == sp.pi / 2
        angle += turn
    assert angle == 5 * sp.pi
    assert (sp.cos(angle), sp.sin(angle)) == (-1, 0)
    return "C，向左"


def opposite_meanings():
    # 同一量纲、且方向彼此相反，两个条件缺一不可。
    comparisons = [
        ("体积", "质量", -1, 1),
        ("位移", "位移", sp.Matrix([1, 0]), sp.Matrix([0, 1])),
        ("金额", "金额", sp.Integer(1), sp.Integer(-1)),
        ("身高", "身高", sp.Integer(1), sp.Integer(1)),
    ]
    matches = [label for label, (unit_a, unit_b, a, b) in zip("ABCD", comparisons)
               if unit_a == unit_b and a == -b]
    assert matches == ["C"]
    return matches[0]


def processing_tolerance():
    tolerance = sp.Interval(-Q("0.05"), Q("0.05"))
    bounds = [sp.Integer(20) + tolerance.sup, sp.Integer(20) + tolerance.inf]
    assert bounds == [Q("20.05"), Q("19.95")]
    return "最大 $20.05$ 米，最小 $19.95$ 米"


def classify_numbers():
    repeating = Q(31 - 3, 100 - 10)
    assert repeating == Q(14, 45)
    rows = [0, -Q("1.5"), Q(1, 4), Q("0.62"), -3, repeating, -Q(9, 8)]
    answers = []
    for mark, value in zip("①②③④⑤⑥⑦", rows):
        num = Q(value)
        checks = [
            ("整数", num.is_integer),
            ("分数", not num.is_integer),
            ("正数", num > 0),
            ("负整数", num.is_integer and num < 0),
            ("正分数", not num.is_integer and num > 0),
            ("非负数", num >= 0),
            ("非负整数", num.is_integer and num >= 0),
        ]
        answers.append(mark + "、".join(name for name, contains in checks if contains))
    return "依次勾：" + "；".join(answers) + "。"


def number_line_basics():
    outer = sp.Interval.open(Q("-1.3"), Q("2.6"))
    book_answer = list(outer.intersect(sp.S.Integers))
    assert book_answer == [-1, 0, 1, 2]
    # 未给墨迹边界。在同一外区间里选不同子区间，可能覆盖不同的整点。
    inner = sp.Interval(Q("-0.5"), Q("1.5"))
    assert inner.is_subset(outer) and list(inner.intersect(sp.S.Integers)) == [0, 1]
    x = sp.symbols("x", real=True)
    assert sp.solveset(sp.Abs(x) - 3, x, domain=sp.S.Reals) == sp.FiniteSet(-3, 3)
    left, right = sp.Integer(-3), sp.Integer(1)
    center = left + (right - left) / 2
    end = sp.Integer(0) + 2 - 3
    assert center == -1 and center - left == right - center and [5, 1, -1, -5].index(end) == 2
    return "（1）按书后答案 $-1,0,1,2$（墨迹边界未标明）；（2）$-3,3$；（3）$-1$；（4）C"


def signs_and_reciprocals():
    x = -Q("3.5")
    assert (-7, sp.Abs(-6), 1 / x, -1 / x) == (-7, 6, -Q(2, 7), Q(2, 7))
    assert -sp.Abs(-Q("1.5")) == -Q(3, 2)
    domain = sp.Interval(-3, 3).intersect(sp.S.Integers)
    assert list(domain) == [-3, -2, -1, 0, 1, 2, 3]
    assert list(sp.Interval.open(-5, -2).intersect(sp.S.Integers)) == [-4, -3]
    y = sp.Symbol("y", rational=True)
    assert (y + (-y)).is_zero and -(-1) > 0 and sp.pi > Q("3.14") and 13 + 31 != 0
    a = sp.Symbol("a", negative=True)
    signs = [-(+a), -(-a), -(+(-a)), -(-(-a)), -(+(-(-a)))]
    assert signs == [-a, a, a, -a, -a]
    assert [term.is_positive for term in signs] == [True, False, False, True, True]
    return (r"（1）$-7,6,-\frac27,\frac27$；（2）$-1.5$，$-3,-2,-1,0,1,2,3$，"
            r"$-4,-3$；（3）C；（4）$-a$ 正、$a$ 负、$a$ 负、$-a$ 正、$-a$ 正。")


def mixed_products():
    first = Q("-0.25") * Q("0.5") * -(70 + Q(3, 5)) * 4
    second = (-Q(1, 12) + Q(1, 3) - Q(1, 2)) / -Q(1, 18)
    third = sp.Integer(-2) / -(1 + Q(6, 7)) * Q("0.5") * -(3 + Q(1, 4)) / 7
    fourth = sp.Abs(-3) ** 2 * -Q(1, 3) * (-Q(1, 2)) ** 2 * Q(2, 3) ** 2
    assert [first, second, third, fourth] == [Q(353, 10), Q(9, 2), -Q(1, 4), -Q(1, 3)]
    return r"（1）$\frac{353}{10}$；（2）$\frac92$；（3）$-\frac14$；（4）$-\frac13$。"


def nested_fractions():
    first_num = (-2)**2 * (-1)**2012 - sp.Abs(-12) / (-((-Q(1, 2))**2))
    first_den = sp.Integer(-1) / -Q(4, 5) * (1 + Q(1, 4))
    bracket = (-Q(3, 5))**2 + (-Q(1, 2))**3 / Q("-0.625")
    second_num = 2012 + Q(5, 3) * bracket / -(2 + Q(4, 5))
    second_den = -(-1)**2012 - (Q(1, 2) - Q(7, 6))**4 * (1 + Q(5, 8) - 5)
    assert (first_num, first_den, bracket) == (52, Q(25, 16), Q(14, 25))
    assert (second_num, second_den) == (Q(6035, 3), -Q(1, 3))
    first = first_num / first_den
    second = sp.Abs(second_num / second_den)
    assert first == Q(832, 25) and second == 6035
    return f"（1）${sp.latex(first)}$；（2）${second}$。"


CHECKS = {
    "w01": altitude,
    "w02": fractions,
    "w03": triangular_reciprocals,
    "w04": interval_range,
    "w05": product_order,
    "w06": rolling_circle,
    "w07": opposite_meanings,
    "w08": processing_tolerance,
    "w09": classify_numbers,
    "w10": number_line_basics,
    "w11": signs_and_reciprocals,
    "w12": mixed_products,
    "w13": nested_fractions,
}


def verify(q):
    qid = q["id"]
    if qid not in CHECKS:
        return verify_advanced(q)
    proof_text = q["stem"] + "\n" + q["level3_solution"]
    if sha256(proof_text.encode()).hexdigest() != REVIEWED[qid]:
        raise ValueError(f"{qid} 的题干或解析已变更，需重新对照原图与算式")
    expected = CHECKS[qid]()
    if q["answer"] != expected:
        raise ValueError(f"{qid} 答案与验算不符，验算结果为 {expected}")
    return True
