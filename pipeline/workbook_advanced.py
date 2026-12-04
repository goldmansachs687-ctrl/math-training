"""练习册思维拓展新增的十二道小题，含原页裁切坐标和独立数学验算。"""
from hashlib import sha256

import sympy as sp

# 坐标取自 1531 × 1878 的 180 DPI 原页。每个框保留原小问号。
REGIONS = {
    "w14": [(15, (207, 175, 572, 248))],
    "w15": [(15, (207, 514, 559, 567))],
    "w16": [(15, (207, 829, 733, 908))],
    "w17": [(15, (207, 1210, 1165, 1295))],
    "w18": [(16, (207, 450, 766, 508))],
    "w19": [(16, (207, 849, 495, 905))],
    "w20": [(16, (207, 1287, 861, 1343))],
    "w21": [(17, (207, 64, 780, 120))],
    "w22": [(17, (207, 495, 788, 550))],
    "w23": [(17, (207, 1120, 1010, 1418))],
    "w24": [(18, (207, 298, 1075, 356))],
    "w25": [(18, (157, 1034, 1375, 1644))],
}

n, k = sp.symbols("n k", positive=True, integer=True)
a = sp.Symbol("a", real=True)


def equal(left, right):
    assert sp.simplify(left - right) == 0


def finite_sum(term, end, start=1):
    return sp.summation(term, (k, start, end))


def geometric_thirds():
    r = sp.Rational(1, 3)
    total = finite_sum(r**k, n, start=0)
    equal((1-r)*total, 1-r**(n+1))
    equal(total, (3**(n+1)-1)/(2*3**n))
    return r"$\frac{3^{n+1}-1}{2\cdot3^n}$"


def geometric_letters():
    # 检查初值与递推恒等式，对全部正整项数都成立；由题设 a!=1 可除。
    value = (1-a**(n+1))/(1-a)
    equal(value.subs(n, 0), 1)
    equal(value-value.subs(n, n-1), a**n)
    for ratio in (0, -1, sp.Rational(-2, 3), 2):
        equal(sum(sp.sympify(ratio)**j for j in range(8)), value.subs({a:ratio, n:7}))
    return r"$\frac{1-a^{n+1}}{1-a}$"


def triple_reciprocals():
    term = 1/(k*(k+1)*(k+2))
    pair = 1/(k*(k+1))
    equal((pair-pair.subs(k, k+1))/2, term)
    total = finite_sum(term, 98)
    equal(total, sp.Rational(4949, 19800))
    return "$" + sp.latex(total) + "$"


def triangular_difference():
    triangular = k*(k+1)/2
    before = triangular.subs(k,k-1)
    term = k/(before*triangular)
    equal(term, 1/before-1/triangular)
    value = 1-finite_sum(term, 100, start=2)
    equal(value, sp.Rational(1,5050))
    return r"$\frac1{5050}$"


def product_of_three():
    term = k*(k+1)*(k+2)
    primitive = term*(k+3)/4
    equal(primitive-primitive.subs(k,k-1), term)
    equal(finite_sum(term,n), primitive.subs(k,n))
    return r"$\frac{n(n+1)(n+2)(n+3)}4$"


def square_sum():
    equal((k+1)**3-k**3, 3*k**2+3*k+1)
    equal(finite_sum(k**2,n), n*(n+1)*(2*n+1)/6)
    return r"$\frac{n(n+1)(2n+1)}6$"


def layered_sum():
    j = sp.Symbol("j", positive=True, integer=True)
    triangular = sp.summation(j, (j,1,k))
    equal(triangular, k*(k+1)/2)
    equal(finite_sum(triangular,n), n*(n+1)*(n+2)/6)
    return r"$\frac{n(n+1)(n+2)}6$"


def mirrored_products():
    term = k*(n+1-k)
    equal(term, (n+1)*k-k**2)
    equal(finite_sum(term,n), n*(n+1)*(n+2)/6)
    return r"$\frac{n(n+1)(n+2)}6$"


def factorial_sum():
    equal(sp.expand_func(sp.factorial(k+1))-sp.factorial(k), k*sp.factorial(k))
    total = finite_sum(k*sp.factorial(k),2012)
    equal(total, sp.factorial(2013)-1)
    return r"$2013!-1$"


def numberline_fractions():
    a, b, u = sp.symbols("a b u", positive=True)
    x, y = (a-b)/(a+b), (a-u)/(a+u)
    equal(y-x, 2*a*(b-u)/((a+u)*(a+b)))
    ab, bu = sp.symbols("ab bu", positive=True)
    # a = u+bu+ab、b = u+bu 遍历 a>b>u>0，覆盖题设给出的全部区间。
    ordered = [x, y, sp.Integer(1), 1/y, 1/x]
    for low, high in zip(ordered, ordered[1:]):
        diff = (high-low).subs({a:u+bu+ab,b:u+bu}, simultaneous=True)
        assert sp.factor(diff).is_positive
    # 选项依原印刷：C 的首尾相同，其他三项也与严格次序冲突。
    ranks = {expr:rank for rank,expr in enumerate(ordered)}
    options = [(x, 1/x, y), (1/x, x, 1/y), (x, y, x), (1/y, 1/x, x)]
    assert not any(ranks[i] < ranks[j] < ranks[k] for i,j,k in options)
    return "按原书印出的选项，A、B、C、D 均不成立。"


def fixed_product():
    a, b = sp.symbols("a b",positive=True)
    equal((111+a)*(111-b)-12345, 111*(a-b)-a*b-24)
    assert ((24+a*b)/111).is_positive
    return "$a>b$"


def spiral_directions():
    # 从题图的 A=(0,0) 起逐格沿方形螺旋行走，正 x 朝东、正 y 朝北。
    # 直接模拟平移和外角转动，与解析的三角数定位法独立核对。
    point = sp.Matrix([0,0])
    heading = sp.Matrix([1,0])
    north_turn = sp.Matrix([[0,-1],[1,0]])
    pointer = sp.Matrix([1,0])
    distance = 0
    origin_at = None
    at_b = at_target = None
    for length in range(1, 65):
        for _ in range(length):
            point += heading
            pointer = north_turn*pointer
            distance += 1
            if length == 5 and point == sp.Matrix([2,-2]):
                origin_at = distance
            if length == 9 and point == sp.Matrix([1,-4]):
                at_b = tuple(pointer)
            if origin_at is not None and distance-origin_at == 2009:
                at_target = tuple(pointer)
        heading = north_turn*heading
        pointer = north_turn*pointer
    assert origin_at == 14 and at_b == (0,1) and at_target == (-1,0)
    return "$B$ 点朝北，$2009$ 处朝西。"


CHECKS = {
    "w14": geometric_thirds, "w15": geometric_letters, "w16": triple_reciprocals,
    "w17": triangular_difference, "w18": product_of_three, "w19": square_sum,
    "w20": layered_sum, "w21": mirrored_products, "w22": factorial_sum,
    "w23": numberline_fractions, "w24": fixed_product, "w25": spiral_directions,
}

# 已与图像/验算逐项比对的题干和解析。文字更改后需重核并更新。
REVIEWED = {
    "w14": "1422a7ff7624c1b03d9c4c6a4fa8260faffe657a2878c30706994b786d02e584",
    "w15": "abc780d9602668d06b1874f885b2ae543f61a0f6b80b5e08ccc721a53d0e7abc",
    "w16": "20c31cf798446afc6a8a300f540fc090eabf71d27684cf6283cf417ae1f1dcb0",
    "w17": "d5fda3faf470b4342ec11edf92bf8935c44a74cda9be93dbbf003a48761862d0",
    "w18": "d54effe541c4e50979d52ce6ef594643f211e29e3e4d8a0498de2a68dab488c6",
    "w19": "66faaec60c0f7646775efa05456fa5ceba2e826705f8c1ba63d73e91a55eba1d",
    "w20": "b198a3c9763ba4c7554c052446079e87682831b46221518d684e805022420b49",
    "w21": "e0436b74dd3d1e52126418af2c1095b4dd38bc5b9ead5f643e73ab0e17b704a8",
    "w22": "b609dc17be5498f851e1e15c353ad21ef22a72f023fbe4b8585cc15134f420ed",
    "w23": "5536ff2e2785e54c1d7ea076bcce9d116002fe160552dc27891de4578e16e0c6",
    "w24": "f2c15ead8aa89ed8facefb5555f2cab5c0cc947f4dbf7a0ba6b186be12cf2b39",
    "w25": "72f225a2c8b3358b5b47922cf4e2cb71fcc898171bf3684640cdcac29f4af03f",
}


def verify(q):
    qid = q["id"]
    signature = sha256((q["stem"] + "\n" + q["level3_solution"]).encode()).hexdigest()
    if signature != REVIEWED[qid]:
        raise ValueError(f"{qid} 题干或解析有变，请核对原图及证明")
    if CHECKS[qid]() != q["answer"]:
        raise ValueError(f"{qid} 答案与独立验算不符")
    return True
