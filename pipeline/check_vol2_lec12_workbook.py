"""由第 2 期第 12 讲练习册条件独立验算原题。"""

from itertools import permutations, product

import sympy as sp


def math(value):
    return "$" + sp.latex(value).replace("- ", "-") + "$"


def expected_answers():
    t, a, b, c, x, y, z = sp.symbols("t a b c x y z", real=True)
    answers = {}

    # 习题 1：直接解原式得到候选根，按标出的不同值、素数与正负条件筛选。
    left = sp.solve((t + 1)**2 + 3*(t + 1) - 3, t)
    right = sp.solve(3*(t + 1) + (t + 1)**2 - 3, t)
    values = set()
    for u, v in product(left, right):
        if u != v:
            assert u < 0 and v < 0
            first_ratio = sp.sqrtdenest(sp.sqrt(sp.simplify(v/u)))
            second_ratio = sp.sqrtdenest(sp.sqrt(sp.simplify(u/v)))
            values.add(sp.simplify(v*first_ratio + u*second_ratio))
    (first,) = values
    equal_case = sp.Rational(2, 1)
    distinct_pairs = [(p, 13-p) for p in sp.primerange(2, 13)
                      if p < 13-p and sp.isprime(13-p)]
    ((p, q),) = distinct_pairs
    assert (p*p - 13*p) == (q*q - 13*q)
    distinct_case = sp.Rational(p, q) + sp.Rational(q, p)
    positive_x2, = [u for u in sp.solve(4 - 2*t - 3*t**2, t) if u > 0]
    positive_y2, = [u for u in sp.solve(t**2 + t - 3, t) if u >= 0]
    third = sp.simplify(4/positive_x2**2 + positive_y2**2)
    answers["w01"] = (
        f"（1）{math(first)}。 （2）{math(equal_case)} 或 {math(distinct_case)}。 （3）{math(third)}。"
    )

    # 固定非零的差 a-b=1；剩余的平移和伸缩在分子、分母相消。
    given = 2014*(a-b) + sp.sqrt(2014)*(b-c) + c-a
    normalized_c, = sp.solve(given.subs({a: 1, b: 0}), c)
    value = sp.expand(normalized_c*(normalized_c-1))
    # 保持纸本题解使用的常数在前的排版。
    answers["w02"] = f"${value.as_coeff_Add()[0]}+{sp.latex(value.as_coeff_Add()[1])}$。"

    given = (c-a)**2 - 4*(a-b)*(b-c)
    assert sp.factor(given) == (a-2*b+c)**2
    target, = sp.solve(given, b)
    assert sp.expand(2*target) == a+c
    answers["w03"] = "$2b=a+c$。"

    # 由 x+y 与 xy 的候选配对反求两根，并按原式直接计算。
    pairs = list(permutations(sp.solve(t**2-17*t+66, t)))
    (s, p), = [(s, p) for s, p in pairs if s**2-4*p >= 0]
    u, v = sp.solve(t**2-s*t+p, t)
    assert sp.simplify(u*v + u + v) == 17
    assert sp.simplify(u**2*v + u*v**2) == 66
    value = sp.simplify(sum(u**(4-j)*v**j for j in range(5)))
    answers["w04"] = f"{math(value)}。"

    # 把 x 看作实二次方程的未知数，判别式决定 z 的取值。
    y_value = 5-x
    equation = z**2 - (x+1)*y_value + 9
    discriminant = sp.discriminant(equation, x)
    possible_z = sp.solve_univariate_inequality(discriminant >= 0, z, relational=False)
    (z_value,) = tuple(possible_z)
    (x_value,) = sp.solve(equation.subs(z, z_value), x)
    total = x_value + 2*y_value.subs(x, x_value) + 3*z_value
    answers["w05"] = f"{math(total)}。"

    # 用配方得到 z 的可行区间，并回代端点。
    y_value = 5-x-z
    polynomial = sp.expand(x*y_value + (x+y_value)*z - 3)
    minimum_square = sp.factor(polynomial.subs(x, (5-z)/2))
    interval = sp.solve_univariate_inequality(minimum_square >= 0, z, relational=False)
    maximum = interval.sup
    assert maximum in interval and polynomial.subs({x: (5-maximum)/2, z: maximum}) == 0
    answers["w06"] = f"{math(maximum)}。"

    first_roots = sp.solve(5*t**2+2001*t+9, t)
    second_roots = sp.solve(9*t**2+2001*t+5, t)
    values = {(sp.simplify(u/v), sp.simplify(u+1/v))
              for u, v in product(first_roots, second_roots) if sp.simplify(u*v) != 1}
    (quotient, total), = values
    answers["w07"] = f"第 1 空 {math(quotient)}；第 2 空 {math(total)}。"

    p_roots = sp.solve(t**2-t-1, t)
    q_roots = sp.solve(1-t-t**2, t)
    total, = {sp.simplify((u*v+1)/v) for u, v in product(p_roots, q_roots)
              if v != 0 and sp.simplify(u*v) != 1}
    answers["w08"] = f"{math(total)}。"

    roots = sp.solve(2*t**2+2*t-1, t)
    zero, distance = sorted({sp.simplify(abs(u-v)) for u, v in product(roots, repeat=2)})
    answers["w09"] = f"{math(zero)} 或 {math(distance)}。"

    equations = [x/sp.Integer(k**3+4**3) + y/sp.Integer(k**3+6**3) - 1
                 for k in (3, 5)]
    solution = sp.solve(equations, (x, y))
    assert all(e.subs(solution) == 0 for e in equations)
    answers["w10"] = f"{math(solution[x] + solution[y])}。"
    return answers
