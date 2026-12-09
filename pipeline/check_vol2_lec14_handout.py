"""由第 2 期第 14 讲讲义题设重算整数解、计数和极值。"""

from itertools import product
from math import gcd, isqrt

import sympy as sp


def coordinates(values):
    return "(" + ",".join(map(str, values)) + ")"


def coordinate_list(rows):
    return ",".join(map(coordinates, rows))


def signed_divisors(n):
    return sorted(sign*d for d in sp.divisors(abs(n)) for sign in (-1, 1))


def expected_answers():
    answers = {}
    a, b, c, x, y, z, k = sp.symbols("a b c x y z k", integer=True)

    # 各取一个基本剩余类，以整步长生成通解，显式核对线性方程组。
    base = [(u, (7-11*u)//15) for u in range(15) if (7-11*u) % 15 == 0]
    assert base == [(2, -1)] and gcd(11, 15) == 1
    bounded = sorted(
        ((u, v) for u in range(90//6+1) for v in range(90//22+1) if 6*u+22*v == 90),
        key=lambda pair: pair[1],
    )
    base = [(u, (25-37*u)//107) for u in range(-54, 53) if (25-37*u) % 107 == 0]
    assert base == [(-8, 3)] and gcd(37, 107) == 1
    (x_in_z, y_in_z), = sp.linsolve((x+2*y+3*z-1, 2*x-y+2*z-3), (x, y))
    canonical_z, = [v for v in range(5) if y_in_z.subs(z, v).is_integer]
    integer_line = [sp.expand(expr.subs(z, canonical_z+5*k)) for expr in (x_in_z, y_in_z, z)]
    assert integer_line == [-7*k, -1-4*k, 1+5*k]
    answers["h01"] = (
        f"（1）$(2+15k,-1-11k)$；（2）${coordinate_list(bounded)}$；"
        r"（3）$(-8+107k,3-37k)$；（4）$(-7k,-1-4k,1+5k)$，其中 $k\in\mathbb Z$。"
    )

    expression = x*y+3*x-5*y-9
    assert expression.subs(x, 5) == 6
    residue = int(expression.subs(x, 5))
    pairs = [(5+d, int(sp.solve(expression.subs(x, 5+d), y)[0]))
             for d in signed_divisors(residue)]
    assert all(expression.subs({x: u, y: v}) == 0 for u, v in pairs)
    answers["h02"] = f"$(x,y)={coordinate_list(pairs)}$。"

    count = sum(
        2015**2+u*u == 2014**2+v*v
        for u in range(1, 2014) for v in [isqrt(2015**2-2014**2+u*u)]
        if u < v < 2015
    )
    answers["h03"] = f"${count}$ 组。"

    left = {(r**3+6*r*r+5*r) % 3 for r in range(-3, 4)}
    right = {(r**3-r+2) % 3 for r in range(-3, 4)}
    assert left.isdisjoint(right)
    answers["h04"] = "没有整数解。"

    complete_turn, straight_angle = 360, 180
    n19 = next(n for n in range(1, complete_turn) if 19*n % complete_turn == 1)
    n17 = next(n for n in range(1, complete_turn) if 17*n % complete_turn == straight_angle+1)
    assert 1 not in {21*n % straight_angle for n in range(straight_angle)}
    answers["h05"] = (
        f"（1）可以，叠放 ${n19}$ 次；（2）可以，叠放 ${n17}$ 次后取反向延长线；"
        f"（3）不能，所得角只能是 ${gcd(21, straight_angle)}^\\circ$ 的整数倍。"
    )

    # 以首日人数和末日人均棵数为未知数；由首项范围与总量直接反解。
    profiles = []
    for people_day_one in range(1, 9948):
        slope = sum(people_day_one + 5*i for i in range(7))
        offset = sum((people_day_one + 5*i)*5*(6-i) for i in range(7))
        trees_per_person_last_day, rem = divmod(9947-offset, slope)
        if rem == 0 and trees_per_person_last_day > 0:
            profiles.append([(people_day_one+5*i, trees_per_person_last_day+5*(6-i)) for i in range(7)])
    (days,) = profiles
    totals = [people*trees for people, trees in days]
    smallest = [days[i][0] for i, total in enumerate(totals) if total == min(totals)]
    assert [i+1 for i, total in enumerate(totals) if total == min(totals)] == [1, 7]
    answers["h06"] = (
        f"（1）最多为第 ${totals.index(max(totals))+1}$ 天的 ${max(totals)}$ 棵；"
        f"（2）第 $1$ 天、第 $7$ 天并列最少，分别有 ${smallest[0]}$ 人、${smallest[1]}$ 人。"
    )

    (m1, n1), (m2, n2) = [(m, 3*m+8) for m in range(1, 14)
                           if 5*(m-1) <= 3*m+8 < 5*m]
    assert 3*14+8 < 5*(14-1)  # 两侧分别按 3、5 递增，后面的 m 也不满足。
    answers["h07"] = f"${m1}$ 只、${n1}$ 颗，或 ${m2}$ 只、${n2}$ 颗。"

    assert all((u*u-3*v*v-17) % 3 for u, v in product(range(3), repeat=2))
    answers["h08"] = "没有整数解。"

    (total,) = {u+v for u, v in product(range(1, isqrt(1997)+1), repeat=2)
                 if u*u+v*v == 1997}
    answers["h09"] = f"${total}$。"

    assert sp.expand(a*(x+b*k)+b*(y-a*k)+c-(a*x+b*y+c)) == 0
    for a_value, b_value in product(range(-6, 7), repeat=2):
        if gcd(a_value, b_value) == 1:
            for u, v in product(range(-12, 13), repeat=2):
                if a_value*u+b_value*v == 0:
                    t = u//b_value if b_value else -v//a_value
                    assert (u, v) == (b_value*t, -a_value*t)
    answers["h10"] = r"全部整数解为 $(x_0+bk,y_0-ak)$，$k\in\mathbb Z$。"

    for value in range(1, 7):
        cube_terms = (v**3 for v in range(1, value**4) if v**3 < value**4)
        squares = {u*u for u in range(1, value**2)}
        if any(value**4-term in squares for term in cube_terms):
            break
    else:
        raise ValueError("未找到正整数解")
    answers["h11"] = f"${value}$。"

    # y 为正时，余项关于 x 的下界会递增；先定位 x 的可行范围。
    feasible = sp.solve_univariate_inequality(3*x*x-2*x-17 < 0, x, relational=False)
    solutions = []
    expression = 3*x*x+7*x*y-2*x-5*y-17
    for u in range(1, int(feasible.sup)+1):
        v, = sp.solve(expression.subs(x, u), y)
        if v.is_Integer and v > 0:
            solutions.append((u, v))
    answers["h12"] = f"$(x,y)={coordinate_list(solutions)}$。"

    (paid_back,) = {
        (original % 100)*100 + original//100-original for original in range(1, 10_000)
        if (original % 100)*100 + original//100-350 == 2*original
    }
    answers["h13"] = f"${paid_back}$ 元。"

    pairs = []
    for u in range(-isqrt(100)-1, isqrt(100)):
        if u == 0 or u == -1 or 100 % (u+1)**2:
            continue
        v, = sp.solve((x+u)+(x-u)+x*u+x/u-100, x)
        assert v.is_Integer
        pairs.append((v, u))
    answers["h14"] = (
        f"（1）${len(pairs)}$ 对；（2）和的最小值为 ${min(u+v for u, v in pairs)}$；"
        f"（3）积的最大值为 ${max(u*v for u, v in pairs)}$。"
    )

    # 用红面计数多项式：t 的指数记录一小块有几个外露的面。
    t = sp.symbols("t")
    single_axis = 2*t+x-2
    general = sp.Poly(sp.expand(single_axis*(2*t+y-2)*(2*t+z-2)), t)
    score = general.nth(0)-general.nth(1)+general.nth(2)
    assert sp.factor(score-8) == (x-4)*(y-4)*(z-4)
    pairs = [(1, d+2, 1985//d+2) for d in sp.divisors(1985) if d*d <= 1985]
    divisors = [d for d in signed_divisors(1985-8) if d >= -2]
    triples = [(u+4, v+4, w+4) for u, v, w in product(divisors, repeat=3)
               if u <= v <= w and u*v*w == 1985-8]
    dimensions = sorted(pairs + triples)
    for m, n, r in dimensions:
        reds = [0]*7
        for indices in product(range(m), range(n), range(r)):
            exposed = sum(int(i == 0)+int(i+1 == length)
                          for i, length in zip(indices, (m, n, r)))
            reds[exposed] += 1
        assert reds[0]+reds[2]-reds[1] == 1985
    answers["h15"] = f"$(m,n,r)={coordinate_list(dimensions)}$。"

    # 假定 p>=q 后另一商只能为 1；代回检验约数候选。
    (total,) = {p+q for q in sp.divisors(3) for p in [2*q-1]
                if p >= q > 1 and (2*p-1) % q == (2*q-1) % p == 0}
    answers["h16"] = f"${total}$。"

    # 先用剩余类核实奇偶限制，再对分解得到的指数条件作小范围复核。
    assert {i for i in (0, 1) if pow(3, i, 4) == 1} == {0}
    assert {i for i in (0, 1) if pow(5, i, 3) == 1} == {0}
    finite = [(u, v, w) for u, v, w in product(range(1, 13), repeat=3)
              if 3**u+4**v == 5**w]
    (only,) = finite
    assert (5-3)*(5+3) == 4**only[1]
    assert [i for i in (0, 1) if pow(4, i, 5) == 4] == [1]
    assert [i for i in (0, 1) if pow(5, i, 8) == 1] == [0]
    answers["h17"] = f"$(x,y,z)={coordinates(only)}$。"
    return answers
