"""按原方程、整数范围、带余除法及有界枚举验算第 2 期第 14 讲。"""

from itertools import product
from math import factorial, gcd

import sympy as sp

from check_vol2_lec14_handout import expected_answers as handout_answers


def verify_workbook():
    answers = {}
    k = sp.symbols("k", integer=True)
    x, y, z = sp.symbols("x y z", integer=True)

    # 两个原方程和一个方程组。互质与齐次解方向给出参数没有漏项。
    assert gcd(72, 157) == gcd(103, 90) == gcd(5, 4) == 1
    for x_value, y_value, a, b, c in (
        (24 + 157*k, -11 - 72*k, 72, 157, 1),
        (35 + 90*k, 40 + 103*k, 103, -90, 5),
    ):
        assert sp.expand(a*x_value + b*y_value - c) == 0
        assert (sp.diff(x_value, k), sp.diff(y_value, k)) == (abs(b), -a if b > 0 else a)
    sol = {x: 1 + 4*k, y: -5*k, z: 1 - 3*k}
    assert sp.expand((3*x + 3*y - z).subs(sol)) == 2
    assert sp.expand((4*x + 5*y - 3*z).subs(sol)) == 1
    assert sp.resultant(3*x + 3*y - z - 2, 4*x + 5*y - 3*z - 1, z) == 5*x + 4*y - 5
    answers["w01"] = r"（1）$(24+157k,-11-72k)$；（2）$(35+90k,40+103k)$；（3）$(1+4k,-5k,1-3k)$，其中 $k\in\mathbb Z$。"

    n = 2014
    assert (n-1)**2 < n*(n+1)
    reciprocal_pairs = [(n+d, n+n*(n+1)//d) for d in sp.divisors(n*(n+1))]
    assert len(reciprocal_pairs) == 64
    assert all(1/sp.Integer(a) + 1/sp.Integer(b) + 1/sp.Integer(a*b) == sp.Rational(1, n)
               for a, b in reciprocal_pairs)
    assert sp.expand((4*y*y-2)*x*x - 3*y*y + 1) == 4*x*x*y*y + 1 - 2*x*x - 3*y*y
    assert sp.reduce_inequalities([y >= 1, (4*y*y-2) <= (3*y*y-1)], y).as_set() == sp.FiniteSet(1)
    assert sp.solve((4*y*y-2)*x*x - 3*y*y + 1, x)[-1].subs(y, 1) == 1
    pos = [(a, b, c) for c in sp.divisors(23) for a in range(1, 23//c)
           for b in [23//c-a] if a*b+b*c == 63 and a*c+b*c == 23]
    assert set(pos) == {(20, 3, 1), (2, 21, 1)}
    answers["w02"] = r"（1）$64$ 组；（2）$2$；（3）$(20,3,1),(2,21,1)$。"

    target_hits = [(a,b,c) for a,b,c in product(range(1, 11), repeat=3)
                   if a+b+c == 10 and 9*a+5*b+2*c == 61]
    assert target_hits == [(5, 2, 3)]
    answers["w03"] = "$5$ 次。"

    rooms = [(a,b,c) for a,b,c in product(range(21), repeat=3)
             if a+b+c == 20 and 3*a+2*b+c == 50]
    assert rooms == [(a, 30-2*a, a-10) for a in range(10, 16)]
    assert min((60*a+60*b+50*c, (a,b,c)) for a,b,c in rooms) == (1150, (15,0,5))
    answers["w04"] = r"（1）所有方案为 $(a,b,c)=(a,30-2a,a-10)$，$a=10,11,12,13,14,15$；（2）最省方案为三人间 $15$ 间、二人间 $0$ 间、单人间 $5$ 间，每天 $1150$ 元。"

    assert 7 not in {(2*a*a-5*b*b) % 8 for a,b in product(range(8), repeat=2)}
    answers["w05"] = "无整数解。"

    assert [-7 % 4, 7 % 4] == [1, 3]
    assert {pow(5, j, 3) for j in (1,3,5)} == {(-7) % 3}
    assert (-7)%16 not in {pow(5, j, 16) for j in (1,3)}
    assert pow(5, 4, 16) == 1 and pow(12, 2, 16) == 0 and abs(12-5) == 7
    answers["w06"] = "$(x,y)=(1,1)$。"

    reverse = [num for num in range(10, 100) if 4*(10*(num % 10) + num//10) == 7*num]
    assert reverse == [12,24,36,48]
    answers["w07"] = "$12,24,36,48$。"

    four_digits = []
    for num in range(1000, 10000):
        a,b,c,d = map(int, str(num))
        if a**3+b**3+c**3+d**3+1 == 10*c+d:
            four_digits.append(num)
    assert four_digits == [1112,1130,1131,2010,2011]
    answers["w08"] = "$1112,1130,1131,2010,2011$。"

    square_difference = [(a,b) for a,b in product(range(1, 36), repeat=2) if a*a-b*b == 35]
    assert square_difference == [(6,1),(18,17)]
    answers["w09"] = "$(18,17),(6,1)$。"

    feasible = [(a,b,c) for a,b,c in product(range(11), repeat=3) if a+b+c == 10 and a+2*b+3*c == 21]
    assert max(feasible) == (4,1,5)
    answers["w10"] = "$4$ 个。"

    terms = [range(j) for j in range(2, 7)]
    valid_digits = [digits for digits in product(*terms)
                    if sum(d*(6*5*4*3*2//factorial(i)) for i,d in enumerate(digits, 2)) == 620]
    assert valid_digits == [(1,2,0,3,2)]
    assert sum(d*d for d in valid_digits[0]) == 18
    answers["w11"] = "$18$。"
    return answers


def verify_new_questions():
    answers = {}
    assert [(x,y) for x,y in product(range(13),range(6)) if 8*x+18*y==100] == [(8,2)]
    answers["v01"] = "$(x,y)=(8,2)$。"
    assert 3 not in {r*r%7 for r in range(7)}
    answers["v02"] = "无整数解。"

    assert 12 % gcd(21,35) != 0
    answers["e11"] = "无整数解。"
    assert [(x,y) for x,y in product(range(1,13),range(1,19)) if 13*x+9*y==167] == [(8,7)]
    answers["e12"] = "$(x,y)=(8,7)$。"
    assert len([(a,b,c) for a,b,c in product(range(1,21),repeat=3)
                if a+b+c==20 and 2*a+5*b+8*c==85]) == 7
    answers["e13"] = "$7$ 组。"

    assert not [(d, 1//d) for d in sp.divisors(1, generator=True) if 1//d >= 5]
    answers["e21"] = "无正整数解。"
    assert 50 % 4 not in {(x*x-y*y)%4 for x,y in product(range(4),repeat=2)}
    answers["e22"] = "无整数解。"
    positive_pairs = [(x,y) for x,y in product(range(1,226),repeat=2) if x*x-y*y==225]
    assert min((x+y,x,y) for x,y in positive_pairs) == (25,17,8)
    answers["e23"] = "$25$。"

    m = sp.symbols("m", integer=True)
    for n, x_val, y_val in ((2*m+1, m+1, m), (4*m, m+1, m-1)):
        assert sp.expand(x_val**2-y_val**2-n) == 0
    residues = {(x*x-y*y)%4 for x,y in product(range(4),repeat=2)}
    assert residues == {0,1,3}
    assert all(any(x*x-y*y == n for x,y in product(range(n+1), repeat=2)) == (n%4 in residues)
               for n in range(1,31))
    answers["c01"] = r"恰为奇数或 $4$ 的倍数。奇数取 $((N+1)/2,(N-1)/2)$；$N=4m$ 时取 $(m+1,m-1)$。"
    feasible = {5*a+8*b for a,b in product(range(10),repeat=2)}
    assert 27 not in feasible and set(range(28,33)) <= feasible
    answers["c02"] = "$27$ 元。"

    # 两个拓展示例及百钱买百鸡原文。
    assert [(x,y) for x,y in product(range(6),range(3)) if 8*x+14*y==40] == [(5,0)]
    assert {(x,y) for x,y in product(range(1,34),repeat=2) if x*x-y*y==33} == {(17,16),(7,4)}
    chickens = [(a,b,100-a-b) for a in range(21) for b in range(34)
                if 100-a-b>=0 and 15*a+9*b+(100-a-b)==300]
    assert chickens == [(0,25,75),(4,18,78),(8,11,81),(12,4,84)]
    return answers


def verify(data):
    expected = handout_answers() | verify_workbook() | verify_new_questions()
    actual = {question["id"]: question["answer"] for question in data["questions"]}
    assert actual.keys() == expected.keys(), f"第 14 讲题号有差异：{actual.keys() ^ expected.keys()}"
    for question_id, answer in expected.items():
        assert actual[question_id] == answer, f"{question_id}：发布答案与独立验算不符"
    assert {item["id"] for item in data["extensions"]} == {"ext01", "ext02"}
    print(f"第 2 期第 14 讲：{len(expected)} 题通过整数范围、枚举、恒等式与拓展示例验算。")
