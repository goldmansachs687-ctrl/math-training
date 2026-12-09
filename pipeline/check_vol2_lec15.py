"""用精确有理数、取整区间、质因数和有界枚举验算第 2 期第 15 讲。"""

from fractions import Fraction
from itertools import product
from math import ceil, factorial, floor, gcd, isqrt

import sympy as sp


Q = sp.Rational


def linear_floor_solutions(domain, coefficients, slope, intercept):
    """在有界区间的每个取整跳点处分段，并与一次等式相交。"""
    lower, upper = domain.inf, domain.sup
    cuts = {lower, upper}
    for coefficient in coefficients:
        cuts.update(Q(j, coefficient) for j in range(ceil(coefficient*lower), floor(coefficient*upper)+1))
    ordered = sorted(cuts)
    pieces = []
    for left, right in zip(ordered, ordered[1:]):
        total = sum(floor(c*left) for c in coefficients)
        if slope:
            root = Q(total-intercept, slope)
            if left <= root < right and root in domain:
                pieces.append(sp.FiniteSet(root))
        elif total == intercept:
            pieces.append(sp.Interval.Ropen(left, right) & domain)
    if upper in domain and sum(floor(c*upper) for c in coefficients) == slope*upper+intercept:
        pieces.append(sp.FiniteSet(upper))
    return sp.Union(*pieces)


def verify_handout():
    answers = {}
    assert (floor(2), 2-floor(2)) == (2,0)
    assert (floor(Q(32,10)), Q(32,10)-floor(Q(32,10))) == (3,Q(1,5))
    neg = Q(-23,10)
    assert (floor(neg), ceil(neg), neg-floor(neg)) == (-3,-2,Q(7,10))
    assert floor(sp.pi) == 3 and ceil(sp.pi) == 4
    answers["h01"] = r"（1）$2$；（2）$0$；（3）$3$；（4）$0.2$；（5）$-3$；（6）$-2$；（7）$0.7$；（8）$\pi-3$；（9）$4$。"
    answers["h02"] = f"${sum(map(isqrt, range(1,101)))}$。"
    count = sum(n//2+n//3+n//6==n for n in range(1,100))
    answers["h03"] = f"${count}$ 个。"

    x = sp.symbols("x", real=True)
    assert sp.reduce_inequalities([11*x>=11,11*x<12], x).as_set() == sp.Interval.Ropen(1,Q(12,11))
    first = linear_floor_solutions(sp.Interval.Ropen(Q(31,7),Q(33,7)), (1,1), -5, 31)
    assert first == sp.FiniteSet(Q(23,5))
    second = set()
    for m in range(-1,4):
        second.update(sp.solveset(x*x-2*m-3, x, domain=sp.Interval.Ropen(m,m+1)))
    assert second == {-1,sp.sqrt(7),3}
    answers["h04"] = r"（1）$x\in[1,12/11)$；（2）$x=23/5$；（3）$x=-1,\sqrt7,3$。"

    assert linear_floor_solutions(sp.Interval.Lopen(Q(1,2),Q(7,6)), (2,3), 8, -Q(7,2)) == sp.FiniteSet(Q(13,16),Q(17,16))
    assert linear_floor_solutions(sp.Interval.Ropen(19,Q(97,5)), (2,3), 0, 95) == sp.Interval.Ropen(19,Q(58,3))
    answers["h05"] = r"（1）$x=13/16,17/16$；（2）$19\le x<58/3$。"

    solutions = []
    for a,b,c in product(range(2013,2015),range(-4,-1),range(1,4)):
        u,v,w = sp.symbols("u v w", real=True)
        fractional = sp.solve((a+u+v-2014, b+w+Q(12,5), c+w+u-Q(23,10)),(u,v,w))
        if all(0<=value<1 for value in fractional.values()):
            solutions.append((a+fractional[u],b+fractional[v],c+fractional[w]))
    assert solutions == [(Q(20137,10),Q(-27,10),Q(8,5))]
    answers["h06"] = f"${sum(solutions[0]).evalf(5)}$。"

    digits = str(factorial(120))
    zeros = len(digits)-len(digits.rstrip("0"))
    assert sp.factorint(factorial(30)) == {2:26,3:14,5:7,7:4,11:2,13:2,17:1,19:1,23:1,29:1}
    answers["h07"] = rf"（1）${zeros}$ 个；（2）$30!=2^{{26}}3^{{14}}5^7 7^4 11^2 13^2\cdot17\cdot19\cdot23\cdot29$。"

    first_count = len({2009//k for k in range(1,101)})
    second_count = len({k*k//2012 for k in range(1,2013)})
    answers["h08"] = f"（1）${first_count}$ 个；（2）${second_count}$ 个。"
    answers["h09"] = f"${sum(23*k//101 for k in range(1,101))}$。"

    n = sp.Symbol("n", real=True)
    gap = n*(n+1)/(4*n-2)-(n+1)/4
    assert sp.cancel(gap-(n+1)/(8*n-4)) == 0
    assert sp.reduce_inequalities([n>2,gap>=Q(1,4)], n) == sp.false
    assert all(floor(Q(k*(k+1),4*k-2))==(k+1)//4 for k in range(3,101))
    answers["h10"] = "等式成立。"

    for denominator in range(2,16):
        for point in range(-2*denominator,2*denominator):
            for offset in (Q(0),Q(1,2)):
                value = (point+offset)/denominator
                assert sum(floor(value+Q(k,denominator)) for k in range(denominator)) == floor(denominator*value)
    answers["h11"] = "（1）等式成立；（2）等式成立。"

    first = set()
    for m in range(2,11):
        roots = sp.solveset(m*x+(m+x)-2*x-10, x, domain=sp.Interval.Ropen(0,1))
        first.update(m+t for t in roots)
    assert first == {Q(34,5),Q(15,2),Q(58,7),Q(73,8),10}
    second = [i for i in range(-11,1) if i//2+i//3==i]
    assert second == [-7,-5,-4,-3,-2,0]
    answers["h12"] = "（1）$x=34/5,15/2,58/7,73/8,10$；（2）$x=-7,-5,-4,-3,-2,0$。"

    answers["h13"] = f"${sum(k**3//100 for k in range(1,101))}$。"
    assert 3**200 < 10**100+3
    answers["h14"] = f"${(10**20000//(10**100+3))%10}$。"
    return answers


def verify_workbook():
    answers = {}
    m,n = sp.symbols("m n", real=True)
    assert sp.expand(Q(2,3)*m - n).subs(n, sp.solve(-2*m+3*n+6-16,n)[0]) == -Q(10,3)
    answers["w01"] = f"${floor(-Q(10,3))}$。"

    assert {floor(9+u-v-w) for u,v,w in product((Q(0),Q(1,4),Q(3,4)),repeat=3)} == {7,8,9}
    answers["w02"] = "$7,8,9$。"

    x = sp.symbols("x", real=True)
    first = linear_floor_solutions(sp.Interval.Lopen(-Q(10,3),-Q(8,3)), (1,1), 5, 8)
    assert first == sp.FiniteSet(-Q(16,5),-Q(14,5))
    second = {v for n in range(-2,2) for v in sp.solveset(2*x-11*(x-n)+5,x,domain=sp.Interval.Ropen(n,n+1))}
    assert second == {-Q(17,9),-Q(2,3),Q(5,9),Q(16,9)}
    answers["w03"] = "（1）$x=-16/5,-14/5$；（2）$x=-17/9,-2/3,5/9,16/9$。"

    standard = [Q(k,30) for k in range(1,30)]
    printed = standard.copy()
    printed[1] = Q(2,3)

    def level_set(offsets):
        cuts = sorted({Q(0),Q(1)} | {1-value for value in offsets})
        return sp.Union(*(sp.Interval.Ropen(a,b) for a,b in zip(cuts,cuts[1:])
                          if sum(floor(a+value) for value in offsets)==18))

    assert level_set(printed) == sp.Interval.Ropen(Q(17,30),Q(3,5))
    assert level_set(standard) == sp.Interval.Ropen(Q(3,5),Q(19,30))
    assert floor(Q(17,30)*10)==5 and floor(Q(3,5)*10)==6
    answers["w04"] = "按原印第二项与本讲取整定义，填 $5$；若将第二项订正为 $[a+2/30]$，填 $6$。"

    value = factorial(2010)
    zeros = 0
    while value % 10 == 0:
        zeros += 1
        value //= 10
    answers["w05"] = f"${zeros}$ 个。"
    answers["w06"] = f"${sum(305*n//503 for n in range(503))}$。"
    answers["w07"] = f"${sum((n+1)//(n-1) for n in range(2,101))}$。"

    term = 1
    for k in range(2,2011):
        term += 1-4*((k-1)//4-(k-2)//4)
    answers["w08"] = f"${term}$。"

    for number in range(1,201):
        assert sum((number+2**k)//2**(k+1) for k in range(number.bit_length()+1)) == number
    for remainder in range(32):
        assert floor(Q(remainder+16,32)) == (remainder//16)
    answers["w09"] = "$n$。"

    a,b,c = sp.symbols("a b c", real=True)
    solution = sp.solve((a+b+Q(9,10),a+c-Q(1,5),b+c-Q(13,10)),(a,b,c))
    assert solution == {a:-1,b:Q(1,10),c:Q(6,5)}
    x_val = floor(solution[a])+solution[b]-floor(solution[b])
    y_val = floor(solution[b])+solution[c]-floor(solution[c])
    z_val = floor(solution[c])+solution[a]-floor(solution[a])
    assert (x_val,y_val,z_val) == (-Q(9,10),Q(1,5),1)
    answers["w10"] = "$(x,y,z)=(-0.9,0.2,1)$。"

    first = sp.solveset(2*x*(x-1)-3, x, domain=sp.Interval.open(1,2))
    assert first == sp.FiniteSet((1+sp.sqrt(7))/2)
    assert sp.solveset(2*x*x,x,domain=sp.Interval.open(0,1)) == sp.EmptySet
    assert sp.reduce_inequalities([x>=0,x<1,2*x*x>=2*(3-2*x)], x) == sp.false
    answers["w11"] = r"$x=(1+\sqrt7)/2$。"

    values = set()
    indices = []
    for k in range(1,2016):
        values.add((2014+k)//k)
        if len(values)==69:
            indices.append(k)
    assert indices == list(range(96,101)) and (2014+2015)//2015 == 1
    answers["w12"] = f"最小值 ${indices[0]}$，最大值 ${indices[-1]}$。"

    assert 44**2 < 2008 < 45**2
    assert 45**2 < 2008+44 < 2008+46 < 46**2
    answers["w13"] = "$45$。"

    for a_int,b_int in product(range(1,51),repeat=2):
        q,r = divmod(a_int,b_int)
        assert q == floor(Fraction(a_int,b_int))
        assert q <= Fraction(a_int,b_int) <= q+1-Fraction(1,b_int)
        assert (Fraction(a_int,b_int) == q+1-Fraction(1,b_int)) == (r==b_int-1)
    answers["w14"] = "商为 $[a/b]$，且所给双边不等式成立。"
    return answers


def verify_new_questions():
    answers = {}
    point = -Q(17,4)
    assert (floor(point), point-floor(point), ceil(point)) == (-5,Q(3,4),-4)
    answers["v01"] = "（1）$-5$；（2）$0.75$；（3）$-4$。"
    assert linear_floor_solutions(sp.Interval.Ropen(2,Q(12,5)), (2,3),0,10) == sp.Interval.Ropen(2,Q(7,3))
    answers["v02"] = r"$2\le x<7/3$。"

    x = sp.symbols("x", real=True)
    assert sp.reduce_inequalities([1-2*x>=3,1-2*x<4], x).as_set() == sp.Interval.Lopen(-Q(3,2),-1)
    answers["e11"] = r"$-3/2<x\le-1$。"
    for x_value in (Q(k,16) for k in range(16)):
        assert (floor(4*x_value)-floor(2*x_value)==1) == (Q(1,4)<=x_value<Q(3,4))
    answers["e12"] = r"$1/4\le x<3/4$。"
    roots = sp.solveset((x-1)**2+1-Q(5,4),x,domain=sp.Interval.Ropen(1,2))
    assert roots == sp.FiniteSet(Q(3,2))
    answers["e13"] = "$x=3/2$。"
    answers["e21"] = f"${sum(7*k//17 for k in range(1,17))}$。"
    answers["e22"] = f"${sum(8*k//12 for k in range(1,12))}$。"
    answers["e23"] = f"${sum(18*k%24 for k in range(1,24))}$。"

    for a,b in product(range(1,11),repeat=2):
        for x_value in (Q(j, a*b) for j in range(-a*b,a*b+1)):
            assert (floor(a*x_value)+floor(b*x_value)==(a+b)*x_value) == ((gcd(a,b)*x_value).q==1)
    answers["c01"] = r"$x=k/\gcd(a,b)$，其中 $k\in\mathbb Z$。"
    for number in range(1,101):
        fac = factorial(number)
        valuation = (fac & -fac).bit_length()-1
        assert valuation == number-number.bit_count()
    answers["c02"] = "质因数 $2$ 的指数为 $n-s_2(n)$。"

    assert sp.reduce_inequalities([-3*x+2>=4,-3*x+2<5],x).as_set() == sp.Interval.Lopen(-1,-Q(2,3))
    assert sum(4*k//6 for k in range(1,6)) == 8
    return answers


def verify(data):
    expected = verify_handout() | verify_workbook() | verify_new_questions()
    actual = {question["id"]: question["answer"] for question in data["questions"]}
    assert actual.keys() == expected.keys(), f"第 15 讲题号有差异：{actual.keys() ^ expected.keys()}"
    for question_id, answer in expected.items():
        assert actual[question_id] == answer, f"{question_id}：发布答案与独立验算不符"
    assert {item["id"] for item in data["extensions"]} == {"ext01", "ext02"}
    print(f"第 2 期第 15 讲：{len(expected)} 题通过取整区间、枚举、质因数与拓展示例验算。")
