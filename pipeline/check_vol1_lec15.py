"""核对第 15 讲的端点、整数解、极值和原书阅读例。"""
from hashlib import sha256
from itertools import product

import sympy as sp

x, y, z, a, b, c, k, m, n, t = sp.symbols("x y z a b c k m n t", real=True)
Q = sp.Rational


def interval(var, *conditions):
    return sp.reduce_inequalities(conditions, var).as_set()


def edges(left, right, first, second):
    """分别假定第一式给下界或上界，求两端处的参数。"""
    positive = sp.solve((first.subs(x, left), second.subs(x, right)), (m, n))
    negative = sp.solve((first.subs(x, right), second.subs(x, left)), (m, n))
    return positive, negative


def endpoints(expr, var, domain):
    return expr.subs(var, domain.start), expr.subs(var, domain.end)


def math_checks():
    first = sp.solve((x + 8 - 4*x - m).subs(x, 3), m)
    second = sp.solve(m - 2 + 1, m)
    third = sp.solve((Q(1,2) + a - 2*b, 4 - b - 2*a), (a, b))
    yield "h01", first == [-1] and second == [1] and (a+b).subs(third) == Q(5,2)

    ratio = sp.solve(((2*a-b)*x + a - 5*b).subs(x, Q(10,7)), b)[0]
    yield "h02", (sp.simplify(ratio/a) == Q(3,5)
                  and interval(x, -5*x > ratio.subs(a,-5)) == sp.Interval.open(-sp.oo,Q(3,5)))
    m3 = set(sp.solve(m+2-5, m) + sp.solve(2*m+1-5, m))
    yield "h03", {j for j in m3 if max(j+2, 2*j+1) == 5} == {2}

    negative = sp.solve(5*x-a+5-(7*x+3*a+6), x)[0]
    positive = sp.solve((x-2, 2*x-3*y-m),(x,y))[y]
    integers = interval(y, 7*y < 4*y+20, 4*y+20 < 8*y).intersect(sp.S.Integers)
    yield "h04", (
        interval(a, negative < 0) == sp.Interval.open(-Q(1,4), sp.oo),
        interval(m, positive > 0) == sp.Interval.open(-sp.oo, 4),
        set(integers) == {6} and (4*y+20).subs(y, 6) == 44,
    )

    result1 = sp.solve((x+y-m-2, x-y-3*m+4), (x,y))
    result2 = sp.solve((2*x+3*y-3*a-11, 3*x+2*y-7*a+1), (x,y))
    positive_pairs = {(i,j) for i,j in product(range(1,7),range(1,11)) if 5*i+3*j == 31}
    yield "h05", (
        interval(m, (2*x-y).subs(result1) > 0) == sp.Interval.open(1, sp.oo),
        interval(a, (x+y).subs(result2) < 3) == sp.Interval.open(-sp.oo, Q(1,2)),
        {i+j for i,j in positive_pairs} == {7,9},
    )

    ab = sp.solve((2*a-3*x+1,3*b-2*x-16), (a,b))
    yield "h06", interval(x, ab[a]<=4, ab[b]>4) == sp.Interval.Lopen(-2,3)

    y1 = sp.solve(x+2*y-10, y)[0]
    feasible1 = interval(x, x>=0, y1>=0)
    yz = sp.solve((3*y+2*z-3-x,3*y+z-4+3*x),(y,z))
    feasible2 = interval(x, x>=0, yz[y]>=0, yz[z]>=0)
    yield "h07", (
        endpoints(3*x+y1, x, feasible1) == (5,30),
        endpoints((3*x-3*y+4*z).subs(yz), x, feasible2) == (-Q(5,2),Q(67,7)),
    )
    xy8 = sp.solve((2*x-3*y+5,-3*x-7*y-m),(x,y))
    solutions8 = [(i,xy8[x].subs(m,i),xy8[y].subs(m,i)) for i in range(-59,-30)]
    ints8 = [(i,j,l) for i,j,l in solutions8 if j.is_integer and l.is_integer]
    yield "h08", ints8 == [(-50,5,5)] and ints8[0][1]**2 + ints8[0][2] == 30

    yield "h09", (
        sp.solve((2-5*x-4*a+1).subs(x,-1),a) == [2] and
        interval(x, 2*x+1<=(5+x)/2, 2-5*x<4*2-1) == sp.Interval.Lopen(-1,1),
        interval(x,(x+4)/3<x/2+1) == sp.Interval.open(2,sp.oo) and
        sp.solve((x-a).subs(x,3),a) == [3],
    )
    m10 = sp.solve((m*(x-2)-x-1).subs(x,Q(5,3)),m)
    yield "h10", m10 == [-8] and interval(x, m10[0]*(x-2)>x+1) == interval(x,3*x-5<0)

    b11 = sp.solve((a*x+b).subs(x,3),b)[0]
    yield "h11", sp.simplify(-a/b11) == Q(1,3) and interval(x, b11.subs(a,-1)*x-1<0) == sp.Interval.open(-sp.oo,Q(1,3))

    roots = sp.solve((3*x+y-2*k,2*y-x-3),(x,y))
    difference = (x-y).subs(sp.solve((3*x+y-k-1,x+3*y-3),(x,y)))
    yield "h12", (
        set(interval(k, roots[x]<1, roots[y]>1).intersect(sp.S.Integers)) == {0,1,2},
        endpoints(difference,k,sp.Interval.open(2,4)) == (0,1) and sp.diff(difference,k) > 0,
    )
    xy13 = sp.solve((x+y-m-2,4*x+5*y-6*m+3),(x,y))
    b13 = sp.solve(2*a+b+1,b)[0]
    x13 = sp.solve(a-b13-2*x,x)[0]
    yield "h13", (
        interval(m, xy13[x]>=0, xy13[y]>=0) == sp.Interval(Q(11,2),13),
        endpoints(x13,a,interval(a,a<=0,b13<=0)) == (-Q(1,4),Q(1,2)),
    )
    bc = sp.solve((a+b+c-6,2*a-b+c-3),(b,c))
    yield "h14", interval(a, bc[b]>=bc[c],bc[c]>=0)==sp.Interval(Q(3,2),3)

    positive = [(i,j,l) for i,j,l in product(range(1,7),repeat=3)
                if i+j+l<7 and 3*i+2*j-l==4 and 2*i-j+2*l==6]
    yield "h15", positive == [(1,2,3)]

    plus, minus = edges(3,5,m*x+3-n,(m+1)*x+2-2*n)
    yield "w01", plus == {m:1,n:6} and minus[m] >= -1 and interval(x,x+3>6,2*x+2<12)==sp.Interval.open(3,5)

    roots = sp.solve((3*x+y-a,2*x+3*y-2),(x,y))
    yield "w02", interval(a,(x*y).subs(roots)<0) == sp.Union(sp.Interval.open(-sp.oo,Q(2,3)),sp.Interval.open(3,sp.oo))

    ab3 = sp.solve((3*7-a-10,2*7+b-15),(a,b))
    grouped = ((3*(x+y)-a*(x-y)-10).subs(ab3),(2*(x+y)+b*(x-y)-15).subs(ab3))
    difference = (a-b).subs(sp.solve(((3*x-a*y-10).subs(y,-1),(2*x+b*y-15).subs(y,-1)),(a,b)))
    coefficient_matrix = sp.Matrix([[3,-a],[2,b]]).subs(ab3)
    yield "w03", (
        ab3 == {a:11,b:1},
        coefficient_matrix.det() == 25 and coefficient_matrix * sp.Matrix([7,1]) == sp.Matrix([10,15]),
        sp.solve(grouped,(x,y)) == {x:4,y:3},
        interval(x,difference>0) == sp.Interval.open(-sp.oo,5),
    )

    m_values = set(sp.solve(2*m+1-7,m) + sp.solve(7-m-7,m))
    yield "v01", {j for j in m_values if max(2*j+1,7-j)==7} == {0,3}
    xy2 = sp.solve((x+y-3,x-y-k),(x,y))
    yield "v02", interval(k,(x*y).subs(xy2)<0) == sp.Union(sp.Interval.open(-sp.oo,-3),sp.Interval.open(3,sp.oo))
    roots = sp.solve((3*x-2*y-1,2*x+y-m),(x,y))
    yield "v03", {(roots[x].subs(m,i),roots[y].subs(m,i)) for i in range(10,19)
                  if roots[x].subs(m,i).is_integer and roots[y].subs(m,i).is_integer} == {(3,4),(5,7)}
    yz4 = sp.solve((x+y+z-8,y-2*x-1),(y,z))
    yield "v04", endpoints((3*x+y-2*z).subs(yz4),x,interval(x,x>=0,yz4[y]>=0,yz4[z]>=0)) == (-13,Q(38,3))

    b11 = sp.solve(((a-2*b)*x+3*a+b).subs(x,2),b)[0]
    yield "e11", sp.simplify(a/b11)==Q(3,5) and interval(x,b11.subs(a,3)*x<3)==sp.Interval.open(-sp.oo,Q(3,5))
    yield "e12", interval(x,x+1<=2*x-3,2*x-3<=5)==sp.FiniteSet(4)
    plus, minus = edges(1,4,m*x-n,(m+1)*x-10-2*n)
    yield "e13", plus == {m:3,n:3} and minus == {m:-Q(9,7),n:-Q(36,7)}

    sample = (m-1)*(x-a), (m+2)*(x-b)
    yield "c01", (
        all(interval(x,sample[0].subs(s)>0,sample[1].subs(s)<0)==sp.Interval.open(1,4)
            for s in ({m:2,a:1,b:4},{m:-3,a:4,b:1})),
        sample[0].subs(m,1)==sample[1].subs(m,-2)==0,
        interval(x,sample[0].subs({m:0,a:1})>0,sample[1].subs({m:0,b:4})<0)==sp.Interval.open(-sp.oo,1),
    )
    objective = t*x+6-x
    domain = interval(x,x>=0,6-x>=0,6-x<=2*x,x<=5)
    yield "c02", domain==sp.Interval(2,5) and endpoints(objective,x,domain)==(2*t+4,5*t+1) and objective.subs(t,1)==6


def verify(data):
    checks = dict(math_checks())
    assert set(checks) == {question["id"] for question in data["questions"]}, "第 15 讲验算题号缺失或重复"
    fields = ("id", "stem", "answer", "level3_solution")
    review_bytes = "\n".join(question[key] for question in data["questions"] for key in fields).encode("utf-8")
    assert sha256(review_bytes).hexdigest() == REVIEWED_MATH, "第 15 讲题干或解答有改动，请逐题对照校核"
    for question in data["questions"]:
        checks_for_question = checks[question["id"]]
        passed = all(checks_for_question) if isinstance(checks_for_question, tuple) else bool(checks_for_question)
        assert passed, f'{question["id"]} {question["title"]} 数学验算失败'
        print(f'  PASS  {question["id"]}  {question["title"]}')

    plus, minus = edges(2,6,m*x+1-n,(m+1)*x-2*n)
    assert plus[m] == -2 and minus[m] == 0
    assert sp.Matrix([[3,2,1],[2,3,1],[1,2,3]]) * sp.Matrix([Q(37,4),Q(17,4),Q(11,4)]) == sp.Matrix([39,34,26])
    print("  PASS  ext01 拓展示例与《九章算术》引例")


REVIEWED_MATH = "399468d93c428469ae575aa0418c2d3c30395b052047f9785d03328a9d2e0553"
