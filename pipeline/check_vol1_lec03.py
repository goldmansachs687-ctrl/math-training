"""第 3 讲：逐小问核对符号、分段表达式、极值、取等区间及有限构造。"""
from hashlib import sha256
from itertools import combinations, product
from math import comb, prod

import sympy as sp

A = sp.Abs
Q = sp.Rational
x, y, z, a, b, c, d = sp.symbols("x y z a b c d", real=True)
p, q, r = sp.symbols("p q r", positive=True)
u = sp.Symbol("u", nonnegative=True)


def eq(left, right):
    assert sp.simplify(left - right) == 0, (left, right)


def positive_abs(expression):
    """在已代入某段的正参数表示后，精确去绝对值。"""
    def resolve(argument):
        argument = sp.factor(argument)
        if argument.is_nonnegative:
            return argument
        if argument.is_nonpositive:
            return -argument
        numerator, denominator = sp.fraction(sp.cancel(argument))
        # 正参数下，同号的多项式系数能确认整个多项式的符号。
        coefficients = sp.Poly(numerator, p, q, r).coeffs()
        if denominator.is_positive:
            if all(value.is_nonnegative for value in coefficients):
                return argument
            if all(value.is_nonpositive for value in coefficients):
                return -argument
        raise AssertionError(("区间内未确定的符号", argument))

    return expression.replace(A, resolve)


def piecewise(variable, expression, cuts, formulas):
    """对每个开区间作满射代换，另检验所有原分段点。"""
    assert len(cuts) + 1 == len(formulas)
    edges = (None, *cuts, None)
    for left, right, formula in zip(edges, edges[1:], formulas):
        if left is None:
            point = right - p
        elif right is None:
            point = left + p
        else:
            point = left + (right - left) * p / (1 + p)
        analytic = positive_abs(expression.subs(variable, point))
        eq(analytic, sp.sympify(formula).subs(variable, point))
    for cut, previous, following in zip(cuts, formulas, formulas[1:]):
        eq(expression.subs(variable, cut), sp.sympify(previous).subs(variable, cut))
        eq(expression.subs(variable, cut), sp.sympify(following).subs(variable, cut))


def signs(number):
    return product((-1, 1), repeat=number)


def finite_solutions(expression):
    return set(sp.solveset(expression, x, domain=sp.S.Reals))


def sgn(value):
    assert value != 0
    return 1 if value > 0 else -1


def h01():
    assert A(-2) == 2 != -2  # （1）A 的反例。
    assert A(-2) > A(1) and -2 < 1
    assert A(1) > -2 and A(1) < A(-2)
    eq(A(a)**2, (-a)**2)
    assert sp.factor((p+q)**2-p**2).is_positive  # （2）绝对值可用严格递增的平方比较。
    eq(A(a)**2 - A(b)**2, a**2 - b**2)
    assert A(-2)**2 > A(1)**2 and -2 < 1
    assert A(2)**2 > A(1)**2 and 2 > 1
    piecewise(a, A(a) + a, (0,), (0, 2*a))
    bounds = A(x-1) - A(x) + 1
    pieces = (2, 2-2*x, 0)
    piecewise(x, bounds, (0, 1), pieces)
    assert all(value >= 0 for value in (pieces[0], pieces[2]))
    assert sp.factor(2-2*p/(1+p)).is_positive
    assert A(1-1) < A(1) and A(0-1) > A(0)
    assert A(0-1) > A(0)-1


def h02():
    piecewise(x, A(x-2)+x-2, (2,), (0, 2*x-4))
    assert (2*p).is_positive  # （1）右段没有根。
    eq((a-b)**2-(a+b)**2, -4*a*b)
    for assignment in ({a: u, b: 0}, {a: 0, b: u}):
        eq((A(a-b) - a-b).subs(assignment), 0)
    # （3）平方之后恰好得到 ab+|ab|=0，符号表检查含零在内。
    for first, second in product((-p, 0, p), (-q, 0, q)):
        given = (A(a-b)**2-(A(a)+A(b))**2).subs({a: first, b: second})
        eq(given, -2*(first*second + A(first*second)))
        assert (sp.simplify(given) == 0) == (sp.sympify(first*second).is_nonpositive is True)
    answers = {
        A(left+right)
        for left, right in product((-2, 2), (-1, 1))
        if A(left-right) == 1
    }
    assert answers == {3}


def h03():
    m, n, plate = sp.symbols("m n plate", real=True)
    candidates = sp.solve([m+3, n-Q(7,2), 2*plate-1], (m,n,plate))
    assert (plate+2*n+3*m).subs(candidates) == -Q(3,2)
    for term in (A(m+3), A(n-Q(7,2)), 2*A(2*plate-1)):
        assert term.subs(candidates) == 0
    ab = sp.solve([a-4, b+2], (a,b))
    assert (a+b).subs(ab) == 2
    eq((A(a-4)+A(b+2)).subs(ab), 0)


def h04():
    assert {A(-aa)/aa-A(bb)/bb for aa, bb in signs(2)} == {-2, 0, 2}
    assert {aa*bb+bb*cc+cc*aa for aa, bb, cc in signs(3)} == {-1, 3}
    retained = [s for s in signs(3) if prod(s) == -1 and max(s) == 1]
    assert len(retained) == 3
    for aa, bb, cc in retained:
        value = aa+bb+cc+aa*bb+aa*cc+bb*cc
        eq(a*value**3+b*value**2+c*value+1, 1)
        magnitudes = [2 if sign == 1 else -1 for sign in (aa, bb, cc)]
        assert sum(magnitudes) > 0 and prod(magnitudes) < 0


def h05():
    first = {a: -p, b: p+q, c: p+q+r}
    eq((A(a)+A(b)+A(a+b)-A(b-c)).subs(first), (3*b-c).subs(first))
    second = {a: -p-q-r, b: -q, c: r}
    eq((A(a+c)+A(c-b)-A(b+a)).subs(second), 0)
    third = {b: -p-q, a: -q, c: r}
    eq((A(a-b)+A(b-c)-A(a-c)).subs(third), (2*(a-b)).subs(third))


def h06():
    point = 1 + 2*p/(1+p)
    eq(positive_abs((A(1-a)+A(3-a)).subs(a, point)), 2)
    eq((A(A(x)-2*x)/(A(x-3)-A(x))).subs(x,-p), p)
    edges = {a: p+q, b: p+r, c: q+r}
    expression = A(a+b+c)-A(a-b-c)-A(a-b+c)-A(a+b-c)
    eq(expression.subs(edges), 0)
    value = 2+Q(2001,2002)
    assert sum(A(value-k) for k in range(6)) == 9


def h07():
    candidates = finite_solutions(A(x-1)-2) & finite_solutions(A(x)-3)
    assert candidates == {3}
    eq((x**2/3-x*y-4*y).subs({x: 3, y: -3}), 24)


def h08():
    piecewise(x, A(x+5)+A(2*x-3), (-5,Q(3,2)), (-3*x-2, 8-x, 3*x+2))
    piecewise(x, A(x)+A(x-1)+A(x-2), (0,1,2), (3-3*x,3-x,x+1,3*x-3))
    piecewise(x, A(x+3)+A(x-2), (-3,2), (-2*x-1,5,2*x+1))
    assert (-2*(-3-p)-1-5).is_positive and (2*(2+p)+1-5).is_positive
    piecewise(x, A(x-1)-A(x+5), (-5,1), (6,-2*x-4,-6))
    middle = (-2*x-4).subs(x,-5+6*p/(1+p))
    assert sp.factor(middle+6).is_positive and sp.factor(6-middle).is_positive


def h09():
    piecewise(x, A(A(x-1)-2)+A(x+1), (-1,1,3), (-2*x-2,2*x+2,4,2*x-2))


def h10():
    assert -2 < -1 and A(-2) > A(-1)
    assert A(0) == 0 == -sp.S.Zero
    assert -1 != 1 and A(-1) == A(1)
    piecewise(x, A(x)-x, (0,), (-2*x,0))
    assert (-2*(-p)).is_positive
    assert {(aa,bb) for aa,bb in signs(2) if aa*bb < A(aa*bb)} == {(-1,1),(1,-1)}
    assert A(2)>A(1) and 2>1 and A(-2)>A(1) and -2<1
    assert all(aa > -2 and A(aa) < A(-2) for aa in (-1,0,1))
    assert sp.simplify((A(a)-A(b)).subs({a:u+p,b:u})) == p


def h11():
    upper = 3 + 2*1 + 4
    assert upper == 9
    # 每一项离开绝对值上界都会在总和里产生一个正缺口。
    for deficit in (p, 2*p, 3*p):
        assert sp.simplify(upper-(upper-deficit)).is_positive
    solutions = [
        (aa,bb,cc) for aa,bb,cc in product((-3,3),(-1,1),(-4,4))
        if A(aa-2*bb+cc) == 9
    ]
    assert set(solutions) == {(3,-1,4),(-3,1,-4)}
    assert {aa**2*bb**4*cc**6 for aa,bb,cc in solutions} == {36864}


def h12():
    piecewise(a, 2*a+A(4-5*a)+A(1-3*a), (Q(1,3),Q(4,5)), (5-6*a,3,10*a-5))
    assert (5-6*(Q(1,3)-p)-3).is_positive
    assert (10*(Q(4,5)+p)-5-3).is_positive


def h13():
    assert all(target not in {sum(s) for s in signs(n)} for n, target in ((2,1),(3,2),(4,3)))
    witness = (1,1,1,-1)
    assert sum(map(sgn,witness)) + A(Q(sum(witness),prod(witness))) == 4
    assert max(sum(s) for s in signs(4) if prod(s) == -1) == 2
    polynomial = a+b+c+a*b+a*c+b*c+a*b*c
    eq(polynomial + 1, (1+a)*(1+b)*(1+c))
    minimum = min(polynomial.subs(dict(zip((a,b,c),s))) for s in signs(3))
    assert minimum == -1 and minimum**11 == -1


def h14():
    candidates = {
        (aa+bb)**3 for aa,bb in product((-3,3),(-4,4))
        if A(aa-bb) == bb-aa
    }
    assert candidates == {1,343}


def h15():
    root2, twice_root3 = sp.sqrt(2), 2*sp.sqrt(3)
    answer = twice_root3-root2
    expression = A(x+root2)+A(2*x+4*sp.sqrt(3))
    piecewise(x, expression, (-twice_root3,-root2),
              (-3*x-root2-2*twice_root3, x-root2+2*twice_root3, 3*x+root2+2*twice_root3))
    eq(expression.subs(x,-twice_root3), answer)
    assert (answer-2).is_positive and (3-answer).is_positive and sp.floor(answer) == 2


def w01():
    assert {A(A(aa+bb)-A(aa-bb)) for aa,bb in product((-3,3),(-5,5))} == {6}


def w02():
    adjacent = (a+b,b+c,c+d,d+a)
    eq(adjacent[0]-adjacent[1]+adjacent[2], adjacent[3])
    # 全枚举绝对值总和为 2 的相邻和。交替和为零是偶数环的必要条件。
    possibilities = {
        A(values[3]) for values in product(range(-2,3),repeat=4)
        if sum(map(A,values)) == 2 and sum(s*v for s,v in zip((1,-1,1,-1),values)) == 0
    }
    assert possibilities == {0,1}
    for values, result in (((0,1,0,0),0),((1,0,0,0),1)):
        combined = [item.subs(dict(zip((a,b,c,d),values))) for item in adjacent]
        assert sum(map(A,combined)) == 2 and A(combined[-1]) == result


def w03():
    results = {
        aa*bb+bb*cc+cc*aa for aa,bb,cc in signs(3)
        if -1 in (aa,bb,cc) and 1 in (aa,bb,cc)
    }
    assert results == {-1}
    inequalities = (a+b-c,a-b+c,-a+b+c)
    eq(inequalities[0]+inequalities[1], 2*a)
    eq(inequalities[0]+inequalities[2], 2*b)
    eq(inequalities[1]+inequalities[2], 2*c)
    as_positive = {a:p,b:q,c:r}
    eq(((a/A(a))**2010-(b/A(b))**2011+(c/A(c))**2012).subs(as_positive), 1)


def w04():
    corners = list(product((-1,1),repeat=2))
    assert min(A(yy+1)+A(2*yy-xx-4) for xx,yy in corners) == 3
    assert max(2*yy-xx-4 for xx,yy in corners) == -1
    assert min(yy+1 for _,yy in corners) == 0
    assert min(xx-yy+5 for xx,yy in corners) == 3
    assert A(1+1)+A(2*1-(-1)-4) == 3


def positive_product_identity():
    return (1+a)*(1+b)*(1+c)+(1-a)*(1-b)*(1-c)


def w05():
    eq(positive_product_identity(), 2*(1+a*b+b*c+c*a))
    inside = {a:(p-1)/(p+1), b:(q-1)/(q+1), c:(r-1)/(r+1)}
    positive_value = (1+a*b+b*c+c*a).subs(inside)
    assert sp.factor(positive_value).is_positive


def w06():
    piecewise(x, A(A(x-2)-1)-A(x-3)+A(x-2)-A(x-1)+1, (1,2,3), (0,0,0,0))


def v01():
    candidate = sp.solve([x+2,2*y-6],(x,y))
    eq((A(x+2)+3*A(2*y-6)).subs(candidate), 0)
    eq((x**2-y).subs(candidate), 1)


def v02():
    assert {aa-bb for aa,bb in signs(2) if aa*bb<0} == {-2,2}


def v03():
    piecewise(x, A(x-3)-(x-3), (3,), (6-2*x,0))
    piecewise(x, A(2*x-10)-(10-2*x), (5,), (0,4*x-20))
    lower = sp.Interval(3,sp.oo)
    upper = sp.Interval(-sp.oo,5)
    assert lower.intersect(upper) == sp.Interval(3,5)


def v04():
    expression = A(x+2)+A(x-4)
    piecewise(x, expression, (-2,4), (2-2*x,6,2*x-2))
    assert finite_solutions(expression-10) == {-4,6}


def v05():
    expression = A(A(x+1)-3)+A(x-2)
    piecewise(x, expression, (-4,-1,2), (-2*x-2,6,4-2*x,2*x-4))
    assert finite_solutions(expression) == {2}


def v06():
    values = {xx**2+xx for xx in finite_solutions(A(x+2)-3) if A(xx)>2}
    assert values == {20}


def v07():
    assert 2*2+3+3*1 == 10
    choices = {(aa,bb,cc) for aa,bb,cc in product((-2,2),(-3,3),(-1,1))
               if A(2*aa+bb-3*cc) == 10}
    assert choices == {(2,3,-1),(-2,-3,1)}
    assert {prod(values) for values in choices} == {-6,6}


def e11():
    piecewise(x, A(A(x-2)-3), (-1,2,5), (-x-1,x+1,5-x,x-5))


def e12():
    assert finite_solutions(A(A(x+1)-4)-2) == {-7,-3,1,5}


def e13():
    piecewise(x, A(A(x)-2)-A(x-2), (-2,0,2), (-4,2*x,0,0))
    assert (-4)<0 and (-2*p).is_negative


def e21():
    piecewise(x, A(x+4)+A(x-1), (-4,1), (-2*x-3,5,2*x+3))
    assert (-2*(-4-p)-3-5).is_positive and (2*(1+p)+3-5).is_positive


def e22():
    expression = 3*A(x+1)+A(x-5)
    piecewise(x, expression, (-1,5), (2-4*x,2*x+8,4*x-2))
    assert finite_solutions(expression-6) == {-1}
    assert (2-4*(-1-p)-6).is_positive
    assert (2*(-1+p)+8-6).is_positive and (4*(5+p)-2-6).is_positive


def e23():
    expression = A(x+3)+2*A(x)+3*A(x-4)
    piecewise(x, expression, (-3,0,4), (9-6*x,15-4*x,15,6*x-9))
    assert (9-6*(-3-p)-15).is_positive and (15-4*(-p)-15).is_positive
    assert (6*(4+p)-9-15).is_positive


def e31():
    eq(((a/A(a))*(A(b)/b)**3+a*b/A(a*b)).subs({a:-p,b:q}), -2)


def e32():
    assert {sum(values) for values in signs(5) if prod(values)<0} == {-5,-1,3}


def e33():
    admissible = [values for values in signs(8) if sum(values) == 2]
    assert len(admissible) == comb(8,3) == 56
    assert {prod(values) for values in admissible} == {-1}


def c01():
    for count in range(1,6):
        indices = tuple(range(count))
        for values in signs(count):
            total = sum(
                prod(values[i] for i in subset)
                for size in range(1,count+1) for subset in combinations(indices,size)
            )
            assert total + 1 == prod(1+value for value in values)
            assert total == (2**count-1 if -1 not in values else -1)


def c02():
    for n in range(2,6):
        terms = sp.symbols(f"t:{2*n}", integer=True)
        adjacent = [left+right for left,right in zip(terms,terms[1:]+terms[:1])]
        eq(sum(adjacent), 2*sum(terms))
        eq(sum((-1)**i*pair for i,pair in enumerate(adjacent)), 0)
        for bound in range(6):
            for proposed in range(bound+1):
                candidate = (proposed,)+(0,)*(2*n-2)+(bound-proposed,)
                measured = [A(left+right) for left,right in zip(candidate,candidate[1:]+candidate[:1])]
                assert sum(measured) == 2*bound and measured[0] == proposed
        assert all(
            sum(A(left+right) for left,right in zip(values,values[1:]+values[:1])) % 2 == 0
            for values in product((-1,1),repeat=2*n)
        )


def c03():
    # 平移已化为 u=x-c，从半径 r 的两个端点给开区间满射代换。
    difference = A(A(x)-r)-A(x-r)-A(x+r)+A(x)+r
    for point in (-r-p,-r*p/(1+p),r*p/(1+p),r+p):
        eq(positive_abs(difference.subs(x,point)), 0)
    for point in (-r,0,r):
        eq(difference.subs(x,point), 0)
    eq(difference.subs(r,0), 0)
    for center, radius, threshold in ((0,2,1),(-2,2,2),(1,2,3),(3,0,1),(1,0,0),(0,3,0)):
        lower, upper = max(0,radius-threshold), radius+threshold
        predicted = sp.Interval(center-upper,center-lower).union(sp.Interval(center+lower,center+upper))
        computed = sp.reduce_abs_inequality(A(A(x-center)-radius)-threshold, "<=", x).as_set()
        assert computed == predicted, (center,radius,threshold,computed,predicted)


def c04():
    eq(positive_product_identity(), 2*(1+a*b+b*c+c*a))
    for known_positive, known_negative in ((a,b),(b,c),(c,a)):
        eq(positive_product_identity().subs({known_positive:1,known_negative:-1}), 0)
    for values in product((-1,-Q(1,2),0,Q(1,3),1),repeat=3):
        aa,bb,cc = values
        result = aa*bb+bb*cc+cc*aa
        assert result >= -1
        assert (result == -1) == (-1 in values and 1 in values)


def examples():
    nested = A(A(x+2)-1)-3
    piecewise(x, nested, (-3,-2,-1), (-x-6,x,-x-4,x-2))
    assert set(sp.solve(nested,x)) == {-6,2}
    assert all(nested.subs(x,solution) == 0 for solution in (-6,2))
    expression = A(x+2)+2*A(x-3)
    piecewise(x, expression, (-2,3), (4-3*x,8-x,3*x-4))
    assert finite_solutions(expression-5) == {3}
    assert {sum(values) for values in signs(4) if prod(values)<0} == {-2,2}


# 原题逐页核对后固定题干、答案和解析。修改数学内容时应先重新对照原图和验算。
REVIEWED_QUESTIONS = {
    "h01": "8bd83c5d0b9dbb484e71dc21e9f26ad3d9c27945898d38d8fe4a10d67d5fb340",
    "h02": "373850f3894d51eaa851c8310ae8da45c024695c96e10b7b34fc52231ccf0e28",
    "h03": "d91b8ed11ccd12a7b76bdcf3002e7fd2eda3ff8e2f3b62327acefccd4a931359",
    "h04": "51c848284ac920cb233a3f05e6990ea18a6d2836f3b0024e52ae3face76eb5c7",
    "h05": "2c7638fa2bd3a378fe6caaf4079eccc1cef94fb30eeefd7f0c43d5aef504b191",
    "h06": "c12eac9be0a459a5c25005aa698fc82465f11c37a5e7067abca59aca86638b29",
    "h07": "2ba278228ba8b7da521bc25505ed4fc729fadeadacd10a3d6bf8858f6402c840",
    "h08": "c9931f1a54a2ce386cd8bbc4fdfcf615a107721a48864bfe31923954c43bf26b",
    "h09": "f181ba2a0fc4707704c4ad1ca5a9eccd6e72eccf9e2d39319e348a824604f4de",
    "h10": "1367022f5aa4892e50f726cfb279549c3b520479d7d70e3e64b9a84715bffbc2",
    "h11": "b3f1c2b6dceb771b537cfba2ffa6974db9753370b66fb491eec7a0ff598eec86",
    "h12": "3cbfcd941e19fa5beb5d7f842e8266d680dbfaa4f9774542b33c40b5c1ad2048",
    "h13": "51221312932a8e594f409459e16bbf433f6ed542d38fb7824a5f3e3187fd7f89",
    "h14": "7c98f5f2b8c5f66e989c2fdc6349a11305f098a39c9ce61b39d2773d553399f9",
    "h15": "e19773b3f545cf1082b268c14868771e98d64d2e031ecb7587933360863e3d70",
    "w01": "b0d8f75abb89939220d3c4916b4b36cfc8cd649855dd5364843fca72d9e31df7",
    "w02": "914d5118e957f4fa36c7e9c229c7f8115d628256f6ad181395f9aafbea78e21d",
    "w03": "69c9cfcf62437d3da5da7e7985d7be8143e466ce7d500d3a06f656954ec3c739",
    "w04": "05cb6c28df0d1cbf9d07468373cc150c49a945488d0b092578a8c097e86803ed",
    "w05": "9af85417a980942205cf5d7dce97bc4c80fe1f4d16786d040452312ced75f160",
    "w06": "64e19e95061822df323b5c56f6bbb9c05ae6c7849def424abb39b0957695d42f",
    "v01": "adc80fe352c25ff789950e3be2e9016f17954c7c6930aa0e75339d5cbe0d44ca",
    "v02": "d958b6cdd096ffb5ad9dc4e094cf3a48996982815db818a23fbe20cdbf7f2cc8",
    "v03": "1ca9aea155dbcd22edde38d9d7a7f6f68accaa055d6083ac7f918f39d0ef31c5",
    "v04": "b402c1e12fa63883d8d964b2618c5a865719aefa70d8ce7562a738ff7437e8df",
    "v05": "34d22d80bf3948b24f3fce57eb95e9d60a57de75469fd89bb59578a30b329144",
    "v06": "8c526b68cc5f5fb0aa1c92b0e674ce2b813fe315bd3fafd5987b799d2ae5522d",
    "v07": "bf84a13389f5068937074718706bff7573b8e0c294ffb3e926ecf0aac21af539",
    "e11": "c869005baa91726e02d775993020fba33c939a89899a448919d19f777272b987",
    "e12": "22e271cce8345eedf984836fcc1e209f02dd7e9cdc8e2e5cc588acca13c1ac25",
    "e13": "44a769549188c0d4cccfdc9026c7384cddf36854670cb0fdcf6adb394e4054e0",
    "e21": "0510673ef3b058def2f9a3c4c998b19f9dac64c27e7a3b59a87f7d80b80111d4",
    "e22": "75f4fab584473415cf9402b463af12113d46627fd675b7d719450734d17b17da",
    "e23": "a4981672bd605fffb871183aed62525f8ba9cf5c0503e70bc802ee5ff7553071",
    "e31": "213e94829fa6602625ba9c53179c35641748d4583a8c629607d85411c11a7129",
    "e32": "ccac6b123613a3d5f7ed85697b7cbc6c8baffac3770b7f0649f1fc30363c9177",
    "e33": "8b91d57a2b665c46308d6c48c0669af7f5f37301cbea8f6789459ccf715c4b9a",
    "c01": "b5b8fcc1dea185571ef12e25eddd5b47f7e04682b96c219a28bfa8a8e0e42d42",
    "c02": "d91164f7abb01dcbda4e131d098db97b1b6dde3597e537f45935013e7ddd8dc1",
    "c03": "f29e1be359f595a116812b9048cf7c4ec1a5b0bb23b73ce9596e9f69f3f81eab",
    "c04": "5d1ec68874918be19476a1ced3f97ca02edf19ebaeb6e99f6622bca34ad7c513",
}

REVIEWED_EXTENSIONS = {
    "ext01": "c81b2d45cdade23a4cee8b0e36a25a3403222035c44cab6b575b9f40bc3a1d08",
    "ext02": "1c88d4e4163c16ea9de53a99409d413529077f613a9a58d0c17cb9b398e8c741",
    "ext03": "def6a5f869477dca935634ee1c286b76181f5c700b01cebcf588343cd4255332",
}


def check_fingerprint(item, fields, expected):
    content = "\n".join(item[field] for field in fields)
    if sha256(content.encode()).hexdigest() != expected:
        raise ValueError(f'{item["id"]} 已校对的数学内容变化，需重新核对')


def verify(data):
    if not __debug__:
        raise RuntimeError("请使用普通 Python 模式，以执行数学断言")
    questions = data["questions"]
    assert len(questions) == len(REVIEWED_QUESTIONS)
    assert {entry["id"] for entry in questions} == REVIEWED_QUESTIONS.keys()
    chapter_extensions = data["extensions"]
    assert {item["id"] for item in chapter_extensions} == REVIEWED_EXTENSIONS.keys()
    for question in questions:
        qid = question["id"]
        try:
            globals()[qid]()
            check_fingerprint(question, ("stem", "answer", "level3_solution"), REVIEWED_QUESTIONS[qid])
        except Exception as error:
            raise ValueError(f'{qid} {question["title"]} 验算失败：{error!r}') from error
        print(f'  PASS  {qid}  {question["title"]}')
    examples()
    for extension in chapter_extensions:
        check_fingerprint(extension, ("derivation", "example"), REVIEWED_EXTENSIONS[extension["id"]])
    print("  PASS  ext01–ext03 拓展示例与推导")
