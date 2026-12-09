"""第 2 期第 5 讲练习册复习、补充题的独立验算。"""

from hashlib import sha256

import sympy as sp


def verify_workbook_extra(questions):
    a, b, c, m, x, y, z = sp.symbols('a b c m x y z', real=True)
    u, v, w = sp.symbols('u v w', real=True)
    Q = sp.Rational

    q1 = (2*a-10)/(9-6*a+a*a)/(a*a-25)*(3*a*a+15*a)/(5-a)
    excluded = set().union(*(sp.solveset(factor, a, domain=sp.S.Reals)
                             for factor in (9-6*a+a*a, a*a-25, 5-a)))
    assert excluded == {-5, 3, 5}
    assert sp.cancel(q1 - 6*a/((a-3)**2*(5-a))) == 0

    q2 = (x*x-4*x+4)/((x-2)*(x+1))-(x-1)/(x+2)
    condition = x*x+3*x-8
    assert all(condition.subs(x, value) != 0 for value in (2, -1, -2))
    numerator, denominator = sp.fraction(sp.cancel(q2))
    assert sp.rem(10*numerator+3*denominator, condition, x) == 0
    assert sp.gcd(denominator, condition) == 1

    q3 = sum((p*p-q*r)/((p+q)*(p+r)) for p, q, r in ((a,b,c),(b,c,a),(c,a,b)))
    assert sp.cancel(q3) == 0

    fractions = ((3*x*x-7*x+2)/((x-1)*(x+1)), (2*x-1)/((x-1)*(x-2)), (3*x+4)/(x*x-x-2))
    first, second, third = [sp.apart(expression, x) for expression in fractions]
    A = sp.limit((x-1)*(first-3), x, 1)
    B = sp.limit((x+1)*(first-3), x, -1)
    assert 4*A-2*B == 8
    assert second == -1/(x-1)+3/(x-2)
    assert third == Q(10,3)/(x-2)-Q(1,3)/(x+1)

    roots_3 = sp.solve(x*x-3*x+1, x)
    assert len(roots_3) == 2 and all(root != 0 for root in roots_3)
    q5_1 = (x**3+x**-3+7)/(x**4+x**-4+3)
    assert all(sp.simplify(q5_1.subs(x, root)) == Q(1,2) for root in roots_3)
    roots_13 = sp.solve(x*x-13*x+1, x)
    assert len(roots_13) == 2 and all(root != 0 for root in roots_13)
    assert {sp.simplify((x**4+x**-4).subs(x, root)) for root in roots_13} == {27887}
    condition_3 = x*x-(m+1)*x+1
    target_denominator = x**6-m**3*x**3+1
    assert sp.rem(target_denominator-(3*m*m-2)*x**3, condition_3, x) == 0
    real_cases = sp.solve_univariate_inequality(sp.discriminant(condition_3, x) >= 0, m, relational=False)
    assert real_cases == sp.Union(sp.Interval(-sp.oo, -3), sp.Interval(1, sp.oo))
    assert all(not real_cases.contains(root) for root in sp.solve(3*m*m-2, m))
    assert condition_3.subs({m:1, x:1}) == condition_3.subs({m:-3, x:-1}) == 0

    numerator_6 = (x-a)*(y-a)+(y-a)*(z-a)+(z-a)*(x-a)
    denominator_6 = (x-a)**2+(y-a)**2+(z-a)**2
    assert sp.expand((2*numerator_6+denominator_6).subs(z, 3*a-x-y)) == 0
    assert denominator_6.subs({x:a, y:a, z:a}) == 0
    assert (numerator_6/denominator_6).subs({x:a+1, y:a-1, z:a}) == -Q(1,2)

    q7 = (a/(a**3+a*a*b+a*b*b+b**3)+b/(a**3-a*a*b+a*b*b-b**3)
          +1/(a*a-b*b)-1/(a*a+b*b)-(a*a+3*b*b)/(a**4-b**4))
    assert sp.cancel(q7) == 0
    assert sp.expand((a*a-b*b)*(a*a+b*b)) == a**4-b**4

    p = a*a-a*b+b*b
    dividend = 1/p-(b-a)/(a**3-b**3)
    divisor_n = a**4-a*a*b*b-2*b**4
    divisor_d = a**6-b**6-(a**4+a*a*b*b+b**4)
    assert sp.expand(divisor_d-(a*a-b*b-1)*(a**4+a*a*b*b+b**4)) == 0
    assert sp.expand(divisor_n-(a*a+b*b)*(a*a-2*b*b)) == 0
    assert sp.expand(p-((a-b/2)**2+Q(3,4)*b*b)) == 0
    assert sp.cancel(dividend/(divisor_n/divisor_d)-2*(a*a-b*b-1)/(a*a-2*b*b)) == 0
    for excluded_case, factor in (({a:1,b:1},a**3-b**3),({a:1,b:0},divisor_d),
                                  ({a:sp.sqrt(2),b:1},divisor_n)):
        assert factor.subs(excluded_case) == 0

    q9 = (m**4-16)/(m**4+4*m*m+16)/((m*m+4)/(m**3-8))*(m*m-2*m+4)/(m*m-4*m+4)/(m+2)
    excluded_9 = set().union(*(sp.solveset(factor, m, domain=sp.S.Reals)
                               for factor in (m**4+4*m*m+16, m*m+4, m**3-8, m*m-4*m+4, m+2)))
    assert excluded_9 == {-2, 2} and sp.cancel(q9) == 1

    solution, = sp.linsolve((u+v-1, v+w-Q(1,2), w+u-Q(1,3)), (u,v,w))
    recovered = tuple(1/value for value in solution)
    x_value, y_value, z_value = recovered
    assert all(left+right != 0 for left,right in ((x_value,y_value),(y_value,z_value),(z_value,x_value)))
    assert [expression.subs(dict(zip((x,y,z), recovered))) for expression in
            (x*y/(x+y), y*z/(y+z), z*x/(z+x))] == [1,2,3]
    assert sum(recovered) == -Q(276,35)

    for qid, fingerprint in REVIEWED.items():
        question = questions[qid]
        checked = '\n'.join(question[field] for field in ('stem', 'answer', 'level3_solution'))
        assert sha256(checked.encode()).hexdigest() == fingerprint, f'{qid} 须重新对照原图及独立验算'


# 原图对读后，将已核对的原式、边界和逐问答案与上面的独立计算一起锁定。
REVIEWED = {
    'w10': 'a4609c9e59ad1bc8ab46ed39b776fd452987d2cac43b84b3d5c26ae8adcc5a61',
    'w11': 'd8aadee717ef7f688c08102f911d23990613a3c571a00776865c49048d1dd547',
    'w12': '0a2c3132fd250121b1d014d198da2a0f0e9fe115bd10477c5879e7fc1757310d',
    'w13': 'fc0e1444dbbbc205c3a660fcbb2cb331c08f2881c23f0b242344f268c5997568',
    'w14': '2e385d5b91960209b7042a1c128f3e2fd414db49c53a65d71089e0b6c1783a35',
    'w15': 'f83766661a71d00d58827ca270ce50fe6cad7c542003a2179416ed2f721a6cd4',
    'w16': '1d788b6a4432bab0352874f614b05078f4ca6804bdafbb96e02493a99028c9e1',
    'w17': 'fcd10ea198569d12dd6445d77ac2adc2c9a4bacd4bd2d5bcfc25310f58de7712',
    'w18': '5d7785abf8835ab83c2e6846e07ceef74931250629665ee87d2b6b7da3007558',
    'w19': '5c987ce89edd8f419d22492bb1ca2ba6f4ad0ee5796ee13cb56c5414a8085872',
}
