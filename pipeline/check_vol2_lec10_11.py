"""按原式独立验算第 2 期判别式、韦达定理和整数根两讲。"""

from hashlib import sha256
from itertools import permutations, product

import sympy as sp


x, a, b, c, d, p, q, k, m, n, t, u, v, w = sp.symbols(
    "x a b c d p q k m n t u v w", real=True
)
Q = sp.Rational


def equal(left, right=0):
    assert sp.simplify(left - right) == 0


def roots(poly, expected, variable=x):
    actual = sp.solveset(poly, variable, domain=sp.S.Reals)
    assert actual == sp.FiniteSet(*expected), (poly, actual, expected)


def signed_divisors(value):
    positive = sp.divisors(value)
    return {-divisor for divisor in positive} | set(positive)


def real_integer_roots(poly):
    values = sp.solveset(poly, x, domain=sp.S.Reals)
    return {value for value in values if value.is_Integer}


def polynomial_gcd(left, right):
    return sp.gcd(sp.Poly(left, x), sp.Poly(right, x)).as_expr()


def check_10_handout():
    # 例 1：查定义域、线性退化与三个重根条件。
    poly = (1 - 2*k)*x**2 - 2*sp.sqrt(k + 1)*x - 1
    equal(sp.discriminant(poly, x), 4*(2-k))
    roots(poly.subs(k, Q(1, 2)), (-sp.sqrt(6)/6,))
    assert sp.Interval(-1, sp.oo) & sp.Interval.open(-sp.oo, 2) == sp.Interval.Ropen(-1, 2)
    equal((a+c)**2 - 4*a*c, (a-c)**2)
    cyclic = (b*b-a*c) + (c*c-a*b) + (a*a-b*c)
    equal(cyclic, ((a-b)**2 + (b-c)**2 + (c-a)**2)/2)

    # 例 2：三角不等式与两类等腰结构。
    poly = b*b*x*x + (b*b+c*c-a*a)*x+c*c
    equal(sp.discriminant(poly,x), ((b-c)**2-a*a)*((b+c)**2-a*a))
    roots(t*t-t-2, (-1, 2), t)
    roots(3*t-2-(3+t)/2, (Q(7,5),), t)
    for side1, side2, perimeter in ((2,2,7),(3,Q(7,5),Q(37,5))):
        assert abs(side1-side2) < 3 < side1+side2
        roots(x*x-(side1+side2)*x+2+Q(side1+side2,2), (side1,side2))

    # 例 3：两分支共根条件互斥。
    assert sp.solve(sp.discriminant(x*x+a*x+4,x),a) == [-4,4]
    for parameter in (-4,4):
        roots(x*x+parameter*x+4, (-Q(parameter,2),))
        roots(x*x+parameter*x-4,(-Q(parameter,2)-2*sp.sqrt(2),-Q(parameter,2)+2*sp.sqrt(2)))

    # 例 4：完全平方、判别式本身为根、两个无实根条件。
    poly = (x+a)*(x+b)+(x+b)*(x+c)+(x+c)*(x+a)
    equal(sp.discriminant(poly,x),2*((a-b)**2+(b-c)**2+(c-a)**2))
    D = b*b-4*a*c
    equal(4*a*(a*D*D+b*D+c),(2*a*D+b)**2-D)
    equal(t-2*t*t,Q(1,8)-2*(t-Q(1,4))**2)
    constructed_b = 1-2*t
    constructed_c = (constructed_b**2-1)/(4*t)
    equal(t+constructed_b+constructed_c)
    equal(sp.discriminant(x*x+2*p*x-q,x),4*(p*p+q))
    equal(sp.discriminant(x*x-2*q*x+p,x),4*(q*q-p))
    assert (p*p+q).subs({p:Q(1,2),q:-Q(1,2)}) < 0
    assert (q*q-p).subs({p:Q(1,2),q:-Q(1,2)}) < 0
    equal(((p+p*q)/q+(q+p*q)/p).subs(q,-p),-2)

    # 例 5：六个表达式分别由精确根直接计算。
    root1, root2 = sp.solve(x*x+5*x+2,x)
    results = (root1**2+root2**2, abs(root1-root2), (2*root1+1)*(2*root2+1),
               root2/root1+root1/root2, 1/root1+1/root2,
               sp.sqrt(root1/root2)+sp.sqrt(root2/root1))
    for actual, expected in zip(results, (21,sp.sqrt(17),-1,Q(21,2),-Q(5,2),5/sp.sqrt(2))):
        equal(sp.sqrtdenest(actual),expected)
    equal((x*x+m*x+n).subs(x,sp.sqrt(5)-2),(m-4)*sp.sqrt(5)+9-2*m+n)
    assert sp.solve((m-4,9-2*m+n),(m,n)) == {m:4,n:-1}

    # 例 6–9：对称式、候选参数回代和根数。
    equal((x-u)*(x-2*u),x*x-3*u*x+2*u*u)
    first = 4*x*x-8*n*x-3*n-2
    distance = sp.discriminant(first,x)/16
    equal(distance,4*(n+Q(3,8))**2+Q(23,16))
    other = x*x-(n+3)*x-2*n*n+2
    params = sp.solve(other.subs(x,distance),n)
    assert params == [-Q(1,2),-Q(1,4),0]
    assert [value for value in params if distance.subs(n,value).is_Integer] == [0]
    roots(other.subs(n,0),(1,2))
    assert set(sp.solve((u+v-5,u*v-6),(u,v))) == {(2,3),(3,2)}
    roots(x*x-2*x+3,())
    roots(x*x-3*x+2,(1,2))
    assert [i for i in range(-2,4) if 2*i>=1 and 4>3*i] == [1]
    for (alpha,beta) in permutations(sp.solve(x*x-x-1,x)):
        equal(alpha**3+beta**3,4)
        equal(alpha**4+3*beta,5)
    matches = sp.solve((2*a+c,a*c+b,b+d+c,b*d-d),(a,b,c,d))
    distinct = {row for row in matches if len(set(row))==4}
    assert distinct == {
        (1,2,-2,0),(sp.sqrt(2)/2,1,-sp.sqrt(2),sp.sqrt(2)-1),
        (-sp.sqrt(2)/2,1,sp.sqrt(2),-sp.sqrt(2)-1)
    }

    # 拓展 1–6：极值等号、三边平移、符号反转、根的筛选与等距。
    poly=x*x+2*(1+a)*x+3*a*a+4*a*b+4*b*b+2
    equal(sp.discriminant(poly,x),-4*((a+2*b)**2+(a-1)**2))
    roots(poly.subs({a:1,b:-Q(1,2)}),(-2,))
    shift=(a+t)**2+(b+t)**2-(c+t)**2
    equal(shift.subs(t,-a),(b-a)**2-(c-a)**2)
    for sides in ((3,4,5),(3,4,6),(4,5,6)):
        offsets = sp.solve(shift.subs(dict(zip((a,b,c),sides))),t)
        assert any(offset > -min(sides) for offset in offsets)
    wrong_roots = ((1-sp.sqrt(32185))/4,(1+sp.sqrt(32185))/4)
    wrong = sp.prod(x-root for root in wrong_roots).expand()
    for A, B, C, expected in ((-1,-Q(1,2),-2011,Q(4023,2)),
                              (1,-Q(1,2),2011,Q(4021,2))):
        assert sp.discriminant(A*x*x+B*x+C,x)<0
        equal((B+C)/A,expected)
    roots(wrong,wrong_roots)
    S, P = -2*p, -3*p-2
    candidates = sp.solve(S*S-2*P+S**3-3*P*S-4,p)
    assert sum(i for i in candidates if 4*(p+1).subs(p,i)*(p+2).subs(p,i)>0)==-Q(3,4)
    roots((x*x-1)*(x*x-4)-Q(7,4),(-3/sp.sqrt(2),-1/sp.sqrt(2),1/sp.sqrt(2),3/sp.sqrt(2)))
    equal(sp.discriminant(x*x-5*x-m*m+1,x),21+4*m*m)
    assert sp.solve_univariate_inequality(21+4*m*m<=36,m,relational=False) == sp.Interval(
        -sp.sqrt(15)/2,sp.sqrt(15)/2
    )


def check_10_workbook():
    # 复习巩固 1–4：参数退化、勾股边长、绝对值临界值和根的线性关系。
    equal(sp.discriminant(x*x-sp.sqrt(1-m)*x-m,x),1+3*m)
    first=(m*m-4)*x*x+2*(m+1)*x+1
    equal(sp.discriminant(first,x),4*(2*m+5))
    roots(first.subs(m,-2),(Q(1,2),))
    roots(first.subs(m,2),(-Q(1,6),))
    p1,p2,q1=sp.symbols("p1 p2 q1")
    q2=p1*p2/2-q1
    equal(p1**2-4*q1+p2**2-4*q2,(p1-p2)**2)
    equal(sp.discriminant(c*(x*x+m)+b*(x*x-m)-2*a*sp.sqrt(m)*x,x),
          4*m*(a*a+b*b-c*c))
    for height, count in ((0,2),(1,4),(Q(25,4),3),(7,2)):
        positive = sp.solveset(x*x-5*x-height,x,domain=sp.S.Reals)
        negative = sp.solveset(x*x-5*x+height,x,domain=sp.S.Reals)
        assert len(positive | negative) == count
    assert sp.solve((u+v-402,u+3-80*v),(u,v)) == {u:397,v:5}
    assert sp.solve((u+v-13,u-3*v-1),(u,v)) == {u:10,v:3}
    assert 397*5==1985 and 10*3==30

    # 复习巩固 5–6：直接求根与多项式余数恒等式。
    roots((1998*x)**2-1997*1999*x-1,(-Q(1,1998**2),1))
    roots(x*x-1998*x-1999,(-1,1999))
    assert 1-(-1)==2
    equal(sp.rem(c*c+p*c+1,c*c+q*c+1,c),(p-q)*c)
    equal(sp.rem(d*d-p*d+1,d*d+q*d+1,d),-(p+q)*d)
    equal((p-q)*(-(p+q)),q*q-p*p)

    # 补充练习 1–5：判别式、增根、立方恒等式与根式定义。
    f=m*x*x-2*(m+2)*x+m+5
    g=(m-5)*x*x-2*(m+2)*x+m
    equal(sp.discriminant(f,x),4*(4-m))
    equal(sp.discriminant(g,x),4*(9*m+4))
    roots(f.subs(m,0),(Q(5,4),))
    roots(g.subs(m,5),(Q(5,14),))
    for height,count in ((0,1),(1,2),(4,3),(5,4)):
        positive = sp.solveset(x*x-height*(x-1),x,domain=sp.S.Reals)
        negative = sp.solveset(x*x+height*(x-1),x,domain=sp.S.Reals)
        assert 1 not in positive | negative and len(positive | negative)==count
    equal(a**3-3*a*(-a)+(-a)**3,3*a*a)
    assert 1993+5*25+9*625==7743
    for value in (-5,5):
        assert sp.discriminant(x*x-value*x-value,x)>0
    root1,root2=sp.solve(a*a*x*x+5*a*x+1,x)
    equal(root1/root2+root2/root1+2,25)
    roots(q*q+4*q-1,(sp.sqrt(5)-2,-sp.sqrt(5)-2),q)
    assert 0 < sp.sqrt(5)-2 < Q(1,4)

    # 补充练习 6：从 5pq 的因数对和正根和列出的有限质数分支。
    primes_under_8 = list(sp.primerange(2,8))
    candidates = [(Q(10*j+5,8-j),j) for j in primes_under_8]
    assert {pair for pair in candidates if pair[0].is_Integer and sp.isprime(pair[0])} == {(7,3)}
    roots(x*x-(8*7-10*3)*x+5*7*3,(5,21))
    roots(x*x-(8*11-10*3)*x+5*11*3,(3,55))
    for p0,q0 in product(sp.primerange(2,50), repeat=2):
        first = (p0,q0) in {(7,3),(11,3)}
        total = 8*p0-10*q0
        matching = any(i + (5*p0*q0)//i == total for i in sp.divisors(5*p0*q0))
        assert matching == first


def check_10_original():
    roots(1+2*t-t*t,(1-sp.sqrt(2),1+sp.sqrt(2)),t)
    roots(((t-2)*x*x+2*x+t).subs(t,2),(-1,))
    assert set(sp.solve((u*u+v*v-10,(u+v)**2-16),(u,v))) == {(1,3),(3,1),(-1,-3),(-3,-1)}
    roots(x*x-6*x-9,(3-3*sp.sqrt(2),3+3*sp.sqrt(2)))
    roots(x*x-6*x+9,(3,))
    roots((k+2)**2-4*(k*k-k),((4-2*sp.sqrt(7))/3,(4+2*sp.sqrt(7))/3),k)
    roots(2*x+1,(-Q(1,2),))
    roots(3*x+1,(-Q(1,3),))
    roots(x*x+x+1,())
    equal(sp.discriminant((t-1)*x*x-2*sp.sqrt(t+2)*x-3,x),4*(4*t-1))
    roots(-2*sp.sqrt(3)*x-3,(-sp.sqrt(3)/2,))
    roots(x*x-5*x+4,(1,4))
    roots(x*x+5*x+4,(-4,-1))
    roots(2*x*x-6*x+3,((3-sp.sqrt(3))/2,(3+sp.sqrt(3))/2))
    roots(x*x-6*x+4,(3-sp.sqrt(5),3+sp.sqrt(5)))
    roots(x*x-4*x+3-2,(2-sp.sqrt(3),2+sp.sqrt(3)))
    roots(x*x-4*x+3+2,())
    roots(x*x-8*(x-2),(4,))
    roots(x*x+8*(x-2),(-4-4*sp.sqrt(2),-4+4*sp.sqrt(2)))
    for height,count in ((0,2),(1,4),(3,3),(4,2)):
        assert len(sp.solveset(x*x-4*x+1-height,x,domain=sp.S.Reals) |
                   sp.solveset(x*x-4*x+1+height,x,domain=sp.S.Reals))==count
    for height,count in ((0,2),(1,4),(4,2),(5,2)):
        unfiltered=(sp.solveset(x*x-4*x-height,x,domain=sp.S.Reals) |
                    sp.solveset(x*x-4*x+height,x,domain=sp.S.Reals))
        assert len(unfiltered-{2})==count
    polynomial=x*x-m*x+m-2
    equal(polynomial.subs(x,0)+polynomial.subs(x,2))
    roots(polynomial.subs(m,2),(0,2))

    # 拓展示例。
    equal(((k-1)*x*x+(k-1)*x).subs(k,1))
    roots(x*x+x,(-1,0))
    r1,r2=sp.solve(x*x-4*x+1,x)
    equal(1/r1+1/r2,4)
    equal(r1/r2+r2/r1+2,16)
    roots(x*x-2*x-1,(1-sp.sqrt(2),1+sp.sqrt(2)))
    roots(x*x-2*x+1,(1,))


def check_11_handout():
    # 例 1–3：用结式、公因式和精确的参数根验证公共根。
    f=x*x+k*x-1
    g=x*x+x+k-2
    assert set(sp.solve(sp.resultant(f,g,x),k))=={0,1}
    roots(polynomial_gcd(f.subs(k,0),g.subs(k,0)),(1,))
    roots(f.subs(k,0),(-1,1))
    roots(g.subs(k,0),(-2,1))
    roots(polynomial_gcd(f.subs(k,1),g.subs(k,1)),((-1-sp.sqrt(5))/2,(-1+sp.sqrt(5))/2))
    equal((x*x+2*a*x+b*b).subs(x,-a-c),-a*a+b*b+c*c)
    equal((x*x+2*c*x-b*b).subs(x,-a-c),a*a-b*b-c*c)
    equal((a*x*x+b*x+c)+(b*x*x+c*x+a)+(c*x*x+a*x+b),(a+b+c)*(x*x+x+1))
    assert sp.discriminant(x*x+x+1,x)<0
    equal((a**3+b**3+c**3-3*a*b*c).subs(c,-a-b))
    f=(a-1)*x*x-(a*a+2)*x+a*a+2*a
    equal(f,(x-a)*((a-1)*x-a-2))
    pairs={(left+1,right+1) for left in sp.divisors(3) for right in sp.divisors(3) if left*right==3}
    assert pairs == {(2,4),(4,2)}
    for a0,b0 in pairs:
        roots(polynomial_gcd(f.subs(a,a0),f.subs(a,b0)),(2,4))
        assert a0**b0*b0**a0==256

    # 例 4、9：整数和实系数参数下的显式根筛选。
    f=(6-k)*(9-k)*x*x-(117-15*k)*x+54
    equal(f,((k-9)*x+6)*((k-6)*x+9))
    roots(f.subs(k,6),(2,))
    roots(f.subs(k,9),(-3,))
    integer_candidates={9-i for i in signed_divisors(6)} & {6-i for i in signed_divisors(9)}
    assert integer_candidates=={3,7,15}
    rational_candidates={9-Q(6,2-i) for i in signed_divisors(6) if i!=2}
    assert rational_candidates=={3,7,Q(15,2),Q(39,5),Q(33,4),Q(21,2),15}
    for value in rational_candidates:
        assert roots_are_integral(f.subs(k,value))

    # 例 5：有或仅有整数根须用不同筛选条件。
    equal((u-1)*(v-1)-1,u*v-u-v)
    first=m*x*x-4*x+4
    second=x*x-4*m*x+4*m*m-4*m-5
    roots(first.subs(m,0),(1,))
    roots(second.subs(m,0),(-sp.sqrt(5),sp.sqrt(5)))
    roots(first.subs(m,1),(2,))
    roots(second.subs(m,1),(-1,5))
    matches={}
    for integer_root in range(-2,3):
        value=Q(3-2*integer_root,integer_root**2-integer_root+1)
        if value.is_Integer:
            matches.setdefault(value,set()).add(integer_root)
    assert matches=={1:{-2,1},3:{0}}
    for value,expected in matches.items():
        assert real_integer_roots((m*x*x-(m-2)*x+m-3).subs(m,value))==expected

    # 例 6–8：固定根后枚举因数，移位后枚举整数候选。
    f=x**3+(a+17)*x*x+(38-a)*x-56
    equal(f,(x-1)*(x*x+(a+18)*x+56))
    candidates = {i + 56//i -18 for i in sp.divisors(56) if i+56//i>18}
    assert candidates == {12,39}
    roots(f.subs(a,12),(-28,-2,1))
    roots(f.subs(a,39),(-56,-1,1))
    f=a*x*x+2*(2*a-1)*x+4*(a-3)
    equal(f.subs(x,x-2),a*x*x-2*x-8)
    values={Q(2*i+8,i*i) for i in signed_divisors(8)}
    assert {value for value in values if value.is_Integer and value>0}=={1,3,6,10}
    assert {i+1 for i in sp.divisors(1)}=={2}
    roots(x*x-3*x+2,(1,2))
    assert 2**(2*3)*(3**3+2**2)==1984
    f=k*x*x+(k+2)*x+k-1
    roots(f.subs(k,0),(Q(1,2),))
    for value, root_pair in ((-Q(1,3),(1,4)),(1,(0,-3))):
        roots(f.subs(k,value),root_pair)
        assert (2*root_pair[0]-1)*(2*root_pair[1]-1)==7

    # 例 10：在由不等式得到的有限范围枚举全部带符号解。
    f=a**3*b-a*b**3+2*a*a+2*b*b+4
    assert {(i,j) for i,j in product(range(-4,5), repeat=2) if f.subs({a:i,b:j})==0} == {
        (3,-1),(-3,1),(1,3),(-1,-3),(3,-2),(-3,2),(2,3),(-2,-3)
    }

    # 拓展 1–2：从公共根的多项式关系独立消元。
    P,Q0,R=u+v,v+w,w+u
    equal(P*P+Q0*Q0+R*R+4*(u*v+v*w+w*u),2*(P*Q0+Q0*R+R*P))
    assert sp.solve((u**3-1,),u)==[(1,)]
    f=x*x+a*x+1
    g=x*x+b*x+c
    h=x*x+x+a
    j=x*x+c*x+b
    substitutions={a:-2,b:-3,c:2}
    for left,right in ((f,g),(h,j)):
        roots(polynomial_gcd(left.subs(substitutions),right.subs(substitutions)),(1,))

    # 拓展 3–4：循环不等式、相邻整数与实根判别式。
    equal((u-1)*(v-1),u*v-(u+v)+1)
    roots(x*x-3*x+2,(1,2))
    poly=3*x*x+3*(a+b)*x+4*a*b
    equal(sp.discriminant(poly,x),9*(a-b)**2-12*a*b)
    assert [(i,i-1) for i in range(-4,5) if sp.discriminant(poly.subs({a:i,b:i-1}),x)>=0]==[
        (0,-1),(1,0)
    ]
    roots(poly.subs({a:0,b:-1}),(0,1))
    roots(poly.subs({a:1,b:0}),(-1,0))

    # 拓展 5–6：符号检查、构造恒等式和三个互换系数的实例。
    equal(m*(m+k)-(m+u)*(m+u+1),(k-2*u-1)*m-u*(u+1))
    even_m=t*(t-1)
    odd_m=t*(t-1)/2
    for leading,sample in ((2*t,even_m),(2*t+1,odd_m)):
        sample_n=sample+t-1
        equal(sample*(sample+leading),sample_n*(sample_n+1))
    assert all(j*(j+1)<j*(j+i)<(j+1)*(j+2) for j in range(1,100) for i in (2,3))
    cases={(4,4):((-2,-2),(-2,-2)),(6,5):((-1,-5),(-2,-3)),(5,6):((-2,-3),(-1,-5))}
    for (B,C),(first,second) in cases.items():
        roots(x*x+B*x+C,first)
        roots(x*x+C*x+B,second)


def roots_are_integral(poly):
    result = sp.solveset(poly,x,domain=sp.S.Reals)
    return bool(result) and all(r.is_Integer for r in result)


def check_11_workbook():
    # 复习巩固 1–2：结式公共根、整数参数边界。
    f=x*x-k*x-7
    g=x*x-6*x-(k+1)
    assert set(sp.solve(sp.resultant(f,g,x),k))=={-6,6}
    roots(polynomial_gcd(f.subs(k,6),g.subs(k,6)),(-1,7))
    roots(f.subs(k,-6),(-7,1))
    roots(g.subs(k,-6),(1,5))
    roots(polynomial_gcd(f.subs(k,-6),g.subs(k,-6)),(1,))
    f=(k*k-1)*x*x-6*(3*k-1)*x+72
    assert {value for value in range(1,7) if len(real_integer_roots(f.subs(k,value)))==2
            and all(j>0 for j in real_integer_roots(f.subs(k,value)))}=={2}
    roots(f.subs(k,2),(4,6))
    roots(f.subs(k,3),(3,))

    # 复习巩固 3–6：平方差因数对、参数移位与消元。
    f=m*x*x-(m-1)*x+1
    equal(sp.discriminant(f,x),(m-3)**2-8)
    assert {3+(i+8//i)//2 for i in signed_divisors(8) if (i-8//i)%2==0}-{0}=={6}
    roots(f.subs(m,6),(Q(1,3),Q(1,2)))
    f=a*x*x+2*(a-3)*x+a-2
    equal(f.subs(x,x-1),a*x*x-6*x+4)
    values={Q(6*i-4,i*i) for i in signed_divisors(4)}
    assert {j for j in values if j.is_Integer}=={-10,-4,2}
    roots(((x-a)*(x-8)-1).subs(a,8),(7,9))
    for value,pair in ((0,(0,6)),(16,(-8,-2))):
        roots(x*x+(value-6)*x+value,pair)
    f=(k*k-6*k+8)*x*x+(2*k*k-6*k-4)*x+k*k-4
    equal(f,((k-4)*x+k-2)*((k-2)*x+k+2))
    roots(f.subs(k,2),(0,))
    roots(f.subs(k,4),(-3,))
    assert {4-Q(2,1-i) for i in signed_divisors(2) if i!=1}=={3,Q(10,3),6}
    for value,pair in ((3,(1,-5)),(Q(10,3),(2,-4)),(6,(-2,))):
        roots(f.subs(k,value),pair)

    # 补充练习 1–4：有限参数、平方差与因数对。
    f=(k*k-1)*x*x-3*(3*k-1)*x+18
    assert {value for value in (-3,-2,-1,0,1,2,3) if len(real_integer_roots(f.subs(k,value)))==2
            and all(j>0 for j in real_integer_roots(f.subs(k,value)))}=={2}
    roots(f.subs(k,2),(2,3))
    f=x*x-2*(2*m-3)*x+4*m*m-14*m+8
    assert {value for value in range(5,40) if len(real_integer_roots(f.subs(m,value)))==2}=={12,24}
    roots(f.subs(m,12),(16,26))
    roots(f.subs(m,24),(38,52))
    f=x*x-6*x-4*n*n-32*n
    equal(f,(x-3)**2-4*(n+4)**2+55)
    assert {Q(i+55//i,4)-4 for i in signed_divisors(55)}=={-18,-8,0,10}
    for value,pair in ((-18,(-24,30)),(-8,(0,6)),(0,(0,6)),(10,(-24,30))):
        roots(f.subs(n,value),pair)
    assert {8+i+16//i for i in sp.divisors(16)}=={16,18,25}
    for value,pair in ((16,(8,)),(18,(6,12)),(25,(5,20))):
        roots(x*x-value*x+4*value,pair)

    # 补充练习 5–7：线性退化、结式和原定义域的完整四位数枚举。
    f=(k*k-2*k)*x*x+(4-6*k)*x+8
    equal(f,(k*x-2)*((k-2)*x-4))
    roots(f.subs(k,0),(-2,))
    roots(f.subs(k,2),(1,))
    assert {Q(2,1-i) for i in signed_divisors(2) if i!=1}=={-2,Q(2,3),1}
    for value in (-2,Q(2,3),1):
        assert roots_are_integral(f.subs(k,value))
    f=x*x-m*x+m+5
    g=x*x-(8*m+1)*x+15*m+7
    assert set(sp.solve(sp.resultant(f,g,x),m))=={-Q(1,7),9}
    roots(f.subs(m,-Q(1,7)),())
    roots(f.subs(m,9),(2,7))
    roots(g.subs(m,9),(2,71))
    assert 2*2*7*71==1988
    matching = {z for z in range(1000,10000) if (z//100+z%100)**2==z}
    assert matching=={2025,3025,9801}
    assert {z for z in matching if z%100>=10}=={2025,3025}


def check_11_original():
    f=x*x+a*x-6
    g=x*x-2*x+a-4
    assert set(sp.solve(sp.resultant(f,g,x),a))=={-2,5}
    roots(polynomial_gcd(f.subs(a,-2),g.subs(a,-2)),(1-sp.sqrt(7),1+sp.sqrt(7)))
    roots(polynomial_gcd(f.subs(a,5),g.subs(a,5)),(1,))
    f=m*x*x-(m-2)*x+2
    equal(sp.discriminant(f,x),(m-6)**2-32)
    assert {6+(i+32//i)//2 for i in signed_divisors(32) if (i-32//i)%2==0}-{0}=={-3,12,15}
    assert {Q(3*i+2,i*i) for i in signed_divisors(2)}=={-1,2,5}
    f=x*x+(k+1)*x-4
    g=x*x+k*x-6
    assert sp.solve(sp.resultant(f,g,x),k)==[-1]
    roots(polynomial_gcd(f.subs(k,-1),g.subs(k,-1)),(-2,))
    f=x*x+t*x-2
    g=x*x+2*x+t-4
    assert set(sp.solve(sp.resultant(f,g,x),t))=={1,2}
    roots(polynomial_gcd(f.subs(t,1),g.subs(t,1)),(1,))
    roots(polynomial_gcd(f.subs(t,2),g.subs(t,2)),(-1-sp.sqrt(3),-1+sp.sqrt(3)))
    roots(x*x-3*x+2,(1,2))
    roots(x*x-5*x+4,(1,4))
    assert 2+4==6
    assert {4+i+4//i for i in sp.divisors(4)}=={8,9}
    assert {Q(i+12//i,2) for i in signed_divisors(12) if (i-12//i)%2==0}=={-4,4}
    assert {abs(i-9//i) for i in sp.divisors(9)}=={0,8}
    assert {Q(-3*i-2,i*i) for i in signed_divisors(2)}=={-5,-2,1}
    assert {Q(3,3-i) for i in signed_divisors(9) if i!=3}=={
        -Q(1,2),Q(1,4),Q(1,2),Q(3,4),Q(3,2)
    }
    f=(t*x-3)*((t-1)*x-3)
    for value in (-Q(1,2),0,Q(1,4),Q(1,2),Q(3,4),1,Q(3,2)):
        assert roots_are_integral(f.subs(t,value))
    assert {val for i in signed_divisors(3) if (val:=Q(i+3,i*i)).is_Integer}=={0,2,4}

    # 两道二试附加的约束恒等式及有限枚举。
    equal((w-v)*(v-u)*(u-w),(v-u)*(u-w)*(w-v))
    assert not [(i,j,l) for i,j,l in product(range(1,15),repeat=3)
                if len({i,j,l})==3 and i*j==j+l and j*l==l+i and l*i==i+j]
    equal(u*v-m*(u+v),(u-m)*(v-m)-m*m)
    assert all(j*j<j*(j+1)<(j+1)**2 for j in range(1,100))

    # 三个拓展示例。
    f=x*x+k*x-2
    g=x*x+x+k-3
    assert sp.solve(sp.resultant(f,g,x),k)==[1]
    roots(polynomial_gcd(f.subs(k,1),g.subs(k,1)),(-2,1))
    roots(x*x-6*x+8,(2,4))
    roots(x*x+6*x+8,(-2,-4))
    f=k*(x+1)**2-2*(x+1)-1
    assert real_integer_roots(f.subs(k,3))=={0}
    assert real_integer_roots(f.subs(k,-1))=={-2}


def verify_reviewed(data, reviewed):
    by_id = {question["id"]: question for question in data["questions"]}
    assert by_id.keys() == reviewed.keys()
    for qid, question in by_id.items():
        checked = "\n".join(question[field] for field in ("stem", "answer", "level3_solution"))
        assert sha256(checked.encode("utf-8")).hexdigest() == reviewed[qid], (
            f"{data['id']} {qid} 的题干、答案或解析已变动，请对照原式重新核验"
        )
    assert {extension["id"] for extension in data["extensions"]} == {"ext01", "ext02", "ext03"}


def verify_lec10(data):
    verify_reviewed(data, REVIEWED_LEC10)
    check_10_handout()
    check_10_workbook()
    check_10_original()
    print("第 2 期第 10 讲：41 题。判别式、退化参数、韦达、增根与拓展示例通过独立验算。")


def verify_lec11(data):
    verify_reviewed(data, REVIEWED_LEC11)
    check_11_handout()
    check_11_workbook()
    check_11_original()
    print("第 2 期第 11 讲：43 题。公共根、整除、平方差、退化参数与拓展示例通过独立验算。")


# 原题、发布结论与分步解答并读后的校对记录。
REVIEWED_LEC10 = {
    "h01": "23ae24c79562c0bf418c10f158316f3d694df69145fd79d57c5984ca948e58d1",
    "h02": "d285d3a4ab166ca5815b79c03ab8797c7cb3a6aa827d1cb11861c1506042b22a",
    "h03": "06854e476961e756b47d78ba7a112e2d36e01df2ac13971af60346d269e749d8",
    "h04": "9697bcf6bfd8e784084337935b83c2e8651b8eb7701dd6db4dbe686f86e0ef36",
    "h05": "bc5d746b576cc2b50a84b03415607c75d6392c3216555fb1bbd35344a3c3b1e0",
    "h06": "85950e0bd7ac6e88376d7e23af0372e413f6108dc7578c8e25f99aa170d57724",
    "h07": "b02fcea53b6aa18caba1f21b08bfe418a26d2480061c7c488e4a93872f921a0c",
    "h08": "6881df42e56942e62990c3b49a4824afac6e97857985cae64028ccbead36248c",
    "h09": "912f7e79a8e39781cf4db3a552117dea0ae1ec5215db0b9cca977a120ba532c6",
    "h10": "8c6f8ceb842462458f08061ac9401845673465ade920b4a465ea837ae2ad6c3e",
    "h11": "74f57765e95b89b5c6b6a52a7f02cd8e2d3b75cb6304cd96ae42f1da7a40e647",
    "h12": "752a1dfe00413504c4397df0a9af85a0ed4f480e67c0810213a2300fa2733e32",
    "h13": "adfac3acd4e4a448b205f2c7e2c0ed1278316616a1cc5eb7d13e403e0b7edc3b",
    "h14": "46fafd5edba10bb2e9fe535287d427d84efcb358d3edb58a60124873ed77c0bd",
    "h15": "e23c9b608b9cb33b183184c138fc077afd073859e8aafe166a9e09483e2c26fc",
    "w01": "fc23623871f9f25bd8fca7a5fd5b0ddade91fe9cdbfa29c8f00d4f82baa527d5",
    "w02": "0e071f20a252675b24e63bdab819a46da45533c640f9e06e2dde4642ac13f5ab",
    "w03": "749db51c36e200b438c88deb1186a2062feb679cf8f1e535ce3a8aac386ffc92",
    "w04": "c376159a8250900f16af61fcfdc3fbb94394da73388b2dc500d5f4fa2a45991d",
    "w05": "993cabe68196cdd8b1a18040e1007c54e9ddc9a1607de6e6553fe762cb81bbae",
    "w06": "e9760ac8a080436a4626e0fe657ccd5337c076774060e9322d020b37435b4a8b",
    "w07": "5e07c4c7c1a114ce1989fac17d7c455b6bb374306721b7e591de1e0ad83a4700",
    "w08": "124ba42282143045e4c0f6ca6d1a80052fa7e4751d951f23ae908234345791da",
    "w09": "698de6998e989f01fa4a02467eec88ee50ce4222dfa55607424a7e8b5ec617a5",
    "w10": "d1bce068c7d91799ebd813cebbb4b59211ce230dc67f8fce9346d63c9c56864b",
    "w11": "d803c9abd506e8a5d1af6d29e36cc36b62a95660726c15db7fbd577ce78922ec",
    "w12": "7a6ee5e3d3757aff3bc3e4ba018f9f306502aebb001377b580a9fc811455cfd0",
    "v01": "5e54ff7b9c96b30bdff837190f695545a376f24ef4752a03c8e1f4b907d98334",
    "v02": "07da87d0942317088fec3e2316c2fe3481da790b92275a6a51b86bed2ec66b37",
    "v03": "fc4b1df81db4505be956b1cc14ffb03131aefd198be7c011df79cfe127f0dbf6",
    "e11": "2ab7bf897ac83b15dff706bd0a1e20a26fe00a7d8dd9b779d8c02f37cc5a5679",
    "e12": "4530b86e8c691726b6bb26a17866e9a25073fcbd7574940c82f7ba1786669de1",
    "e13": "b045c2536560a6e1ee16e3ebd0a13b7bd9cced84dc2df843aa7aecddea2405d3",
    "e21": "eb895c4a5f8e5791aeeee2d65d1c10ae2963ddb845e8f89e4be69942328dcdc8",
    "e22": "2372a2a001f5f96377735a6b023f0e16bf84d9eb50df205cd74c6d86165499ce",
    "e23": "436dd09dfd1f7ce08580f2721d8e360cf08aaeb2bddb21d03baeb593e67630bc",
    "e31": "0720645d0f577732b299cf059f04443b2e31ca10ab64bd7883abf0f1366de78b",
    "e32": "18714e9a43132c94b71360ea2c80455162f5d38ac37e836ef95c864e63567dcf",
    "e33": "1f6083fc0aa6c59053b9f8e925b04c16a6cc99c5dadc0523724fccb44fa618c6",
    "c01": "ba93cc89943fae00a3a83387a29838189f00a1b258acccdb5c4c752395839e85",
    "c02": "8f52877ea0aa4ef8c09e3df2536f50b982e940f9658b693de0848c7a9d3ca9b1",
}
REVIEWED_LEC11 = {
    "h01": "b5fbaa0b1fc4a61ee4a74d20d03080a5175db0c541f0d139d78bbc2a6507f201",
    "h02": "a98f53cf10d5d5a4adcb6c040de104f0216265923f0847973e38bcaa84a8285b",
    "h03": "638a0a2b6f4309181c872e66089e544ef9d67cc21bb3beb11dd8d9ec22898b16",
    "h04": "5be825c4027986f15efb4377bb4795eff834200d7832f3b80b3122a845844c33",
    "h05": "e0aca587818c4220d82dbe7bc9443161cf991420cad6e9f4c420b7ea30ed29eb",
    "h06": "1e07f98bf62ccfaff9b2a6ab12c48f291978f281c5b05f4453d4126a76c5fb61",
    "h07": "1843b7d5b708d86dbf7d6f14baa169f06512bfacda9d8294a16fe8f49931c59f",
    "h08": "8215b2a3b80308a8c1f1df1f5c962ba44a112f40ccd7e9e4a20d6f40cb00eb65",
    "h09": "6eac76b6bbe6d94bb7e0ed9f36a2abb6690a4f8cd65f4c0d71097986c59d1d82",
    "h10": "2bbbc18fd22763688a631fb23604acc769886da0200201c47aeba8aac8d39988",
    "h11": "81c5312de3cde0e695fafeb5eda7e494b9dafbdd28a7756e9e517aef6082011b",
    "h12": "5cb5a626521e1d5f1fa5f64899701f1bbd69c953c1eb7afbb9adb3880ffe595c",
    "h13": "97b47b13bff67c423f376c5a181d5a3ddac211e954196ec58fd0d53c723bdb15",
    "h14": "788d414df0d842a2b6ed9d5f636d528754a72d6423646992fc237eeb4d9a77f1",
    "h15": "61a446781e5211a4123d3466ae8312e77e5df2cf078575ed0540e6c5b934f651",
    "h16": "5e961e88467f948c340c158892a9285a62607d0a3bf98bb57bcf0acee8bb9b06",
    "w01": "c756692487b1e80766ba5bb080cf382b6ba26869a3cfbae2746bcb41a88ce983",
    "w02": "86416311ede21f6bb4315f4d38182584078d0d9c59ec417f8c5c417c7619b9f9",
    "w03": "3699fa892988d2e12df3bd725c159e171b4228f3831ef3b2f8b436d8aa4ced8b",
    "w04": "fff785b640d718646df43f0deb91cc6aab25635e1f92971f7e8982b17ecf9078",
    "w05": "0d1f2443aeb7b24c2662675191eaa9b6effc72e56c2471426d7e9d8efb881e70",
    "w06": "d7df38e41f943d7d96186df8e0a50d23239966e43270df109c9b72795099bf5f",
    "w07": "ab7cb263cf37f80f08cd46556e1d0a203b5e7af1ea767a6c7e85f3fca2febb10",
    "w08": "85c22ec78bf9bb1b26eecb1681a6c15d37a104bcaf4858219ca1d881bdc97f23",
    "w09": "9b074df8f5a6ebbe7303ed9f9eea9d05731230cc29b1358a113fb9b6a4ffd14c",
    "w10": "ec30712d96ac779a885fad1029ba0e33a0a6854352e037b1db98cc4b67277226",
    "w11": "31d01abaea8d83ec7260c3b7dd8763cc5df60117f7648fe5d2a1d920f3cbe4e1",
    "w12": "6378ea2fdebb0c018085241c02ef67c5f3018cecb9834b307930d5672f11d1b1",
    "w13": "6ae678d0dd8a2361f379215988617052c67770000f901708305b093a2265e381",
    "v01": "38cd919d7ba01c1ffac83fcb47e98482b174ab4363426aef1b8ea4fbdfd04f53",
    "v02": "a71b592e1b800957ffd1093c76d339d2170e2112ee7d444051e183a15b5edca9",
    "v03": "887387f2d8056a5b37b23090995e9b09a2dfa3793a7550cfc5ad2013d0980f72",
    "e11": "d20e20dd780e814ae207d8a31f2c4934b7384ee4f6c24cb4e3b7c480a42361a5",
    "e12": "123027a823cfae102a65883c54246560e2ec0aaf638eab4b8308767f18963392",
    "e13": "aee5d4f46c6b37c8db3b3013237b2ff19391c198e6ffe994d043bf1630ec0dd8",
    "e21": "1b8fd443edb6612cae1c9b61a5bc097048fee738f44fc98e2c7dfbb656189384",
    "e22": "b3de2229d0a642d7cfecef6952752cdbc4120aa1b7838c93fb2910cb0a118565",
    "e23": "db5c5cbfa0869568eb8099d39c5a6f805ec1dee42a641fde7e12c9ae6bd97eb0",
    "e31": "b8cfac1035b3e006b166c06b85dff56e3d0ed775142c88d59a42f35fc0caa894",
    "e32": "72187b1b26fb53633dc349dcf3bfc188c7cdfc4a5874fbb9cea0342eafa93558",
    "e33": "506b694c734a87aa9de06025e6f048ff6c0bdb3873e53c2cf66e04fa34ca3749",
    "c01": "2946dec83c7245f792428824b67e29b5425bfe249b89d794a12629fbced49e48",
    "c02": "28cff772ab9e69ed08ae735d4a045e03825486f80470dfa3155bd40655094307",
}
