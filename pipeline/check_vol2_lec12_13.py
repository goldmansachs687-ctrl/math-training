"""从原始等式、余数类与有限边界独立复算第 2 期第 12–13 讲。"""

from hashlib import sha256
from itertools import combinations, permutations, product
from math import gcd, isqrt, lcm, prod

import sympy as sp

from check_vol2_lec12_workbook import expected_answers as workbook12_answers


x, t = sp.symbols("x t", real=True)


def equal(left, right=0):
    assert sp.simplify(left - right) == 0, (left, right)


def roots(expression, expected, variable=x):
    assert sp.solveset(expression, variable, domain=sp.S.Reals) == sp.FiniteSet(*(sp.simplify(root) for root in expected))


def square(number):
    return number >= 0 and isqrt(number) ** 2 == number


def check_lecture12_handout():
    # 例 1–2：用直接求根分别枚举同根与异根，以及交换根的次序。
    first = list(sp.solveset(x*x - 3*x + 1, x, domain=sp.S.Reals))
    equal(sum(root**-2 for root in first), 7)
    second = sp.solveset(x*x + 2*x - 2, x, domain=sp.S.Reals)
    assert {sp.simplify(1/a + 1/b) for a,b in product(second, repeat=2)} == {
        1, 1 + sp.sqrt(3), 1 - sp.sqrt(3)
    }
    roots(1/x**2 + 5/x - 2, tuple(sp.solve(2*x*x - 5*x - 1, x)))
    equal(sum(1/r for r in sp.solve(2*x*x - 5*x - 1, x)), -5)
    for s, inverse in permutations(sp.solve(19*x*x + 99*x + 1, x)):
        equal((x*x + 99*x + 19).subs(x, 1/inverse))
        equal(s + inverse + 4*s*inverse, -5)

    # 例 3–5：平方边界、作差平方以及任意三维向量的平方和恒等式。
    assert [n for n in range(9) if square(2**8 + 2**11 + 2**n)] == []
    assert [d for d in sp.divisors(6) if d % 2 == 0 and d & (d-1) == 0] == [2]
    assert [n for n in range(9, 31) if square(2**8 + 2**11 + 2**n)] == [12]
    y,z = sp.symbols("y z", real=True)
    equal(y*y - 4*(sp.sqrt(3)*y - 3*z)*z, (y-2*sp.sqrt(3)*z)**2)
    difference = (sp.sqrt(5)-sp.sqrt(3)+1)**2 - 4*(sp.sqrt(5)-sp.sqrt(3))
    assert sp.simplify(difference).is_positive
    aa = sp.symbols("a b c", real=True)
    bb = sp.symbols("m n p", real=True)
    equal(sum(a*a for a in aa)*sum(b*b for b in bb) - sum(a*b for a,b in zip(aa,bb))**2,
          sum((aa[i]*bb[j]-aa[j]*bb[i])**2 for i,j in combinations(range(3),2)))

    # 例 6–9：直接整数枚举，重根、等号条件以及无理根系数。
    pairs = [(a,b) for a,b in product(range(1,24), repeat=2)
             if a*b+a+b == 23 and a*b*(a+b) == 120]
    assert pairs == [(3,5),(5,3)]
    assert {a*a+b*b for a,b in pairs} == {34}
    equal(x*x - 8*sp.sqrt(2)*x + 48, (x-4*sp.sqrt(2))**2 + 16)
    equal(x*x - 12*x + 52, (x-6)**2 + 16)
    roots(4*x*x + 4*sp.sqrt(2)*x - 4, ((-sp.sqrt(2) + sp.sqrt(6))/2,
                                       (-sp.sqrt(2) - sp.sqrt(6))/2))
    assert 4 + 4 > 6 and 4*4 + 4*4 < 6*6
    u,v = sp.symbols("u v", positive=True)
    equal((u+v)**2-4*u*v, (u-v)**2)
    equal((u+v)**3+u**3+v**3 - (2*(u+v)**3-3*u*v*(u+v)))
    assert (1+1)*1*1 == 2 and (1+1)**3 + 1**3 + 1**3 == 10
    a,b,m = sp.symbols("a b m", integer=True)
    expr=(a*x+m)*(b*x+m)-31*m
    equal(sp.rem(expr,x*x+x-1,x), (m*(a+b)-a*b)*x+a*b+m*m-31*m)
    assert [(a,b,m) for a,b,m in product(range(1,31), repeat=3)
            if a+b+m==31 and a*b==m*(a+b)] == [(10,15,6),(15,10,6)]

    # 拓展 1–6：符号恒等式、相邻严格边界和分式方程的完整根集。
    p = sp.Symbol("p", positive=True)
    u = (p-1/p)/2
    equal(1+u*u, (p-u)**2)
    assert sp.simplify(p-u).is_positive
    aa = sp.symbols("a1:7", real=True)
    bb = sp.symbols("b1:7", real=True)
    equal(sum(a*a for a in aa)*sum(b*b for b in bb) - sum(a*b for a,b in zip(aa,bb))**2,
          sum((aa[i]*bb[j]-aa[j]*bb[i])**2 for i,j in combinations(range(6),2)))
    a = sp.sqrt(sp.sqrt(2)+sp.Rational(1,8))/2 - sp.sqrt(2)/8
    equal(a*a, sp.sqrt(2)*(1-a)/4)
    equal((sp.sqrt(2)-a*a)**2, a**4+a+1)
    assert sp.simplify(sp.sqrt(2)-a*a).is_positive
    b_sum = 1-x
    b_prod = (b_sum*b_sum-(3-x*x))/2
    possible = sp.reduce_inequalities([
        x>sp.Rational(1,3), b_sum*b_sum-4*b_prod>0, x*x-x*b_sum+b_prod>0],x)
    assert possible.as_set() == sp.Interval.open(1, sp.Rational(5,3))
    equal(((1+1/x)*(1+1/(1-x))-9)*x*(1-x), 2*(2*x-1)**2)
    equal(((1+1/x)*(1+1/(1-x))).subs(x, sp.Rational(1,2)), 9)
    expr=(13*x-x*x)/(x+1)*(x+(13-x)/(x+1))-42
    roots(expr,(1,6,3-sp.sqrt(2),3+sp.sqrt(2)))


def check_lecture12_training():
    # 变式 1–3。
    values=sp.solveset(x*x-7*x+10,x,domain=sp.S.Reals)
    assert {1/a+1/b for a,b in product(values,repeat=2)} == {
        sp.Rational(2,5),sp.Rational(7,10),sp.S.One
    }
    equal(x*(10-x)-(t*t-6*t+34), -(x-5)**2-(t-3)**2)
    assert not [(a,b) for a,b in product(range(1,30),repeat=2)
                if a+b+a*b==29 and a*b*(a+b)==168]

    # 专项组 1：倒数、退化、平方倒数的和与积。
    values=sp.solve(2*x*x-9*x+4,x)
    equal(sum(1/v for v in values), sp.Rational(9,4))
    k=sp.Symbol("k", real=True)
    first=(k-1)*x*x-3*x+k
    roots(first.subs(k,1),(sp.Rational(1,3),))
    roots(first.subs(k,0),(-3,0))
    equal(t*t*first.subs(x,1/t),k*t*t-3*t+k-1)
    equal(sp.discriminant(k*t*t-3*t+k-1,t),9-4*k*(k-1))
    roots((k*t*t-3*t+k-1).subs(k,2),(sp.Rational(1,2),1),t)
    roots((k*t*t-3*t+k-1).subs(k,3),(),t)
    for edge in sp.solve(9-4*k*(k-1),k):
        roots((k*t*t-3*t+k-1).subs(k,edge),(3/(2*edge),),t)
    vals=sp.solve(3*x*x-10*x+3,x)
    equal(sp.prod(t-v**-2 for v in vals),t*t-sp.Rational(82,9)*t+1)
    vals=sp.solve(x*x-5*x+6,x)
    equal(sum(1/v for v in vals),sp.Rational(5,6))

    # 专项组 2：判别式、积、平移及各边界。
    assert sp.solve_univariate_inequality(sp.discriminant(x*x-4*x+k,x)>0,k,relational=False) == (
        sp.Interval.open(-sp.oo,4))
    assert sp.reduce_inequalities([sp.discriminant(x*x-7*x+k-2,x)>=0,k-2>0],k).as_set() == (
        sp.Interval.Lopen(2,sp.Rational(57,4)))
    shifted=(x*x-8*x+k).subs(x,t+1)
    equal(shifted,t*t-6*t+k-7)
    assert sp.reduce_inequalities([sp.discriminant(shifted,t)>0,k-7>0],k).as_set() == (
        sp.Interval.open(7,16))
    roots(x*x-6*x+9,(3,))

    # 专项组 3：直接求根而非调用递推公式。
    equal(sum(r*r for r in sp.solve(x*x-6*x+7,x)),22)
    equal(sum(r**3 for r in sp.solve(x*x-4*x+1,x)),52)
    roots(x**3+(6-x)**3-72,(2,4))
    vals=sp.solve(x*x-5*x+4,x)
    assert (sum(r*r for r in vals),sum(r**3 for r in vals)) == (17,65)

    # 二试：有限整数枚举及非负差分解。
    assert not [(a,b,m) for a,b,m in product(range(1,24),repeat=3) if a+b+m==24 and a*b==m*(a+b)]
    p=8-t
    equal(t*t-4*p,(t-4)*(t+8))
    assert sp.reduce_inequalities([t*t-4*p>=0,t>0,p>0],t).as_set() == sp.Interval.Ropen(4,8)
    equal(t*t-2*p-8,(t-4)*(t+6))
    roots(x*x-4*x+4,(2,))
    assert 2+2+2*2==8


def has_pair(values, modulus):
    return any((a+b)%modulus == 0 or (a-b)%modulus == 0 for a,b in combinations(values,2))


def check_lecture13_handout():
    # 例 1–3：模运算周期、奇偶像以及所有小规模奇排列。
    assert all((pow(6,n,60)-pow(3,n,60)-pow(2,n,60)-1)%60==0 for n in range(1,200,2))
    assert {((a+b+c)*(a-b+c)*(a+b-c)*(b+c-a))%16
            for a,b,c in product(range(16), repeat=3)}.isdisjoint({3388%16})
    for n in (1,3,5,7):
        assert all(prod((a-i)**2 for i,a in enumerate(seq,1))%2==0
                   for seq in permutations(range(1,n+1)))
    # 例 4–6：有限选择验证阈值、站位构造以及相邻平方。
    nonprimes=[i for i in range(1,50) if not sp.isprime(i)]
    assert min(max(p) for p in combinations(nonprimes,5)
               if all(gcd(a,b)==1 for a,b in combinations(p,2))) == 49
    line=[41]
    for i in range(2,41,2):
        line += [i,41-i]
    assert sorted(line)==list(range(1,42))
    assert all(sp.isprime(a+b) for a,b in zip(line,line[1:]))
    assert not sp.isprime(line[0]+line[-1])
    assert [n for n in range(1,1000) if square(n*n+5*n+13)] == [4]
    equal(x*x+5*x+13-(x+2)**2,x+9)
    equal((x+3)**2-(x*x+5*x+13),x-4)

    # 例 7–9：周期、同余配对、完全剩余系的必要条件。
    assert {pow(2,n,7) for n in range(3)}=={1,2,4} and pow(2,3,7)==1
    assert 2014==53*38
    population=list(range(-40,-40+54))
    a,b=next((a,b) for a,b in combinations(population,2) if (a-b)%53==0)
    c,d=next((c,d) for c,d in combinations(set(population)-{a,b},2) if (c-d)%38==0)
    assert (a-b)*(c-d)%2014==0
    for n in range(2,201,2):
        residue_total=sum(range(n))
        assert residue_total%n==n//2 and 2*residue_total%n==0

    # 拓展 1–5：真实枚举所有子集、构造核验、精确余数与约分。
    values=(61,181,241,421,541,601)
    assert all(gcd(a,b)==1 for a,b in combinations(values,2))
    assert all(not sp.isprime(sum(p)) for k in range(2,7) for p in combinations(values,k))
    assert max(d for d in sp.divisors(2008) if d*d<=2008)+1==9
    witness=[1,9,17,25,33,41,49,57,2009]
    assert all(sum(part)%8==0 for part in combinations(witness,8))
    assert min(max(2011*s,2012*t) for s,t in product(range(1,10),repeat=2) if (4*s-5*t)%9==0)==10055
    assert 2011*5 == 1789*4 + 223*13 == 10055
    for n in range(2,25):
        value=(100**n-1)//99
        if n==2:
            assert value==101 and sp.isprime(value)
        elif n%2==0:
            assert value>101 and value%101==0
        else:
            assert value == ((10**n-1)//9)*((10**n+1)//11)
    for m in range(1,40):
        reduced={i for i in range(m) if gcd(i,m)==1}
        assert all({(i*a)%m for i in reduced}==reduced for a in reduced)


def check_lecture13_workbook():
    # 基础练习 1–7：三个命题分查，随后枚举组合、数位与余数。
    assert all((b*d)%(a*c)==0 for a,b,c,d in product(range(1,8),repeat=4) if b%a==d%c==0)
    assert any(b*c%a==b%a==0 and c%a!=0 for a,b,c in product(range(1,8),repeat=3))
    assert all((b+c)%a==0 for a,b,c in product(range(1,8),repeat=3) if b%a==c%a==0)
    assert all((i**3-i)%6==0 for i in range(-6,6))
    even=set(range(2,21,2))
    quotients=[]
    for s in range(1,len(even)):
        for first in combinations(even,s):
            a,b=prod(first),prod(even-set(first))
            if a%b==0:
                quotients.append(a//b)
    assert min(quotients)==7
    assert {gcd(10101*(10*a+b),4017) for a,b in permutations(range(1,10),2)}=={39}
    valid=[]
    for y in range(10):
        digits=[9,6,2,y,7,0,7,0,1,5]
        if sum(d*w for d,w in zip(digits,range(10,0,-1)))%11==0:
            valid.append(y)
    assert valid==[7]
    assert set(range(10))-{n*(n+1)//2%10 for n in range(20)}=={2,4,7,9}
    assert pow(2,40,23)==13

    # 复习 1–6：奇幂周期、素因子筛、平方差和相反剩余类。
    assert all((pow(1602,n,2014)+pow(1154,n,2014)-pow(508,n,2014)-pow(234,n,2014))%2014==0
               for n in range(1,2014,2))
    assert {(a-b)%4 for a,b in product(range(4),repeat=2)
            if ((11111+a)*(11111-b)-123456789)%4==0}=={0}
    assert all(any(all(gcd(a,b)==1 for b in range(k,k+10) if b!=a)
                   for a in range(k,k+10)) for k in range(210))
    assert {n for n in range(-1000,1001) if square(n*n-19*n+91)}=={9,10}
    a=sp.symbols("a", positive=True, integer=True)
    for n in ((19+sp.sqrt(4*a*a-3))/2,(19-sp.sqrt(4*a*a-3))/2):
        equal(n*n-19*n+91,a*a)
    assert all(not sp.isprime(4*p+1) for p in sp.primerange(5,1000) if sp.isprime(2*p+1))
    for n in range(1,7):
        assert all(has_pair(values,2*n) for values in combinations(range(2*n),n+2))
        assert not has_pair(range(n+1),2*n)

    # 补充 1–8：分问验值、上下界枚举以及整数方程。
    for k in range(1,21):
        n=41*k
        assert (n*n+n+41)%41==0 and n*n+n+41>41
        n=43*k+1
        assert (n*n+n+41)%43==0
    assert min(100000*a+10000*b+1000*c+321 for a,b,c in permutations(range(4,10),3)
               if (100000*a+10000*b+1000*c+321)%7==0)==468321
    assert min(k for k in range(2,11) if 2000<lcm(*range(1,k+1))-1<3000)==9
    base=10**4-1
    ratios=[sp.Rational(n,base) for n in range(1,base)]
    assert sum(100<=r.q<1000 and sp.n_order(10,r.q)==4 for r in ratios)==900
    assert sum((n*n-n+3)*(n*n+n+3)%5==0 for n in range(1,2013))==1610
    candidates=sorted({sign*d for d in sp.divisors(2009) for sign in (-1,1)})
    assert {sum(p) for p in combinations(candidates,5) if prod(p)==2009}=={41}
    assert (41+9)//5==10
    assert max(sum(i%33==r for i in range(1,2011)) for r in range(33) if 3*r%33==0)==61
    assert [(p,1+isqrt(2*p*p+p+9)) for p in sp.primerange(2,3000)
            if square(2*p*p+p+9)]==[(5,9)]
    equal(2*x*x+x+9-(x+3)**2,x*(x-5))
    equal((2*x-3)**2-(2*x*x+x+9),x*(2*x-13))


def check_lecture13_training():
    assert pow(5,6,84)==1
    assert sum((-3*x-6)%12==0 for x in range(-30,31))==16
    assert [n for n in range(1,1000) if square(n*n+7*n+19)]==[3]
    equal(x*x+7*x+19-(x+3)**2,x+10)
    equal((x+4)**2-(x*x+7*x+19),x-3)
    assert (-47)%9==7
    assert not [x for x in range(24) if (8*x-12)%24==0]
    assert [x for x in range(-40,1) if (15*x+10)%35==0]==[-38,-31,-24,-17,-10,-3]
    assert [x for x in range(18) if (6*x-12)%18==0]==[2,5,8,11,14,17]
    assert [x for x in range(15) if (x%3,x%5)==(2,1)]==[11]
    assert [x for x in range(20) if (x%4,x%5)==(1,2)]==[17]
    assert not [x for x in range(30) if (x%6,x%10)==(1,4)]
    assert max(x for x in range(-140,0) if (x%4,x%5,x%7)==(1,2,3))==-123
    assert all(has_pair(p,9) for p in combinations(range(9),6)) and not has_pair(range(5),9)
    assert len({min(x,(-x)%11) for x in range(11)})==6
    assert all(has_pair(p,10) for p in combinations(range(10),7)) and not has_pair(range(6),10)
    assert max(sum(x%12==r for x in range(1,101)) for r in range(12) if (3*r)%12==0)==9
    for m in range(1,101):
        assert (len({2*i%m for i in range(m)})==m) == bool(m%2)
        assert (sum(range(m))%m==0) == bool(m%2)
    for m in range(1,8):
        assert any(len({(i+p[i])%m for i in range(m)})==m
                   for p in permutations(range(m))) == bool(m%2)
    for count, expected in ((54,False),(55,True)):
        nums=range(count)
        possible=any((a-b)%53==0 and any((c-d)%52==0 for c,d in combinations(set(nums)-{a,b},2))
                     for a,b in combinations(nums,2))
        assert possible==expected
    assert [x for x in range(105) if (x%3,x%5,x%7)==(2,3,2)]==[23]


def verify_cards(data, reviewed):
    cards={q["id"]:q for q in data["questions"]}
    assert cards.keys()==reviewed.keys(), "题库编号与独立验算记录不同"
    for qid,card in cards.items():
        checked="\n".join(card[field] for field in ("stem","answer","level3_solution"))
        assert sha256(checked.encode("utf-8")).hexdigest()==reviewed[qid], (
            f"{qid} 题干、答案或解析已修改，请先重新逐问复核"
        )


def verify_vol2_lec12(data):
    check_lecture12_handout()
    check_lecture12_training()
    cards={q["id"]:q for q in data["questions"]}
    workbook=workbook12_answers()
    assert {qid for qid in cards if qid.startswith("w")}==workbook.keys()
    for qid,answer in workbook.items():
        assert cards[qid]["answer"]==answer, (qid,answer)
    verify_cards(data, REVIEWED_12)
    assert {ext["id"] for ext in data["extensions"]}=={"ext01","ext02","ext03"}
    print("第 2 期第 12 讲：39 题，根的数域、退化分支、证明与拓展示例通过独立验算。")


def verify_vol2_lec13(data):
    check_lecture13_handout()
    check_lecture13_workbook()
    check_lecture13_training()
    verify_cards(data, REVIEWED_13)
    assert {ext["id"] for ext in data["extensions"]}=={"ext01","ext02","ext03"}
    print("第 2 期第 13 讲：49 题，整除、同余、边界枚举与拓展示例通过独立验算。")


# 逐题核对题干、最终结论及分步证明后登记。
REVIEWED_12 = {
    'h01': '444960843fd89c2b692ddfae346c4072cf895b10b9395bac7d04ae4397d974f8',
    'h02': '9c95bb900e2e2c33348467cc0212ff5cc61fa5b42262271685e930186cad9efd',
    'h03': 'c0c10bab89ff36ebc15d2a630b1d5de92e25d7a9bf87b511fb332eb5e8c16b02',
    'h04': 'd17ba2e6af82d90b42227df023c453d390a22258bcf949e573c2393a6a3df7cc',
    'h05': '799d0e9d597cf0a8d148c353560e35250e75d76b48447a05f8b7ac2656546873',
    'h06': '4157d4ab3a09576a416a1199a47c5c9a7caadcd88dde26caa7536fd5214d416e',
    'h07': '9829d134e641a35919c64f04b10f536fd0485f462f53015d5439f7caabce07e5',
    'h08': '63ca81e19d32906345edf82b1d7ef19c2f967e63e868b94a484db7698ec342ec',
    'h09': 'a4435101ce121fbcfb6e89d8254e95ba21f606c6165a8c605d14576a1887ed1b',
    'h10': '51157d2abe1b73d0f56668fe498ce84ae98706e06a4ef228c5aa33d4d8cc4826',
    'h11': 'e162cd4715a988a72c8d342963943f392ae8dc22084d66e22d2f203b832cbe63',
    'h12': 'b9a1f58c68f7991ae9467476437755bca2bf24df89a87c0897ce353947d3052f',
    'h13': 'f5e233c6e7cbd600d5d887285196949f6dc1162d6da5644a955486883f6cfaed',
    'h14': '945ec6775942282f047869d8d2622bc75bb336fbb0b3d3ff2c8db9501e923b7a',
    'h15': '1d86f0b0fef6a5b884d5aabb752a8da1b1d899d015b057904f3b4a249b0a27ab',
    'w01': 'bc71f2ca6cd5d401419dff3efce67e1c0993ab9d3381aa0972729c6d3ce48405',
    'w02': '8c9c9621b23a6e0f3ae7b835ed1d261c95418ade2556c7ed8864fe45645e6f78',
    'w03': 'c5309551914ed533313f367ce4ad2ba39903f562e36b9b1fd290f1e1fcba93da',
    'w04': 'a8a289dab345226f3eb68b5148039938adef33beb6656c4862e86d5c4b8c6213',
    'w05': '9e5eb617008d9cb1d0b046720a3986981eeb8b994e556b70d215d160087e24f8',
    'w06': '47c2ba539e6d7ba9b40f851b9dc88d0292f69a64cfb4120407aff9fd0ce93532',
    'w07': '44022840bd1e517c9562697c2464b33e0301fa231e001f7d122f221a361779af',
    'w08': '7fb82214205a1daecb539191ba366e8d6e3d740f14cec046e542a08c4e3c33b6',
    'w09': '34071226e43f5163464679ae812776d191c66426491f762ccf3caca2e42467e5',
    'w10': 'f261eaa17c29945d1ec93dd6e2bcab1230d681fa76c4d990ba2dcba93f1ebc0e',
    'v01': 'e7dcf8b915714b68773a1502a01bffa373fc129bb3cb42d615f42f8ced6abbb0',
    'v02': '4bdac20256db1ac32365c7bd686197e4a2dd1bc6de3755d0fc20749697c08572',
    'v03': '9763c00a7134a37d2a925214bab246d29999928c713bc37e22415a3b96d6add6',
    'e11': 'afd192e01042d9864a333b96df542f40493638ea5f5538d1b08ccd7a04b80514',
    'e12': 'c62980b7fccae6900c7d22bdc2bde9604b53c9b605aeaadbb615d7f513c04028',
    'e13': 'fa6f24f565ef242b8e81e8ef5d184b9c7cac8b8d18a09c4e7272de03edee0886',
    'e21': '9a791b24d63c097cadd8a14740f9bdfffbcd40c8a7d8179441be081d728a1369',
    'e22': '5c43b872c2840cb046bf2f6caa03db16c32d62d938ac4c87d08b2fa5c4f21efc',
    'e23': '63a0095915684ad032889a2f25409693692e75b14ed14a3e6d11d2244fd21c7f',
    'e31': 'd4ac52ad9ed0027328fce8c283701a14003f29eb29ca86fc65c39bcab3c2f9fe',
    'e32': '29e31c4bd3717a1be4e2e8c1e36f6e0a91dfce1f82321dfeb512f2ff3d6d7d95',
    'e33': '03d357c4b5c337fe20998ece7fe6a5832a9b4710565d8b32bf77accbabc8e740',
    'c01': '501155bd0da0115a0d4b4c2e60888719d9ca5544470b640d7dbfe6caedb84998',
    'c02': '1bcbcb78091cea7af80a1f98330ff8dff3b3bd1ed9736c56275ba657e90d3096',
}
REVIEWED_13 = {
    'h01': '82015e52a79ba1f96e1340154cad0383d6da2a2350cc81401cfd0ddfa05c6974',
    'h02': 'f06a0b24b48d864f26fdf220f1b2798735570360657851745b769d349e89a9b6',
    'h03': 'c5fc529d35f0e1b0bcf6f679172073724abe23ca70d2e5105946095fcb6c24bf',
    'h04': 'fcac24d8ba6ce5cb3509230d89f01f7b49311541715ab48168a431a89b68054b',
    'h05': '17d0340e54f4bfbfd1dd260d18f8a8f9462bf5a4eadecd678a1a02692ed54331',
    'h06': 'a5eb65bd40e4f9f5b886633d1049509411cc09b84ac401d6797e546f9a6da839',
    'h07': '8c335ac8750854ba48cd214b0520c8c5d85af7e60a79d53ea940a53c1716d58e',
    'h08': '29cd6744cda10076d2cf4ebedbce48b379da6e8a17d748570d10363566b451f4',
    'h09': 'd987ad46b3bcf5b74d8fe965e32301b54d4c5780e2128d17ad3498cf0e71b2cc',
    'h10': '65b29feca089a8a0e36965ce9491462386ec6d49278e1f3abc8aacb72db87f57',
    'h11': '43d30fd077ee57aacc03b593342f42cbd3a8ea67f1e8a6eb8075b5a6f8b2fea7',
    'h12': 'f98212a70abe4d7406548704360530495c2268234153496bc471156f04e0778c',
    'h13': '3e6c537f6e5b58b3fdf31e7bac01d892035c37ec7c6044795bb6cfb5e35f1ba5',
    'h14': 'b167ef05b0919f312e26e4a69dab0475b21efca1cecedec53d8dff3dac5f938f',
    'w01': 'b92713b28747954c052dee18d588fe424605becc5139b5b5afdb03b31be0cfec',
    'w02': 'ac448633efa45cd1a2d51c631b3b0fac0e45b08a8b063b2d47e23ca3514edc5c',
    'w03': 'd008f44c475433aecf67bf0df6b56766356de1642d16be9a1b5fb7f2b98a86a4',
    'w04': 'c1c17e852565e715c21350ff063f080be9294cde499993d1ecfa6ee3e08fad71',
    'w05': 'b912fa05d705bbd4d2fc486881bcd27269272502afe23768549752a441fde8f4',
    'w06': '098dac9ac8c0b71600ab4b5a709307e83349a8c851edd1fdd5e000ccd560dd8b',
    'w07': '703215541f71f07f6be5c2d4cc72f83d47dc71dfdb9dd415c777704f62fdbb6c',
    'w08': '3b661303029147ddf5c1b84948769d4d4d193f787868330cd66a187faa505835',
    'w09': '8f1c491a72e017ff47df08351203470740240c0f8741002e5fc819be5b09430b',
    'w10': 'fe4615e983667523db587d1413e1c9ac95fed15072fa51134dda11d96ee4cb07',
    'w11': 'fb1e929281a0c2ec35bd55f3bd963ba2e38e44a5a8bd9131bd96147dae3e5d59',
    'w12': '59308cb29a0628f1ae5e99f94b1efb10943b31a5cb125219a19d86fab07778df',
    'w13': '0c5d89e542c9d69958600bc365452d9cf66ede48b9adcddf1a3d901b4e8eb1a5',
    'w14': 'e358bdd6101bebfee20da6cbb74d74f1411720a8f6a42b8d72bacf4da023df99',
    'w15': 'a3b3185b31e7800014ff3a8df1468c62c4e3c8aa8a3735f811d1157a63b543e1',
    'w16': 'c4771836fc5e72e62367781204bb9bc08d73dc7b49f28424fee75e388f81f51d',
    'w17': '1a8f5b8204409b36bc7519e2b179b4cbebaf6f739e12413e9b411cca53277e19',
    'w18': '6b04301247e17f5859f6e0c7c0d45ef26cbe5abfc057a62650caf92d4daeb219',
    'w19': '6de732c71aa342392a88c4595b66d60421cce7ce4a0f858fffaa6907f421dee7',
    'w20': '16bc1db4dd2ce2da81bb38fc3b4411587ab5075b4b31ff788ed033918bee81ba',
    'w21': 'c9916909a8b6545b6729aaddc0f056f317115397a56c2bbe86cf7d1d8a5b84df',
    'v01': 'c34b3e9cd17a9dbbfe6917fb76ca486f2e95989c0832e699ccccfc7bb299f921',
    'v02': '5b020f0b6ba616d0e1a71187eac94f23ba11e95176dfbafd9fb0e1d6fc5cee7c',
    'v03': '01e758bfd2e90f6f6c5abd9dfc61e3e5676ca474bfa5de1f5c90706ecb2490ef',
    'e11': '6692f62aefa24ca09b047f4fad52d171dfbb8f1297407b4c677fe65aef0cf550',
    'e12': '9198606d0dc803e5e729253942f80561f1a8add04f4a6bc992373e041b688ae8',
    'e13': '730b41f455e4218df688e575a1093c4f2d9ee8a42a89a67b658f1c445cfc1c45',
    'e21': '3501660330ba6d233e0b24287bd46caf03bea5a399a35e7c0f913c5ed3be3cf6',
    'e22': '6b366f6228e9d459ae44eb038cd66b22092f4a0f249ce3c235026c5a13e9f500',
    'e23': 'fbff032426edbf92214568184b09ea61a62e8c9bf77b356655d2e1f0d8464dec',
    'e31': 'c3bf955a46a0f2eb0942cf5db7a40b93d067863507a62784d1951fb6288da8a1',
    'e32': 'eb1d9874c7867c46fbef7340898a3c62ed1d0fb38fb4272de0b9bb1cd0b38438',
    'e33': 'e2e218a377304d992ce5648da9d8bc1e3c821700ff760c87e7f078de240debe5',
    'c01': 'b8f50d112f1d3210c329f59726cb60a17b057769aa7ee5cce0ab80fff58a7f0c',
    'c02': '8252088b11c6e7fab9394d711b2c9b03ef6ea5fd4e1869f1530eb641ec035c3b',
}
