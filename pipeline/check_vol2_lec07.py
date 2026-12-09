"""第 2 期第 7 讲。用精确根式、定义域和边界分类逐题核对发布答案。"""

from hashlib import sha256
from math import isqrt

import sympy as sp


x, y, z, u, v, t = sp.symbols("x y z u v t", real=True)
k = sp.Symbol("k", nonnegative=True)
R = sp.Rational
sqrt = sp.sqrt


def equal(left, right):
    assert sp.simplify(sp.radsimp(left-right)) == 0, (left,right)


def positive(value):
    assert sp.simplify(value).is_positive, value


def numbered(*parts):
    return "\n".join(f"（{index}）{part}" for index, part in enumerate(parts,1))


def inequality(expr, symbol):
    return sp.solve_univariate_inequality(expr, symbol, relational=False)


def integer_root_pairs(radicand):
    """整数根对必有 0≤x,y≤radicand，且两次移项平方给出整数候选。"""
    pairs = []
    for first in range(radicand+1):
        product = radicand*first
        root = isqrt(product)
        if root*root == product:
            second = radicand+first-2*root
            assert second >= 0
            pairs.append((first,second))
    return pairs


def check_handout():
    answers = {}
    pairs = integer_root_pairs(1998)
    assert pairs == [(0,1998),(222,888),(888,222),(1998,0)]
    assert sp.factorint(1998) == {2:1,3:3,37:1}
    for first,second in pairs:
        equal(sqrt(first)+sqrt(second),sqrt(1998))
    answers["h01"] = "$(x,y)=(0,1998),(222,888),(888,222),(1998,0)$。"

    root = sqrt(2003)
    expanded = x*x*y+x*y*y-root*x-root*y+root*x*y-2003
    equal(expanded,(x+y+root)*(x*y-root))
    assert sp.divisors(2003) == [1,2003]
    for first,second in ((1,2003),(2003,1)):
        equal(expanded.subs({x:sqrt(first),y:sqrt(second)}),0)
    answers["h02"] = "$(x,y)=(1,2003)$ 或 $(2003,1)$。"

    t3 = 3**R(1,4)
    equal(1/(1-t3)+1/(1+t3)+2/(1+sqrt(3)),-2)
    r2,r3,r5 = sqrt(2),sqrt(3),sqrt(5)
    equal((-r2+r3+r5)*(r2-r3+r5)*(r2+r3-r5)*(r2+r3+r5),24)
    minus,plus = 2*r3-sqrt(11),2*r3+sqrt(11)
    equal(minus*plus,1)
    assert sp.Pow((minus*plus).expand(),16)*plus == plus
    equal((5+sqrt(6))*(5*r2-2*r3),19*r2)
    equal((3*sqrt(15)-sqrt(10)-2*sqrt(6)+3*r3-r2+18)/(r5+2*r3+1),3*r3-r2)
    answers["h03"] = numbered("$-2$。","$24$。",r"$2\sqrt3+\sqrt{11}$。",r"$19\sqrt2$。",r"$3\sqrt3-\sqrt2$。")

    equal(1/(r3-r2),r3+r2)
    equal(3/(sqrt(10)+sqrt(7)),sqrt(10)-sqrt(7))
    equal(r2/(sqrt(6)+2),r3-r2)
    equal((sqrt(7)-2)/(sqrt(7)+2),(11-4*sqrt(7))/3)
    answers["h04"] = numbered(r"$\sqrt3+\sqrt2$。",r"$\sqrt{10}-\sqrt7$。",
                              r"$\sqrt3-\sqrt2$。",r"$\frac{11-4\sqrt7}{3}$。")

    equal((sqrt(k+1)-sqrt(k))*(sqrt(k+1)+sqrt(k)),1)
    finite = [sqrt(i+1)-sqrt(i) for i in range(1,2014)]
    equal(sum(finite),sqrt(2014)-1)
    answers["h05"] = r"$\sqrt{2014}-1$。"

    assert sp.solveset(t-2,t,domain=sp.Interval(0,sp.oo)) == sp.FiniteSet(2)
    equal((t*t-1)/(t+1)-(t*t-4)/(t-2),-3)
    assert inequality(x>=3,x)-sp.FiniteSet(7) == sp.Interval.Ropen(3,7)|sp.Interval.open(7,sp.oo)
    answers["h06"] = r"$-3$，原式定义域为 $x\ge3$ 且 $x\ne7$。"

    positive((2+sqrt(6))**2-(sqrt(3)+sqrt(7))**2)
    positive((2*sqrt(11))**2-(sqrt(10)+sqrt(12))**2)
    positive(sp.radsimp(1/(sqrt(7)-sqrt(6))-1/(sqrt(6)-sqrt(5))))
    positive((sqrt(14)-sqrt(12))-(sqrt(15)-sqrt(13)))
    answers["h07"] = numbered("填 $>$。","填 $<$。","填 $>$。","填 $<$。")

    positive((2*sqrt(2011))**2-(sqrt(2012)+sqrt(2010))**2)
    equal((sqrt(2012)-sqrt(2010))*(sqrt(2012)+sqrt(2010)),2)
    positive(sqrt(5)-2)
    for n in (R(4),R(9,2),R(7),R(200)):
        aa, bb, cc = 1/n-1/(n+1),1/sqrt(n)-1/sqrt(n+1),1/(n*(sqrt(n)+sqrt(n+1)))
        positive(bb-aa)
        positive(cc-bb)
    alpha,beta = sp.symbols("alpha beta", positive=True)
    equal((1/alpha-1/beta)*(alpha*beta*(alpha+beta)),beta*beta-alpha*alpha)
    # 当 r>=4，两平方根分别至少为 2 和 sqrt(5)，倒数和严格小于 1。
    positive(1-1/R(2)-1/sqrt(5))
    answers["h08"] = numbered("$A>B$。","$a<b<c$。")

    plus,minus = 9+sqrt(13),9-sqrt(13)
    a,b = plus-sp.floor(plus),minus-sp.floor(minus)
    equal(a*b-3*a+4*b+8,8)
    answers["h09"] = "$8$。"

    power = sp.Symbol("power", positive=True)
    equal(sqrt(6*power/(50*power)),sqrt(3)/5)
    for n in (1,2,5):
        top = sum(i*(2*i)*(3*i) for i in range(1,n+1))
        bottom = sum(i*(5*i)*(10*i) for i in range(1,n+1))
        equal(sqrt(R(top,bottom)),sqrt(3)/5)
    answers["h10"] = r"$\frac{\sqrt3}{5}$。"

    assert sp.solveset(x*x+x**-2-2,x,domain=sp.S.Reals-sp.FiniteSet(0)) == sp.FiniteSet(-1,1)
    original = (sqrt(1+x*x+x**4)-sqrt(1+x**4))/x
    equal(original.subs(x,1),sqrt(3)-sqrt(2))
    equal(original.subs(x,-1),sqrt(2)-sqrt(3))
    positive(sqrt(3)-sqrt(2))
    answers["h11"] = r"最大值为 $\sqrt3-\sqrt2$，仅在 $x=1$ 时取得。"

    equal(sqrt(2)/(sqrt(2)+sqrt(3)-sqrt(5)),(sqrt(6)+3+sqrt(15))/6)
    equal(sqrt(6)/(sqrt(7)-sqrt(3)-2),-(sqrt(14)+sqrt(6)+2*sqrt(2))/4)
    answers["h12"] = numbered(r"$\frac{\sqrt6+3+\sqrt{15}}{6}$。",r"$-\frac{\sqrt{14}+\sqrt6+2\sqrt2}{4}$。")

    equal((1+3*t)-(1+t)**2,t*(1-t))
    assert inequality(t*(1-t)>0,t) == sp.Interval.open(0,1)
    equal(sqrt(1+3*0),1)
    equal(sqrt(1+3*1),2)
    answers["h13"] = "选 A，$p>5$。"

    assert 5**6 < 2**15 < 3**10
    answers["h14"] = r"$\sqrt[5]5<\sqrt2<\sqrt[3]3$。"
    return answers


def check_workbook():
    answers = {}
    assert inequality(x-1>=0,x) == sp.Interval(1,sp.oo)
    assert inequality(1-x>=0,x) == sp.Interval(-sp.oo,1)
    assert inequality(x-1>0,x) == sp.Interval.open(1,sp.oo)
    denominator_zeros = sp.solveset(sqrt(x)-1,x,domain=sp.Interval(0,sp.oo))
    assert denominator_zeros == sp.FiniteSet(1)
    assert sp.Interval(0,sp.oo)-denominator_zeros == sp.Interval.Ropen(0,1)|sp.Interval.open(1,sp.oo)
    answers["w01"] = numbered(r"$x\ge1$。",r"$x\le1$。","$x>1$。",r"$x\ge0$ 且 $x\ne1$。")

    equal(sqrt(R(1,2)),sqrt(2)/2)
    equal(sqrt(4*k),2*sqrt(k))
    equal(1/sqrt(3),sqrt(3)/3)
    assert sp.gcd(t*t+1,sp.diff(t*t+1,t)) == 1
    answers["w02"] = r"$\sqrt{a^2+1}$。"

    degree = [sp.minimal_polynomial(expr,t).as_poly(t).degree()
              for expr in (sqrt(18),sqrt(3)-1,sqrt(9),-sqrt(27))]
    assert degree == [2,2,1,2]
    assert [sp.simplify(expr/sqrt(3)).is_Rational for expr in (sqrt(18),sqrt(3)-1,sqrt(9),-sqrt(27))] == [False,False,False,True]
    answers["w03"] = "选 D。"

    value, = sp.solve((3*t-5)-(t+7),t)
    assert value == 6
    assert 3*value-5 == value+7 == 13
    answers["w04"] = "$6$。"

    feasible = sp.solveset(x*x-9,x,domain=sp.S.Reals)-sp.FiniteSet(3)
    assert feasible == sp.FiniteSet(-3)
    value, = feasible
    supplied_y = ((sqrt(x*x-9)-sqrt(9-x*x)+1)/(x-3)).subs(x,value)
    equal(5*value+6*supplied_y,-16)
    answers["w05"] = "$-16$。"

    expressions = [
        sqrt(2)+sqrt(3)-sqrt(5),3*sqrt(3)-3-sqrt(3),
        sqrt(63)+sqrt(28)-5*sqrt(7),(sqrt(8)+sqrt(18))/2-sqrt(4)-sqrt(9),
    ]
    assert [sp.simplify(term)==0 for term in expressions] == [False,False,True,False]
    answers["w06"] = "选 C。"

    equal(sqrt(32)-sqrt(2),3*sqrt(2))
    answers["w07"] = r"$3\sqrt2$。"
    equal(9*sqrt(3)+7*sqrt(12)-5*sqrt(48)+2*sqrt(R(1,3)),11*sqrt(3)/3)
    answers["w08"] = r"$\frac{11\sqrt3}{3}$。"
    equal(3*sqrt(R(4,3))-(sqrt(R(1,2))+R(3,4)*sqrt(12)-4*sqrt(R(1,8))),(sqrt(3)+sqrt(2))/2)
    answers["w09"] = r"$\frac{\sqrt3+\sqrt2}{2}$。"

    quotient = ((x*x+4*x+3)/(x*x-2*x+1))/((x+3)/(x*x-1))-1/(x-1)
    excluded = set(sp.solve(x*x-2*x+1,x))
    excluded.update(sp.solve(x*x-1,x))
    excluded.update(sp.solve(x+3,x))
    assert excluded == {-3,-1,1}
    equal(quotient,(x*x+2*x)/(x-1))
    equal(quotient.subs(x,1+sqrt(2)),4+5*sqrt(2)/2)
    answers["w10"] = r"$4+\frac{5\sqrt2}{2}$。化简式为 $\frac{x^2+2x}{x-1}$，要求 $x\ne-3,-1,1$。"

    equal((sqrt(10)+sqrt(2)-sqrt(5))**2-(sqrt(10)-sqrt(2)+sqrt(5))**2,8*sqrt(5)-20*sqrt(2))
    equal((1+sqrt(k))*(1-sqrt(k))*(1+k+sqrt(k))*(1+k-sqrt(k)),1-k**3)
    equal((sqrt(2)+sqrt(3)+sqrt(5))*(3*sqrt(2)+2*sqrt(3)-sqrt(30))+2,14)
    sum1 = sqrt(10)+sqrt(14)
    sum2 = sqrt(15)+sqrt(21)
    equal((sum1-sum2)/(sum1+sum2),2*sqrt(6)-5)
    answers["w11"] = numbered(r"$8\sqrt5-20\sqrt2$。",r"$1-x^3$（$x\ge0$）。","$14$。",r"$2\sqrt6-5$。")

    equal((sqrt(3)+sqrt(5))/(3-sqrt(6)-sqrt(10)+sqrt(15)),sqrt(3)+sqrt(2))
    answers["w12"] = r"$\sqrt3+\sqrt2$。"
    given_a = -2+sqrt(2)
    equal(1+1/(2+1/(3+given_a)),sqrt(2))
    answers["w13"] = r"$\sqrt2$。"

    positive(10-(sqrt(3)+sqrt(2))**2)
    positive((sqrt(7)+1)**2-10)
    for value in (R(3,2),2,10):
        low,mid,high = (sqrt(value+i+1)-sqrt(value+i) for i in (-1,0,1))
        positive(low-mid)
        positive(mid-high)
    positive((2+sqrt(3))**2-(sqrt(5)+sqrt(2))**2)
    answers["w14"] = numbered("$c<a<b$。","$x>y>z$。",r"$-\sqrt5-\sqrt2>-2-\sqrt3$。")

    positive(sp.radsimp((sqrt(7)+sqrt(3))/(sqrt(7)-sqrt(3))-(sqrt(5)+1)/(sqrt(5)-1)))
    answers["w15"] = r"$\frac{\sqrt5+1}{\sqrt5-1}<\frac{\sqrt7+\sqrt3}{\sqrt7-\sqrt3}$。"

    aa,bb,cc = sp.symbols("aa bb cc",positive=True)
    equal(sqrt(aa)+1/sqrt(bb*cc),sqrt(aa)*(1+1/sqrt(aa*bb*cc)))
    denominator = (sqrt(k)+5)*(sqrt(k)+6)
    assert denominator.is_positive
    equal(((sqrt(k)+5)/(sqrt(k)+6)-(sqrt(k)+4)/(sqrt(k)+5))*denominator,1)
    answers["w16"] = numbered("$a<b<c$。",r"$\frac{\sqrt a+4}{\sqrt a+5}<\frac{\sqrt a+5}{\sqrt a+6}$，其中 $a\ge0$。")

    # 三个正量是三角不等式给出的边长差。
    triangle_sub = {x:u+v,y:v+t,z:t+u}
    for value in (x+y-z,-x+y+z,x-y+z):
        assert value.subs(triangle_sub) in {2*u,2*v,2*t}
    equal((x+y-z)-(x-y-z)+(y-z-x),3*y-x-z)
    answers["w17"] = "$3b-a-c$。"

    radicand = 2005*2006*2007*2008+1
    assert isqrt(radicand)**2 == radicand
    assert isqrt(radicand)-2006**2 == 2005
    answers["w18"] = "$2005$。"

    fixed, = (root for root in sp.solve(x*x-x-1,x) if root.is_positive)
    equal(sqrt(1+fixed),fixed)
    equal(sp.rem(x**4-x**3-x-1,x*x-x-1,x),0)
    answers["w19"] = "$0$。"

    values = sp.solve([y-2*x+1,16-x*x],(x,y))
    assert values == [(-4,-9),(4,7)]
    valid = [(m,n) for m,n in values if m<4]
    assert valid == [(-4,-9)]
    m,n = valid[0]
    equal(sqrt(1/(m*n+n-2)),R(1,5))
    answers["w20"] = r"$\frac15$。"

    original_m = 2007+2006**2
    equal(sqrt((2006-original_m)**2)+sqrt(original_m-2007),original_m)
    assert sp.solveset(sqrt(x-2007)-2006,x,domain=sp.Interval(2007,sp.oo)) == sp.FiniteSet(original_m)
    answers["w21"] = "$2007$。"

    equal(sum(1/(sqrt(n)+sqrt(n+3)) for n in range(8,30,3)),2*sqrt(2)/3)
    answers["w22"] = r"$\frac{2\sqrt2}{3}$。"
    return answers


def check_new_problems():
    answers = {}
    equal(sqrt(27)+sqrt(12),sqrt(75))
    assert sp.solveset(sqrt(x)+sqrt(12)-sqrt(75),x,domain=sp.S.Reals) == sp.FiniteSet(27)
    answers["v01"] = "$x=27$。"
    equal(1/(sqrt(7)-sqrt(5)),(sqrt(7)+sqrt(5))/2)
    answers["v02"] = r"$\frac{\sqrt7+\sqrt5}{2}$。"
    positive((2*sqrt(20))**2-(sqrt(19)+sqrt(21))**2)
    answers["v03"] = r"$\sqrt{19}+\sqrt{21}<2\sqrt{20}$。"

    assert inequality(x+2>=0,x)&inequality(3-x>0,x) == sp.Interval.Ropen(-2,3)
    answers["e11"] = r"$-2\le x<3$。"
    equal(sqrt(50)-2*sqrt(8)+sqrt(18),4*sqrt(2))
    answers["e12"] = r"$4\sqrt2$。"
    assert sp.solveset(sqrt(x+5)-(x-1),x,domain=sp.S.Reals) == sp.FiniteSet(4)
    answers["e13"] = "$x=4$。"

    equal(sqrt(3)/(sqrt(7)+sqrt(3)),(sqrt(21)-3)/4)
    answers["e21"] = r"$\frac{\sqrt{21}-3}{4}$。"
    equal(sum(1/(sqrt(3*n+1)+sqrt(3*n+4)) for n in range(1,7)),(sqrt(22)-2)/3)
    answers["e22"] = r"$\frac{\sqrt{22}-2}{3}$。"
    equal(1/(sqrt(2)+sqrt(3)-sqrt(5)),(2*sqrt(3)+3*sqrt(2)+sqrt(30))/12)
    answers["e23"] = r"$\frac{2\sqrt3+3\sqrt2+\sqrt{30}}{12}$。"

    assert 5**2 < 3**3
    answers["e31"] = r"$\sqrt[3]5<\sqrt3$。"
    equal((sqrt(k+1)-sqrt(k))*(sqrt(k+1)+sqrt(k)),1)
    equal((sqrt(k+2)-sqrt(k+1))*(sqrt(k+2)+sqrt(k+1)),1)
    positive((sqrt(k+2)-sqrt(k)).subs(k,0))
    assert inequality(x+2>x,x) == sp.S.Reals
    answers["e32"] = r"$\sqrt{t+1}-\sqrt t>\sqrt{t+2}-\sqrt{t+1}$。"
    equal((1+k)+(1+(4-k)),6)
    equal((u+v)**2+(u-v)**2,2*(u*u+v*v))
    equal(sqrt(1+2)+sqrt(1+2),2*sqrt(3))
    for value in (0,1,3,4):
        positive(2*sqrt(3)-(sqrt(1+value)+sqrt(5-value)))
    answers["e33"] = r"最大值 $2\sqrt3$，在 $a=b=2$ 时取得。"
    return answers


def check_challenges():
    answers = {}
    for m in (1,2,3,8):
        pairs = integer_root_pairs(6*m*m)
        assert pairs == [(6*j*j,6*(m-j)**2) for j in range(m+1)]
        for left,right in pairs:
            equal(sqrt(left)+sqrt(right),m*sqrt(6))
    j,m = sp.symbols("j m",nonnegative=True,integer=True)
    equal(sqrt(6*j*j)+sqrt(6*m*m),(j+m)*sqrt(6))
    answers["c01"] = r"恰有 $m+1$ 个，全部为 $(6j^2,6(m-j)^2)$，其中 $j=0,1,\ldots,m$。"

    s = sp.Symbol("s",real=True)
    equal((x*x+x**-2)-2,(x-1/x)**2)
    assert sp.solveset(x*x+x**-2-2,x,domain=sp.S.Reals-sp.FiniteSet(0)) == sp.FiniteSet(-1,1)
    equal((sqrt(x**4+s*x*x+1)-sqrt(x**4+1))*(sqrt(x**4+s*x*x+1)+sqrt(x**4+1)),s*x*x)
    f = (sqrt(x**4+s*x*x+1)-sqrt(x**4+1))/x
    t = sp.Symbol("t",nonnegative=True)
    equal(((sqrt(2+t)-sqrt(2))*(sqrt(2+t)+sqrt(2))),t)
    for parameter in (-2,-1,0,1,3):
        bound = abs(sqrt(parameter+2)-sqrt(2))
        if parameter:
            optimizer = 1 if parameter>0 else -1
            equal(f.subs({s:parameter,x:optimizer}),bound)
            for value in [-3,-1,R(-1,2),R(1,2),1,3]:
                if value != optimizer:
                    positive(bound-f.subs({s:parameter,x:value}))
        else:
            equal(f.subs(s,0),0)
    answers["c02"] = r"最大值为 $|\sqrt{s+2}-\sqrt2|$。$s>0$ 时仅 $x=1$ 取等，$-2\le s<0$ 时仅 $x=-1$ 取等，$s=0$ 时所有 $x\ne0$ 都取等。"
    return answers


def check_demonstrations():
    assert sp.solveset(sqrt(2*x+3)-x,x,domain=sp.S.Reals) == sp.FiniteSet(3)
    equal(sum(1/(sqrt(2*j+1)+sqrt(2*j+3)) for j in range(1,4)),(3-sqrt(3))/2)
    positive((2*sqrt(8))**2-(sqrt(6)+sqrt(10))**2)


def verify(data):
    bank = {question["id"]: question for question in data["questions"]}
    assert len(bank) == len(data["questions"]), "题号重复"
    answers = check_handout() | check_workbook() | check_new_problems() | check_challenges()
    assert bank.keys() == answers.keys() == REVIEWED.keys(), "题号与清点表不一致"
    for key, expected in answers.items():
        question = bank[key]
        fingerprint = sha256(question["stem"].encode()).hexdigest()
        assert fingerprint == REVIEWED[key], f"{key} 题干变动，需要和原图及独立算式重新核对"
        assert question["answer"] == expected, f"{key} 发布答案与独立验算不一致：{expected}"
    check_demonstrations()
    print(f"第 2 期第 7 讲：{len(bank)} 题及 3 个拓展示例通过独立验算。")


REVIEWED = {
    "h01": "e21274302486882c1570d7fd18b2a9599090e1e8e42e9e5b77622539650e40a9",
    "h02": "d08aeddc5d87f8f66d9e0dde071c34a2d68db95158a01668cfd9ff7161b0b4f9",
    "h03": "bd4d74950dd092edf2e4c8a69bf16c82382c3e71096d46fadf57695d36d7784e",
    "h04": "0feb6d1e597cd64049d33b759b67bb97271dbf5185faf17b195e4d7ccfee8f98",
    "h05": "365ac430989a91119817763beecf2c3d3f8c3d7b702394366b1acb7ba4e08df7",
    "h06": "1043ce8ae5971fb278087ebb7306f2af65010410ca3e7e82a725a55a12a164d5",
    "h07": "219377e73851abd536f639ead6dc7a88233dcc9b2c0c9a74a8875e19efd35024",
    "h08": "461f04c2eb409960f955ed4c92801d85de3002e3d36d2db21fd85ce52a02349b",
    "h09": "13a6090b17cf2edbac21e91d76033c848c6da8cfb86202bd91eca7ad8f03d2e3",
    "h10": "c100ceb477317c4691c30f5658c2950bb941a650b93e154307e51ba58863e4a2",
    "h11": "de586fa0aa32eb4107e0beaa69107f846261ff29cfba2936b1022de726b2b1c4",
    "h12": "c66f34d9e7d9b79578294c8f5032c0457c119ee718fbfb37071afeb5fa53c64d",
    "h13": "95b64ccd62b02f11276664248607a28b47e84c036dbf1e691c7b164bd9dce7c0",
    "h14": "3c75eba15bbd626c566cb71d590ab00f2497d833256b784c4b5f244c8f8e6aa2",
    "w01": "8540e3ba534e912c2428319aec85659dc71098302c8f13c6da9fead6886c643a",
    "w02": "0967c1a7b4a6cd8552a410bac2e007077252aa887c9c37ff5aa4a1fd4ae98287",
    "w03": "71e371deb06be2ee719f785dc3bc29a00147f5f2c4d062d1f50e9f4e212038a2",
    "w04": "4501b062fed1024139fc3b365cf65c9410b657e041281fd2a06686551cce1fd7",
    "w05": "b8008bd800dd31de2a2df01f5843e02a643159378daa7761e510a0416104420b",
    "w06": "d037054e05efd55223fcf7045fd66679da3fed4f2bafdc44902eb12bcffad101",
    "w07": "c09841e157fe750319abbb49b704f20919efcff7b01ff31830ad719e19ac3191",
    "w08": "21fb163f904138886220ca1b0a8f19b4265ba696e711758acba6278629ed4a7a",
    "w09": "cee883d321961ac34cb486a8a03ca61ab472e136ed74497e1027f82be239f88f",
    "w10": "ca935f3bebe523a642c76bfe690a4c14d034010160fd99d623bb9575d0307be0",
    "w11": "0f3f5c38e9ff6dbf459e5df395ad32cdf24acc9fa7eb81d07311e49907fefa5f",
    "w12": "32c7f0468987a7b3f2fc55e2cf07e40bb3a1774a7e3c3e21972bb4ba97c8ef69",
    "w13": "004f8deac870684bbd73a5ed35aef1804c632303534d196a51769ff05461070e",
    "w14": "5daf4a848a694eeda12cde47b35c9a119453835325889c4026c3309d0792b7a3",
    "w15": "2737972b6b4910baac911ff7ef8fb810a44e19377132591efdf282364c6949a0",
    "w16": "48bd296d21727110e7b8b072d9e9a8947141a66344b90eb199a88ef1f49a2677",
    "w17": "9b441dbb0930bd774386b877f2e5b1a9007e04c67f6ada30b92b7309975805dc",
    "w18": "6dda7866dca7cbfd086a73431ed5b32427232fc5099853f05938620153bf4d15",
    "w19": "233937960f00e755970fd7e02ef4f432ff42f77471f53bbe79815c321b9483fc",
    "w20": "3bbca538b2b1e3fbff7aba9b5b0555adff751084ad708d58b4fc21ff30370b1e",
    "w21": "b2b5ef4c91ace4325446ec7db46aff6952ea5a9d62d75679fe18a1d78f1b7208",
    "w22": "1f2a58e612388284808652292d1f8a262a4e1a9175dec20f1729315e89f0d35b",
    "v01": "122d7f5fe305656914afed899361f5ef662f03ee8ce290cc26f8887858b65451",
    "v02": "05f9e94692697fb35bb6260ad9da331dc92a9b48644da1651390c4cddf87dc07",
    "v03": "1c2b69a5c7bf2a80f4f1d5d89f7e4f919af791c909ff7a003468e48cb767b71a",
    "e11": "7f093965fe29aaea89b9459e705fd3bc7a9d13033003e3638c9a7f63e2a4482f",
    "e12": "c9755a8db08e9ae08db86f31dde91ffee22283739d4ae1ee4a417ff11827cd98",
    "e13": "0158f90af3540cacb0ae95b58c42836315006ca7dab482310b38247c9c8378c8",
    "e21": "125e2c357370545af2f541353f97c25b68aa1139de536d7c9856fb783fb984c6",
    "e22": "bf790300f72729e6029bc3441d829e1e604e063182bec53fbfc56dff32efdba3",
    "e23": "9c2b620947f268612b3a2d716fc2f4890a889a8b062a2b0f191b9e96262dad86",
    "e31": "570e3d03bb27c66c88d63ae51875a5547908d473557039e290a88f13e0600be2",
    "e32": "2165a7078d973ca5f04cfdb476d495f918f5f3634da3a3a9c0c2b80cb4f784f1",
    "e33": "b0687ff1b10c0bb024add447abc5cd9b637604b563807cc597183abfaf599aa8",
    "c01": "1437d4bfba21e3bc33fed46a5b1914f2a67eb10dd71504cf3d64d50a0d6b3ea4",
    "c02": "de488e80b5b339a094855d0b4b978013cd841209f38f71b791e720e63058fafb",
}
