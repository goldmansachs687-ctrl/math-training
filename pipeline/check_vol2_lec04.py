"""第 2 期第 4 讲。独立核对整式余式、参数分支、最值及恒等式。"""

from hashlib import sha256
from itertools import product

import sympy as sp


a, b, c, d, x, y, z, s, p, t, u, v = sp.symbols("a b c d x y z s p t u v", real=True)
R = sp.Rational


def identity(left, right=0):
    assert sp.expand(left - right) == 0, (left, right)


def numeric(value):
    return "$" + sp.latex(value) + "$。"


def moments(values):
    return [(a*x**k + b*y**k).subs(values) for k in range(1, 5)]


def check_handout():
    scores = {}

    condition = b*b+c*c-4*a*c+6*c+1
    identity(condition.subs(a,1-b-c),(b+2*c)**2+(c+1)**2)
    real_values = sp.solve([a+b+c-1,b+2*c,c+1],(a,b,c))
    assert real_values == {a:0,b:2,c:-1}
    identity(condition.subs(real_values))
    complex_values = {a:2-2*sp.I,b:-2+2*sp.I,c:1}
    identity((a+b+c).subs(complex_values),1)
    identity(condition.subs(complex_values))
    identity((a*b*c).subs(complex_values),8*sp.I)
    scores["h01"] = f"$abc={(a*b*c).subs(real_values)}$。"

    quotient, remainder = sp.div(6*x**4+11*x**3-7*x*x-3*x-7,3*x*x+4*x-7,x)
    assert quotient == 2*x*x+x+1 and remainder == 0
    scores["h02"] = numeric(remainder)

    identity(a**4+a*b+b**4,(a*a+b*b)**2+a*b-2*(a*b)**2)
    reduced = 1+p-2*p*p
    interval = sp.Interval(-R(1,2),R(1,2))
    candidates = [interval.start,interval.end,*sp.solve(sp.diff(reduced,p),p)]
    low = min(reduced.subs(p,value) for value in candidates if value in interval)
    assert low == 0 and sp.solveset(reduced-low,p,domain=interval) == sp.FiniteSet(-R(1,2))
    assert set(sp.solve([a+b,a*a+b*b-1],(a,b))) == {
        (-sp.sqrt(2)/2,sp.sqrt(2)/2),(sp.sqrt(2)/2,-sp.sqrt(2)/2),
    }
    scores["h03"] = r"最小值为 $0$，且在 $(a,b)=(\frac{\sqrt2}{2},-\frac{\sqrt2}{2})$ 或 $(-\frac{\sqrt2}{2},\frac{\sqrt2}{2})$ 时取得。"

    equivalence = sp.groebner([x+y-a-b,x*x+y*y-a*a-b*b],x,y,a,b,domain=sp.QQ)
    for coefficient in sp.Poly((t-x)*(t-y)-(t-a)*(t-b),t).all_coeffs():
        assert equivalence.reduce(coefficient)[1] == 0
    for left, right in (((2,3),(3,2)),((4,4),(4,4))):
        assert sum(value**2014 for value in left) == sum(value**2014 for value in right)
    scores["h04"] = "$x^{2014}+y^{2014}=a^{2014}+b^{2014}$。"

    real_root, = sp.real_roots(a**3+3*a*a+3*a+2)
    scores["h05"] = numeric(sum((real_root+1)**j for j in (2012,2013,2014)))

    conditions = (
        a**4-b**4-c**4+b*b*c*c,
        b**4-c**4-a**4+a*a*c*c,
        c**4-a**4-b**4+a*a*b*b,
    )
    identity(conditions[0]+conditions[1],c*c*(a*a+b*b-2*c*c))
    identity(conditions[0]+conditions[2],b*b*(a*a+c*c-2*b*b))
    assert sp.solve([u+v-2*t,u+t-2*v],(u,v)) == {u:t,v:t}
    for expression in conditions:
        identity(expression.subs({b:a,c:a}))
    scores["h06"] = r"$\triangle ABC$ 为等边三角形。"

    identity(t*(9*t+2)-2*t,(3*t)**2)
    for length in (1,2,3,8):
        assert int("1"*(2*length))-int("2"*length) == int("3"*length)**2
    scores["h07"] = "等式对每个正整数 $n$ 都成立。"

    partition = ((0,3,5,6),(1,2,4,7))
    assert sorted(partition[0]+partition[1]) == list(range(8))
    polynomials = [sum((x+i)**2 for i in block) for block in partition]
    identity(*polynomials)
    scores["h08"] = "能。把偏移量 $0,3,5,6$ 分为一组，$1,2,4,7$ 分为另一组。"

    identity(3*(a+b)*(b+c)*(c+a),(a+b+c)**3-a**3-b**3-c**3)
    scores["h09"] = "等式为恒等式。"

    identity(a**3+b**3-c**3-(a+b-c)**3,3*(a+b)*(c*(a+b-c)-a*b))
    example = {a:1,b:-1,c:2,d:-2}
    identity((a+b-c-d).subs(example))
    identity((a**3+b**3-c**3-d**3).subs(example))
    assert (a**2014+b**2014-c**2014-d**2014).subs(example) != 0
    identity((t-a)*(t+a)-(t-c)*(t+c),-(a-c)*(a+c))
    scores["h10"] = r"原命题一般不成立。若 $a+b=c+d\ne0$，则成立。若共同和为零，按实数范围，结论成立当且仅当 $|a|=|c|$。"

    identity((a*x**3+b*y**3),(x+y)*(a*x*x+b*y*y)-x*y*(a*x+b*y))
    sv,pv = sp.Matrix([[49,-7],[133,-49]]).inv() * sp.Matrix([133,406])
    weights = (7*sv-49)/pv
    assert (sv,pv,weights) == (R(5,2),-R(3,2),21)
    assert moments({x:3,y:-R(1,2),a:5,b:16}) == [7,49,133,406]
    scores["h11"] = numeric(1995*sv+6*pv-R(17,2)*weights)

    metric = x*x+y*y+z*z-x*y-y*z-z*x
    identity((x-y)**2+(y-z)**2+(z-x)**2,2*metric)
    identity((p+u)**2+p*p+u*u-R(3,2)*(p+u)**2,R(1,2)*(p-u)**2)
    optimum = sp.sqrt(16/R(3,2))
    assert optimum == 4*sp.sqrt(6)/3
    sample = {x:-optimum/2,y:0,z:optimum/2}
    assert metric.subs(sample) == 8
    scores["h12"] = r"$A$ 的最大值为 $\frac{4\sqrt6}{3}$，当间距均为 $\frac{2\sqrt6}{3}$ 时取得。"

    identity(a**4+b**4+(a+b)**4,2*(a*a+a*b+b*b)**2)
    scores["h13"] = "等式为恒等式。"

    equality_for_abs_sum(2,4)
    scores["h14"] = "最小值为 $4$，在 $(-1,-1,2)$ 的各排列处取得。"

    quantities = (x+y-2*z,y+z-2*x,z+x-2*y)
    identity(sum(quantities))
    identity(sum(term**3 for term in quantities),3*sp.prod(quantities))
    scores["h15"] = "等式为恒等式。"
    return scores


def equality_for_abs_sum(given_product,optimum):
    identity((p+u)**3-4*p*u*(p+u),(p+u)*(p-u)**2)
    equal = sp.real_root(R(given_product,2),3)
    assert equal > 0 and (-equal)*(-equal)*(2*equal) == given_product
    assert sum(map(abs,(-equal,-equal,2*equal))) == optimum


def check_workbook():
    scores = {}
    scores["w01"] = numeric(sp.rem(x**8-7*x**4+11,x*x+x-1,x))
    unique_root, = sp.real_roots(x**3+2*x*x+2*x+1)
    scores["w02"] = numeric(sum(unique_root**k for k in (2008,2011,2014)))

    expr = x**4-x*y**3-x**3*y-3*x*x*y+3*x*y*y+y**4
    scores["w03"] = numeric(sp.expand(expr.subs(x,y+1)))

    relations = sp.groebner([a+b+c,a*a+b*b+c*c-1],a,b,c,domain=sp.QQ)
    pair_value = relations.reduce(a*b+b*c+c*a)[1]
    fourth_value = relations.reduce(a**4+b**4+c**4)[1]
    assert (pair_value,fourth_value) == (-R(1,2),R(1,2))
    scores["w04"] = r"（1）$-\frac12$。"+"\n"+r"（2）$\frac12$。"

    identity(a**3+b**3-(a+b)**3,-3*a*b*(a+b))
    odd_sum = a**19+b**19+(-a-b)**19
    for value in ({a:0},{b:0},{a:-b}):
        identity(odd_sum.subs(value))
    scores["w05"] = "$0$。"

    values = sp.solve([a+b-c,b+c-d,d+a-b],(a,b,d))
    expr = (a+b)*(b+c)*(c+d)*(d+a)
    identity(expr.subs(values),24*c**4)
    assert expr.subs(values).subs(c,1) == 24
    assert all(expr.subs(values).subs(c,n) >= 24 for n in range(1,8))
    scores["w06"] = "$24$，在 $c=1$ 时取得。"

    scores["w07"] = numeric(sp.rem(9*x**4+12*x**3-3*x*x-7*x+2010,3*x**3-x-1,x))
    factor_scales = sp.solve((2*t)**2+(3*t)**2+(5*t)**2-(2*t)*(3*t)*(5*t),t)
    scale, = (solution for solution in factor_scales if solution != 0)
    scores["w08"] = numeric(10*scale)

    metric = a*a+b*b+c*c-a*b-b*c-c*a
    identity(2*metric,(a-b)**2+(b-c)**2+(c-a)**2)
    values = sp.solve([a-b,b-c,a+2*b+3*c-12],(a,b,c))
    assert values == {a:2,b:2,c:2}
    scores["w09"] = numeric((a+b*b+c**3).subs(values))

    equation = s*s - 2*((1-s)/2)**2 - R(7,2)
    viable, = (candidate for candidate in sp.solve(equation,s) if candidate.is_nonnegative)
    x1,x2 = sp.solve(t*t-t+(1-viable)/2,t)
    assert x1.is_real and x2.is_real
    assert sp.simplify(x1**4+x2**4) == R(7,2)
    scores["w10"] = numeric(viable)

    difference = sp.expand((s+a)*(s+b)-s*(s+a+b))
    assert difference == a*b
    endpoint_left, endpoint_right = sp.symbols("endpoint_left endpoint_right",negative=True)
    assert difference.subs({a:endpoint_left,b:endpoint_right}).is_positive
    scores["w11"] = "$M>N$。"

    identity(3*t*(3*t+1),t*(9*t+1)+2*t)
    for length in (1,2,3,8):
        assert int("3"*length)*int("3"*(length-1)+"4") == int("1"*length+"2"*length)
    scores["w12"] = "等式对每个正整数 $n$ 都成立。"

    identity((x*y-1)**2+(x+y-2)*(x+y-2*x*y),(x-1)**2*(y-1)**2)
    scores["w13"] = "等式为恒等式。"
    return scores


def check_new_problems():
    scores = {}
    scores["v01"] = numeric(sp.rem(x**3-x*x-5*x,x*x-2*x-3,x))
    roots = sp.solve(t*t-3*t+2,t)
    assert sum(roots) == 3 and sum(root**2 for root in roots) == 5
    scores["v02"] = numeric(sum(root**3 for root in roots))
    scores["v03"] = numeric(sp.expand((t+2)*(t+7)-t*(t+9)))
    scores["e11"] = numeric(sp.rem(x**3-2*x,x*x-x-1,x))
    expr = x**4+3*x**3-5*x
    assert sp.rem(expr,x*x+x-2,x) == -x
    assert [(root,expr.subs(x,root)) for root in (1,-2)] == [(1,-1),(-2,2)]
    scores["e12"] = "$x=1$ 时为 $-1$，$x=-2$ 时为 $2$。"

    sv,pv = sp.Matrix([[11,-5],[29,-11]]).inv()*sp.Matrix([29,83])
    assert moments({x:1,y:3,a:2,b:1}) == [5,11,29,83]
    scores["e13"] = f"$x+y={sv}$，$xy={pv}$。"
    roots = sp.solve(t*t-5*t+4,t)
    squared = sum(root**2 for root in roots)
    cubed = sum(root**3 for root in roots)
    scores["e21"] = f"$a^2+b^2={squared}$，$a^3+b^3={cubed}$。"
    relations = sp.groebner([a+b+c,a*a+b*b+c*c-28],a,b,c,domain=sp.QQ)
    scores["e22"] = numeric(relations.reduce(a**4+b**4+c**4)[1])

    equality_for_abs_sum(16,8)
    scores["e23"] = "$8$，在 $(-2,-2,4)$ 的各排列处取得。"
    scores["e31"] = numeric(sp.expand((x+1)*(x+5)-x*(x+6)))
    identity((x*y-1)**2-(x-1)**2*(y-1)**2,(x+y-2)*(2*x*y-x-y))
    scores["e32"] = "$(x+y-2)(2xy-x-y)$。"
    identity((3*t)**2+3*t,t*(9*t+1)+2*t)
    for length in (1,2,3,8):
        block = int("3"*length)
        assert block*block+block == int("1"*length+"2"*length)
    scores["e33"] = "成立，对每一个正整数 $n$ 都适用。"
    return scores


def check_challenges():
    identity_function = t*(9*t+2)-d*t-(p*t)**2
    solutions = sp.solve([identity_function.subs(t,1),identity_function.subs(t,11)],(d,p))
    assert set(solutions) == {(2,-3),(2,3)}
    possible_digits = [
        (m,n) for m,n in product(range(10),repeat=2)
        if all(int("1"*(2*k))-int(str(m)*k) == int(str(n)*k)**2 for k in (1,2,6))
    ]
    assert possible_digits == [(2,3)]
    identity(identity_function.subs({d:2,p:3}))

    for j in (1,2):
        identity(a*x**(j+2)+b*y**(j+2),(x+y)*(a*x**(j+1)+b*y**(j+1))-x*y*(a*x**j+b*y**j))
    identity((4*s-2*p).subs(p,2*s-4),8)
    identity(x*y-2*(x+y)+4,(x-2)*(y-2))
    identity((a*x*x+b*y*y-2*(a*x+b*y)).subs(x,2),b*y*(y-2))
    identity((a*x*x+b*y*y-2*(a*x+b*y)).subs(y,2),a*x*(x-2))
    for values in (
        {x:2,y:2,a:R(3,2),b:-1},
        {x:2,y:-3,a:R(1,2),b:0},
        {x:5,y:2,a:0,b:R(1,2)},
    ):
        assert moments(values) == [1,2,4,8]
    return {
        "c01": "唯一的有序数对是 $(d,e)=(2,3)$。",
        "c02": r"（1）$U_4=8$。"+"\n"+r"（2）$x=y=2,\ a+b=\frac12$；或 $x=2,\ y\ne0,2,\ a=\frac12,\ b=0$；或 $y=2,\ x\ne0,2,\ a=0,\ b=\frac12$。",
    }


def check_demonstrations():
    assert sp.rem(x**3-3*x,x*x+x-2,x) == -2
    assert 1**4+3**4 == 82 and 1+3 == 4 and 1**2+3**2 == 10
    identity((x+3)*(x+8)-x*(x+11),24)


def verify(data):
    published = {question["id"]: question for question in data["questions"]}
    assert len(published) == len(data["questions"]), "题号重复"
    expected = check_handout() | check_workbook() | check_new_problems() | check_challenges()
    assert set(published) == set(expected) == set(REVIEWED), "题号与清点表不一致"
    for key, answer in expected.items():
        question = published[key]
        stem_digest = sha256(question["stem"].encode()).hexdigest()
        assert stem_digest == REVIEWED[key], f"{key} 题干变动，需要和原图及独立算式重新核对"
        assert question["answer"] == answer, f"{key} 发布答案与独立验算不一致：{answer}"
    check_demonstrations()
    print(f"第 2 期第 4 讲：{len(published)} 题及 3 个拓展示例通过独立验算。")


REVIEWED = {
    "h01": "d47e3a24cb1b3aadb6945c9ee9c4761f9a811170b440328a291cf91920ad4757",
    "h02": "11032964409c67f1b45e4eda586325a37f3358d2c26439c8b7bad1c0ccd4b3b3",
    "h03": "49f79943d5020f8881eab9b6584efea286b1eee31fc0f18c94714d158a20c387",
    "h04": "d6c58c669677b5f3b94602c2e11763f995bd0ef76bd0b1f574e0a2844fa94280",
    "h05": "23ec3b753504aa3a60e7ef7be73fa604949c0dd7f497bb3961989163b6c7789d",
    "h06": "6553cd476976e7ebd669fdef71724e13a3a745230a529aed516bb9e78d9285bc",
    "h07": "02665dcb2b71327f79c506f4b34c725eeb719b5b327cb81609c8fe6b6a77a27e",
    "h08": "890c17d0062d36a27a90bbcc41e4275e51e1621e812032d0db31f4f8926bc95b",
    "h09": "69bda0380637ba9e683027355234f9c3cc22937b0b21d28418ed5a0a790fb60d",
    "h10": "2e4f52a74eae5b4530cd4e02266340b87d8fa1accc28d045c591a31accaced5c",
    "h11": "d31fabf510a788d930e6f213359e0702ed37b7000779f55e88776db7e021f070",
    "h12": "0c0bb893ca6386b2b9517f5efc3ef8a7e8556dfb3de54e238e5b3f81ea8d8517",
    "h13": "46afada81fdbf6ed7926af1525cf681f2015cea72f0be1698ec425063049f2d0",
    "h14": "e49a2faa1b44be6d6b73cbf5d80f1b3d2336701277f97a9c41ab9b0aca4ec0c7",
    "h15": "c392ba567f5be17e9416556eed45b15e4c58b789b0c062ccec6cf96c3657c940",
    "w01": "89b99e2f16a7f19538ce921be209cc8d523d9114a223c3ff5dc919a95b958369",
    "w02": "8a9e5290b9cbc7158001ec618620eafb61f63591227d899e7ae5677677928a5b",
    "w03": "6ccce40502979dddd8ff9dbac396d1c6977dc40e19fabc63a5fe78d1a8a99607",
    "w04": "8d1a3e083f53d21494c5f5e882af27e5808d9a73b7fda253f6156226f876d818",
    "w05": "b819b00dd784ec96541d8b1fe74eb20ce71d5d88f19658b64067e4e97053b0c2",
    "w06": "45f1e6467aef47b043df5814d30072ab69be86ebb344d8b7f71d7d714d0f7ada",
    "w07": "3c206d01c047ef077cade671efeb4e1351437f56ffac3fceeceb4fa9d3425f40",
    "w08": "ed1ca17bb1fdfc2321363fa0cea409f3ace3b783adcca5e4dc4cbee2dd877f0d",
    "w09": "3de9f533bd9a7762be0a9bccb3e2c14415437bc17ff601b89b9cc6a1ce1a566e",
    "w10": "1b34a4c5f168c70d95bab99184b3a232edad79f67ea9e0bba4fbbcf2d3dd27b6",
    "w11": "c2009b3da1717d4980a87c101028f6c2dc66bcebb9806093adc5fb26e072218a",
    "w12": "5292db4d6eef87eba189b6504f42fc9df8c7f2d07a479ab1d4a7808f8ec0bf24",
    "w13": "dac1513759ea1de6d5b7e1c80fad5a0030d4e00b51df78cdc2c2deb1ee49050d",
    "v01": "0bd65c97b80ffff05a48f05b82d1b28b6e4e178d6150f3c9e378610e431997e7",
    "v02": "7a151daa9727c2021294618e4c696d12aff4238e6fbaf3b89032fb470fb030e2",
    "v03": "426742cbeaaeaccaddc0f577b17491ac36e580522c5e55b5565bf54f94a40dd1",
    "e11": "c7f681921ac913fabaf751ebd830e74fb1e7080fabb9f3fbfffe707c0620e9de",
    "e12": "18acb76240b2f0d2d8fd23ffd48ea4cec43c850dc35e97fbda459f4c8bd49c7e",
    "e13": "7eaa1abbfc70136c171da2d49797ae023a9ebdf0386699dcd799a11813add9ca",
    "e21": "a28dd8794d104b6f16f6e27b6e5cd7c41902d163470591a57521b9042bb88ed6",
    "e22": "f50bba7b5aa1baac266e319bc6ee0f938da37931eb754e81d52d4e89be717f6e",
    "e23": "3d5579faf994d871decf86da383711be51f657a0c553a24a23bfdf6f332d3857",
    "e31": "77455b749962309b5fae2b07f88467909f7c897eff57d870dadb90cce1dc3382",
    "e32": "cab38e274b07ddb145296c4dbc1c49a73cecce90d5c51e78919aa48d2c2d5e75",
    "e33": "51b386fcb06971b9c7992b903eb0e95f30858ab929f5123290a93c69dbf0d1d6",
    "c01": "8c028199746c351e2bd1dee855c2a3a3487d443461f26e243e691f5c5abd3b8f",
    "c02": "d1cd41b6ffd0af3ef59312c6ad8253e0d4ed0fd0a7b700b62a861c8c849ccdc4",
}
