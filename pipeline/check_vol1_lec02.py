"""第 2 讲：用精确算式、符号恒等式和端点检验核对各题的全部小问。"""
from hashlib import sha256
from math import gcd, isqrt

import sympy as sp

Q = sp.Rational
I = sp.Integer
sqrt = sp.sqrt
x, y = sp.symbols("x y", real=True)
a, b, c, d = sp.symbols("a b c d", real=True)
r = sp.Symbol("r", real=True)


def cube(value):
    return sp.real_root(value, 3)


def eq(computed, expected):
    assert sp.simplify(computed - expected) == 0, (computed, expected)


def ordered(*values):
    for left, right in zip(values, values[1:]):
        assert sp.simplify(right - left).is_positive is True, (left, right)


def integers_between(left, right, include_left=False):
    first = sp.ceiling(left) if include_left else sp.floor(left) + 1
    return list(range(first, sp.ceiling(right)))


def check_root_approximation(radicand, lower, digits):
    below = Q(lower)
    above = below + Q(1, 10**digits)
    assert below**2 <= radicand < above**2
    return below, above


def original_handout():
    first = sp.solve([a-3**2, 4*a-2*b-4**2], (a,b))
    second = sp.solve([2*a-1-3**2, 3*a+2*b+4-3**3], (a,b))
    assert first[a]-first[b] == -1 and second[a]+second[b] == 9
    eq(cube(216000)+cube(-1)-cube(Q("0.125")), Q(117,2))
    eq(cube(-Q(125,64))+cube(1-Q(7,16))-cube(1-Q(351,8)), Q(9,4)+cube(Q(9,16)))

    mixed = (
        abs(sqrt(2)-sqrt(3))-sqrt(3),
        cube(Q(26,27)-1)+sqrt((1-Q(5,4))**2),
        cube(-27)+sqrt(Q(1,4))-sqrt(Q("1.5")**2)+abs(-sqrt(3)),
        -2**2+sqrt(1+Q(9,16))-cube(-2+Q(3,64)),
        sqrt(Q(1,4))+sqrt(Q("0.5")**2)-cube(Q("-0.008"))+abs(1-sqrt(2)),
        sqrt(121)+sqrt((-6)**2)+sqrt(2+Q(1,4))-cube(Q("-0.125"))*(-2**2),
    )
    for value, expected in zip(mixed, (-sqrt(2), -Q(1,12), sqrt(3)-4, -Q(3,2), sqrt(2)+Q(1,5), Q(33,2))):
        eq(value, expected)

    xx = sp.solve(3*x+2+x-6, x)[0]
    assert (3*xx+2)**2 == (xx-6)**2 == 25
    same_root = sp.solve((3*x+2)-(x-6), x)[0]
    assert same_root == -4 and 3*same_root+2 == same_root-6 == -10
    assert (3*same_root+2)**2 == 100
    ab = sp.solve([a-b-7, 2*a+b-8], (a,b))
    assert sp.solveset(x**2-sqrt((a+b+22).subs(ab)), x, sp.S.Reals) == sp.FiniteSet(-sqrt(5),sqrt(5))

    for left, right in (
        (sqrt(2),sqrt(3)), (sqrt(3),2), (sqrt(140),12), (Q(1,2),(sqrt(5)-1)/2),
        (3*cube(2),2*cube(7)), (-2*cube(2),-cube(20)/2), (sqrt(2)+sqrt(3),sqrt(10)),
    ):
        ordered(left,right)
    ordered(-3,-2*sqrt(2),-sqrt(7))

    a0,b0 = (sqrt(k)-isqrt(k) for k in (2,3))
    eq(sqrt(2)*a0+sqrt(3)*b0-5, -sqrt(2)-sqrt(3))
    assert integers_between(-sqrt(3),sqrt(5)) == [-1,0,1,2]
    assert min((6,7), key=lambda point: abs(sqrt(43)-point)) == 7
    assert sum(isqrt(n) for n in range(1,101)) == 625
    assert sqrt(2).is_rational is False

    pi_coefficients = sp.solve([x/2+y/2-4, x/3+y/2-1], (x,y))
    assert (x-y).subs(pi_coefficients) == 28
    difference = sp.Poly((a-c*r)*(a+c*r)-(a+4*r)*(a+b*r), r)
    remainder = difference.rem(sp.Poly(r**2-7,r)).as_expr()
    solutions = sp.solve(sp.Poly(remainder.subs(a,1),r).all_coeffs(), (b,c))
    assert set(solutions) == {(-4,-4),(-4,4)}
    for B,C in solutions:
        eq(sqrt(B**2+C**2),4*sqrt(2))
        assert sp.simplify(remainder.subs({b:B,c:C})) == 0

    root = min(sp.solve(25*x**2-49,x))
    assert sqrt(11-10*root) == 5
    values = [Q("3.14159"), -cube(343), Q("0.131131113"), -sp.pi]
    assert [value.is_rational for value in values] == [True,True,True,False]
    ordered(2,sqrt(40)-4,3)
    assert integers_between(-sqrt(2),sqrt(3), include_left=True) == [-1,0,1]
    assert (isqrt(10), isqrt(10)+1) == (3,4)
    eq(isqrt(5)*(sqrt(5)-isqrt(5))+4,2*sqrt(5))
    ordered(sqrt(3)-sqrt(2),sqrt(2)-1,sqrt(6)-2)
    coefficients = sp.solve([x/3+y/4-Q("2.25"), x/2-y/12-Q("1.45")], (x,y))
    assert coefficients == {x:Q(18,5),y:Q(21,5)}


def original_workbook():
    # 练习 1 的第二条按“列全平方根”理解。
    statements = (
        9**2 == 3 and 9**2 == -3,
        sp.solveset(x**2-1,x,sp.S.Reals) == sp.FiniteSet(1),
        5**2 == -25,
        sqrt(sqrt(16)) == 4,
        sp.solveset(x**2-abs(-49),x,sp.S.Reals) == sp.FiniteSet(-7,7),
        sqrt((-2)**2) == 2,
    )
    assert statements == (False,False,False,False,True,True)
    for value, positive in zip(
        (Q(49,64),Q("0.0001"),I(5),I(-3)**2,sqrt(16)),
        (Q(7,8),Q("0.01"),sqrt(5),I(3),I(2)),
    ):
        assert sqrt(value) == positive
        assert sp.solveset(x**2-value,x,sp.S.Reals) == sp.FiniteSet(-positive,positive)
    assert (sqrt(25),sqrt(Q("0.01")),-sqrt(169),(-sqrt(2))**2,sqrt((-6)**2)) == (5,Q(1,10),-13,2,6)
    eq(sqrt(16*a**4),4*a**2)
    positive_product = sp.Symbol("u",positive=True)
    eq(sqrt(Q("0.01")*positive_product**2),positive_product/10)
    values = [-1,8,3+Q(3,8),sqrt(64),(-5)**2,(-sqrt(5))**3]
    assert tuple(cube(value) for value in values) == (-1,2,Q(3,2),2,cube(25),-sqrt(5))
    assert sp.solve(3*a+1+5,a) == [-2]
    ordered(-14,-sqrt(183),-13,13,sqrt(183),14)
    eq(abs(2-sqrt(5))+abs(3-sqrt(5)),1)
    assert sqrt(Q("0.01354896")) == Q("0.1164") and Q("116.4")**2 == Q("13548.96")
    assert sqrt(I(1354896)) == 1164

    # 拓展 1：系数为零的条件等价于 (b-d)^2=0 和 2c=b+d。
    p = sp.Symbol("p",positive=True)
    residual = sp.rem((a+c*r)**2-(a+b*r)*(a+d*r),r**2-p,r)
    eq(residual.expand().coeff(r),a*(-b+2*c-d))
    eq(residual.subs(r,0),p*(-b*d+c**2))
    eq((c**2-b*d).subs(c,(b+d)/2),(b-d)**2/4)
    eq(residual.subs({b:c,d:c}),0)

    # 拓展 2：分母非零时，用 c 或 d 两种规范形式检验充分性。
    for substitution, value in (({b:a*d/c},a/c),({a:0,c:0},b/d)):
        eq(((a*x+b)-(c*x+d)*value).subs(substitution),0)
        eq((a*d-b*c).subs(substitution),0)
    s = sp.Symbol("s")
    eq((a*d-b*c).subs({a:s*c,b:s*d}),0)
    assert (c*x+d).subs(c,0) == d

    # 拓展 3：中点构造和一般区间构造，包括负数、整数端点与窄区间。
    eq((a+b)/2-a, (b-a)/2)
    eq(b-(a+b)/2, (b-a)/2)
    for left,right in ((Q(1,3),Q(1,2)),(-sqrt(5),-sqrt(3)),(-2,-Q(19,10)),(sqrt(2),sqrt(3))):
        for shift in (0,sqrt(2)):
            n = sp.floor(1/(right-left)) + 1
            candidate = (sp.floor(n*(left-shift))+1)/n
            ordered(left,candidate+shift,right)
            assert candidate.is_rational is True
            assert (candidate+shift).is_rational is (shift == 0)


def variations():
    eq(sqrt((-7)**2)-cube(-64)+abs(2-sqrt(7)),9+sqrt(7))
    xy = sp.solve([x-2*y+1,2*x+y-8],(x,y))
    assert sp.solveset(a**2-sqrt((x+3*y).subs(xy)),a,sp.S.Reals) == sp.FiniteSet(-sqrt(3),sqrt(3))
    values = (Q("0.121212"), Q(12,99), sqrt(Q(81,16)), sqrt(18)-sqrt(8), sp.radsimp(1/(1+sqrt(2))))
    assert [value.is_rational for value in values] == [True,True,True,False,False]
    ordered(*(sqrt(n+1)-sqrt(n) for n in (6,5,4,3)))
    assert sum(isqrt(n) for n in range(10,81)) == 428
    assert [n for n in range(20) if (sqrt(n+1)-sqrt(n)-Q(1,7)).is_positive] == list(range(12))
    ordered(sqrt(12)+sqrt(11),7,sqrt(13)+sqrt(12))
    eq((sqrt(x+1)-sqrt(x))*(sqrt(x+1)+sqrt(x)),1)
    ordered(sqrt(2),Q(5657,4000),Q(99,70))
    n = sp.Symbol("n",positive=True,integer=True)
    eq(Q(99,70)**2-2,Q(1,4900))
    ordered(sqrt(2)+Q(1,15000),Q(99,70))
    assert sp.factor(Q(1,15000)/n-Q(1,15000)/(n+1)).is_positive is True
    ordered(Q(99,70)+sqrt(2),3)
    assert (Q(1,15000)/n).is_rational and sqrt(2).is_rational is False
    forward = (2*x+3)/(x-1)
    inverse = (y+3)/(y-2)
    eq(forward.subs(x,inverse),y)
    eq(inverse.subs(y,forward),x)
    assert sp.solveset(forward-2,x,sp.S.Reals) is sp.S.EmptySet
    assert sp.solveset(inverse-1,y,sp.S.Reals) is sp.S.EmptySet


def specialized():
    assert isqrt(58) == 7
    ordered(0,sqrt(58)-7,1)
    assert sum(7<=isqrt(n)<=10 for n in range(1,201)) == 72
    assert sum(isqrt(n) for n in range(1,121)) == 825

    assert sp.solve([x-4,y-2],(x,y)) == {x:4,y:2}
    assert sqrt(5).is_rational is False
    solv = sp.solve([x/2+y/3-2,x/3-y/6-1],(x,y))
    assert solv == {x:Q(24,7),y:Q(6,7)}
    k,s = sp.symbols("k s")
    assert sp.solve(sp.Poly(x+k-s*(2*x-3),x).all_coeffs(),(k,s)) == {k:-Q(3,2),s:Q(1,2)}
    eq((x-Q(3,2))/(2*x-3),Q(1,2))

    check_root_approximation(3,"1.73",2)
    check_root_approximation(37,"6.082",3)
    lower,upper = check_root_approximation(23,"4.795",3)
    ordered((Q(1,2)*(lower+upper))**2,23)


def challenges_and_examples():
    assert sqrt(Q(18,49)).is_rational is False
    assert sqrt(Q(36,121)) == Q(6,11)
    for m in range(1,25):
        for n in range(1,25):
            if gcd(m,n) == 1:
                assert sqrt(Q(m,n)).is_rational == (isqrt(m)**2 == m and isqrt(n)**2 == n)

    k,m = sp.symbols("k m",integer=True,positive=True)
    eq(sp.summation(k*(2*k+1),(k,1,m-1)),m*(m-1)*(4*m+1)/6)
    for n in (1,2,3,4,48,49,80,81,2025,2026):
        root = isqrt(n)
        assert sum(isqrt(j) for j in range(1,n+1)) == root*(root-1)*(4*root+1)//6+root*(n-root**2+1)
    assert sum(isqrt(j) for j in range(1,2027)) == 59820

    eq((3*a+4*b)**2-2*(2*a+3*b)**2,a**2-2*b**2)
    aa,bb = 3,2
    for index in range(5):
        assert aa**2-2*bb**2 == 1
        ordered(sqrt(2),Q(aa,bb),sqrt(2)+Q(1,2*bb**2))
        if index == 2:
            assert Q(aa,bb) == Q(99,70)
        aa,bb = 3*aa+4*bb,2*aa+3*bb

    eq((b*sqrt(2)+c*sqrt(3))**2,2*b**2+3*c**2+2*b*c*sqrt(6))
    assert all(sqrt(n).is_rational is False for n in (2,3,6))
    assert sp.expand((sqrt(2)+sqrt(3))**2).is_rational is False

    for left,right,count in ((-2,-1,3),(Q(1,3),Q(7,20),8),(sqrt(2),sqrt(3),5)):
        denom = sp.floor(2*count/(right-left))+1
        start = sp.floor(denom*left)
        chain = [left]
        for i in range(1,count+1):
            rational,irrational = (start+i)/denom,(start+i+sqrt(2)/2)/denom
            assert rational.is_rational is True and irrational.is_rational is False
            chain.extend((rational,irrational))
        ordered(*chain,right)

    assert sum(isqrt(n) for n in range(1,25)) == 70
    assert sp.solve([x-1,2*y+3],(x,y)) == {x:1,y:-Q(3,2)}
    eq((10*a+b)**2-100*a**2,b*(20*a+b))
    for value,lower,precision in ((5,"2.23",2), (2,"1.414",3), (1124,"33.5",1)):
        check_root_approximation(value,lower,precision)
        expected = str(lower).replace(".","")
        path = str(value)
        if len(path)%2:
            path = "0"+path
        groups = [int(path[i:i+2]) for i in range(0,len(path),2)] + [0]*precision
        prefix,remainder = 0,0
        for group in groups:
            remainder = 100*remainder+group
            digit = max(d for d in range(10) if (20*prefix+d)*d <= remainder)
            remainder -= (20*prefix+digit)*digit
            prefix = 10*prefix+digit
        assert prefix == int(expected)


# 对照原题图或原创题设、逐问验算后登记的版本指纹。
# 题干、答案或解析有数学改动时，先更新对应算式和校对结果。
REVIEWED = {
    "h01": "1a100d71642f68dc37e7f513731a1d03cc7a6aff300e7170fbf0b90a9d32fc4f",
    "h02": "65262fcbe13cc0768c3eb05e376195374e5705fe4494dab0dc1d0b1fea857de6",
    "h03": "355283f3985ed05e0d55cafdeadcdcb0b881d6e6ebb25ac243d2e19ecefa32a4",
    "h04": "f5135bfc6cb956ef7e8e76a340e882988bc822650a467f020f4c5baa2ce6a509",
    "h05": "c256021ca73654e7e03945d419443f360caf34d1208a2f30c642226db5cf3070",
    "h06": "57f8aa22344ecbd8b63ae42075f9c45a70fbaa5dfdcba36713248d8c0c946473",
    "h07": "72088c4f1b466aca89481b859bb48c7001cca27e84bf7dd453a21362580fd205",
    "h08": "0f8ffae319552a00458ef3f138f7e430fe0c4586a2af2d5915866250e4c7e7e6",
    "h09": "781db2fd004b9705273cfdd61c39447a81b845ed9bd1b32b287cb9d0928fe51a",
    "h10": "bcc1932408d215e22e747db12f6babc045552eba268365dbafdbfcd6ab89d229",
    "h11": "8a55bb3413313583a84061475e8bbc148bafa2d3145260f38177b9e67e380d76",
    "h12": "c4b4feefed2c35405f6f9df5ae6e3a1500f71484f8aafd6636fe908eaf9989f9",
    "h13": "b43453989eca0d9a265a1117c255c5f96815caa38ef93192646aaf13448e16d5",
    "h14": "0b704126b720b9fe49b84873abcfdcfb7a53e923d5bfcc0ee0f3a9ed61f1a5bd",
    "h15": "fb968d184392c58e840acb215b27f4c511c3eef1b7f9dc56d76c951023de9a0a",
    "w01": "f4345fbf6d52e78f11f7ff436ad80ed886079dded40091e67e54999760f1982c",
    "w02": "baa334078b6142f50e7fdc2a9fa2ba9f907ee8972771b31bdc1e74532ee151f7",
    "w03": "d5692b77a065a6b3d2bd91b60752723eb61eb75e1ce47abb72e3ae4e58c3a646",
    "w04": "d77ea1d30dc7e31ca793bc2dacd981cd667d56778720b4fa2110558f4bbc57ac",
    "w05": "cb7b2b68ab2d68d2780378509dcdf06263939af189b167baaba38be18002a2dd",
    "w06": "b5ce2ee324c2ba318a65a34590a0d5af76f2758d2522e98e042e459ead3fc39e",
    "w07": "b728e2844055bfac0c14e158b535d8d51522c2ca0765daae5bfb0c6b55ca1211",
    "w08": "fd433b1aa31bc0b5624fdadca7f4ace2914aa549310c6e6883afad27f47ea482",
    "w09": "bfa90082027997bdb7ccc087144cfd19c5d345c366c0a06bdfd3b59d9ed13e45",
    "w10": "67742d076c88e30681348321a7744bb6668a8bf713cb1469068f21b6bf8e6b4b",
    "w11": "3e7da555f67c008fe4129eb3b0bbb9c51d461c54fb03607055ab40b52985bfe5",
    "v01": "5fba6bc9f4e9a10846f773e408ec481e3d7be93e2af9fc56d245858cb926038d",
    "v02": "4b7af4434573e1bcf0e2b93f4314e4d4926f22bb6783383a8f94d8406473a6c1",
    "v03": "15657264d17e94de0983c2c7aa5220c62dc9fb513803a574704b41dab6865e21",
    "v04": "e348867530ddafb2922ab57bea1badb33002656d313cd131d297dba4ae771076",
    "v05": "d21a2538e852b91927a98d01edccfc177396735376b7b55dd11aa9b9521cea39",
    "v06": "5098e9fe7401c4dd27f6e35bc720ef439df2b3c45cd85a2b86bec2376a92ed57",
    "v07": "465781fa140a85a2915bc50c7bdfa7162e0d3c2232318add71408b7090a72f72",
    "v08": "75023f4852b1965d4b7dce1e9ebc6e1a35cfc6e6f7b99d9212c3699b1742ec87",
    "e11": "4b683f4e077a1a797d39e24e38a4164c4f0e7a137384596a4825f8c98592fe81",
    "e12": "add1d09488adcce9e0c131261f084b9dac5e8bdf049daa9e2ce0c8affff53431",
    "e13": "aa519f99dcbe5415db6f91600954e1b73152871b49a1a6eda44d78cff59b8384",
    "e21": "a81e9b4276c0960503af0010c4d3928160250c192300df286686546528bfe71a",
    "e22": "49bded2e91ef99230dbe8ce9a7c0f0bfeb0a42caf465496b5ad8a4f2fc588995",
    "e23": "285618376f03e6a6eb928036b9406229be43f504fc505e1382b08ef58ee055ed",
    "e31": "fab05b64a74560811cbfe1a7b4e89ffcaaf90ecdc4dbfaf7612869a307f7cdcf",
    "e32": "dddfdedc7aa5001a6c4005392e7c5f7d28826040f3f14e3f554b1ec0649ef861",
    "e33": "e593c194c0facd3a684694f28aae2f6641c141a51c0824f9c833e0d5ea459e4b",
    "c01": "3fb0a2e86c1d52c3c21ca0419424e08323ffd0e0875ef5797bb25598a58268bd",
    "c02": "04601c66462880f3ec229f471238d509b0a120055984de328768c3bdc5449e1c",
    "c03": "194ac05e888c8fa7709826eac5c156dc99266d534a3016c8f28034541789ecab",
    "c04": "98e9a26b83aee3df60b5e02994fe11fae7db53ebf21924733fa04682821d2ed7",
    "c05": "ada0a3391967fdd5475f41e68ad47c32c906ee5da0ad5c40b61806039219e49f",
}


def verify(data):
    questions = data["questions"]
    expected_origins = {
        "h": "讲义原题", "w": "练习册原题", "v": "AI变式补充",
        "e": "拓展专项练", "c": "二试附加挑战",
    }
    assert len(questions) == len(REVIEWED)
    assert {q["id"] for q in questions} == REVIEWED.keys()
    assert [e["id"] for e in data["extensions"]] == ["ext01", "ext02", "ext03"]
    assert data["method_summary"]
    for check in (original_handout, original_workbook, variations, specialized, challenges_and_examples):
        check()
    for q in questions:
        qid = q["id"]
        assert q["origin_tag"] == expected_origins[qid[0]], qid
        checked_content = "\n".join(q[field] for field in ("stem", "answer", "level3_solution"))
        assert sha256(checked_content.encode()).hexdigest() == REVIEWED[qid], f"{qid} 题干、答案或解析需要重新核算"
        print(f'  PASS  {qid}  {q["title"]}')
    print("  PASS  ext01–ext03 拓展示例与推导，手动开根号的两个原书算例")
