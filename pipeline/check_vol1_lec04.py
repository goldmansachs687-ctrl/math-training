"""第 4 讲独立验算：精确分段、数轴构造、闭合行程与约束极值。"""
from hashlib import sha256
from itertools import combinations, permutations, product

import sympy as sp

Q = sp.Rational
INF = sp.oo
R = sp.S.Reals
NONE = sp.S.EmptySet


def absolute_terms(*centers):
    return tuple((1, point) for point in centers)


def value(terms, x):
    return sum(weight * abs(x - center) for weight, center in terms)


def segments(terms):
    """从原距离式的折点和任意段内精确取样，恢复每段的一次式。"""
    breaks = [-INF, *sorted({center for _, center in terms}), INF]
    for left, right in zip(breaks, breaks[1:]):
        if left == -INF:
            first, second = right - 2, right - 1
        elif right == INF:
            first, second = left + 1, left + 2
        else:
            first = Q(2 * left + right, 3)
            second = Q(left + 2 * right, 3)
        slope = Q(value(terms, second) - value(terms, first), second - first)
        yield sp.Interval(left, right), slope, value(terms, first) - slope * first


def solve(terms, target, op="=", domain=R):
    x = sp.Symbol("x", real=True)
    comparisons = {"=": sp.Eq, "<": sp.Lt, ">": sp.Gt, "<=": sp.Le, ">=": sp.Ge}
    result = NONE
    for segment, slope, intercept in segments(terms):
        condition = comparisons[op](slope * x + intercept, target)
        result |= segment & domain & condition.as_set()
    return result


def extreme(terms, domain=R, *, maximum=False):
    bounds = []
    for segment, slope, intercept in segments(terms):
        common = segment & domain
        if common.is_empty:
            continue
        if slope == 0:
            bounds.append(intercept)
        else:
            bounds.extend(slope * endpoint + intercept for endpoint in (common.inf, common.sup))
    point = max(bounds) if maximum else min(bounds)
    return (point, NONE) if point in (-INF, INF) else (point, solve(terms, point, domain=domain))


def below(x, *, closed=False):
    return sp.Interval(-INF, x, right_open=not closed)


def above(x, *, closed=False):
    return sp.Interval(x, INF, left_open=not closed)


def outside(left, right):
    return below(left) | above(right)


def finite(*values):
    return sp.FiniteSet(*values)


def integer_count(solution):
    integer_solutions = solution & sp.S.Integers
    return len(integer_solutions)


def pair_endpoints(coords):
    """奇偶中位点的候选区间，供不同坐标配置的精确分段法交叉验证。"""
    points = sorted(coords)
    half = len(points)//2
    return sp.Interval(points[(len(points)-1)//2], points[half])


def check_pairing(points):
    ordered = sorted(points)
    half = len(ordered)//2
    bound = sum(ordered[-i-1]-ordered[i] for i in range(half))
    assert extreme(absolute_terms(*points)) == (bound, pair_endpoints(points))


def handout():
    # h01–h03：逐小问验算数轴极值与最优位置。
    assert extreme(absolute_terms(-5,-1,4)) == (9,finite(-1))
    assert extreme(absolute_terms(-1,2,-3,7)) == (13,sp.Interval(-1,2))
    assert extreme(((1,1),(-1,-3)),maximum=True) == (4,below(-3,closed=True))
    assert extreme(((1,1),(-1,-3))) == (-4,above(1,closed=True))
    for points in ((1,7),(1,3,7),(1,4,8,9),(2,5,6,9,20)):
        check_pairing(points)
    # 本问有 617 个折点：逐个代回，段内线性且两端外侧单调远离。
    points = range(1,618)
    candidates = [sum(abs(x-center) for center in points) for x in points]
    smallest = min(candidates)
    assert (smallest,[x for x,n in zip(points,candidates) if n==smallest]) == (95172,[309])

    cases = [
        (((2,1),(1,2)), (1,finite(1))),
        (((1,1),(2,2),(3,3),(1,4)), (5,finite(3))),
        (((1,1),(2,Q(1,2))), (Q(1,2),finite(Q(1,2)))),
        (((1,1),(2,Q(3,2)),(3,Q(4,3))), (Q(2,3),finite(Q(4,3)))),
    ]
    for terms, answer in cases:
        assert extreme(terms) == answer

    # h04–h09：求集合或极值，再独立与所列参数临界值交叉校验。
    assert solve(absolute_terms(3),2) == finite(1,5)
    for a in (-2,0,1,Q(5,2)):
        solutions = NONE if a<0 else finite(-1-a,-1+a)
        assert solve(absolute_terms(-1),a) == solutions
    assert solve(absolute_terms(-4,5),9) == sp.Interval(-4,5)
    assert solve(absolute_terms(3,-2),6) == finite(-Q(5,2),Q(7,2))
    assert solve(absolute_terms(7,-1),6) == NONE
    for a in (-5,0,1,2,Q(5,2),6):
        result = NONE if a<2 else sp.Interval(-1,1) if a==2 else finite(-Q(a,2),Q(a,2))
        assert solve(absolute_terms(-1,1),a) == result
    assert solve(((1,1),(-1,3)),1) == finite(Q(5,2))
    assert solve(((1,3),(-1,-2)),5) == below(-2,closed=True)
    assert solve(((1,-6),(-1,-4)),-3) == NONE
    assert solve(absolute_terms(-2,3),7,">") == outside(-3,4)
    assert solve(absolute_terms(-2,-5),3,">") == outside(-5,-2)
    assert solve(((1,2),(-1,-5)),3,"<") == above(-3)
    assert solve(((1,-3),(-1,6)),9,">") == NONE
    assert extreme(absolute_terms(-1,1)) == (2,sp.Interval(-1,1))
    for a in (1,2,3):
        assert (solve(absolute_terms(-1,1),a,"<=").is_empty is False) == (a>=2)

    # h10–h16：附约束的极值、数轴构造、地图拓扑、三角形与整数区间。
    assert extreme(absolute_terms(-4,-3,0,1,5)) == (13,finite(0))
    capped = below(2,closed=True)
    assert extreme(((1,3),(-1,-2)),capped,maximum=True) == (5,below(-2,closed=True))
    assert extreme(((1,3),(-1,-2)),capped) == (-3,finite(2))
    assert extreme(tuple((k,k) for k in range(1,6))) == (15,finite(4))
    assert extreme(tuple((k,Q(1,k)) for k in range(1,6))) == (Q(7,4),finite(Q(1,4)))
    assert chain_lengths(1,1) == {3}
    # 里程只要求保持入口顺序；用两组不同的间距检验站址及区间。
    for f,e,d,c,b in ((0,1,2,3,4),(-5,0,4,12,20)):
        assert extreme(absolute_terms(f,f,e,d,d,c,b))[1] == finite(d)
        assert extreme(absolute_terms(f,f,f,e,d,d,c,b))[1] == sp.Interval(e,d)
    inter = solve(absolute_terms(3,7),4)
    assert [idx for idx,(a,b) in enumerate(((1,5),(2,5),(3,5),(3,4)))
            if inter.is_subset(sp.Interval.open(abs(a-b),a+b))] == [2]
    assert solve(absolute_terms(-1,-3),4) == finite(-4,0)
    assert solve(((1,-3),(-1,10)),3) == finite(5)
    assert solve(((2,Q(1,2)),(-2,Q(7,2))),0) == finite(2)
    assert solve(absolute_terms(-1,2),7,"<") == sp.Interval.open(-3,4)
    assert integer_count(sp.Interval.open(-3,4)) == 6
    assert solve(((3,-Q(1,3)),(-3,Q(4,3))),1,"<") == below(Q(2,3))
    assert solve(((4,Q(5,4)),(-4,3)),5,">") == above(Q(11,4))


def chain_lengths(radius, final_step):
    # 平移使 c=0；枚举方向并要求四点互不重合。
    return {
        abs(a - d)
        for a,b,sign in product((-radius,radius),(-radius,radius),(-1,1))
        if len({a,b,0,(d := b + sign * final_step)}) == 4
    }


def shortest_tours(n):
    lengths = [
        sum(abs(first-second) for first,second in zip((1,*tail),(*tail,1)))
        for tail in permutations(range(2,n+1))
    ]
    shortest = min(lengths)
    return shortest,lengths.count(shortest)


def feasible_vertices(centers_x, centers_y, limit):
    # 绝对值和不超过上限，等价于每一种带符号的一次式都不超过上限。
    constraints = set()
    for p,q,r,s in product((-1,1),repeat=4):
        offset = p*centers_x[0] + q*centers_x[1] + r*centers_y[0] + s*centers_y[1]
        constraints.add((p+q,r+s,limit+offset))
    solutions = set()
    for (a,b,c),(d,e,f) in combinations(constraints,2):
        det = a*e - b*d
        if det == 0:
            continue
        x,y = Q(c*e - b*f,det),Q(a*f - c*d,det)
        if all(u*x+v*y<=w for u,v,w in constraints):
            solutions.add((x,y))
    return solutions


def workbook():
    # w01–w07：次序与所有参数端点均保留。
    for points in ((-6,-2,0,5,7,11),(-5,0,1,2,6),(-2,-1),(-8,2,9)):
        check_pairing(points)
    assert extreme(((1,-2),(1,1),(-3,2)),maximum=True) == (5,finite(2))
    c,d,b,a = sp.symbols("c d b a", real=True)
    # 已知最大点 a、最小点 c，去符号后的残差只剩这一项。
    assert sp.simplify((a-c)-(b-c)+sp.Abs(b-d)-(a-d)) == -b+d+sp.Abs(b-d)
    valid_order = []
    for A,B,C,D in permutations(range(4)):
        if A==3 and C==0 and abs(A-C)-abs(B-C)+abs(B-D)==abs(A-D):
            valid_order.append((A,B,C,D))
    assert valid_order == [(3,2,0,1)]
    vertices = feasible_vertices((-2,1),(-1,5),9)
    assert vertices == {(-2,-1),(-2,5),(1,-1),(1,5)}
    assert (min(map(sum,vertices)),max(map(sum,vertices))) == (-3,6)
    assert shortest_tours(6)[0] == 10
    assert solve(absolute_terms(1,2,3),6) == finite(0,4)
    for a in (-3,-2,-1,Q(-1,2),0,Q(3,2),2,3):
        assert bool(solve(((1,-1),(-1,1)),a,"<=") != NONE) == (a>=-2)
        assert bool(solve(((1,-1),(-1,1)),a,">=") == NONE) == (a>2)
        terms = ((1,-1),(-1,a))
        assert bool(solve(terms,1,">=") != NONE) == (a<=-2 or a>=0)
        assert bool(solve(terms,-1,"<=") == NONE) == (-2<a<0)


def variants_and_extensions():
    assert extreme(absolute_terms(-6,-2,3,8)) == (19,sp.Interval(-2,3))
    for a in (-1,1,3,Q(7,2)):
        expect = NONE if a<1 else finite(-2-Q(a-1,2),-2+Q(a-1,2))
        assert solve(((2,-2),),a-1) == expect
    assert extreme(((2,-4),(3,1),(1,3))) == (12,finite(1))
    assert extreme(absolute_terms(-4,2))[0] == 6
    for a in (5,6,7):
        assert (solve(absolute_terms(-4,2),a,"<") != NONE) == (a>6)
    interval = solve(absolute_terms(-2,3),8,"<=")
    assert interval == sp.Interval(-Q(7,2),Q(9,2))
    assert integer_count(interval) == 8
    assert solve(((2,-2),(-2,4)),4) == finite(2)
    assert extreme(((1,-1),(1,2),(-3,4)),maximum=True) == (7,finite(4))
    assert chain_lengths(2,4) == {8}
    assert extreme(((1,-2),(2,1),(1,5))) == (7,finite(1))
    assert extreme(((1,-4),(3,0),(1,5),(3,8))) == (33,sp.Interval(0,5))
    for t in (0,1,2,3,4):
        low, minimal = extreme(((2,-3),(t,1),(4,6)))
        assert (minimal == sp.Interval(1,6)) == (t==2)
        if t==2:
            assert low == 28
    assert solve(absolute_terms(-6,2),10) == finite(-7,3)
    assert solve(absolute_terms(-8,2),12,">") == outside(-9,3)
    for t in (0,2,7,Q(15,2),8,9,Q(19,2),10,11):
        assert (integer_count(solve(absolute_terms(-1,1),t,"<="))==9) == (8<=t<10)
    assert solve(((1,-3),(-1,5)),8) == above(5,closed=True)
    assert solve(((1,6),(-1,-4)),2,"<") == above(0)
    for a in (-8,-5,-4,-2,0,1,3):
        expect = below(Q(a-5,2),closed=True) if a<=-5 else (
            above(Q(a+1,2),closed=True) if a>=1 else NONE)
        assert solve(((1,-2),(-1,a)),3,">=") == expect

    # 三个专题的示范及基本恒等式，包含中点、端点、外侧和两固定点重合。
    assert extreme(((3,-1),(1,4))) == (5,finite(-1))
    assert solve(absolute_terms(-4,2),8,"<=") == sp.Interval(-5,3)
    assert solve(((1,-4),(-1,2)),3,">=") == above(Q(1,2),closed=True)
    for a,b in ((-5,3),(0,0),(Q(1,3),Q(8,3))):
        midpoint, radius = Q(a+b,2), Q(b-a,2)
        for x in (a-1,a,midpoint,b,b+1):
            assert value(absolute_terms(a,b),x) == 2*max(radius,abs(x-midpoint))


def challenges():
    for t in (0,1,Q(3,2),2,3,5):
        result = (INF,NONE) if t<2 else (6,finite(1))
        assert extreme(((1,-3),(1,3),(-t,1)),maximum=True) == result
    for n in range(3,8):
        assert shortest_tours(n) == (2*(n-1),2**(n-2))

    a,b,p,q = sp.symbols("a b p q",positive=True)
    lower = p*q*(b-a)/(p+q)
    point = (p*a+q*b)/(p+q)
    assert sp.simplify(p*(point-a)-lower) == 0
    assert sp.simplify(q*(b-point)-lower) == 0
    assert sp.simplify(point.subs({a:2,b:8,p:2,q:1})) == 4
    assert sp.simplify(lower.subs({a:2,b:8,p:2,q:1})) == 4

    vertices = feasible_vertices((-2,1),(0,4),11)
    smallest, biggest = min(map(sum,vertices)),max(map(sum,vertices))
    assert (smallest,biggest) == (-4,7)
    assert {point for point in vertices if sum(point)==smallest} == {(-4,0),(-2,-2)}
    assert {point for point in vertices if sum(point)==biggest} == {(3,4),(1,6)}

    for a in (-2,-1,-Q(1,2),0,Q(1,2),1,2):
        assert (abs(a+1)+abs(a-1)==2*abs(a)) == (abs(a)>=1)
    terms = absolute_terms(-1,-1,1,1)
    assert solve(terms,4) == sp.Interval(-1,1)
    assert (value(terms,2),value(terms,-2)) == (8,8)


# 核对原图、题干、答案和分步解析后保留的校对指纹。
# 改动数学内容时先重新逐问对读并更新独立算式，再更新相应指纹。
REVIEWED = {
    "h01": "0687cb684f22694369500c0c455a3c3833bf024f79391d61887cf43fc25b90e0",
    "h02": "5a934c48641246d64c79d08317542d9a59edcb7a1cbf386a42f9f9f16e6a7845",
    "h03": "42c3a3904ca1fdc57307dc8bab2bfbd00068635cf0f41cd628e3e4758c089b54",
    "h04": "e348c69dea48f5f1d26e4b493b28fee5ca294f91152f05a322e6f7828acf9423",
    "h05": "9784cde24b9a0561a9408a6bdcc9d178a8bd8834a1deaba0b1f5b8c66a4598ea",
    "h06": "20286bea225e271ea7b99dac2c72633065dcbd412a06b007c8ff7ac0db90d767",
    "h07": "b1cbb0dc08954ef8e47530cd820cf2350286665ddeeed3d8dfbd15612f7ced11",
    "h08": "1b2b3b40c4506216808fc45dfd9753c757c718625ccbd40de1990326d67337bf",
    "h09": "e8f30f80fe2fd6995cc904189c89d30ec550114b340e7e15542622fdb9648144",
    "h10": "a28e6a5dfbb5aa36dabe496fc53476e9efbf945e65baa10c80feb9009cdd0e72",
    "h11": "5e4ed242394ed18a69d20e4df317b82d19cb92ea6a08ab21f21e0e3a93c15649",
    "h12": "2dc4b4a37c1a1bda89ac4229bf6a3e520e318eac76dc65a87f642ce744e621fa",
    "h13": "e4bfa68f52e39dfec0b586e8e8176380d36762e0b57da0cb8f7ee92413d1312e",
    "h14": "b1e7cdbf3a806f407bfbc99689405ea171081e3810ef4ab9198cd0d5a7d98a88",
    "h15": "0a3fb3a864e1e9c6a548c52c8548cd2e4daec5be66b13f8d37d46ea3a46c9df1",
    "h16": "d28741588d00e6f261c5e1db17bc739acc3d38d83005139c082959b0ef0c1c32",
    "w01": "e174ec2c76ee61d9c6d7208e65d9596ac4657020861dee11bb05683cb1a49050",
    "w02": "be22d48429b366d45eef6f688bf890ac71aa42f455a743e4c090c8a11579c891",
    "w03": "239f3bd34a99bb0e1780c784e0cabe2dc16a5dc77cb3fc9f885b62169159e1e6",
    "w04": "b637799fe01d768c77a24bed598303c684c1b4b3067a03978e159d714d5f4435",
    "w05": "0d274d52bc19e11863e78a924e49ef450c1bb0b0aa0310b3c1157cadb18f4870",
    "w06": "ff17c368cb2434cdc666c14d0f8223cb606407c716c9c4c2e9c5239123581c86",
    "w07": "2b764b4313aa173319eebff1380e16966d00b1af96463b631663e50b22540174",
    "v01": "0dc69f399f863ad748c087f7dbdd12538553da0501371f6bb036b6ff81613214",
    "v02": "54f4431cf7e757884fa610ab7eb44c81f0b78d9147c706b8d2b493d745c50dce",
    "v03": "f54a70b74f0d5c91d0f6426120ca2dfad52c403a0273f99bdd26e497d9b63e36",
    "v04": "304d0b9f68fecde2f2f46b96e274b1baaf25a80d950dd5526593cbf15eed9d6f",
    "v05": "ae16a5e5155f7f869401ba2588fef3038711763dd86f29e84453c530bb40f6b5",
    "v06": "cecd1ba526c923337d10b6205b2e38b8b4da1f553c9e486547e1811b614f865f",
    "v07": "a3f2bd12782470ea91281927b527bf11d5eb0e146f86218e07c3a7c8f4dd9a3e",
    "v08": "a065139c49d6070173c20552cd58c8132aa9ddcf34835b45b35ef5a7ee7a36e7",
    "e11": "a23e05de37c45516a45e9e664a83749d236882beb0cbd7d7ce36ec63afa2e55e",
    "e12": "04fdca435cea69f9fe7e0b9216f21e84b7b6915f0ff410322f1cffd93218163a",
    "e13": "49f993abb46f99eeec216ff31225dba9521e2022400de20ce502437816c60dd1",
    "e21": "1521445609d9be0dcf1937b4d764302294d4c89032d2e3d7b69e5a31fd05b8ca",
    "e22": "371bc0c31dda88ff360224022d2f4b4a355b2ac7f3a261cdd8e1c1a658e7aaf6",
    "e23": "d58314f13222f8ef413f7ca5a4b50675329713fa803eef907809e2b3df996b5a",
    "e31": "d07376d93a0bf7470e518528355393c21667bde8a26181aaf830826e25aff451",
    "e32": "3d64c3d1ae6b1ae5c4aeea221ffff60f90a2eede0bf6639e4777eccfa86eea87",
    "e33": "8646015d1426525989eeb4e36229da577859d960cc3e2778e2eb1606de0f4a21",
    "c01": "c2d53956aecfc771183c2e8ebd79cc08e6d8a2e41e84987f086a88db37f13154",
    "c02": "2e144e93e42b90161cccc28cd430e9ea09c871eac146a0cd9e5d34ab230229e1",
    "c03": "42aac8f12dc8738372edee1ddae51e2b2eba67c3c1c1b22d4028338e1eba4c8e",
    "c04": "22fe4ecd378b83a8db1c2238eac9c2a7034dd59159e58b498477bbfa72fe75a3",
    "c05": "d7930795585a0ad3743c0a4a3147e333ef027e142da8c67b939870991ae4a48b",
}

EXTENSIONS_REVIEWED = {
    "ext01": "b092c5f4b97a2f3a65f791fbecf0c5ca242ffce94b65d8256cb75f0cc3ab9208",
    "ext02": "7f85db53ccf16a3ea7c571f1c66f15fe4cd8b76e4db9d525458f338d0a9c445a",
    "ext03": "2390a6cefa8e5c423ef33086471f83c090f58c2026e88479d02f76efe08ee6aa",
}


def check_version(row, review, fields):
    contents = "\n".join(row[field] for field in fields).encode("utf-8")
    assert sha256(contents).hexdigest() == review[row["id"]], f'{row["id"]} 文字有变动，请重新对读验算'


def verify(data):
    """独立验算后比对逐题校对版本及扩展示范，拒绝漏题和错用旧算式。"""
    questions = data["questions"]
    identifiers = {q["id"] for q in questions}
    assert len(questions) == len(identifiers) and identifiers == REVIEWED.keys()
    assert [ext["id"] for ext in data["extensions"]] == ["ext01","ext02","ext03"]
    expected_origins = {"h": "讲义原题", "w": "练习册原题", "v": "AI变式补充",
                        "e": "拓展专项练", "c": "二试附加挑战"}
    for q in questions:
        assert q["origin_tag"] == expected_origins[q["id"][0]]
        check_version(q, REVIEWED, ("stem", "answer", "level3_solution"))
    for ext in data["extensions"]:
        check_version(ext, EXTENSIONS_REVIEWED, ("derivation", "example"))
    handout()
    workbook()
    variants_and_extensions()
    challenges()
    print(f"第 4 讲：{len(questions)} 题的独立数学验算通过，含 48 个原书小问及 3 道专题示范。")
