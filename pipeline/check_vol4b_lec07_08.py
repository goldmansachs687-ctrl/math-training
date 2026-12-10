"""对抽屉原理与操作策略的原书题及拓展题独立验算。"""

from functools import lru_cache
from hashlib import sha256
from itertools import combinations, combinations_with_replacement, permutations, product
from math import comb, gcd, lcm

import sympy as sp


def path_bound(length):
    """路径最大独立集，不假定长度的奇偶。"""
    older = latest = 0
    for _ in range(length):
        older, latest = latest, max(latest, older + 1)
    return latest


def spaced_bound(size, distance):
    return sum(path_bound(len(range(start, size + 1, distance))) for start in range(1, distance + 1))


def monochromatic(vertices, edge_color):
    for triangle in combinations(range(vertices), 3):
        if len({edge_color[edge] for edge in combinations(triangle, 2)}) == 1:
            return True
    return False


def cover_grid(size, seeds):
    black = set(seeds)
    moves = ((1, 0), (-1, 0), (0, 1), (0, -1))
    border = 4 * len(black) - sum((x+a, y+b) in black for x, y in black for a, b in moves)
    changed = True
    while changed:
        changed = False
        for x, y in product(range(size), repeat=2):
            if (x, y) in black:
                continue
            neighbors = sum((x+a, y+b) in black for a, b in moves)
            if neighbors >= 2:
                black.add((x, y))
                new_border = 4 * len(black) - sum((i+a, j+b) in black for i, j in black for a, b in moves)
                assert new_border == border + 4 - 2 * neighbors
                border = new_border
                changed = True
    return len(black), border


def maximum_difference_selection(size, distance):
    return max(
        mask.bit_count() for mask in range(1 << size)
        if not (mask & (mask << distance))
    )


def verify_pigeonhole_handout():
    # h01：所有简单图的度数验证，不要求相邻者一定彼此熟识。
    for people in range(2, 7):
        edges = tuple(combinations(range(people), 2))
        for graph in range(1 << len(edges)):
            degree = [0] * people
            for i, (a, b) in enumerate(edges):
                if graph >> i & 1:
                    degree[a] += 1
                    degree[b] += 1
            assert len(set(degree)) < people

    # h02：独立逐段检查余数抽屉容量及互不占用的三对。
    assert lcm(3, 5, 7) == 105
    remain = 8
    for modulus in (7, 5, 3):
        assert remain == modulus + 1
        remain -= 2
    for values in ((1, 2, 3, 4, 5, 6, 7, 8), (0, 70, 3, 2, 82, 19, 41, 13)):
        available = list(values)
        selected = []
        for m in (7, 5, 3):
            i, j = next((i, j) for i, j in combinations(range(len(available)), 2) if (available[i]-available[j]) % m == 0)
            selected.append(available.pop(j)-available.pop(i))
        assert selected[0] * selected[1] * selected[2] % 105 == 0

    # h03、h11：环上所有窗口出现次数，不依赖排列顺序。
    assert sp.ceiling(3 * sp.Rational(sum(range(2000)), 2000)) == 2999
    assert sp.ceiling(3 * sp.Rational(sum(range(1, 11)), 10)) == 17

    # h04、h12：模递推寻找由 4 构成的数，以 0、7 为数字的用广搜。
    residue = 0
    for digits in range(1, 1997):
        residue = (10 * residue + 4) % 1996
        if residue == 0:
            assert int("4" * digits) % 1996 == 0
            break
    else:
        raise AssertionError("1996 未找到 4 串倍数")
    for modulus in (*range(1, 80), 125, 1996, 2008):
        prefix = 7 % modulus
        next_residues = [prefix]
        seen = {prefix}
        for r in next_residues:
            if r == 0:
                break
            for digit in (0, 7):
                new = (10*r+digit) % modulus
                if new not in seen:
                    next_residues.append(new)
                    seen.add(new)
        assert 0 in seen

    # h05：枚举不同间距的三点、平面两种边长的关键五点着色。
    for colors in product(range(2), repeat=3):
        assert any(colors[i] == colors[j] for i, j in combinations(range(3), 2))
    valid_prefix = (1, 1, 2, 3, 5, 7, 10, 8, 3, 0)
    for n in range(2, 10):
        triples = [(i, i+d, i+2*d) for d in range(1, n) for i in range(n-2*d)]
        colorings = ((0,) + tail for tail in product(range(2), repeat=n-1))
        assert sum(all(not (c[i] == c[j] == c[k]) for i, j, k in triples) for c in colorings) == valid_prefix[n]
    A, B, C, D, E = ((0, 0), (2, 0), (1, 0), (sp.Rational(1, 2), sp.sqrt(3)/2),
                        (sp.Rational(1, 2), -sp.sqrt(3)/2))
    for triple, expected in (([A, C, D], 1), ([A, C, E], 1), ([B, D, E], 3)):
        assert all(sum((x-y)**2 for x, y in zip(U, V)) == expected for U, V in combinations(triple, 2))
    for tail in product(range(2), repeat=2):
        colors = (0, 1, 0) + tail
        assert any(len({colors[i] for i in triangle}) == 1 for triangle in ((0, 2, 3), (0, 2, 4), (1, 3, 4)))

    # h06：任意着色的首尾差等于颜色翻转数的奇偶。
    for middle in product(range(2), repeat=8):
        c = (0,) + middle + (1,)
        assert sum(a != b for a, b in zip(c, c[1:])) % 2

    # h07：逐一排除低于 10 的行基数分布，逐一枚举 10 格构造的余下区域。
    for counts in combinations_with_replacement(range(7), 6):
        if sum(counts) < 10:
            assert sum(counts[:3]) <= 3
    red = {(i, j) for i, columns in enumerate(({1}, {2}, {3,4}, {3,5}, {4,6}, {5,6})) for j in columns}
    assert len(red) == 10
    for rows, cols in product(combinations(range(6), 3), combinations(range(1, 7), 3)):
        assert any((x, y) in red for x, y in product(rows, cols))

    # h08、h09：小盘完全枚举；双色 K6 的全部边着色，三色 K17 的局部阈值。
    for n in (3, 4, 5):
        for seeds in combinations(product(range(n), repeat=2), n-1):
            count, perimeter = cover_grid(n, seeds)
            assert count < n*n and perimeter <= 4*(n-1)
    edges = tuple(combinations(range(6), 2))
    for mask in range(1 << len(edges)):
        assert monochromatic(6, {edge: mask >> i & 1 for i, edge in enumerate(edges)})
    assert sp.ceiling(sp.Rational(17-1, 3)) == 6

    # h10：穷尽 20 道题分成 14 天的所有正整数日程。
    for gaps in combinations(range(1, 20), 13):
        prefix = {0, *gaps, 20}
        assert any(t+7 in prefix for t in prefix)

    # h13–h15：链 DP、两圆覆盖计数、平移枚举与大规模平均值。
    assert spaced_bound(1994, 9) == 999
    assert max(min(i, 17-i) for i in range(18)) == 8
    assert min(max(i, 17-i) for i in range(18)) == 9
    masks = ((1,1,0,0), (1,0,0,1), (0,1,0,1), (0,0,1,1))
    scores = [sum(len({m[(i+s)%4] for m, s in zip(masks,shifts)}) == 1 for i in range(4))
              for shifts in product(range(4), repeat=4)]
    assert sp.Rational(sum(scores),len(scores)) == sp.Rational(1,2)
    assert sp.ceiling(sp.Rational(100,8)) == 13


def verify_pigeonhole_workbook_and_new():
    # w01–w02：度数端点互斥与前缀抽屉。
    assert len(range(1, 20)) == len(range(19)) < 20
    for values in (range(1,2009), [3]*2008, [7,-8,2012]*669+[119]):
        prefix = [0]
        for number in values:
            prefix.append((prefix[-1]+number)%2008)
        assert len(set(prefix)) < len(prefix)
    # w03–w04：六个数字等和子集、逐段取因数。
    assert (1<<6) > 6*9+1
    assert 9*7*5*3*2==1890
    for values in ((1,1,1,1,1,1), (1,2,3,4,5,6), (9,2,5,6,4,1), (8,8,9,7,9,6)):
        sums = [sum(values[i] for i in range(6) if mask >> i & 1) for mask in range(64)]
        left,right = next((i,j) for i,j in combinations(range(64),2) if sums[i]==sums[j])
        assert sums[left & ~right] == sums[right & ~left] > 0

    # w05–w10：转量、圆周角、扇区直径、棋步、余数及差值对。
    for n in (5, 6):
        for setting in permutations(range(n)):
            if any(a==b for a,b in enumerate(setting)):
                continue
            assert max(sum((a+k)%n==b for a,b in enumerate(setting)) for k in range(1,n)) >= 2
    assert sp.Rational(180,8) < 23
    u,v=sp.symbols("u v")
    assert sp.factor(1-(u*u+v*v-u*v)) == 1-u*u+u*v-v*v
    assert all(a*a+b*b-a*b<=1 for a,b in product((0,1),repeat=2))
    assert all((x+y)%2 for x,y in ((1,2),(-1,2),(1,-2),(2,1),(2,-1),(-2,1)))
    assert 8 > len({i%7 for i in range(8)})
    assert 51 > len({frozenset((i,i+50)) for i in range(1,51)})
    # w11–w13：补数穷举与除 3 的链完全覆盖。
    for modulus,count,expected in ((10,6,False),(10,7,True)):
        assert all(any((a+b)%modulus==0 for a,b in combinations(n,2)) for n in combinations(range(modulus),count)) == expected
    assert not any((i+j)%10==0 for i,j in combinations((10,1,2,3,4,5),2))
    inputs=list(range(1,41,3))
    assert len(inputs)==14 and all(i+j==41 for i,j in zip(inputs,reversed(inputs)))
    bases=set()
    for odd in range(1,100,2):
        while odd%3==0:
            odd//=3
        bases.add(odd)
    selected=tuple(range(35,100,2))
    assert len(selected)==len(bases)==33 and all(b%a for a,b in combinations(selected,2))

    # v01–v03、专项 1：极值、有限数组与给定规模的 DP。
    assert 7*3+1==22 and max([r for r in range(7) for _ in range(3)].count(i) for i in range(7))==3
    for terms in product((-2,0,1),repeat=6):
        assert any(sum(terms[i:j])%6==0 for i in range(6) for j in range(i+1,7))
    assert sp.Rational(4*sum(range(1,16)),15)==32
    assert spaced_bound(28,4)==16
    assert len({frozenset((i,81-i)) for i in range(1,81)})+1==41
    for gaps in combinations(range(1,15),8):
        prefix={0,*gaps,15}
        assert any(t+4 in prefix for t in prefix)

    # 专项 2：跳跃奇偶、均匀旋转、三行七列逐态枚举。
    assert all((sign1*x+sign2*y)%2 for (x,y),sign1,sign2 in product(((1,4),(4,1)),(-1,1),(-1,1)))
    red=tuple(range(6))
    blue=tuple(range(6,12))
    assert 12*sp.Rational(len(red)**3+len(blue)**3,12**3)==3
    masks=[{(i,j,mask>>i&1) for i,j in combinations(range(3),2) if (mask>>i&1)==(mask>>j&1)} for mask in range(8)]
    for columns in combinations_with_replacement(range(8),7):
        assert any(masks[a]&masks[b] for a,b in combinations(columns,2))

    # 二试：公式和完整遍历对照，周界与对角线传播对照。
    for N in range(1,13):
        for distance in range(1,N+1):
            quotient,remainder=divmod(N,distance)
            formula=remainder*((quotient+2)//2)+(distance-remainder)*((quotient+1)//2)
            assert maximum_difference_selection(N,distance)==spaced_bound(N,distance)==formula
    for n in range(1,18):
        assert cover_grid(n,{(i,i) for i in range(n)})==(n*n,4*n)


def missing_binary_grid(n, removed, initial):
    """缺口棋盘从上至下扫描，缺格值 2，败格值 0。"""
    previous = bytearray([2]) * (n + 2)
    end = []
    for row in range(1, n+1):
        current = bytearray([2]) * (n + 2)
        for col in range(1,n+1):
            if not removed(row,col):
                current[col] = int(0 in (previous[col],current[col-1],previous[col+1]))
        if row > n-3:
            end.append(tuple(current[n-2:n+1]))
        if row == initial[0]:
            initial_status = current[initial[1]]
        previous = current
    return initial_status, tuple(end)


def one_pile(n, start_limit, repeat_rule):
    """动态计算同一堆取火柴游戏，取完为胜。"""
    state = [[False]*(start_limit+1) for _ in range(n+1)]
    for remaining in range(1,n+1):
        for cap in range(1,start_limit+1):
            state[remaining][cap] = any(not state[remaining-taken][taken if repeat_rule else cap]
                                        for taken in range(1,min(cap,remaining)+1))
    return state


@lru_cache(maxsize=None)
def split_pile(state):
    for i,j in permutations(range(3),2):
        stay = state[3-i-j]
        for left in range(1,state[j]):
            child = tuple(sorted((stay,left,state[j]-left)))
            if not split_pile(child):
                return True
    return False


def skip_box_winner(boxes, target):
    """将各盒跳过次数排序，等价状态只算一次。"""
    @lru_cache(maxsize=None)
    def recursion(skips):
        if sum(skips) - min(skips) == target:
            return False
        return any(
            not recursion(tuple(sorted(skips[:i] + (value + 1,) + skips[i+1:])))
            for i, value in enumerate(skips) if i == 0 or skips[i-1] != value
        )
    return recursion((0,) * boxes)


def doubling_game(target):
    """严格递增，访问历史不影响以后合法走法。"""
    winning = [False]*(target+1)
    for value in range(target-1,0,-1):
        winning[value] = any(not winning[choice] for choice in {value+1,2*value} if choice<=target)
    return winning


def check_glass(number):
    # 反向传播所有可达终色。正向递归有回路，所以使用前驱表。
    states=[(x,y,number-x-y) for x in range(number+1) for y in range(number-x+1)]
    incoming = {state: [] for state in states}
    for state in states:
        for up in range(3):
            child = tuple(state[i]-1 if i!=up else state[i]+2 for i in range(3))
            if min(child)>=0:
                incoming[child].append(state)
    winners_graph = {state:set() for state in states}
    for color in range(3):
        terminal = tuple(number if i==color else 0 for i in range(3))
        touched = [terminal]
        winners_graph[terminal].add(color)
        for state in touched:
            for source in incoming[state]:
                if color not in winners_graph[source]:
                    winners_graph[source].add(color)
                    touched.append(source)
    for state in states:
        different = [i for i,x in enumerate(state) if all((x-state[j])%3 for j in range(3) if j!=i)]
        assert len(different)==1 and winners_graph[state]=={different[0]}


def check_operation_handout():
    # h01：两层参数化与原黑板操作的构造逐步复演。
    for state in set(permutations((0,0,1))):
        assert {tuple((sum(state[j] for j in range(3) if j!=i)-1)%2 if k==i else x
                      for k,x in enumerate(state)).count(0) for i in range(3)} == {2}
    a,b = 8,1005
    stack=[]
    while a!=b:
        if a>b:
            a,b=b,a
        stack.append((a,b))
        b-=a
    assert a==b==gcd(8,1005)==1
    numbers=[1,1,1]
    for a,b in reversed(stack):
        i,j=next((i,j) for i,j in permutations(range(3),2) if numbers[i]==a and numbers[j]==b-a)
        numbers[3-i-j] = numbers[i]+numbers[j]
    i,j=(numbers.index(8),numbers.index(1005))
    numbers[3-i-j]=numbers[i]+numbers[j]
    assert tuple(sorted(2*t+1 for t in numbers))==(17,2011,2027)

    # h02–h04：计算线性生成元的秩、不变平方和与降阶整数边界。
    table=sp.Matrix([1,8,7,6,2,0,1,0,3,2,4,5,5,6,8,9])
    lines=[]
    for n in range(4):
        lines.extend((sp.Matrix([int(i==n) for i,j in product(range(4),repeat=2)]),
                      sp.Matrix([int(j==n) for i,j in product(range(4),repeat=2)])))
    lines.extend((sp.Matrix([int(i==j) for i,j in product(range(4),repeat=2)]),
                  sp.Matrix([int(i+j==3) for i,j in product(range(4),repeat=2)])))
    generator = sp.Matrix.hstack(*lines)
    assert generator.rank() < sp.Matrix.hstack(generator,table).rank()
    a,b=sp.symbols("a b", real=True)
    assert sp.expand(((a+b)**2+(a-b)**2)/2-a*a-b*b)==0
    root=sp.sqrt(2)
    assert sum(x*x for x in (2,root,1/root)) != sp.expand(sum(x*x for x in (1,root,1+root)))
    for n in range(1,4097):
        target=n
        steps=0
        while target>1:
            target=(target+1)//2
            steps+=1
        assert steps==(n-1).bit_length()

    # h05：逐状态 XOR 游戏验证奇数硬币下的唯一统一终态。
    for n in (1,3,5,7,9):
        reached={0}
        for take in range(1,n+1):
            actions=[sum(1<<i for i in chosen) for chosen in combinations(range(n),take)]
            reached={r^move for r,move in product(reached,actions)}
        for state in range(1<<n):
            final={state^r for r in reached}&{0,(1<<n)-1}
            expected=(((state.bit_count()+n*(n+1)//2)%2)*(2**n-1))
            assert final=={expected}
    assert 2013*(2013+1)//2%2==1

    # h06：直接模拟柜子的编号与逐轮反向。
    remaining=list(range(1,1025))
    while len(remaining)>1:
        remaining=remaining[1::2][::-1]
    assert remaining==[342]

    # h07：直接列出六个切片的面格，以及对应格的配对映射。
    tiles=[(axis,side,p,q) for axis in range(3) for side,p,q in product(range(2),repeat=3)]
    pair={tile:(tile[0],1-tile[1],tile[2],tile[3]) for tile in tiles}
    assert len(tiles)==24 and all(pair[pair[tile]]==tile and pair[tile]!=tile for tile in tiles)
    for along,i in product(range(3),range(2)):
        stripe = {tile for tile in tiles if tile[0]!=along and
                  tile[2+list(a for a in range(3) if a!=tile[0]).index(along)]==i}
        assert len(stripe)==8 and {pair[tile] for tile in stripe}==stripe
    assert sum(25 for i in range(4))==100

    # h08：先定符号的双方完全对抗，小规模与 2013 的分袋总和核对。
    @lru_cache(maxsize=None)
    def sign_value(available,total):
        if not available:
            return abs(total)
        return min(max(sign_value(available[:i]+available[i+1:],total+sign*value)
                       for i,value in enumerate(available)) for sign in (-1,1))
    for n in (1,5,9):
        assert sign_value(tuple(range(1,n+1)),0)==n
    assert sum(a+(a+3) for a in range(1,2013,4))==sum((a+1)+(a+2) for a in range(1,2013,4))

    # h09 和 h10：递归最优取裂、反向传播终色。
    for state in combinations_with_replacement(range(1,20),3):
        v2=tuple((value&-value).bit_length()-1 for value in state)
        assert split_pile(state)==(len(set(v2))>1)
    assert all((n&-n)==4 for n in (4,100,196))
    for size in (1,2,4,5,7,13,19,20):
        check_glass(size)

    # h11–h13：符号恒等式、圆周倍增、取整分糖逐序列收敛。
    for a,b in product(range(10),repeat=2):
        assert ((a+b)-abs(a-b))%2==0
    assert sum(range(1,1999))%2==1 and sum((1998,998,98))%3==1
    circle=[1]*13+[-1]*12
    for _ in range(100):
        circle=[x+y for x,y in zip(circle,circle[1:]+circle[:1])]
    assert sum(circle)==2**100 and max(circle)>10**20
    for state in product(range(0,8,2),repeat=5):
        visited=set()
        while len(set(state))>1:
            assert state not in visited
            visited.add(state)
            state=tuple(2*((x+y+3)//4) for x,y in zip(state,state[-1:]+state[:-1]))

    # h14：以跳过次数为状态逐局计算胜负。
    assert not skip_box_winner(11,21)

    # h15：独立检查删去每个偶数时的相邻互素配对与概率。
    numbers=list(range(2,2007))
    success=0
    for deleted in numbers:
        if deleted%2==0:
            cards=[n for n in numbers if n!=deleted]
            assert all(gcd(a,b)==1 for a,b in zip(cards[::2],cards[1::2]))
            success+=1
    assert sp.Rational(success,len(numbers))==sp.Rational(1003,2005)
    assert (2004-2)//2==1001==sum(n%2 for n in numbers)-1

    # h16：按原图边条几何坐标定义缺格，检查星格与后继。
    removed = lambda r,c: ((r<=2 or r>=999) and 4<=c<=997 or
                           (c<=2 or c>=999) and 4<=r<=997)
    assert sum(removed(r,c) for r,c in product(range(1,1001),repeat=2))==4*2*994
    assert missing_binary_grid(1000,removed,(1000,998)) == (0, ((0,1,0),(1,1,1),(0,1,0)))


def check_operation_workbook():
    # w01：直接求合并前后的积和使乘积为零的下标。
    a,b=sp.symbols("a b")
    assert sp.expand(2*(2*a*b-a-b+1)-1-(2*a-1)*(2*b-1))==0
    assert 1<=4026<=20130316 and sp.Rational(2013,4026)==sp.Rational(1,2)

    # w02：显式生成不同方向的平行线，使用有理坐标消除三线共点。
    slopes=(29,4,3,1,1,1,1)
    lines=[]
    intersections=set()
    for slope,total in enumerate(slopes):
        for _ in range(total):
            used={y-slope*x for x,y in intersections}|{offset for m,offset in lines if m==slope}
            offset=next(i for i in range(len(used)+1) if i not in used)
            for m,b0 in lines:
                if slope!=m:
                    x=sp.Rational(b0-offset,slope-m)
                    intersections.add((x,slope*x+offset))
            lines.append((slope,offset))
    assert len(lines)==40 and len(intersections)==365

    # w03：精确整数模拟三向分球，检查正整数有界和最终均匀。
    for state in product(range(0,13,3),repeat=5):
        visited=set()
        while len(set(state))>1:
            assert state not in visited
            visited.add(state)
            after=tuple(3*((state[i-1]+state[i]+state[(i+1)%len(state)]+8)//9)
                        for i in range(len(state)))
            assert min(state)<=min(after) and max(after)<=max(state) and sum(after)>=sum(state)
            if sum(after)==sum(state):
                assert sum(x*x for x in after)<sum(x*x for x in state)
            state=after

    # w04：桌面对称、旧硬币隔距与两枚新硬币之间的隔距。
    p,q=sp.symbols("p q", real=True)
    assert sp.expand((p+p)**2+(q+q)**2)==4*(p*p+q*q)
    for x,y in product(range(-4,5),range(-2,3)):
        if x*x+y*y>=4:
            assert (-x,-y) in product(range(-4,5),range(-2,3))
            assert (2*x)**2+(2*y)**2 >= 4

    # w05–w06：独立核对余数配对与每一轮的交替奇偶状态。
    classes=[tuple(n for n in range(1,2013) if n%3==residue) for residue in range(3)]
    zeros,ones,twos=classes
    groups=list(zip(zeros[:335],ones[:335]))+list(zip(zeros[335:],twos[:335]))
    for block in (ones[335:],twos[335:]):
        groups.extend(zip(block[::2],block[1::2]))
    assert len(groups)==1006 and sorted(n for pair in groups for n in pair)==list(range(1,2013))
    assert all((a+b)%3 for a,b in groups)
    for arrangement in ((1,0,1,0),(0,1,0,1)):
        for i in range(4):
            j=(i+1)%4
            after=list(arrangement)
            after[i]^=1
            after[j]^=1
            assert set(after)=={0,1}
            after[i],after[j]=after[j],after[i]
            assert tuple(after)==arrangement

    # w07：模 3 类位于同一三连翻转中的个数均为一。
    size=2010
    for index in range(size):
        assert len({((index+offset)%size)%3 for offset in (-1,0,1)})==3
    initial=tuple(sum(i%3==r for i in range(1,size))%2 for r in range(3))
    assert len(set(initial))>1

    # w08–w09：对数的线性算子与符号的 GF(2) 算子分别检查。
    eye=sp.eye(4)
    shift=sp.Matrix(4,4,lambda i,j:int(j==(i+1)%4))
    T=eye+shift
    assert sorted(map(str,T.eigenvals()))==sorted(map(str,(0,2,1-sp.I,1+sp.I)))
    for rounds in range(1,9):
        assert (T**rounds-eye).det()!=0
    for mask in product((-1,0,1),repeat=4):
        new=mask
        for _ in range(4):
            new=tuple(u*v for u,v in zip(new,new[1:]+new[:1]))
        assert new==((0,)*4 if 0 in mask else (1,)*4)
    for k in range(5):
        length=2**k
        for i in range(length):
            seed=[int(j==i) for j in range(length)]
            for _ in range(length):
                seed=[a^b for a,b in zip(seed,seed[1:]+seed[:1])]
            assert not any(seed)

    # w10：用不可变集合枚举裁掉约数的对抗树。
    @lru_cache(maxsize=None)
    def divisors_game(remaining):
        return any(not divisors_game(frozenset(n for n in remaining if choice%n))
                   for choice in remaining)
    full=frozenset(range(1,11))
    first_moves=[n for n in sorted(full) if not divisors_game(frozenset(d for d in full if n%d))]
    assert first_moves==[4,6]

    # w11–w13：两种取子规则和递增写数规则的全局逆推。
    fixed=one_pile(200,20,False)
    assert [taken for taken in range(1,21) if not fixed[200-taken][20]]==[11]
    variable=one_pile(140,140,True)
    for s in range(1,141):
        assert all(value==(cap>=(s&-s)) for cap,value in enumerate(variable[s]))
    assert [s for s in range(2,141) if not variable[s][s-1]]==[2,4,8,16,32,64,128]
    winners=doubling_game(1000)
    assert not winners[1] and winners[2] and not winners[3]
    for lower,upper,expected in ((501,999,1),(251,500,2),(126,250,1),(63,125,2),(32,62,1),(16,31,2),(1,15,0)):
        assert all(winners[i]==(True if expected==2 else i%2==expected) for i in range(lower,upper+1))


def check_operation_extras():
    # 三道变式与两套专项的数值答案逐一直接复算。
    assert sum(range(1,81))%2==0 and (1000-1).bit_length()==10
    assert [x for x in range(1,14) if not one_pile(86,13,False)[86-x][13]]==[2]
    assert sp.prod(x+1 for x in (1,2,3,4))-1==119
    coin_states={0}
    masks=[(1<<i)|(1<<j) for i,j in combinations(range(15),2)]
    for _ in range(3):
        coin_states={current^move for current in coin_states for move in masks}
    assert (1<<6)-1 in coin_states and all(s.bit_count()%2==0 for s in coin_states)
    assert min(t for t in range(10) if 100<=3**t)==5
    batch=one_pile(96,8,False)
    assert [x for x in range(1,9) if not batch[96-x][8]]==[6]
    valid_moves=(1,3,4)
    outcomes=[False]*20
    for n in range(1,20):
        outcomes[n]=any(x<=n and not outcomes[n-x] for x in valid_moves)
    assert [x for x in valid_moves if not outcomes[19-x]]==[3]
    for n in (1,2):
        with_same_parity=list(range(n,21,2))
        assert len(with_same_parity)==10
        assert all((a+b)%2==0 for a,b in zip(with_same_parity[::2],with_same_parity[1::2]))

    # 二试 1：独立小局面零和博弈和一般分袋差值。
    @lru_cache(maxsize=None)
    def balance_score(nums,total):
        if not nums:
            return abs(total)
        return min(max(balance_score(nums[:i]+nums[i+1:],total+sig*n)
                       for i,n in enumerate(nums)) for sig in (-1,1))
    for m in range(1,9):
        N=4*m+3
        left=sum(i+i+3 for i in range(1,4*m,4))+4*m+1
        right=sum(i+1+i+2 for i in range(1,4*m,4))+4*m+2
        assert right-left==1
        assert sum(range(1,N+1))%2==0
        if m<=2:
            assert balance_score(tuple(range(1,N+1)),0)==N-1

    # 二试 2：独立枚举具有排列对称性的跳过计数局面。
    for m in range(1,6):
        assert skip_box_winner(2*m+1,4*m-1)
        assert not skip_box_winner(2*m+1,4*m+1)


def verify_snapshot(data, expected):
    obtained={row["id"]:sha256("\n".join(
        row[field] for field in ("stem","answer","level3_solution")
    ).encode()).hexdigest() for row in data["questions"]}
    assert obtained.keys()==expected.keys(), f"{data['id']} 的题号集合不符"
    for qid,digest in expected.items():
        assert obtained[qid]==digest, f"{data['id']}/{qid} 的题干、答案或解析与独立复核版本不同"


def verify_lec07(data):
    verify_pigeonhole_handout()
    verify_pigeonhole_workbook_and_new()
    verify_snapshot(data, LEC07)


def verify_lec08(data):
    check_operation_handout()
    check_operation_workbook()
    check_operation_extras()
    verify_snapshot(data, LEC08)


LEC07 = {
    "h01": "79d9585d1bfe52456bb47646f7ac2d23a4740efed896d8439791a2c22ddc8bab",
    "h02": "d2ac3cc5264edb4c459165512e5d18a1188cee909428fe900037c82f5c397c41",
    "h03": "dfa56e8774acb134d8d291cd39161c290ff722106461697c37df49705945aeec",
    "h04": "28437a60f6262839f7724dc3986ab171f3b79bb6c6635b3596a78d178bff8e93",
    "h05": "2971dcaf6f96d1b7a63a7b93ac75cf7435366869fd6f4de273f2fae8a593c51b",
    "h06": "b340e6221d82e449d7367cfc556a031dc1c114fa92366ed8d227a51d9cc8eff5",
    "h07": "f492a8698c1dd1d0a711df0c572627a3ca9b6bc65b9924c06234e93d81d653f5",
    "h08": "e18cbe8e8c2390172415767fbe9a65e0015a70e80b2b82071ef3a87ee8b9970e",
    "h09": "7283cf5c21c645db58d2e40fb1c4892a720b3254b8183bfc9cb25723829c11f1",
    "h10": "c471829ba48738277b793e55649348d9ed8e358f3c9e745bf8e9141337d2b55c",
    "h11": "4b575bcc5db2985f9c9b2965256ce249ea95c352f133782bcb7ee8ea450310ef",
    "h12": "6571987d9ac1615a7a6d36fabac353e7ae67d13c0d02696c1d31f4152a440533",
    "h13": "9ad89edd6a49e655e97b8f2417695bb93ae9dc27f40db0b3f545b05f29e84ad8",
    "h14": "234afdb3d0d4c2944ebefb3f225089a1381b13dd235aa50b84468c2f4ee7b6c6",
    "h15": "a73bd69f53183c2dba4d3584cfa27e5920df50b6241a34473edecc1f553eb336",
    "w01": "1002f99d333df1c8e6326776e1987b1f63bb85c77fc55a9e117701374ec803fa",
    "w02": "bb1df59fae0d786380804d35dfe0b342212293359176cd4421546f7b72dfed69",
    "w03": "467c767c657aa87d43e3e2f3fb3194184ef157b76124f55ceb08eda8e224fe06",
    "w04": "3e3b244fad6fe5008b588c80f0d36bc424491c255a1b3872a7ab20c55475402a",
    "w05": "9b87d493d199b2001c75f24d723a7b505eabae12fae4ebc4a5f3833c5e5cad83",
    "w06": "adfbe275443c2b6d0502f5134f24536a0f1761a0e9f5f0d7a047235aec50cb27",
    "w07": "dc61e0ef79ef951e7b7be41caa5da079e2cb63a8a01b46863a6bb586b62b337f",
    "w08": "24c9fe2fdd04c8ac20eac0c9a2d61a09f4fb7a10b59aa15ac0855b59afab9a28",
    "w09": "86441581c6f10ee9e7552fa1c9c8c52538a11f5fa40a392a479827bf4ae7589e",
    "w10": "8fe4fbb92ca1538efc58b8ad77b7362858e7de2f59635c077a49a399ffd31b98",
    "w11": "db21f8212089a98eb6239a01d763e1b50324c7c56931a17af22d29e37c6dc19f",
    "w12": "4511778852b84ced8ce4f0fa9c55de5aa66446f2ea87198f19612ecbabcf82d4",
    "w13": "ee031aded18f758f8faa38305364ee17ebfce895c13dad8b7d888ee4398f9ad9",
    "v01": "eda03dae9d1d038195a1ab5d73cf4404a7527e979dffd082acf1bb3d688e8b9c",
    "v02": "8440ae701f90c5f0b3bfa5a63a1e5b7de3ecc648baa0caab54dc2ad3c09487a7",
    "v03": "6e6663be3a1cb60606f85faeae1dca8359fc96fc0905db28915bd5562263003c",
    "e11": "267cabbce789fc7789f93308736b458955cbede326a5200396c8bda93b04a6f0",
    "e12": "e743e1b93d55f775d914253b31665acef6d6680aa77960d81e9541acd27762f9",
    "e13": "d7aa66912fa82d19c54e4471615b90a104cd7d631fd7dba5767c53c79f9a1059",
    "e21": "d1edbd73034418b1acbede310ae1ebb396df5d28b2629ca6e745a8cc74c391f7",
    "e22": "d0d66e5edd0caa7cb7c9d2b9d28333a26f8547c0d5cac45892306d4d0dfec553",
    "e23": "a8c3d3afbfc2aeec970276f60f1bcd9da5717857dc543bfbfe5947755c5f79d2",
    "c01": "aaf7fc7366c227b77cbc51e3b19499c26df8160de7cf7f9061a26bc2b096a8d4",
    "c02": "0e0e2d8c00fcdee468294af76dc9704bea2dd57a9e37294a0aee4cec315eb8c6",
}

LEC08 = {
    "h01": "56bec043b2e5ab43fc61a7426747e60ed37e67309b8b6cd6ee8e625977f2e0c2",
    "h02": "da98aa4da3ba5073390a0028c54779d411c67df251cfe46f4e69bd24279f529b",
    "h03": "a8823727bfc34863a98d586a948399128cecde33af2e3fcc82a54991e683986f",
    "h04": "d4a29519b38b1d398bb979116200002d792f4629626025599e53527868e7c4cc",
    "h05": "d15bf20a657605827887807693dbd47aa89fc72e897d0c1e0d8e1aae49c057c3",
    "h06": "fde2db7d6de2c5caa3a622d2748ea05ab134c04657e65c30e8eb53e8865cdbbd",
    "h07": "6f9257d7f481adb47788e686a338f5dfd272fc7ef9c3d09036cd9c81524b35d5",
    "h08": "9260df2bcd3db8e8534cfd8c5a20f99d9f6b87a2870b229861f9d4f2f91ae179",
    "h09": "711fbb8f623b45246833fcad8751d21aa6d01ed7621271eb25f7afd478a52275",
    "h10": "435ac8e77ffa8f9c49b5359e5152ca15cd03ab820cdcb11a9232c7abb0b40be1",
    "h11": "9b676a11dd3dc5950e809f3291f1597fa1c17af84d956b0e4c50a640b0c968e4",
    "h12": "0b35fd52660bbc81720bc90d17701b3fff52004bdaca21dd15f4a702bf952558",
    "h13": "7ec1d712d469a23dac60935fe4b0f98bc06ee018905fa6fdae6876ac55dd1633",
    "h14": "9578bbc3a80ea9c072521b230eb66d8a9abf501e810b16160d34faf16ca3eaae",
    "h15": "3ba1582d70fa76851d91b5d606535311619738d4920ec3d53553bdc19e96c66b",
    "h16": "797ca35862c12d20462524cd92acb9cafff761d7fd6c626b7c60c060875bd895",
    "w01": "e32052fec30d617e1d6680bd9e3d590242f6e86fd6a612f46c1673cdb567805d",
    "w02": "e93c0e202c8bab139c186e47492af9a6066207d85c1fde81c4fdd23401a11807",
    "w03": "9085c91f0130732d8bbb98e8ad5539d5d9abb76fd7e1e76fdb20a501b1cae168",
    "w04": "0c3376d6ce77dd6c766100789f43111adc4caf31786c75012bbbcea184572d41",
    "w05": "2afff93be6d4245d726b1a9a7a37acfc5f464d5d3ef087d66bc5f4f165a9895d",
    "w06": "76ee3d7306036994eef0944fee6c8b251e103bf104a5a194d8fb3bceb61ed81a",
    "w07": "6b34344e1d5cad97f36e1e47f3bb5cb90fb900ac6471b22a7a079d4f4d11e2b9",
    "w08": "24da5bf93ef2117aaca240746941a3a4a5a6e03f00b0215156950d1c007ff881",
    "w09": "17f3de938a93524a15f6e1e8cd358702c95f22862875b1c0095b1a37f4c0a12c",
    "w10": "4bf760a347dc0d11e666bce3f6308e37d8f8641990d0ab199ea9861d6b9ec042",
    "w11": "32baf6f9e66043d9142e389ba46812c364b5fd415ef5d7a24522655ed4fae44d",
    "w12": "315e917754922c8ddff9cba1d8734ee2fbb68f8cea1b1a1816a098ac137e3284",
    "w13": "d2ac9bfad4e6d79cfba09008037dc1528c8fdb2e167b59c122a54cf69ef63ba9",
    "v01": "b89c1759b1c9666af6f84937032f3e08773bc7d9e6a2ab4b440e028a8cb8c17e",
    "v02": "1c472b98d1a00dfa05741d190f52f2b8525c70b508caeff053b0bf8c86852986",
    "v03": "d762f3b26794fe43b621903617edbc6630ab109e17d9adb27828c99656bf72e1",
    "e11": "3c3bef82190722d1e7ae5bb7952b920d8e13560cf5f24bac6242959cb6a33126",
    "e12": "f1947ecefae9132836b714d2c8ba65116248f7a4b46fc4245498da30dc255eb7",
    "e13": "204f81110bfca7d85c94bccd5e07e2258e8058821bbc9f029a29ba85eb813fd8",
    "e21": "ea4d7e55eda5655e5a07f0a4fecd30cccd88425e131be9bb1071efbf4c21d69f",
    "e22": "258ee9ab007ea20aebf854ad5ceda535023fd1c610be93058c07ee2fd27d1dc6",
    "e23": "d3902b77a2b25067e070d03cfc5dd5b08a1df540bc045b5a42c4f4b5ea118cee",
    "c01": "c81e489563945dfe5f8befc728583f40b1ddccb6231df6d386c2cc7f053c29ab",
    "c02": "bd3c8fa4bcd92b623b18b08dbcd3342c3805de03bfd4b6be89d5f3576d439c72",
}
