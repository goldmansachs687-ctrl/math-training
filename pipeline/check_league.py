"""第 1 讲联赛实战题与二试附加题的精确验算。"""
from itertools import product
from math import gcd

import sympy as sp

R = sp.Rational


def identity(left, right):
    if sp.cancel(left - right) != 0:
        raise ValueError(f"恒等式不成立：{left} ≠ {right}")


def v07():
    k = sp.symbols("k", positive=True, integer=True)
    summand = 1/(k*(k+1)*(k+2))
    identity(summand, (1/(k*(k+1)) - 1/((k+1)*(k+2)))/2)
    exact = sum(summand.subs(k, index) for index in range(10, 41))
    assert 1/exact == 220 + R(24200, 1612)
    assert sp.floor(1/exact) == 235


def v08():
    x = sp.symbols("x", real=True)
    a, b, c = x/(x-1), (x+1)/x, R(3,2)
    differences = (a-b, a-c, b-c)
    formulas = (1/(x*(x-1)), (3-x)/(2*(x-1)), (2-x)/(2*x))
    switches = set()
    for difference, formula in zip(differences, formulas):
        identity(difference, formula)
        num, den = sp.fraction(sp.cancel(difference))
        switches.update(sp.solve(num, x))
        switches.update(sp.solve(den, x))
    assert switches == {0, 1, 2, 3}
    # 相邻临界点之间无零点、极点，每个差在该段保持同号。
    signs = {
        -1: (1, -1, -1), R(1,2): (-1, -1, 1), R(3,2): (1, 1, 1),
        2: (1, 1, 0), R(5,2): (1, 1, -1), 3: (1, 0, -1), 4: (1, -1, -1),
    }
    for value, expected in signs.items():
        assert tuple(sp.sign(d.subs(x, value)) for d in differences) == expected


def v09():
    # 直接长除 8104 位，独立于题解所用的三项读取周期。
    remainder, digits = 5, []
    for _ in range(4*2026):
        digit, remainder = divmod(10*remainder, 28)
        digits.append(digit)
    assert digits[:8] == [1,7,8,5,7,1,4,2]
    assert digits[3::4][:6] == [5,2,1,5,2,1]
    assert sum(digits[3::4]) == 5405
    assert (R(17, 100) + R(857142, 100*999999)) == R(5, 28)


def v10():
    # 按各自实际抵达端点的时间切开运动，在线性小段上独立解位置差为零。
    stop, length = 54, 6
    segments = {R(0), R(stop)}
    for speed in [2,5]:
        step = R(length, speed)
        segments.update(step*i for i in range(1, int(stop/step)+1))
    breaks = sorted(segments)

    def position(start, speed, t):
        phase = (start + speed*t) % (2*length)
        return phase if phase <= length else 2*length-phase

    def gap(t):
        return position(0, 2, t) - position(length, -5, t)

    contacts = set()
    for lo, hi in zip(breaks, breaks[1:]):
        left, right = gap(lo), gap(hi)
        if left == 0:
            contacts.add(lo)
        if right == 0:
            contacts.add(hi)
        if left*right < 0:
            contacts.add(lo-left*(hi-lo)/(right-left))
    contacts.discard(0)
    first = {R(6*(2*k+1), 7) for k in range(32)}
    second = {R(2*(2*k+1)) for k in range(14)}
    assert contacts == first | second and len(contacts) == 41
    endpoints = {t for t in contacts if position(0,2,t) in {0,6}}
    assert endpoints == first & second == {6,18,30,42,54}


def v11():
    a,b = sp.symbols("a b", integer=True, positive=True)
    identity((a-12)*(b-12)-144, a*b-12*a-12*b)
    candidates = [(u+12, 144//u+12) for u in sp.divisors(144) if u<=12]
    assert candidates == [(13,156),(14,84),(15,60),(16,48),(18,36),(20,30),(21,28),(24,24)]
    assert all(R(1,i)+R(1,j)==R(1,12) for i,j in candidates)
    assert [(i,j) for i,j in candidates if (i+j)%2] == [(13,156),(15,60),(21,28)]


def c01():
    a,b,c,d,p,q,m,n=sp.symbols("a b c d p q m n")
    det = b*c-a*d
    denominator = m*b+n*d
    target = (m*a+n*c)/denominator
    identity(d*(b*p-a*q)+b*(c*q-d*p),det*q)
    identity(target-a/b,n*det/(b*denominator))
    identity(c/d-target,m*det/(d*denominator))
    # 对给定区间，只需枚举 [0,1] 内候选；更大的正分数更远。
    for a,b,c,d in [(7,17,5,12),(1,3,1,2),(1,2,2,3)]:
        low, high = R(a,b), R(c,d)
        candidates = {R(i,j) for j in range(1,b+d) for i in range(1,j+1)}
        assert not any(low < x < high for x in candidates)
        for m,n in [(3,2),(1,3),(d,b)]:
            target = R(m*a+n*c,m*b+n*d)
            minimum = min(abs(target-r) for r in candidates)
            nearest = {r for r in candidates if abs(target-r)==minimum}
            expected = {low,high} if n*d==m*b else {low} if n*d<m*b else {high}
            assert nearest == expected
    assert R(31,75)-R(7,17) == R(2,17*75) < R(5,12)-R(31,75)


def c02():
    n,k=sp.symbols("n k", integer=True, positive=True)
    difference = 1/(k-R(1,2))-1/(k+R(1,2))
    identity(1/k**2, (1-1/(4*k**2))*difference)
    upper = 1/(n+R(1,2)) - 1/(2*n+R(1,2))
    lower = (1-1/(4*(n+1)**2))*upper
    identity(1/(2*n+1)-upper, 1/((2*n+1)*(4*n+1)))
    identity(lower-1/(2*n+2), (n-1)/(2*(n+1)**2*(4*n+1)))
    for index in range(1, 41):
        exact = sum(R(1,j*j) for j in range(index+1,2*index+1))
        assert lower.subs(n,index)<=exact<upper.subs(n,index)
        assert sp.floor(1/exact) == (4 if index==1 else 2*index+1)


def c03():
    # 广度优先枚举最短步数，不使用证明中的充要条件来生成可达态。
    start = (0,0,0)
    shortest, frontier = {start:0},{start}
    for count in range(1,9):
        new = set()
        for state in frontier:
            for selected in range(3):
                dest = tuple(x+(2 if i==selected else -1) for i,x in enumerate(state))
                if dest not in shortest:
                    new.add(dest)
        shortest.update({state:count for state in new})
        frontier = new
    for state,count in shortest.items():
        assert sum(state)==0 and len({i%3 for i in state})==1
        assert -min(state)==count
        choices = [(value+count)//3 for value in state]
        assert sum(choices)==count and tuple(3*i-count for i in choices)==state
    for a,b in product(range(-8,9),repeat=2):
        state = (a,b,-a-b)
        if -min(state)<=8:
            assert (state in shortest)==(len({i%3 for i in state})==1)
    assert shortest[(5,-1,-4)] == 4
    t,v = sp.symbols("t v",integer=True)
    identity(2*v-(t-v),3*v-t)


def c04():
    def prefix_period(p,q):
        steps = {}
        remainder = p
        while remainder not in steps:
            steps[remainder]=len(steps)
            remainder = 10*remainder % q
        return steps[remainder], len(steps)-steps[remainder]

    def predicted(q):
        factors=sp.factorint(q)
        a,b = factors.get(2,0),factors.get(5,0)
        u=q//(2**a*5**b)
        if u==1:
            return None
        return max(a,b), int(sp.n_order(10,u))

    for q in range(3,91):
        expected=predicted(q)
        if expected:
            for p in range(1,q):
                if gcd(p,q)==1:
                    assert prefix_period(p,q)==expected
    assert predicted(1480)==prefix_period(7,1480)==(3,3)


def c05():
    a,b,c=sp.symbols("a b c",positive=True)
    u=a/(a+b)+b/(b+c)+c/(c+a)
    identity(2*u-3,(a-b)*(b-c)*(a-c)/((a+b)*(b+c)*(a+c)))
    identity(b/(a+b)-c/(a+c),a*(b-c)/((a+b)*(a+c)))
    k=sp.symbols("k",integer=True,positive=True)
    low = u.subs({a:1+2/k,b:1+1/k,c:1},simultaneous=True)
    high = u.subs({a:k**2,b:k,c:1},simultaneous=True)
    assert sp.limit(low,k,sp.oo)==R(3,2)
    identity(2-high,2/(k+1)-1/(k**2+1))
    assert sp.limit(high,k,sp.oo)==2
    for first in range(3,10):
        for second in range(2,first):
            for third in range(1,second):
                value=u.subs({a:first,b:second,c:third})
                assert R(3,2)<value<2


CHECKS = {fn.__name__:fn for fn in (v07,v08,v09,v10,v11,c01,c02,c03,c04,c05)}
