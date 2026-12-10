"""独立复算二次式、平移、对称和分段交点。"""

from hashlib import sha256
from itertools import combinations, product

import sympy as sp


Q = sp.Rational
x, a, b, c, m, n, p, q, t = sp.symbols("x a b c m n p q t", real=True)
R = sp.S.Reals


def equal(left, right):
    assert sp.expand(left - right) == 0, (left, right)


def roots(expr, domain=R):
    return sp.solveset(expr, x, domain=domain)


def leading(expr):
    return sp.Poly(expr, x).nth(2)


def vertex(expr):
    stationary, = sp.solve(sp.diff(expr, x), x)
    return stationary, sp.simplify(expr.subs(x, stationary))


def flip_center(expr, h, k):
    return sp.expand(2 * k - expr.subs(x, 2 * h - x))


def absolute_roots(expr, height):
    if height < 0:
        return sp.EmptySet
    return roots(expr - height).union(roots(expr + height))


def folded_intersections(expr, line, left, right):
    return sp.Union(roots(expr - line, sp.Interval(-sp.oo, left)),
                    roots(-expr - line, sp.Interval(left, right)),
                    roots(expr - line, sp.Interval(right, sp.oo)))


def handout():
    # h01–h02：开口约束后确定顶点；枚举 55 的所有因子对。
    curve = (m*m - 2)*x*x - 4*m*x + n
    h, k = vertex(curve)
    base = {y for y in sp.solve(h - 2, m) if y*y < 2}
    assert base == {-1}
    assert sp.solve(k.subs(m, -1) - 2, n) == [-2]
    equal(curve.subs({m: -1, n: -2}), -(x - 2)**2 + 2)
    assert len(roots(4 - (x - 6)**2)) == 2
    assert sum(roots(4 - (x - 6)**2)) == 12
    for height in (Q(1, 3), Q(2), Q(4), Q(9)):
        left, right = sorted(roots(height - height**3 / 64 * (x - 2*height + 2)**2))
        assert (right-left)*height/2 == 8
    candidates = {left + right + 2 for left, right in product(sp.divisors(55), repeat=2)
                  if left*right == 55 and sp.isprime(left+right+1)}
    assert candidates == {18}
    equal((x-2)*(x-18), x*x-20*x+36)
    assert ((x-2)*(x-18)).subs(x, 7) == ((x-2)*(x-18)).subs(x, 13) == -55

    # h03–h07：直接将坐标代换后求表达式，另由判别式复核相切。
    equal(-(x + 1)**2 + 3, -x*x - 2*x + 2)
    original = -2*x*x + 4*x + 1
    equal(original.subs(x, x+1)-3, -2*x*x)
    equal((x*x+x).subs(x, x-2), x*x-3*x+2)
    assert sp.solve(sp.discriminant(2*(x-p)**2-(x-4), x), p) == [Q(31, 8)]
    assert sp.solve(sp.discriminant(2*x*x-q-(x-4), x), q) == [Q(31, 8)]
    shifted = 2*(x+p)**2+q
    assert sp.solve([shifted.subs(x, 1)-3, shifted.subs(x, 4)-9], [p, q]) == [(-2, 1)]
    equal((-Q(1, 2)*(x-3)**2+2).subs(x, x+3)-2, -x*x/2)
    f = x*x-2*x-1
    equal(-f, -x*x+2*x+1)
    equal(f.subs(x, -x), x*x+2*x-1)
    equal(flip_center(f, 0, 0), -x*x-2*x+1)
    equal(flip_center(x*x+x-2, 0, 0), -x*x+x+2)
    first = a*(x+2)**2-1
    second = flip_center(first, 1, 0)
    equal(second, -a*(x-4)**2+1)
    gap = (first-second).subs(x, 0)
    assert set(sp.solve(gap**2-18**2, a)) == {1, -Q(4, 5)}

    # h08–h10：每一临界水平的根数，及封闭图形的纵向宽度。
    for level, expected in ((-1,0), (0,2), (1,4), (Q(25,4),3), (7,2)):
        assert len(absolute_roots(x*x-5*x, level)) == expected
    assert roots(x*x-2*abs(x)+2-2) == sp.FiniteSet(-2,0,2)
    f1 = (-(x-2)**2+5).subs(x, x+2)
    f2 = -(-(x-2)**2+5)
    assert sp.reduce_inequalities([sp.diff(f1,x)<=0, sp.diff(f2,x)<=0],x).as_set() == sp.Interval(0,2)
    assert roots(f1-f2) == sp.FiniteSet(-1,3)
    assert vertex(sp.expand(f1-f2)) == (1,8)

    # h11–h14：图象方向、横截距裂项、等腰直角和等距数据纠错。
    for sign in (-1,1):
        value=Q(sign,4)
        assert sp.sign(leading(-value*x*x+2*x+2)) == -sp.sign(value)
        assert sp.sign(vertex(-value*x*x+2*x+2)[0]) == sp.sign(value)
    assert vertex(x*x/4+2*x+2) == (-4,-2)
    equal((n*x-1)*((n+1)*x-1), (n*n+n)*x*x-(2*n+1)*x+1)
    assert sum(Q(1,j)-Q(1,j+1) for j in range(1,2005)) == Q(2004,2005)
    assert roots(x*x-abs(x)-12) == sp.FiniteSet(-4,4)
    assert set(sp.solve(sp.Matrix([-4,16*a]).dot(sp.Matrix([4,16*a])), a)) == {-Q(1,4),Q(1,4)}
    measurements=[51,107,185,285,407,549,717]
    possible=set()
    for sample in combinations(enumerate(measurements),3):
        model=sp.interpolate(sample,x)
        errors=tuple((index,model.subs(x,index)) for index,value in enumerate(measurements)
                     if model.subs(x,index)!=value)
        if len(errors)==1:
            possible.add(errors[0])
    assert possible == {(5,551)}

    # h15：用三点插值逐个对照普通位置及横坐标冲突的特殊位置。
    for horizontal in (Q(-5), Q(-3), Q(-1,2), Q(0), Q(1,2), Q(3), Q(5)):
        coords={"A":(-1,0),"B":(1,0),"M":(horizontal,3),"N":(-horizontal,-3),
                "P":(horizontal-2,3),"Q":(horizontal+2,3)}
        baseline=leading(sp.interpolate([coords[i] for i in "ABM"],x))
        matches=set()
        for fourth in "NPQ":
            for trio in combinations("ABM"+fourth,3):
                if fourth not in trio:
                    continue
                sample=[coords[i] for i in trio]
                if len({point[0] for point in sample}) != 3:
                    continue
                if abs(leading(sp.interpolate(sample,x))) == abs(baseline):
                    matches.add("".join(trio))
        assert matches == {"ABN","AMP","BMQ"}

    # h16–h19：独立复算值域、根数奇偶、翻折后斜线的边界。
    assert sp.minimum(x*x-2*x,x,sp.Interval(0,3)) == -1
    assert sp.maximum(x*x-2*x,x,sp.Interval(0,3)) == 3
    assert sp.reduce_inequalities([abs(t+1)<=2, abs(t-3)<=2],t).as_set() == sp.FiniteSet(1)
    assert vertex(x*x/4+x) == (-2,-1)
    assert len(absolute_roots(x*x-2*x, 1)) == 3
    f = abs((x-5)*(x+3))-abs(x-1)
    assert f.subs(x,1) == 16
    u = sp.Symbol("u",real=True)
    left=sp.solveset(16-u*u-u-16,u,domain=sp.Interval(0,4))
    right=sp.solveset(u*u-u-16-16,u,domain=sp.Interval(4,sp.oo))
    assert left == sp.FiniteSet(0) and right == sp.FiniteSet((1+sp.sqrt(129))/2)
    allowed=[value for value in range(1,10) if sp.discriminant(2*x*x+4*x+value-1,x)>=0]
    assert allowed == [1,2,3]
    assert [value for value in allowed if all(r.is_integer and r!=0 for r in roots(2*x*x+4*x+value-1))] == [3]
    for level, count in ((-1,0),(-Q(1,2),1),(0,2),(1,2),(Q(3,2),3),(2,4)):
        assert len(folded_intersections(2*(x+1)**2-8,x/2+level,-3,1)) == count


def workbook():
    # w01–w05：二次项检查、顶点、等高点及图示系数。
    assert [v for v in sp.solve(m*m-m-2,m) if v*v+v!=0] == [2]
    equal((m*m+m).subs(m,2)*x*x+(m*m+3*m+2).subs(m,2)*x+(m*m+2*m).subs(m,2),6*x*x+12*x+8)
    for factor in (1,-1,-Q(1,2),2):
        assert vertex(factor*x*x) == (0,0)
        assert (factor*x*x).subs(x,-2) == 4*factor
    assert {vertex(x*x+d) for d in (-1,0,1)} == {(0,-1),(0,0),(0,1)}
    h,k=vertex(2*x*x-4*x+4)
    assert sp.solve([2*m-2*n-h,4*n-3*m-k],(m,n)) == {m:4,n:Q(7,2)}
    f=2*x*x+9*x+34
    assert 2*vertex(f)[0] == -Q(9,2) and f.subs(x,-Q(9,2)) == f.subs(x,0) == 34
    for coefficient, linear, constant in ((2,1,-5),(1,2,-4),(3,1,-1)):
        assert coefficient+linear>0 and coefficient*constant<0

    # w06–w10：逐个验证图示数据、用插值复核三个解析式和两根距离。
    assert vertex(x*x-x-1)[0] == Q(1,2)
    assert leading(x*x-x-1) == 1
    f=-(x-Q(3,4))**2+Q(1,3)
    aa,bb,cc=sp.Poly(f,x).all_coeffs()
    assert [sp.sign(i) for i in (aa*bb,aa*cc,aa+bb+cc,aa-bb+cc,2*aa+bb,2*aa-bb)] == [-1,1,1,-1,-1,-1]
    for ax,h,cx in ((1,Q(1,2),-1),(2,Q(1,2),-1),(1,Q(1,3),-2)):
        bx=-2*ax*h
        if ax+bx+cx<0<ax-bx+cx:
            assert abs(ax+bx+cx)-abs(ax-bx+cx)+abs(2*ax+bx)-abs(2*ax-bx)<0
    interpolated=[sp.interpolate(rows,x) for rows in (
        ((0,0),(-1,11),(1,9)), ((1,4),(3,4),(5,0)), ((1,3),(0,2),(5,3)))]
    for f,g in zip(interpolated,(10*x*x-x,-(x-2)**2/2+Q(9,2),-(x-1)*(x-5)/5+3)):
        equal(f,g)
    for f in (x*x-4*x+2,-Q(9,7)*x*x-Q(12,7)*x+2):
        assert f.subs(x,0)==2 and f.subs(x,1)==-1
        first,last=sorted(roots(f),key=float)
        assert sp.simplify(last-first)==2*sp.sqrt(2)

    # w11–w17：抛物线形状和移动、去重，验角度变换与双分支。
    first=-2*x*x+2*x
    top=vertex(first)
    assert top==(Q(1,2),Q(1,2)) and first.subs(x,1)==0
    assert -top[1]/(1-top[0])==-1
    equal((-2*(x+2)**2+3).subs(x,x-3)-4,-2*(x-1)**2-1)
    assert sp.solve((a*x*x-5*x+4*a).subs(x,5)-4,a)==[1]
    f=x*x-5*x+4
    assert vertex(f)==(Q(5,2),-Q(9,4))
    assert vertex(f.subs(x,x+3)+3)==(-Q(1,2),Q(3,4))
    equal(flip_center(-x*x,0,0),x*x)
    for coefficient in (-4,4):
        assert absolute_roots(x*x+coefficient*x,4)==sp.FiniteSet(-Q(coefficient,2),
               -Q(coefficient,2)-2*sp.sqrt(2),-Q(coefficient,2)+2*sp.sqrt(2))
    for value,count in ((-1,0),(0,2),(Q(1,2),4),(1,3),(2,2)):
        assert len(absolute_roots(x*x-4*x+3,value))==count
    assert roots(x*x+sp.sqrt(3)*abs(x))==sp.FiniteSet(0)
    assert roots(x*x-sp.sqrt(3)*abs(x))==sp.FiniteSet(-sp.sqrt(3),0,sp.sqrt(3))
    for linear,constant in ((-4,1),(-2,5),(-3,-7)):
        old=x*x+linear*x+constant
        shifted=sp.expand(old.subs(x,x-linear))
        equal(shifted,x*x-linear*x+constant)
        bottom=vertex(old)[1]
        for h in (bottom-1,bottom,(bottom+constant)/2,constant,constant+1):
            assert (len(roots(old-h).union(roots(shifted-h)))==4)==(h>bottom and h!=constant)

    # w18–w23：整式公根、逆平移、折叠交点、函数和图象。
    f=(x-t)*(x-2*t)
    equal(f.subs(x,2*t),0)
    assert sp.cancel(f.subs(x,0)/sp.Poly(f,x).nth(1)**2)==Q(2,9)
    assert set(sp.solve(f.subs(x,1)-28,t))=={Q(9,2),-3}
    equal((-2*(x+2)**2+4).subs(x,x-3)-2,-2*x*x+4*x)
    f=-2*(x-4)**2+8
    assert roots(f)==sp.FiniteSet(2,6) and vertex(f)==(4,8)
    assert (-2*(x-4)**2+40).subs(x,0)==8
    equal(flip_center(a*x*x+b*x+c,0,0),-a*x*x+b*x-c)
    assert roots(abs((x-2)*(x+3))-4-abs(x-1))==sp.FiniteSet(-1-2*sp.sqrt(3),-1,1,3)
    zeroes=roots(x*x-2009*abs(x)+2011)
    assert len(zeroes)==4 and sp.simplify(sum(zeroes))==0
    f=x*x-2*x
    g=f.subs(x,-x)
    assert vertex(f)==(1,-1) and vertex(g)==(-1,-1)
    assert sp.solve(sp.discriminant(f-x-b,x),b)==[-Q(9,4)]
    for level,count in ((-3,0),(-Q(9,4),1),(-1,2),(-Q(1,4),3),(0,3),(1,4)):
        assert len(roots(f-x-level).union(roots(g-x-level)))==count


def original():
    # 原创变式、专项训练、二试挑战逐个复算。
    assert (m*m-4<0).as_set()==sp.Interval.open(-2,2)
    assert vertex(-3*(x+1)**2+5)==(-1,5)
    equal(flip_center(x*x-4*x+1,1,2),-x*x+7)
    assert sp.interpolate([(-2,0),(4,0),(1,-18)],x)==sp.expand(2*(x+2)*(x-4))
    assert set(sp.solve(sp.discriminant(x*x+m*x+4,x)-36,m))=={-2*sp.sqrt(13),2*sp.sqrt(13)}
    assert set(sp.solve(vertex((t-1)*x*x+2*(t+1)*x+3)[1]+6,t))=={2,5}
    equal((x*x+2*x-3).subs(x,x-2)-1,(x-1)**2-5)
    equal(flip_center(-(x-2)**2+3,-1,2),(x+4)**2+1)
    f=(x+1)**2-2
    g=(x-2)**2-2
    assert roots(f-g)==sp.FiniteSet(Q(1,2))
    assert f.subs(x,Q(1,2))==Q(1,4)
    assert absolute_roots((x+2)**2-9,9)==sp.FiniteSet(-2,-2-3*sp.sqrt(2),-2+3*sp.sqrt(2))
    assert roots(x*x-4*abs(x)+5-5)==sp.FiniteSet(-4,0,4)
    for level,count in ((-1,0),(0,2),(1,4),(4,3),(5,2)):
        assert len(absolute_roots(x*x-2*x-3,level))==count
    for level,count in ((-4,0),(-3,1),(0,2),(1,3),(2,4),(Q(13,4),3),(4,2)):
        assert len(folded_intersections((x-1)**2-4,x+level,-1,3))==count
    diff = (-(x-1)**2+6)-((x-p)**2+2*p-8)
    assert set(sp.solve(vertex(diff)[1]-12,p))=={-3,1}
    for position in (-3,1):
        f=diff.subs(p,position)
        first,last=sorted(roots(f))
        assert sp.simplify(last-first)==2*sp.sqrt(6)
        assert vertex(f)[1]==12


def verify_lec01(data):
    assert data["id"]=="lec01"
    assert [q["id"] for q in data["questions"]]==(
        [f"h{i:02}" for i in range(1,20)]+[f"w{i:02}" for i in range(1,24)]+
        ["v01","v02","v03","e11","e12","e13","e21","e22","e23","e31","e32","e33","c01","c02"])
    handout()
    workbook()
    original()
    text="\n".join(row[field] for row in data["questions"] for field in ("stem","answer","level3_solution"))
    assert sha256(text.encode()).hexdigest()=="5284b2b962493ae9adc911ad1cee35e2bfea0745a1d89a122e1621f5ec53ced2", "第 1 讲题干、答案或解析有改动，请复核"
