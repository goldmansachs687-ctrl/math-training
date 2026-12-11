"""独立核对第 4 期上册第 3、4 讲的坐标、角度和拼接枚举。"""

from hashlib import sha256
from itertools import combinations, product
from math import isqrt

import sympy as sp

from check_vol3_lec03_04 import det, equal, length2, midpoint, point


def project(p, start, end):
    direction = end - start
    return start + (p - start).dot(direction) / direction.dot(direction) * direction


def area(*points):
    return sp.Abs(sum(det(left, right) for left, right in zip(points, (*points[1:], points[0])))) / 2


def check_right_triangle_examples():
    # h01–h02：等积计算和带参数的垂直条件。
    a, b, c = point(0, 4), point(4, 1), point(2, 0)
    assert 2 * area(a, b, c) / sp.sqrt(length2(a, b)) == 2
    a, b, e, f = point(0, 4), point(4, 4), point(4, 1), point(1, 0)
    m = project(b, a, e)
    assert det(m - b, f - b) == 0 and length2(b, m) == sp.Rational(144, 25)
    x, y = sp.symbols('x y', positive=True)
    z = sp.sqrt(x*x + y*y)
    height = x*y/z
    equal(1/x**2 + 1/y**2, 1/height**2)
    equal(z + height - x - y, (z-x)*(z-y)/z)
    e, f = sp.symbols('e f', real=True)
    a, b, c = point(0, 0), point(x, 0), point(0, y)
    m = midpoint(b, c)
    e, f = point(e, 0), point(0, f)
    equal(length2(b, e) + length2(c, f) - length2(e, f), 4 * (e-m).dot(f-m))

    # h03–h06：特殊角、斜率及等腰直角的坐标模型。
    assert [sp.tan(angle) for angle in [sp.pi/4, sp.pi/6, sp.pi/3]] == [
        1, sp.sqrt(3)/3, sp.sqrt(3)
    ]
    slopes = [sp.Rational(1, n) for n in (1, 2, 3)]
    assert slopes[0]*slopes[1] + slopes[0]*slopes[2] + slopes[1]*slopes[2] == 1
    e, c = point(0, 0), point(x+y, 0)
    m = midpoint(point(0, x), point(x+y, y))
    equal(length2(m, e), length2(m, c))
    equal((e-m).dot(c-m))
    p = sp.Rational(2, 3)
    f, d = point(p, 2*p), point(0, 1)
    equal((f - point(0, 0)).dot(d - point(2, 0)))
    equal(f[0] / (f-d)[1], 2)

    # h07–h08：直径判据、任意垂足的等距式与重合反例。
    a, b, c = point(0, 0), point(x, y), point(x, -y)
    m = midpoint(b, c)
    equal(4 * length2(a, m) - length2(b, c), 4 * (b-a).dot(c-a))
    d = point(2, 1)
    p, q = project(d, b, a), project(d, c, a)
    equal(length2(midpoint(a, d), p), length2(midpoint(a, d), q))
    a, b, c, d = point(0, 0), point(2, 0), point(0, 2), point(1, 1)
    assert midpoint(a, d) == midpoint(project(d, a, b), project(d, a, c))

    # h09–h13：角度分支、滑动时的最大距离、垂线及相似比例。
    assert sp.sin(sp.pi/6) == sp.Rational(1, 2)
    assert sp.pi/12 < sp.pi/4 < 5*sp.pi/12
    u, v = sp.symbols('u v', real=True)
    o, a, b, c = point(0, 0), point(u, 0), point(0, v), point(u+v/2, u/2)
    equal((b-a).dot(c-a), 0)
    equal(length2(a, c), length2(a, b)/4)
    t = sp.symbols('t', nonnegative=True)
    oa = 2/sp.sqrt(1+t*t)
    radius2 = length2(o, c).subs({u: oa, v: t*oa})
    maximum2 = 3+2*sp.sqrt(2)
    equal(maximum2-radius2, (2+2*sp.sqrt(2))*(t-(sp.sqrt(2)-1))**2/(1+t*t))
    equal(radius2.subs(t, sp.sqrt(2)-1), maximum2)
    equal(length2(o, c).subs({u: 0, v: 2}), 1)
    a, b, c = point(0, 2), point(-2*sp.sqrt(3), 0), point(2*sp.sqrt(3), 0)
    f = sp.Line(*[sp.Point(*p) for p in (a,b)]).perpendicular_line(
        sp.Point(*midpoint(a,b))).intersection(sp.Line(sp.Point(*b),sp.Point(*c)))[0]
    equal(length2(point(*f), c), 4*length2(point(*f), b))
    b, a, c = point(0,0), point(5,3), point(-3,5)
    assert (a-b).dot(c-b) == 0 and length2(a,c) == 68
    short = sp.Rational(1,2)
    assert short * sp.sin(sp.pi/6) + short * sp.cos(sp.pi/6)**2 / sp.sin(sp.pi/6) == 1

    # h14：钝角情形两圆圆心不同，两个投影仍在两圆上。
    a,b,c = point(2,1),point(0,0),point(4,0)
    d, e, f = project(a,b,c),project(c,b,a),point(2,4)
    assert d == point(2,0) and e == point(sp.Rational(16,5), sp.Rational(8,5))
    assert (f-d).dot(c-b) == (f-e).dot(a-b) == 0
    p,q = midpoint(b,f),midpoint(a,c)
    assert p != q and length2(p,d)==length2(p,e) and length2(q,d)==length2(q,e)


def check_right_triangle_workbook():
    # w01–w04：垂距、平方差、公垂边与反方向的两种角。
    a,b,c = point(0,0), point(6,0), point(3,4)
    d=project(c,a,b)
    assert [sp.sqrt(length2(p,project(p,m,n))) for p,m,n in
            [(c,a,b),(a,b,c),(d,b,c)]] == [4,sp.Rational(24,5),sp.Rational(12,5)]
    s,t,u,v,d=sp.symbols('s t u v d', real=True)
    b,c,m,n,o=point(-d,0),point(d,0),point(s,t),point(u,v),point(0,0)
    equal(length2(b,m)+length2(c,n)-length2(o,m)-length2(o,n),2*d*(s-u+d))
    equal(((m-b).dot(n-c) - m.dot(n)).subs(u,s+d))
    assert sp.solve(sp.Symbol('h')*sp.Rational(3,2)-6) == [4]
    assert (sp.pi/4 + sp.pi/3,sp.pi/3 - sp.pi/4) == (7*sp.pi/12,sp.pi/12)
    p,q=sp.Rational(1,3),sp.Rational(1,2)
    assert (p+q)/(1-p*q)==1

    # w05–w08：等腰向量、折线在直径圆上、角度分支与重合。
    x,y=sp.symbols('x y', real=True)
    m=point(x/2,x/2)
    u,v=point(0,y)-m,point(x-y,0)-m
    equal(u.dot(v))
    equal(u.dot(u),v.dot(v))
    assert ((1+sp.sqrt(3))**2-4).expand()/4 == sp.sqrt(3)/2
    assert 2*6*5/2 == 30
    a,b,c=point(3,0),point(0,0),point(0,4)
    for offset, sign in [(-8,-1),(sp.Rational(-16,3),0),(-2,1),(2,1),(8,1)]:
        e=point(offset,0)
        d=project(e,c,a)
        m=midpoint(e,c)
        assert length2(m,b)==length2(m,d)
        assert sp.sign((d-c).dot(a-c))==sign
    p=point((x+y)/2,(x+y)/2)
    a,b=point(0,x),point(y,0)
    equal(length2(a,p),length2(b,p))
    equal((a-p).dot(b-p))

    # w09–w16：最大半径、周长反推、折叠递推与整数穷举。
    o,m=point(0,0),point(sp.sqrt(2)/2,sp.sqrt(2)/2)
    equal(length2(o,m + sp.sqrt(3)*m),(1+sp.sqrt(3))**2)
    assert (14**2-10**2)/4==24 and sp.sin(sp.pi/6)==sp.Rational(1,2)
    assert (1/sp.sqrt(2))**2==sp.Rational(1,2)
    base_angle=25*sp.pi/180
    exterior=base_angle+(sp.pi-(sp.pi-2*base_angle))
    assert exterior==5*sp.pi/12
    equal((4*sp.sqrt(6))/sp.sqrt(3)+2*sp.sqrt(2),6*sp.sqrt(2))
    solutions=set()
    for d in (2,4):
        for factor in sp.divisors(d*d//2):
            other=d*d//(2*factor)
            if factor<=other:
                a,b=factor+d,other+d
                c=a+b-d
                assert a*a+b*b==c*c and (a+b+c)*2 % (a*b)==0
                solutions.add((a,b,c))
    assert solutions=={(3,4,5),(5,12,13),(6,8,10)}
    assert min((d+57//d)//2 for d in sp.divisors(57) if d<57//d)==11


def check_right_triangle_training():
    # v01–v03.
    assert sp.Rational(7,2)*sp.sqrt(14**2-7**2)==49*sp.sqrt(3)/2
    assert (17**2-13**2)//4==30 and sp.sqrt(10**2-6**2)==8
    for u,v,h,s in [(1,9,3,15),(2,8,4,20),(4,25,10,145)]:
        assert sp.sqrt(u*v)==h and (u+v)*h==2*s
    for a,b,m in [(6,8,5),(10,24,13),(16,30,17)]:
        assert a*a+b*b==4*m*m
    for delta,least in [(21,5),(33,7),(77,9)]:
        assert min((a+delta//a)//2 for a in sp.divisors(delta) if a<delta//a)==least
    # c01–c02.
    t=sp.symbols('t',real=True)
    d=16*(1-t)**2+9*t*t
    minimum=sp.solve(sp.diff(d,t),t)[0]
    assert sp.sqrt(d.subs(t,minimum))==sp.Rational(12,5)
    assert sp.sqrt(max(d.subs(t,value) for value in [0,1]))==4
    pairs=set()
    for a in sp.divisors(18):
        b=18//a
        if a<=b:
            triple=a+6,b+6,a+b+6
            assert triple[0]**2+triple[1]**2==triple[2]**2
            pairs.add(triple)
    assert pairs=={(7,24,25),(8,15,17),(9,12,15)}


def check_parallelogram_examples():
    # h01：四图坐标和三组相对顶点。
    a,b,c,d,e,f=sp.symbols('a b c d e f')
    vectors=[
        (point(0,0),point(1,2),point(4,0),point(5,2)),
        (point(0,0),point(c,d),point(e,0),point(c+e,d)),
        (point(a,b),point(c,d),point(e,b),point(c+e-a,d)),
        (point(a,b),point(c,d),point(e,f),point(c+e-a,d+f-b)),
    ]
    for a,b,d,c in vectors:
        assert midpoint(a,c)==midpoint(b,d)
    r=sp.Rational
    g,s,h=point(r(-1,2),r(5,2)),point(r(1,2),r(9,2)),point(2,0)
    assert {tuple(sum_ - opposite) for sum_,opposite in [(s+h,g),(g+h,s),(g+s,h)]}=={
        (-2,7),(1,-2),(3,2)
    }

    # h02–h03：面积相等及余弦平方差。
    a,b,c,d=point(0,2),point(0,0),point(4,0),point(4,2)
    e,f=point(1,2),point(0,1)
    assert area(c,b,e)==area(c,d,f)==area(a,b,c,d)/2
    u,v,t,k=sp.symbols('u v t k',real=True)
    diff=(u*u+v*v-2*u*v*k)-((u-t)**2+(v-t)**2-2*(u-t)*(v-t)*k)
    equal(diff,2*t*(u+v-t)*(1-k))

    # h04：核实四组反例和对角线相关的代数判据。
    a,b,c,d=point(1,0),point(2,1),point(-3,0),point(-2,-1)
    assert length2(a,b)==length2(c,d) and midpoint(b,d)==point(0,0)
    assert midpoint(a,c)!=midpoint(b,d)
    a,b,c,d=point(0,2),point(-1,0),point(0,-1),point(1,0)
    assert length2(a,b)==length2(a,d) and length2(c,b)==length2(c,d)
    assert midpoint(a,c)!=midpoint(b,d)
    assert sp.sin(75*sp.pi/180)==sp.sin(105*sp.pi/180)
    assert 45+105 != 75+15
    a,b,c,d=point(1,1),point(0,0),point(3,0),point(2,1)
    assert det(a-d,b-c)==0 and length2(a,b)==length2(c,d)
    assert det(b-a,c-d)!=0
    x,y=sp.symbols('x y',positive=True)
    base=point(1,0)
    assert det(base,point(x,y))==y and det(base,point(-x,-y))==-y

    # h05–h06：垂足半转以及互相对应的路线。
    a,b=point(3,1),point(1,-2)
    c,d=-a,-b
    o=point(0,0)
    assert project(a,b,d)+project(c,b,d)==o and project(b,a,c)+project(d,a,c)==o
    x,y,h=sp.symbols('x y h',real=True)
    a,b,c,d,e,f=point(0,0),point(x+y,0),point(x,h),point(y,h),point(0,h),point(0,2*h)
    assert length2(b,d)==length2(c,f) and length2(d,a)==length2(b,c)
    assert length2(a,e)==length2(f,e)

    # h07–h09：梯形三边筛选、高、底角及两种水平投影。
    assert 2*sp.sqrt(2)/3*5==10*sp.sqrt(2)/3 and r(3+8,2)==r(11,2)
    feasible=[]
    for bases in combinations(range(1,5),2):
        legs=sorted(set(range(1,5))-set(bases))
        if legs[1]-legs[0] < abs(bases[0]-bases[1]) < legs[1]+legs[0]:
            feasible.append(bases)
    assert feasible==[(1,4)]
    x,a,b,h=sp.symbols('x a b h',real=True)
    equal((x-(b-a)/2)**2+h*h-((b-a)/2)**2,x*(x+a-b)+h*h)
    assert (180-30)//2==75 and sp.sqrt(8**2-2**2)*4/2==4*sp.sqrt(15)
    for a,b,s in [(6,15,150),(13,4,42)]:
        pa,pb,pc,pd=point(a,12),point(0,0),point(b,0),point(16,12)
        assert length2(pa,pc)==225 and length2(pb,pd)==400 and area(pa,pb,pc,pd)==s

    # h10–h13：严格单调、缺角的截面积、圆心和双比例。
    u,t=sp.symbols('u t',positive=True)
    norm2=length2(point(t,0),point(u,2))
    derivative=1+sp.diff(norm2,t)/(2*sp.sqrt(norm2))
    equal(derivative,1+(t-u)/sp.sqrt((t-u)**2+4))
    equal(norm2-(t-u)**2,4)
    a,b=r(1,3),r(1,4)
    target=(1-a*(1-b))/2
    cut_x=target+a*(1-b)
    cut_y=b+(target-b)/(1-a)
    assert cut_x>a and cut_y>b
    assert cut_x-a*(1-b)==b+(1-a)*(cut_y-b)==target
    centers=[point(-1,-1),point(1,-1),point(1,1),point(-1,1)]
    assert set(map(tuple,centers))=={tuple(-p) for p in centers}
    p,q,r0,s,u,v=sp.symbols('p q r s u v',positive=True)
    equal((u*p/r0+(1-u)*q/s-1).subs({p:r0,q:s}))
    equal((v*r0/p+(1-v)*q/s-1).subs({p:r0,q:s}))

    # h14–h16：源图角度范围、拼块比例、互补角的底长。
    theta=sp.symbols('theta',real=True)
    equal(180-theta+(180-theta)/2, 3*(180-theta)/2)
    a,b,c=point(sp.sqrt(2)/2,sp.sqrt(2)/2),point(0,0),point(2,0)
    assert project(c,b,a)==point(1,1)
    assert 2*3 == 3*2 and 2*3*4==24 and 1+2*sp.cos(sp.pi/3)==2
    q=(sp.sqrt(2)-1)/2
    equal(4*q*(1+q),1)
    equal(1/(sp.Rational(1,2)-2*q*q),1+sp.sqrt(2))


def unit_triangle(x, y, downward):
    if downward:
        return frozenset(((x+1,y),(x,y+1),(x+1,y+1)))
    return frozenset(((x,y),(x+1,y),(x,y+1)))


def tile_cells(position):
    turns,x,y=position
    template=[unit_triangle(0,0,False),unit_triangle(1,0,False),unit_triangle(0,0,True)]
    cells=set()
    for cell in template:
        vertices=[]
        for i,j in cell:
            for _ in range(turns):
                i,j=-j,i+j
            vertices.append((i+x,j+y))
        cells.add(frozenset(vertices))
    return cells


def check_trapezoid_tilings():
    # w32：先枚举面积可行项，再验证每张纸片覆盖完整且没有重叠。
    layouts={
        (4,1): [(0,0,0),(0,3,0),(3,3,1)],
        (7,1): [(0,0,0),(0,6,0),(3,6,1),(0,3,0),(3,3,1)],
        (2,2): [(4,0,2),(2,4,0),(3,2,2),(0,1,0)],
        (1,3): [(0,0,0),(2,4,0),(2,3,0),(5,0,3),(4,0,3)],
    }
    feasible={(a,k) for a,k in product(range(1,8),range(1,4))
              if k*(2*a+k) in range(6,16,3)}
    assert feasible==layouts.keys()
    for (a,k),pieces in layouts.items():
        whole={unit_triangle(x,y,flip) for y in range(k) for flip in (False,True)
               for x in range(a+k-y-int(flip))}
        covered=set()
        for position in pieces:
            cells=tile_cells(position)
            assert covered.isdisjoint(cells)
            covered |= cells
        assert covered==whole and len(whole)==3*len(pieces)
    assert [4*a+6*k for a,k in layouts]==[22,34,20,22]


def check_parallelogram_training():
    # v01–v03 与三个专项的各题。
    a,b,c=point(0,0),point(4,0),point(1,3)
    assert {tuple(p) for p in [a+b-c,b+c-a,a+c-b]}=={(5,3),(3,-3),(-3,3)}
    h=isqrt(5**2-((14-6)//2)**2)
    assert h==3 and h*(14+6)//2==30
    a,e,o=point(-5,0),point(0,0),point(0,7)
    c,f=2*o-a,2*o-e
    assert length2(e,o)==49 and length2(c,f)==25
    for a,b,c,d,x,y in [(4,1,2,5,6,6),(1,3,-2,4,-1,7),(5,2,3,-3,8,-1)]:
        b,d=point(a,b),point(c,d)
        assert midpoint(b,d)==midpoint(point(0,0),point(x,y))
    for a,b,h,s in [(4,8,6,36),(7,13,10,100),(10,16,13,169)]:
        a,b=sp.Rational(a,2),sp.Rational(b,2)
        c,d=point(a,h),point(-a,h)
        assert (c-point(-b,0)).dot(d-point(b,0))==0
        assert area(d,point(-b,0),point(b,0),c)==s
    for a,b,c,d in [(3,6,10,5),(4,10,15,6),(6,9,12,8)]:
        assert a*c==b*d
    # c01–c02：水平投影的两解与相似变换面积。
    for xa,xc,s in [(4,10,84),(10,4,36)]:
        a,b,c,d=point(xa,8),point(0,0),point(xc,0),point(15,8)
        assert length2(a,c)==100 and length2(b,d)==289 and area(a,b,c,d)==s
    r=sp.Rational
    assert 48*area(point(r(1,2),0),point(0,0),point(0,r(1,3)),point(r(1,2),r(1,2)))==10


def check_reviewed_cards(data, reviewed):
    by_id={question['id']:question for question in data['questions']}
    assert len(data['questions'])==len(by_id) and by_id.keys()==reviewed.keys()
    for qid,card in by_id.items():
        payload='\n'.join(card[field] for field in ('stem','answer','level3_solution'))
        digest=sha256(payload.encode('utf-8')).hexdigest()
        assert digest==reviewed[qid], f'{qid} 的题干、答案或解析有变化，请重新验算'
    return by_id


def verify_lec03(data):
    check_right_triangle_examples()
    check_right_triangle_workbook()
    check_right_triangle_training()
    check_reviewed_cards(data, REVIEWED_03)
    print('第 4 期上册第 3 讲：44 题，直角检验、角度分支、面积、动点最值及整数穷举通过。')


def verify_lec04(data):
    from check_vol4a_lec04_workbook import verify_workbook_exact

    check_parallelogram_examples()
    check_trapezoid_tilings()
    check_parallelogram_training()
    by_id=check_reviewed_cards(data, REVIEWED_04)
    verify_workbook_exact(by_id)
    print('第 4 期上册第 4 讲：62 题，平行判定、投影面积、等腰梯形与拼接枚举通过。')


# 对逐题复核后的题干、短答案和分步解析留存指纹。
REVIEWED_03 = {
    'h01': '3b4c1763eaeab21a0c7084714e8bb2814c47ddbb9843eeccbf3b97b8c49899c5',
    'h02': 'a70ea1c46616143feb260935c67d839aadb608ece02d448ec62d44c647ff2d37',
    'h03': 'e979a293a46b598ecdcda81ebe6e7814f6a7aaa65c449740dc735fba98e2688a',
    'h04': '38ad3ae94f94afbf41d494e76f7861c64b1d19697a83514c1c053f8ca6e85859',
    'h05': '73d1edc0c155bd3ce70e5c7a4e91466c5e38962049bb2508a6c4b4ffa377c65f',
    'h06': '59e9a7a7af3c63db243d848426f4bfa8b8467ae1f3264d15ed29655efc747263',
    'h07': 'bcb937979c0dca880f7d5671c8d0ee265b0377e513dbcc7216ac00eba70020d9',
    'h08': 'e71653a2cdeb28a4de6542730a302a4e099f6fc67e2563788771fd497a314fd0',
    'h09': '4f35c04a72e7938729926d9666e463a519ecdb6c4ffb23a97798f5b821b3659a',
    'h10': '9b924bbed090c3c66cd18d81da7278cc5b661ff28925b75fce19522771141a55',
    'h11': '6b0ee1c14d7fab6d4eea261f66cbf30a5178d5aa4820cf5831430983b7266ca7',
    'h12': '8d03db88af5e553f2b9ec2ccf3a130b6c31096786d746047649273c9c75b13ab',
    'h13': 'ea8c0b9800f2be54ff35faf9245d62d6b224680df86802d8871f48d6e912ee4f',
    'h14': 'b958741fe8204833eff090f8f8a8ff23db8ab679abd366c001e555e247546894',
    'w01': '063a34c5e9abb9b13b909ced9222272590469743ef23e6bcdc968039e7e80ecf',
    'w02': '941e5ed0fcf414d022e9bc4a2ff3b0c43ee441da48076519bc01c4b900cacd1a',
    'w03': '1b1ec92e6cda275788e0de39d8cdc28b105d19ccf8ff46f16a916b3cb604f060',
    'w04': 'acf039a099a0d46ff4b7c5e2f7fcf1ebbf9d8934b115e5a03490d32306153cdd',
    'w05': '405cc2b4d74b800dae2250472232933a35a2f242f89419fb506685255cf610b9',
    'w06': 'f1c8ad367a336296387128ae5d71e5c4fac445b4080217aa2339aa9953c823b6',
    'w07': '979499c533f2273dcad142ffb15c8340dd758c7aba45fe4b385099e8f8f7c453',
    'w08': 'f95dc0e537048a0653da12f1e19e3722f030dee15677b3538b6dca3da8b2c261',
    'w09': 'd00ae766c0cd4b746ea64f1400d54982cad6d6f3b8a6478388196909d73c899a',
    'w10': '192ff06b2363fde6a1bee9d370beca94c3dad9cebe3d9bfba01d67d6d37a22f1',
    'w11': '0bad7651cd27914cee4d8f57e1fe6b8834db7faefc360e73557475840bb51f82',
    'w12': '30f739d6f5fe30791cf92decf4570f18cf1f726c710eeae9b4326028e7e97de8',
    'w13': '64208709fb2203a5425757acb54877b60742bf6d5d883ebf45ea1f2d01c2373c',
    'w14': 'a1c5bf7818fb4c41ffd7231634fafe15b4d0fe434fc8e5cd42bc69d7697f7951',
    'w15': '1ed1d5de2953ae33d0a706a38a8b32588a6ed6a12e04686bec863d702a4b92dd',
    'w16': 'b375f75228b90904b7bee223999b35702e61b4621be14377763a35ee14734850',
    'v01': '781e253f5877217f09e31ce41f57cd1940604575d66378089f35c2d7e130bf21',
    'v02': '82c6c596b9c2fd9744e287c7dc0f2c4a60680602db35e4bc61b94e369f00c26f',
    'v03': 'c5f3fe1ea18f71d94e23404e347a83e7e1e24610146a8f4c7983863a0d4d34a0',
    'e11': 'c6fe780226e0ad9b8066095e981f0f3498d1c0dd74234dffa835358fd089b472',
    'e12': '54eb93c8f4ec938d937dba27cc6c2c20a04dd15c46c3d9bc985f448d5c89da62',
    'e13': '9dae652e8aded25d900cbf107317324939112d383b3db26287a28e8713ed1c8f',
    'e21': '664737fccbda04122bce08bbe209e7f09e443bb6ad26a1cd9bd55040b3f8d1eb',
    'e22': '18a564da18dd5e589797ab94886399137fa5f37583a469b36b0f20375156520a',
    'e23': 'c6904a938e1cdd5a18b60efd62169d4f2655e2b5d5362995a2c11f3f40933fbe',
    'e31': '0edc75d04cc21e0c9883b3822fd3094178507383a64cb3908228dd9d1ec13e15',
    'e32': '8017890d0572566e8267ce965f27a773fc3dc76a36e29d10584deada3a387ba7',
    'e33': '5ff82d48bc00fef0eefe123578d74f28c071ae55dd45ceaa48c5eed4b0b7162f',
    'c01': '8cc8bd67ec6b5fbba33b9a8bcdb8983d0f95bdb6b9d4302a5f438e4382b1b211',
    'c02': 'a8059f98bdb2110790c7a850e8dee32ac3e40baecb19ab86c1a7254c5e802923',
}
REVIEWED_04 = {
    'h01': 'fe083b313ed3ee4c42072ae7eb24ec58774b948f825eb6e270971dd2466b0a2f',
    'h02': '22ab82a64678e84d56cf83e17df1ded157b3018f92565730bb3852ba6ecbf64d',
    'h03': 'f61262a4874a16e74d8127e334bc11e372f7f35770a09f43739530bd11f8a588',
    'h04': '66a382a0bdafd6b539628a79aad74169f099c38919730c44ff71ce15bddf826a',
    'h05': 'e2889d83c495434bd8662e5d06666238d5b31c0a9fb3189e252775d63b89ef1e',
    'h06': 'ed5f412d00da12f1b4fbd060695f8a7b6f668c75613431d709a44a39ba3c928a',
    'h07': '806c8ce39514c4daddedb015c132157ffcf0906dd9667ff0f467cb52c6202f8b',
    'h08': 'a34af2d834c486eea675ccf9a48bc485e67c9f0e4edd619fe805076312c97d3d',
    'h09': '551df6fb25f9197589f4efc3550df7b0c99e14a5c4f26ba542d651a5bb8f49e2',
    'h10': 'b3dcce3de63b32afa1139da022bf5cd64743699863a79d3093be754c76009f4f',
    'h11': '3b28db08077c133e3a269d86fda537d1d3aa66f2198890800ee5e3bce95862c9',
    'h12': 'a8ef40c96b1b60e0ab1d074819661209ac25b26a1e2ba345b5477b38b3b1f9d3',
    'h13': '7909967219eaf5d45e08e8cfac410b4e53bae359489c07fc14050c38417bbcc0',
    'h14': '400b9cd1190966a9a5ad138c952ddb9ecd15e92e57d1dea80fb40f57c4fec6d6',
    'h15': 'a6de94e6762785e94e92f9c22d5685595df1d0439edc9a3d25fb1b591f31717f',
    'h16': '97810d16f5ed03571320d2dc6d492f2898fa78b11f486a0988b8c2639f6af493',
    'w01': '797b102c01768862818b0fef0f6ecd88936375a1974f3b0fbaeec84190cd40d4',
    'w02': '3ab70323328ecfa3498df06cb27dc8f2e02dc58426c445c247ea5149bdeef7d5',
    'w03': '084668183a61d05f10c7e6f9b1d96dcdd59ee71e3fd1c94902fb5dac7714955e',
    'w04': '9a0b9ea859042ff4bba1bc60528a8791c14babe8d775fc9102aeac968c44b59c',
    'w05': '0479f361a460abc3468a948ad45cad37b1da40a43bc149c392ec8a966182a97a',
    'w06': '9a6212d266b584acf98652fcca467b3682f2024c9e048a2993043b677a55024c',
    'w07': 'd34f3bfaa5269d3396dad4cba21f05bf5908d3e06c4de93725b1c929a95c8d9e',
    'w08': 'a860587520f6323e9585f8aaf1d12e7dfb3405d1056d227ec6889f8f53ecb868',
    'w09': '2d9eb0478bed8c34b8fd34058e8dbc1425a3b412ebf276ed1b7af930b824761d',
    'w10': '42d8bfcb416b503e645bac224504be08dd9f0c1ce1d2ea053889738a9e72b506',
    'w11': '16f69be23ca226c65bef6b679239134f57962f74cfe81604aa37323614afd5d1',
    'w12': '5be3a765d0cbdb143f25ff62fdeb204c40189c23345aea54f75e49f8a574a9e7',
    'w13': 'adb61c51936165164cb817b1fa8babe51a6a185855494e08373c7f2755c94201',
    'w14': 'e19e79224d7bdbda20474d1652a9ccb8ea0f081c853b4dc4904c0c9870368b9b',
    'w15': 'b9ff102a1d795901d71a8062f215115b1056e486f0e2d336143e790a16b90700',
    'w16': 'dc1004e52693dd7cb0df2033aa0265511a8d5d7b8072b10886d8fdf5e8f62769',
    'w17': '26cdb6289062acbe8aa20de3eebe46417d721e8b27daa79073ccf5dfa0226227',
    'w18': '46caea09ffa6187c120426c4cf8a4219779ea5a60182142025c111cc536bc468',
    'w19': 'b6015427bd2d805661aab9aa8ce5311a81b10ccaaa6ed26866f5fd629106b576',
    'w20': '63571c77a4a975950f12acce948e56e209bc8903dcc303397973ea27802ecbdf',
    'w21': '323ce35dc0e2c9f0edc084c62fc3e0578676782a13be95edda52fee7804aa4e1',
    'w22': '2e2193bd77845d24a022cbbb41ab36b69494a5c8f503d56ae7e1036711afac94',
    'w23': 'ed8ac7017e61e6ce00218763f453554293763027ed01d3ea9fdb235e8a317108',
    'w24': 'c10f1eefb1bcbb1196381a38d3739a90d324da0428318d5da82b2fcc3c9ffb14',
    'w25': 'bfc03aec88b6511f804660b3de9ae812844202299318ae7df22466f74580ac98',
    'w26': 'f55cbd844a291809c664a96c6357ef781984e52b8f67dbbb16595c79dae82909',
    'w27': '1e1c5ce4aeb962030cc6810b9e89630a9bc237b3a17b522348d048286dbf0e7e',
    'w28': '89ebc80d8164558e480ff4583612dbb502133428163cd4241ef81424d515ec39',
    'w29': '5341a9bb48ea5afb2402ed6d52bca5ff70bc7f33085881362d3e16bbc107b4f9',
    'w30': '45189bbf280f56be9fe90941f151a80678efc42f1f4f6c768fd84dc5cd773dc6',
    'w31': '5ba5f2b161e1e4c7b8929a3eceaa901deef14be0a7f6e9e621da7f320ec7ea4b',
    'w32': '76f74231bbe063adba2983087e35b3a0e04e580ff7e7a68984db9b1bd8c01386',
    'v01': '5dad25dde37f633cf62f592647b64937b682e10e860804a0750e91e02d5efec3',
    'v02': '335c998d718dd3ee8af815d1fe3fdaea8e086bd07c93dca2c428ffc242b93a33',
    'v03': '5b225ef64577b1204c0d295d9068ae11333b26f16bfcdd90d2d1b5e427cc1d1e',
    'e11': '2092b6b5bcddbe44fb9a2e62126b38a88b7acabe5f8c1128b78fea871c59ce01',
    'e12': '24a4460e6f21b974753f19cae849bfffd93b8da307fb31f96510becd1cb58be5',
    'e13': '362eba9638ced9e246fdc7da843a354e591800d307e6597c58aa18a1bbb50755',
    'e21': '7875fa3883ace5df4c783f57bac187b981e0ec8ee4b575fa537ba0b7c9444e0d',
    'e22': '0a10dacfc5203b31c78cd03079154c43ad042f6a9afbcaa0b0200baab696a59d',
    'e23': 'a4f045f820cab106cec1d03122c651f2ce4ef8745a8ef3ab304d31ad57a8e5ce',
    'e31': '97b1eb70d2108d5b48690c34b616381f4ce92b34ccae19d847d073d9c3889428',
    'e32': '7e2187c09bbc44c736ae4f229f9f7704a3ca272937afa036873293680d5365ca',
    'e33': '14177a5e9a8a7cb8ac834da86add91b7dfccc02167a4bf582ee9428982a470c4',
    'c01': 'cc48779977ce3166424f219432d725abf6accb10bf94422126ffd6c216734bf6',
    'c02': '4a4d9e929563c861aef9bc1cbb3157f001f31ace411ae7c18c0256be06d3ff94',
}
