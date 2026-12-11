"""以原方程、定义域和精确临界参数验算第 2 期第 9 讲。"""
from hashlib import sha256

import sympy as sp

from check_vol2_lec09_workbook import Q, R, equal, roots, verify as verify_workbook, x


a, k, m, n, t, u, v = sp.symbols('a k m n t u v', real=True)


def radical_values(expression, candidates):
    for candidate in candidates:
        equal(expression.subs(x, candidate))


def check_handout_examples():
    # 例 1–3：参数系数退化、整体换元的回代范围和互换式分支。
    poly = a*a*(x*x-x+1)-a*(x*x-1)-(a*a-1)*x
    equal(poly, (a*x-a-1)*((a-1)*x-a))
    assert set(sp.solve(poly, x)) == {(a+1)/a, a/(a-1)}
    assert sp.solve((a+1)*(a-1)-a*a, a) == []
    roots(poly.subs(a, 0), (0,))
    roots(poly.subs(a, 1), (2,))

    roots(x**4-6*x*x+5, (-sp.sqrt(5), -1, 1, sp.sqrt(5)))
    z = x*x+3*x
    roots(z*z-2*z-8, (-4, -2, -1, 1))
    roots(sp.prod(x+j for j in range(1, 5))-120, (-6, 1))
    u1 = x*x+3*x-2
    roots(u1*u1+3*u1-2-x, (-1-sp.sqrt(3), -1+sp.sqrt(3), -2-sp.sqrt(2), -2+sp.sqrt(2)))

    # 例 4：使用不重叠的实区间排除越界候选，对绝对值零点单独计数。
    roots((2*x-1)**2-3*(2*x-1)+2, (1, Q(3,2)), domain=sp.Interval(Q(1,2), sp.oo))
    roots((2*x-1)**2+3*(2*x-1)+2, (-Q(1,2), 0), domain=sp.Interval.open(-sp.oo,Q(1,2)))
    roots(x*x-(2*x-1)-4, (3,), domain=sp.Interval(Q(1,2), sp.oo))
    roots(x*x+(2*x-1)-4, (-1-sp.sqrt(6),), domain=sp.Interval.open(-sp.oo,Q(1,2)))
    abs_poly = t*t-2*t+2-m
    assert sp.solve(abs_poly.subs(t,0),m) == [2]
    roots(abs_poly.subs(m,2), (0,2), t, domain=sp.Interval(0,sp.oo))
    for parameter, count in ((0,0),(1,2),(Q(3,2),4),(2,3),(3,2)):
        roots_t = sp.solveset(abs_poly.subs(m,parameter),t,domain=sp.Interval(0,sp.oo))
        assert sum(1 if value==0 else 2 for value in roots_t) == count

    # 例 5–7：按未经约分的分母记录禁值，结合参数降次与失根。
    first = 5*x/(x*x+x-6)+(2*x-5)/(x*x-x-12)-(7*x-10)/(x*x-6*x+8)
    second = 16/(4-x*x)+(x-2)/(x+2)-(x+2)/(x-2)
    roots(first, (1,), forbidden=(-3,2,4))
    roots(second, (), forbidden=(-2,2))
    roots((x+2)/(x+1)-(x+4)/(x+3)-(x+6)/(x+5)+(x+8)/(x+7),(-4,),forbidden=(-7,-5,-3,-1))
    roots((x*x+x-3)/(x*x+x-2)+1-(2*x*x+4*x+1)/(x*x+2*x+1),(-3,),forbidden=(-2,-1,1))
    original = 2*k/(x-1)-x/(x*x-x)-(k*x+1)/x
    numerator = k*x*x+(2-3*k)*x-1
    equal(original*x*(x-1),-numerator)
    discriminant=sp.discriminant(numerator,x)
    equal(discriminant,9*(k-Q(4,9))**2+Q(20,9))
    assert numerator.subs(x,0)==-1
    assert sp.solve(numerator.subs(x,1),k)==[Q(1,2)]
    roots(original.subs(k,0),(Q(1,2),),forbidden=(0,1))
    roots(original.subs(k,Q(1,2)),(-2,),forbidden=(0,1))

    # 例 8：空定义域、非负换元与平方后符号的交集。
    assert sp.Interval(5,sp.oo) & sp.Interval(-sp.oo,3) == sp.EmptySet
    roots(3*(t+2)-2*(t*t+2),(2,),t,domain=sp.Interval(0,sp.oo))
    radical_values(3*(sp.sqrt(x-2)+2)-2*x,(6,))
    isolated=(5*x+20)-(-x-4)**2
    roots(isolated,(-4,),domain=sp.Interval(-4,sp.oo) & sp.Interval(-sp.oo,-4))
    radical_values(sp.sqrt(x+8)-sp.sqrt(5*x+20)-2,(-4,))

    # 例 9：将根式方程充分化为整式候选并代回原式。
    roots(t*t-1998-t+18,(45,),t,domain=sp.Interval(0,sp.oo))
    roots(2*x*x-15*x+1998-45**2,(-Q(3,2),9))
    radical_values(2*x*x-15*x-sp.sqrt(2*x*x-15*x+1998)+18,(-Q(3,2),9))
    first,second=sp.symbols('A B',real=True)
    result=sp.solve([first+second-6*sp.sqrt(2),first*first-second*second-24],(first,second),dict=True)
    assert result==[{first:4*sp.sqrt(2),second:2*sp.sqrt(2)}]
    roots(x*x-12-result[0][second]**2,(-2*sp.sqrt(5),2*sp.sqrt(5)))
    radical_values(sp.sqrt(x*x+12)+sp.sqrt(x*x-12)-6*sp.sqrt(2),(-2*sp.sqrt(5),2*sp.sqrt(5)))


def check_handout_challenges():
    # 拓展 1–2：因式根与重合点、线性退化和根式换元的门槛。
    poly=x*x-3*m*x+2*m*m-m*n-n*n
    assert set(sp.solve(poly,x))=={m-n,2*m+n}
    assert sp.solve((m-n)-(2*m+n),m)==[-2*n]
    poly=(k*k-6*k+8)*x*x+(2*k*k-6*k-4)*x+k*k-4
    first=(2-k)/(k-4)
    second=-(k+2)/(k-2)
    assert all(poly.subs(x,point).cancel()==0 for point in (first,second))
    assert sp.solve(first-second,k)==[6]
    assert sp.solve(sp.Poly(poly,x).LC(),k)==[2,4]
    for parameter,value in ((2,0),(4,-3),(6,-2)):
        roots(poly.subs(k,parameter),(value,))
    poly=2*x**3+(1-t)*x*x-2*t*x+t*t-t
    equal(poly,(x*x-t)*(2*x+1-t))
    roots(poly.subs(t,-1),(-1,))
    roots(poly.subs(t,0),(-Q(1,2),0))
    for value in (3-2*sp.sqrt(2),3+2*sp.sqrt(2)):
        equal((value-1)**2/4,value)
    roots(t-(t-1)**2/4,(3-2*sp.sqrt(2),3+2*sp.sqrt(2)),t)

    # 拓展 3–5：逐段验绝对值、分母禁值和倒数对的真实根集合。
    left=(x-2)*(x+3)
    right=x-1
    cases=((1,-1,sp.Interval.open(-sp.oo,-3),(-1-2*sp.sqrt(3),)),
           (-1,-1,sp.Interval.Ropen(-3,1),(-1,)),
           (-1,1,sp.Interval.Ropen(1,2),(1,)),
           (1,1,sp.Interval(2,sp.oo),(3,)))
    for lsign,rsign,domain,expected in cases:
        roots(lsign*left-4-rsign*right,expected,domain=domain)
    rational=(3*x*x+9*x+7)/(x+1)-(2*x*x+4*x-3)/(x-1)-(x**3+x+1)/(x*x-1)
    roots(rational,(-Q(5,4),),forbidden=(-1,1))
    roots(6*x**4-35*x**3+62*x*x-35*x+6,(Q(1,3),Q(1,2),2,3))

    # 拓展 6：三个可能改变正根计数的参数和区间代表点。
    original=(x*x+k*x+3)/(x-1)-3*x-k
    numerator=2*x*x-3*x-k-3
    equal(original*(x-1),-numerator)
    assert sp.solve(sp.discriminant(numerator,x),k)==[-Q(33,8)]
    assert sp.solve(numerator.subs(x,0),k)==[-3]
    assert sp.solve(numerator.subs(x,1),k)==[-4]
    domain=sp.Interval.open(0,sp.oo)
    for parameter,count in ((-5,0),(-Q(33,8),1),(-Q(41,10),2),(-4,1),(-Q(7,2),2),(-3,1),(0,1)):
        values=sp.solveset(numerator.subs(k,parameter),x,domain=domain-sp.FiniteSet(1))
        assert len(values)==count, (parameter,values)
    roots(original.subs(k,-Q(33,8)),(Q(3,4),),domain=domain,forbidden=(1,))
    roots(original.subs(k,-4),(Q(1,2),),domain=domain,forbidden=(1,))
    roots(original.subs(k,-3),(Q(3,2),),domain=domain,forbidden=(1,))
    equal(-sp.Poly(numerator,x).nth(1)/sp.Poly(numerator,x).LC(),Q(3,2))
    equal(sp.Poly(numerator,x).nth(0)/sp.Poly(numerator,x).LC(),-(k+3)/2)

    # 拓展 7：显式求解根式换元，再用实立方根和原式消去增根。
    roots(t*t-t-2,(2,),t,domain=sp.Interval.open(0,sp.oo))
    radical_values(sp.sqrt((x-2)/2)-2*sp.sqrt(2/(x-2))-1,(10,))
    roots((v+2)**3-v**3-56,(-4,2),v)
    radical_values(sp.real_root(x+28,3)-sp.real_root(x-28,3)-2,(-36,36))
    first,second=7*x*x+9*x+13,7*x*x-5*x+13
    assert sp.discriminant(first,x)<0 and sp.discriminant(second,x)<0
    equal(first-second,14*x)
    roots(first-((7*x+2)/2)**2,(Q(12,7),),domain=domain)
    radical_values(sp.sqrt(first)+sp.sqrt(second)-7*x,(Q(12,7),))


def check_new_questions():
    # 三道变式。
    poly=(a-1)*x*x-(a+1)*x+2
    assert set(sp.solve(poly,x))=={1,2/(a-1)}
    roots(poly.subs(a,1),(1,))
    roots(poly.subs(a,3),(1,))
    equal((x-1)/(x-2)-1-1/(x-2))
    assert (x-2).subs(x,2)==0
    roots(x+3-(3-x)**2,(1,),domain=sp.Interval(-3,3))
    radical_values(sp.sqrt(x+3)-3+x,(1,))

    # 九道拓展专项练，验算退化、定义域和换元真根。
    equal(((a-1)*x-2*(a-1)).subs(a,1))
    assert sp.solve((a-1)*x-2*(a-1),x)==[2]
    poly=(a-2)*x*x+(5-2*a)*x+a-3
    equal(poly,(x-1)*((a-2)*x+3-a))
    roots(poly.subs(a,2),(1,))
    assert set(sp.solve(poly,x))=={1,(a-3)/(a-2)}
    original=(t-1)*(x*x-1)/(x-1)
    equal(original.subs(t,1))
    equal(original,(t-1)*(x+1))
    roots(original.subs(t,2),(-1,),forbidden=(1,))
    equivalent=x*x-x
    roots(equivalent**2-2*equivalent,(-1,0,1,2))
    roots(2*x+1-x-2,(1,),domain=sp.Interval(-Q(1,2),sp.oo))
    roots(-2*x-1-x-2,(-1,),domain=sp.Interval.Ropen(-2,-Q(1,2)))
    roots(sp.prod(x+j for j in range(1,5))-24,(-5,0))
    roots(x+4-(x-2)**2,(5,),domain=sp.Interval(2,sp.oo))
    radical_values(sp.sqrt(x+4)-x+2,(5,))
    radical_values(sp.sqrt(x+2)-sp.sqrt(x+1)-1,(-1,))
    u1,v1=sp.symbols('A B',real=True)
    assert sp.solve((u1-v1-1,u1*u1-v1*v1-1),(u1,v1))==[(1,0)]
    assert sp.solve((u1+v1-4,u1*u1-v1*v1-8),(u1,v1))==[(3,1)]
    roots(x*x-3-1,(-2,2))
    radical_values(sp.sqrt(x*x+5)+sp.sqrt(x*x-3)-4,(-2,2))

    # 二试 1：零新元、禁值新元与重根是全部改变解数的临界点。
    poly=t*t-4*t+m
    assert sp.solve(sp.discriminant(poly,t),m)==[4]
    assert sp.solve(poly.subs(t,0),m)==[0]
    assert sp.solve(poly.subs(t,1),m)==[3]
    for parameter, expected in ((-1,2),(0,3),(1,4),(3,3),(Q(7,2),4),(4,2),(5,0)):
        t_values=sp.solveset(poly.subs(m,parameter),t,domain=sp.Interval(0,sp.oo))
        assert sum(1 if value in (0,1) else 2 for value in t_values)==expected
    for parameter, expected in ((0,{-4,0,4}),(3,{-3,1,3})):
        signed=set()
        for lower,sign in ((sp.Interval(0,sp.oo),1),(sp.Interval.open(-sp.oo,0),-1)):
            signed.update(sp.solveset(x*x-4*sign*x+parameter,x,domain=lower-sp.FiniteSet(-1)))
        assert signed==expected

    # 二试 2：利用平方与定义域独立核验参数范围、两种符号和端点。
    s=sp.Symbol('s',positive=True)
    radicand=1-(s*s/2-1)**2
    equal(radicand,s*s*(4-s*s)/4)
    admissible=sp.reduce_inequalities([s*s/2-1>=0,s*s/2-1<1],s).as_set()
    assert admissible==sp.Interval.Ropen(sp.sqrt(2),2)
    equal(radicand.subs(s,sp.sqrt(2)),1)
    equal(radicand.subs(s,2))
    expr=sp.sqrt(x*x+3)+sp.sqrt(x*x-3)-k*x
    for point,ratio in ((sp.sqrt(3),sp.sqrt(2)),(-sp.sqrt(3),-sp.sqrt(2)),
                        (2,(sp.sqrt(7)+1)/2),(-2,-(sp.sqrt(7)+1)/2)):
        equal(expr.subs({x:point,k:ratio}))
        assert point**2>0 and abs(ratio)>0 and 4-ratio**2>0
        equal(36/(ratio**2*(4-ratio**2)),point**4)

    # 三个拓展示例与讲读中需要校对的原式。
    equal(((k+1)*x*x-(k+1)).subs(k,-1))
    assert set(sp.solve((k+1)*x*x-(k+1),x))=={-1,1}
    roots((x*x-2)**2-(x*x-2),(-sp.sqrt(2),sp.sqrt(2),-sp.sqrt(3),sp.sqrt(3)))
    roots(x+9-(x+3)**2,(0,),domain=sp.Interval(-3,sp.oo))
    radical_values(sp.sqrt(x+9)-x-3,(0,))
    roots(x*x+34*x+71000,())
    roots(x*x+34*x-71000,(-284,250))


def verify(data):
    own={question['id']:question for question in data['questions'] if not question['id'].startswith('w')}
    assert own.keys()==REVIEWED.keys()
    for qid,card in own.items():
        checked='\n'.join(card[field] for field in ('stem','answer','level3_solution'))
        assert sha256(checked.encode('utf8')).hexdigest()==REVIEWED[qid], f'{qid} 题干、答案或解析已变更，请重新逐问核对'
    check_handout_examples()
    check_handout_challenges()
    check_new_questions()
    verify_workbook(data)
    assert {extension['id'] for extension in data['extensions']}=={'ext01','ext02','ext03'}
    print('第 2 期第 9 讲：54 题，含 66 个原书题目与小问，逐题、定义域、分支与拓展示例通过独立验算。')


# 对照原题、列出候选并验根后登记。修订数学内容须同步复核。
REVIEWED={
    'h01': 'cf354b14172ccd946663d1c5120f82061ab3757b5aadd5a5385b00d6cb8cd792',
    'h02': 'c4bdbda55b9c62c152b153d2caa441faec04adc57b7f6b63c1a3b3b9ffdb83db',
    'h03': '0afc2171222d32ab3a0833248bd90778097be81deb8f8de515e95699de04a466',
    'h04': '49fcd5ad51d0c0c3dd9b71c4e0092789936673dd56af659a89e35f1b6e628158',
    'h05': '6af74428ac29ec15e803f16380610d86066f34777ea754fa48e8119c898c81ac',
    'h06': 'ca54cfdaef8216d67125b733e25bc0e1d44b26c63d6b57e48fc278ef64cf845a',
    'h07': '930223817799a4d143b85e10dfb25eb817f8ad4b88a99b10bccf549e064b0008',
    'h08': '5fbc4930a59eacc431069e97a9d2f459c2a0dd3859cb565845120115ba37f38d',
    'h09': '15dd7832b70c101ec6c7c332d5d588f81012fece938a336a24472ef27a580bd0',
    'h10': '66a0924161b99ca60d4728f407508ce63c61db3647ee65b5142e2adb5b54d797',
    'h11': 'fd73e90a62241ab5549b8072437f6d701152da104cbb30fce8653c827e62a7d5',
    'h12': 'e01e37f80baca0dbd6caed8a0f8ec6bb8fc7e19cd1f6504f0dcc2ab8137edb54',
    'h13': 'eba12131b59cbb37c5db099747b389594635059b570657b9df410538be792348',
    'h14': 'f2300008950d8a6406e0fed5e5640f0fa9438f3605f70cc38916354ba49cb85d',
    'h15': '924351b6ceb8c6c3874fc378b7f002b93902587516d7cb8e8bc3d988f6d4ef8d',
    'h16': '58f5f97c29ad6b0da331f9a5e6acdbab26d8cda391700e814445fb1c46927b97',
    'v01': '310810c4d36b48cdae480aa8a694d283c97afafb44322fe6f46f9aff2d13f0a8',
    'v02': '5a65b8d443b29b3cdb2c8e9fba33185fea7435b4d45d75bc6c79aade9682648f',
    'v03': '2a59df81145b3ce7fa80b0e4fcf17459e10427ef1187af3a0ab661096bd7808d',
    'e11': '228a23bf5a813b2742cc5e691db9a2e26aa01362337845b928eba7f7a1204236',
    'e12': '7ccb8aece917892ef846db36818f1d7faec9b66e2480ceaf0a9e1838b3817196',
    'e13': '5aee080c5b5fe31d76c36d8acebfcbcb21b955b95b47dcc1aba2e6dbe3c0ec4a',
    'e21': '93277f66ba799b58df6f38c18961befdab4c9ad217d1e134681fe5e0bfda48d8',
    'e22': '7e4f0f22ab0f9fa09d18e4f61683a8e5267011ec88b52ee0bc2379aef368d9a5',
    'e23': '50002f9df02787055bd228ebb155867bb284ecbb4281abd73512afff98e37086',
    'e31': 'c6fd18ed4f8e137e2964bc21e70fd6b0ce7e943fd31b1a7bb51c1053a4caf216',
    'e32': '03d751c8ac87fb8fb0d17971352a1460a7357ea3dfaad3083e1c499893be10e5',
    'e33': 'fb3d206e1e344a178a49515dee9cb447df48db6c1032d54f4de22b7a80d0c507',
    'c01': '47053a885f72db47db4c83d898a2f51bc3561c3c057f5356fe8f0cbf1e23ff42',
    'c02': 'bbd8f0faf01ae4238510bc6fc869b4b773feca5a42afb83e0b9e7f52d9cc4a6e',
}
