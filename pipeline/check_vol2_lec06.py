"""以精确有理算式、完整分类和分母边界验算第 2 期第 6 讲。"""
import re
from hashlib import sha256
from itertools import permutations

import sympy as sp

Q = sp.Rational
x, y, z, u, a, b, c, d, t, s, k, E, R = sp.symbols('x y z u a b c d t s k E R')


def equal(left, right=0):
    assert sp.cancel(left - right) == 0, (left, right)


def triple(function, values=(a, b, c)):
    first, second, third = values
    return sum((function(first, second, third), function(second, third, first),
                function(third, first, second)))


def quad(function, values):
    return sum(function(*(values[i:] + values[:i])) for i in range(4))


def frac(a1, a2):
    return sp.sympify(a1) / sp.sympify(a2)


def scalar(tex):
    if re.fullmatch(r'-?[0-9]+', tex):
        return sp.Integer(tex)
    fraction = re.fullmatch(r'(-?)\\frac(?:\{(-?[0-9]+)\}|([0-9]))(?:\{(-?[0-9]+)\}|([0-9]))', tex)
    if fraction:
        negative, n1, n2, d1, d2 = fraction.groups()
        return Q(n1 or n2, d1 or d2) * (-1 if negative else 1)
    root = re.fullmatch(r'(-?)\\sqrt(?:\{([0-9]+)\}|([0-9]))', tex)
    if root:
        negative, n1, n2 = root.groups()
        return sp.sqrt(int(n1 or n2)) * (-1 if negative else 1)
    return None


def parts(text):
    return re.findall(r'\$([^$]+)\$', text)


def numeric_parts(text):
    return tuple(value for formula in parts(text) if (value := scalar(formula)) is not None)


def held(text, *fragments):
    assert all(fragment in text for fragment in fragments), (text, fragments)


def mathematical_values():
    values = {}

    # h01：分别求原条件的精确根，直接代入发布的两个目标式。
    solutions = sp.solve((x+y+4, x*y+3), (x, y), dict=True)
    assert len(solutions) == 2
    first = 1/(x+1)+1/(y+1)
    result_set = {sp.simplify(first.subs(solution, simultaneous=True)) for solution in solutions}
    assert len(result_set) == 1
    y1, = sp.solve(y+x-5*x*y, y)
    second = (2*x-5*x*y+2*y)/(x+2*x*y+y)
    values['h01'] = (result_set.pop(), sp.cancel(second.subs(y, y1)))

    # h02：清分母后必须有一对相反数；奇整数幂对负底保持变号。
    reciprocal_difference = triple(lambda a,b,c: 1/a) - 1/(a+b+c)
    equal(reciprocal_difference*a*b*c*(a+b+c), (a+b)*(b+c)*(c+a))
    odd = sp.Symbol('odd', integer=True, odd=True)
    assert sp.simplify((-1)**odd) == -1
    for power in (-5,-1,1,3,7):
        equal((1/(a**power+b**power+c**power)-triple(lambda a,b,c: 1/a**power)).subs(b,-a))
        assert sp.simplify((a**power+b**power+c**power).subs(b,-a)) == c**power

    # h03：同一个比例参数与零和分支分别验证。
    proportional = (2*x*y+3*y*z+4*z*x)/(x*x+y*y+z*z)
    assert (x*x+y*y+z*z).subs({x:0,y:0,z:0}) == 0
    ratios = ((x+y-z)/z, (x-y+z)/y, (-x+y+z)/x)
    equal(ratios[0]-ratios[1], (x+y+z)*(1/z-1/y))
    equal(ratios[1]-ratios[2], (x+y+z)*(1/y-1/x))
    target = (x+y)*(y+z)*(z+x)/(x*y*z)
    nonzero = sp.cancel(target.subs({y:x,z:x}))
    zero = sp.cancel(target.subs(z,-x-y))
    for sample in ({x:1,y:1,z:1},{x:1,y:1,z:-2}):
        assert len({item.subs(sample) for item in ratios}) == 1
    values['h03'] = (sp.cancel(proportional.subs({x:2*t,y:3*t,z:4*t})), nonzero, zero)

    # h04、h05：用原始轮换和做有理恒等式检验，然后才用给定值。
    reciprocal = triple(lambda a,b,c: 1/(b+c))
    linear = triple(lambda a,b,c: a/(b+c))
    quadratic = triple(lambda a,b,c: a*a/(b+c))
    equal(linear, (a+b+c)*reciprocal-3)
    equal(quadratic, (a+b+c)*(linear-1))
    values['h04'] = (11*Q(13,17)-3,)
    values['h05'] = (s*(sp.S.One-1),)

    # h06：检验每支条件和三组实际达到的取值。
    cross = triple(lambda a,b,c: a*(1/b+1/c))
    equal(cross+3, (a+b+c)*(a*b+b*c+c*a)/(a*b*c))
    equal((a+b+c)**2-(a*a+b*b+c*c), 2*(a*b+b*c+c*a))
    h06_samples = ((1/sp.sqrt(6),1/sp.sqrt(6),-2/sp.sqrt(6)),
                   (Q(2,3),Q(2,3),-Q(1,3)),(-Q(2,3),-Q(2,3),Q(1,3)))
    h06_values = []
    for sample in h06_samples:
        substitution = dict(zip((a,b,c), sample, strict=True))
        assert all(sample) and sum(value**2 for value in sample) == 1
        equal(cross.subs(substitution, simultaneous=True), -3)
        h06_values.append(sp.simplify(sum(sample)))
    assert set(h06_values) == {0,*sp.solve(s*s-1,s)}
    values['h06'] = tuple(h06_values)

    # h07：连乘约化，同时验证一个原分母无定义的例子。
    product_one = {c:1/(a*b)}
    assert all((1+a+a*b).subs(dict(zip((a,b,c), rotation, strict=True))) == 0
               for rotation in ((-2,-Q(1,2),1),(-Q(1,2),1,-2),(1,-2,-Q(1,2))))
    values['h07'] = (sp.cancel(triple(lambda a,b,c: 1/(1+a+a*b)).subs(product_one)),)

    # h08：直接通分原式，再用 SymPy 的对称多项式分解导入原条件。
    original = 1/(a*b+2*c)+1/(b*c+2*a)+1/(c*a+2*b)
    converted = triple(lambda a,b,c: a/(1+2*a*a))
    equal((original-converted).subs(product_one))
    numerator, denominator = sp.fraction(sp.together(converted))
    symmetric = (2,-6,1)
    transformed=[]
    for poly in (numerator, denominator):
        form, residue, mapping = sp.symmetrize(poly,(a,b,c),formal=True)
        assert residue == 0
        transformed.append(form.subs(dict(zip([symbol for symbol,_ in mapping],symmetric,strict=True))))
    assert transformed[1] != 0
    values['h08'] = (frac(*transformed),)

    # h09：相邻差的乘积必要性，并用两个符号的精确小例验证。
    original_diff = (x+1/y-y-1/z, y+1/z-z-1/x, z+1/x-x-1/y)
    expected_diff = ((x-y)-(y-z)/(y*z), (y-z)-(z-x)/(z*x), (z-x)-(x-y)/(x*y))
    for left,right in zip(original_diff,expected_diff,strict=True):
        equal(left,right)
    equal(((y-z)/(y*z))*((z-x)/(z*x))*((x-y)/(x*y))*(x*y*z)**2,
          (x-y)*(y-z)*(z-x))
    for sample, product in (((2,-1,Q(1,2)),-1),((2,-Q(1,3),-Q(3,2)),1)):
        point=dict(zip((x,y,z),sample,strict=True))
        assert len(set(sample))==3 and all(sample)
        for expression in original_diff:
            equal(expression.subs(point,simultaneous=True))
        assert sp.prod(sample)==product

    # h10：从三个比重直接约化，保留目标式分母为零的分支。
    weights=(x*x-y*z,y*y-z*x,z*z-x*y)
    total=x+y+z
    weighted=k*sum(factor*value for factor,value in zip(weights,(x,y,z),strict=True))
    equal(weighted,total*k*sum(weights))
    assert total.subs({x:1,y:2,z:-3})==0
    assert all(factor.subs({x:1,y:2,z:-3})==7 for factor in weights)
    values['h10']=(sp.cancel((weighted/total).subs(k,9/sum(weights))),)

    # h11：对全天然数区间逐对求精确值，同时检查固定点。
    f=lambda value: (1-value*value)/(1+value*value)
    equal(f(t)+f(1/t))
    values['h11']=(sum(f(sp.Integer(i))+f(Q(1,i)) for i in range(2,2015))+f(sp.S.One),)

    # h12：通分后仅三条边退化情况，分别比较三个实际分式。
    forms=tuple((v*v+w*w-t1*t1)/(2*v*w) for t1,v,w in ((a,b,c),(b,c,a),(c,a,b)))
    equal((sum(forms)-1)*2*a*b*c,(b+c-a)*(a+b-c)*(a+c-b))
    for p0,p1,p2 in ((a,b,c),(b,c,a),(c,a,b)):
        assert sorted(sp.cancel(form.subs(p0,p1+p2)) for form in forms)==[-1,1,1]
    values['h12']=tuple(sp.cancel(form.subs(a,b+c)) for form in forms)

    # h13：海伦公式检验给定边长可形成非退化三角形，并用真实高复算。
    sides=(sp.Integer(2),sp.Integer(3),sp.Integer(4))
    half=sum(sides)/2
    area=sp.sqrt(half*sp.prod(half-length for length in sides))
    assert area>0
    heights=[2*area/side for side in sides]
    values['h13']=(sp.simplify(sum(heights)*sum(1/height for height in heights)),)

    # h14：原式给出三个乘积的确切比例，构造一个满足全部条件的解。
    attained={x:Q(23,10), y:Q(23,6), z:Q(23,2)}
    for variable,rest,coeff in ((x,y+z,2),(y,z+x,3),(z,x+y,4)):
        equal((1/variable+1/rest).subs(attained),Q(1,coeff))
        equal(1/variable+1/rest,total/(variable*rest))
    values['h14']=((2/x+3/y+4/z).subs(attained),)
    equal(((y+z)+(z+x)+(x+y))/total,2)

    # h15：用 Groebner 余式检查每一个分母，随后从乘积方程求对称和。
    ideal=sp.groebner([a*b*c+1,a+b+c-4],a,b,c)
    assert ideal.reduce(a*a-3*a-1-a*(1-b)*(1-c))[1]==0
    lhs=triple(lambda a,b,c: a/(a*a-3*a-1))
    witness={a:4,b:Q(1,2),c:-Q(1,2)}
    assert (a*b*c).subs(witness)==-1 and (a+b+c).subs(witness)==4
    equal(lhs.subs(witness),Q(4,9))
    for denominator in (a*a-3*a-1,b*b-3*b-1,c*c-3*c-1):
        assert denominator.subs(witness)!=0
    e_solutions=sp.solve(-1/(E-2)-Q(4,9),E)
    assert len(e_solutions)==1
    values['h15']=(4**2-2*e_solutions[0],)

    # h16：等式的充要关系包含一个二重因式，三个原分母均不能消失。
    h16=triple(lambda a,b,c: a/(1+a+a*b))
    equal((h16-1)*(1+a+a*b)*(1+b+b*c)*(1+c+c*a),-(a*b*c-1)**2)
    equal(h16.subs(product_one),1)
    return values


def workbook_values():
    values={}
    y1,=sp.solve(1/x-1/y-Q(1,4),y)
    quotient=(2*y+3*x*y-2*x)/(y-x-2*x*y)
    qden=sp.cancel((y-x-2*x*y).subs(y,y1))
    assert qden != 0
    m=1/(1+a)+1/(1+b)
    n=a/(1+a)+b/(1+b)
    equal((m-n).subs(b,1/a))
    assert (1+a).subs(a,-1)==(1+b).subs(b,-1)==0
    orig3=triple(lambda a,b,c: a*a/(b*c))
    values['w01']=(sp.cancel(quotient.subs(y,y1)),sp.cancel(m.subs(b,1/a)),sp.cancel(orig3.subs(c,-a-b)))

    d_a=(a-b)*(a-c); d_b=(b-a)*(b-c); d_c=(c-a)*(c-b)
    for denominator, expanded in ((d_a,a*a-a*c-a*b+b*c),(d_b,b*b-a*b-b*c+a*c),(d_c,c*c-a*c-b*c+a*b)):
        equal(denominator,expanded)
    equal(1/d_a+1/d_b+1/d_c)
    values['w02']=((1/d_a+2/d_b+1/d_c).subs({a:Q('1.67'),b:Q('1.71'),c:Q('0.46')}),)

    variables=(x,y,z,u)
    total=sum(variables)
    common=tuple(v/(total-v) for v in variables)
    equal(common[0]-common[1],total*(x-y)/((total-x)*(total-y)))
    target=quad(lambda x,y,z,u:(x+y)/(z+u),variables)
    values['w03']=(sp.cancel(target.subs({y:x,z:x,u:x})),sp.cancel(target.subs(u,-x-y-z)))
    special={x:1,y:-1,z:2,u:-2}
    assert [term.subs(special) for term in common]==[-1]*4
    assert (x+y).subs(special)==(z+u).subs(special)==0

    reciprocal=triple(lambda a,b,c:1/(b+c))
    equal(triple(lambda a,b,c:a/(b+c)),(a+b+c)*reciprocal-3)
    values['w04']=(9*Q(10,9)-3,)

    original=triple(lambda a,b,c: a/(b-c))
    squared=triple(lambda a,b,c: a/(b-c)**2)
    equal(squared*(a-b)*(a-c)*(b-c), (a*a+b*b+c*c-a*b-b*c-c*a)*original)

    polynomial=t**3-2*t*t+t/2-1
    equal(polynomial,(t-2)*(t*t+Q(1,2)))
    assert sp.polys.polytools.intervals(polynomial)==[((sp.Integer(2),sp.Integer(2)),1)]
    roots=tuple(sp.solve(polynomial,t))
    assert len(roots)==3 and all(root**2-root+1!=0 for root in roots)
    assert sp.simplify(sum(roots))==2 and sp.simplify(sp.prod(roots))==1
    assert sp.simplify(sum(root*root for root in roots))==3
    values['w06']=(sp.simplify(sum(root/(root*root-root+1) for root in roots)),)

    numerator_a=y+z-x; numerator_b=z+x-y; numerator_c=x+y-z
    total3=x+y+z
    equal(numerator_a+numerator_b+numerator_c,total3)
    q1=numerator_a/total3
    q2=numerator_b/numerator_a
    q3=numerator_c/numerator_b
    equal(q1+q1*q2+q1*q2*q3,1)
    values['w07']=(sp.cancel(q1+q1*q2+q1*q2*q3),)

    s1=a+b+c
    values['w08']=(sp.cancel(triple(lambda a,b,c:(s1-2*a)**2/((a-b)*(a-c)))),)

    special_product=(triple(lambda a,b,c:(a-b)/c)*triple(lambda a,b,c:c/(a-b)))
    values['w09']=(sp.cancel(special_product.subs(c,-a-b)),)
    degenerate={a:1,b:1,c:-2}
    assert (a*b*c).subs(degenerate)!=0 and (a+b+c).subs(degenerate)==0 and (a-b).subs(degenerate)==0

    cyc_den=lambda x,y,z,u:1+x+x*y+x*y*z
    sum4=quad(lambda x,y,z,u:x/cyc_den(x,y,z,u),variables)
    product_one={u:1/(x*y*z)}
    values['w10']=(sp.cancel(sum4.subs(product_one)),)
    dset={x:-1,y:1,z:-1,u:1}
    assert (x*y*z*u).subs(dset)==1 and cyc_den(*variables).subs(dset)==0

    values['w11']=(sp.cancel(triple(lambda a,b,c:a*a/(2*a*a+b*c)).subs(c,-a-b)),)
    return values


def additional_values():
    values={}
    points=sp.solve((x+y-3,x*y-2),(x,y),dict=True)
    ratios={sp.simplify((1/(x+1)+1/(y+1)).subs(point,simultaneous=True)) for point in points}
    assert len(ratios)==1
    values['v01']=(ratios.pop(),)

    pos=triple(lambda a,b,c:a/(b+c))
    squares=triple(lambda a,b,c:a*a/(b+c))
    values['v02']=(pos.subs({a:3,b:3,c:6}),)
    assert triple(lambda a,b,c:1/(b+c)).subs({a:3,b:3,c:6})==Q(7,18)
    fn=lambda arg:(arg*arg-1)/(arg*arg+1)
    values['v03']=(sum(fn(arg) for arg in (sp.Integer(2),Q(1,2),sp.Integer(3),Q(1,3),sp.Integer(1))),)
    values['e11']=(pos.subs({a:3,b:3,c:3}),)
    values['e12']=(squares.subs({a:1,b:1,c:2}),)
    e13={a:1,b:2,c:5}
    values['e13']=(pos.subs(e13),squares.subs(e13))
    assert triple(lambda a,b,c:1/(b+c)).subs(e13)==Q(9,14)

    sum4=a+b+c+d
    generic_values=(a,b,c,d)
    common=tuple(v/(sum4-v) for v in generic_values)
    assert len({q1.subs(dict.fromkeys(generic_values,Q(5,2)),simultaneous=True) for q1 in common})==1
    values['e21']=(sp.cancel((t/(10-t)).subs(t,Q(5,2))), Q(5,2))
    values['e22']=(sp.cancel(triple(lambda a,b,c:(a+b)/c).subs(c,-a-b)),)
    target=(a+b)/(c+d)+(c+d)/(a+b)
    values['e23']=(sp.cancel(target.subs({b:a,c:a,d:a})),sp.cancel(target.subs(d,-a-b-c)))
    dset={a:1,b:-1,c:2,d:-2}
    assert (a+b).subs(dset)==(c+d).subs(dset)==0
    assert {q1.subs(dset) for q1 in common}=={-1}

    values['e31']=(sp.cancel(triple(lambda a,b,c:a/(1+a+a*b)).subs(c,1/(a*b))),)
    g=lambda arg:(arg-1)/(arg+1)
    values['e32']=(sum(g(arg) for arg in (Q(3,2),Q(2,3),sp.Integer(5),Q(1,5),sp.Integer(1))),)
    cyc_den=lambda a,b,c,d:1+a+a*b+a*b*c
    values['e33']=(sp.cancel(quad(lambda a,b,c,d:1/cyc_den(a,b,c,d),generic_values).subs(d,1/(a*b*c))),)
    invalid=dict(zip(generic_values,(-1,1,-1,1),strict=True))
    assert all(cyc_den(*(generic_values[i:]+generic_values[:i])).subs(invalid)==0 for i in range(4))

    matrix=sp.Matrix([[k,-1],[1,0]])
    equal((matrix**4)[0,1],-k*(k*k-2))
    equal((matrix**4)[1,0], k*(k*k-2))
    equal((matrix**4)[0,0]-(matrix**4)[1,1], k*k*(k*k-2))
    assert sp.cancel(-1/(-1/t))==t
    candidates={value for value in sp.solve((matrix**4)[0,1],k) if value!=0}
    for kval in candidates:
        sign=sp.sign(kval)
        orbit=[sign,sign*(sp.sqrt(2)-1),-sign,sign*(sp.sqrt(2)+1)]
        assert len(set(orbit))==4 and all(orbit)
        for i,value in enumerate(orbit):
            equal(kval-1/value,orbit[(i+1)%4])
    assert len(candidates)==2
    values['c01']=tuple(sorted(candidates,reverse=True))

    factor=lambda a,b,c:(a-b)*(a-c)
    for power in range(3):
        equal(triple(lambda a,b,c:a**power/factor(a,b,c)),int(power==2))
    equal(triple(lambda a,b,c:a**3/factor(a,b,c)),a+b+c)
    equal(triple(lambda a,b,c:1/(a*factor(a,b,c))),1/(a*b*c))
    for example in permutations((1,2,4)):
        example=dict(zip((a,b,c),example,strict=True))
        equal(triple(lambda a,b,c:a**3/factor(a,b,c)).subs(example,simultaneous=True),7)
        equal(triple(lambda a,b,c:1/(a*factor(a,b,c))).subs(example,simultaneous=True),Q(1,8))
    return values


def verify_extensions(data):
    examples={extension['id']:extension['example'] for extension in data['extensions']}
    assert examples.keys()=={'ext01','ext02','ext03'}
    point={a:2,b:2,c:2}
    first=triple(lambda a,b,c:a/(b+c)).subs(point)
    second=triple(lambda a,b,c:a*a/(b+c)).subs(point)
    assert (first,second)==(Q(3,2),3)
    held(examples['ext01'],f'={first}$',f'={second}$')
    linear=tuple(v/(x+y+z-v) for v in (x,y,z))
    positive={x:1,y:1,z:1}
    zero={x:1,y:1,z:-2}
    assert {v.subs(positive) for v in linear}=={Q(1,2)} and {v.subs(zero) for v in linear}=={-1}
    held(examples['ext02'], '$1/2$', '$-1$')
    equal((1/(1+x)+1/(1+y)).subs(y,1/x),1)
    held(examples['ext03'],'$1/3+2/3=1$')


def verify(data):
    rows={question['id']:question for question in data['questions']}
    assert rows.keys()==REVIEWED.keys() and len(rows)==len(data['questions'])
    for qid,row in rows.items():
        math='\n'.join(row[key] for key in ('stem','level3_solution'))
        assert sha256(math.encode()).hexdigest()==REVIEWED[qid], f'{qid} 题干或解析已改变，请逐问核对'
    actual={qid:question['answer'] for qid,question in rows.items()}
    values=mathematical_values() | workbook_values() | additional_values()
    proof_ids={'h02','h09','h16','w05','c02'}
    assert values.keys() | proof_ids == rows.keys() and not values.keys() & proof_ids
    for qid,expected in values.items():
        if qid in {'h06','h12'}:
            result=tuple(scalar(tex) for tex in parts(actual[qid])[-1].split(','))
        elif qid=='e21':
            result=(scalar(parts(actual[qid])[0]),scalar(parts(actual[qid])[-1].rsplit('=',1)[-1]))
        elif qid=='c01':
            result=tuple(scalar(tex.rsplit('=',1)[-1]) for tex in parts(actual[qid]))
        else:
            result=numeric_parts(actual[qid])
        assert result==expected, (qid,result,expected)
    held(actual['h02'],'恒等式成立','各分式有意义')
    held(actual['h03'],r'(x,y,z)\ne(0,0,0)',r'x+y+z\ne0','x+y+z=0')
    held(actual['h07'],'有定义')
    held(actual['h09'],'$x^2y^2z^2=1$')
    held(actual['h10'],r'x+y+z\ne0','无定义')
    held(actual['h16'],'$abc=1$')
    held(actual['w01'],'（2）B','M=N','选 A')
    held(actual['w03'],r'x+y+z+u\ne0','x+y+z+u=0','无定义')
    held(actual['w05'],'等式成立','两两不同')
    held(actual['w06'],'实数','无解','分式和')
    for qid in ('w09','w10','w11'):
        held(actual[qid],'有定义' if qid!='w11' else '非零')
    for qid in ('e23','e33'):
        held(actual[qid],'无定义')
    held(actual['c02'],'$a+b+c$',r'$\frac1{abc}$')
    verify_extensions(data)
    print(f'第 2 期第 6 讲：{len(rows)} 题、逐问计算、定义域、二试特例与拓展示范通过独立验算。')


# 原题和原创题在数学验算及逐页对读后，以题干和解析指纹固定。
REVIEWED={
    'h01': '17ef7ed2325d045d2aa1e198a30f2c3fad2cd1099bd5edf9de159c4c7098dbad',
    'h02': 'adcad489f90194757f6bce8cf9484e1e10a242c89c63b3e767001d12f6c37c36',
    'h03': 'c60a2d77ad85bdbba4d041b37991abb61513e0ed9aee6d42f9ff0efe82f39e8a',
    'h04': '4c118828546a61d50a3252a42b6258fce0971ca3a3308d113eb408b2c5323de8',
    'h05': 'd6fe48061601b6b5b1d125ee5456e2ec51250e91a6438a2646e58d3494bc3391',
    'h06': 'da3c778f86ac43c9738fbdaa81a0a326eac141fd34afa2ac805bf1d366f00a55',
    'h07': '4b396ddd38fc808c55209cc591b9643121c4809aff055faa8c35b610245cce53',
    'h08': '4ad14a30d394278a0997e5d2125da6cb41c638552cd7252af7419dfdbca88abb',
    'h09': '2eb49e3a2c4cedffdefac2a276d436a2fec4d29cc87eeb6736705276e5ba9217',
    'h10': '71f33e0148b2cd9a4a4630ad87d84bb19747f012c687d32262dafb67fcab8ff8',
    'h11': '4350d57970853273bcde079630cd00e8223f4b4d35c07b561a785d2b7a0744cb',
    'h12': 'cf5914ce490012f0a6b0fdb2c153ea9134ecaa3bda58d7c0f5781f9251afedc4',
    'h13': 'c34f8693333827ef7bd6d455b41017dc861f1ac66cc78b929349b1c6621a9d8f',
    'h14': '1a862afaa7f40226dc1f5ae49723882e726c28808dd4d3f8723e51079882eaac',
    'h15': 'cb877e866f3ff5ea84c4eab77377946108ad746b3125fff238018d1137fc62db',
    'h16': '401b0a697f34e905dd1e55c6cadd9956f9b149744bf70cd373e275e7e1b654cb',
    'w01': 'f893bdf3cb30f05af2311e38a7d9aec1bb623656c62f475aa171de980f1dd3e7',
    'w02': '95bf1a126fe83c27795d5552f70f1dc510c3ed5f6c8b47cb5706310e9c59f1ec',
    'w03': '70c31f8be09f7260539ebfe8376a0d70ca059f2b8b260c43d1e96495ec2806ce',
    'w04': '5f8dc7b47f416825a68504624deb942eabea3626dd93cb3d5c2496930d3fde9e',
    'w05': '709a09bb56b9da68a2f5005716a99ce176100a841743a6ad5dcdf78cb0e8a756',
    'w06': 'cd1d264c8cf4a3a54b64bc758f75596b29d7fab5020a014a585b525c4caafd7b',
    'w07': '30d0bc678acd43687d3f02d011d33797aa66daf901b9eb774bc9f6cd553e3643',
    'w08': 'e15ae5d933a1fcbcca8fb87d862f65726a30b42eed2d8ad3754143679d1b062d',
    'w09': 'ac1116dd8cf7c58191f470bf4155db7cfe2d0586fc721326372881b288d17a1f',
    'w10': 'ec1ddeb34bcbbfe843d69066b594da06cbc43e1406626425dce95515942f83a4',
    'w11': '985327a2f5d9db752fdbd117006a5525d82cf4280572a7dd07415f856577b0eb',
    'v01': '11684040619af38780533305497f88f6fce50faa529c36098a99bdf33011ccd3',
    'v02': 'b4cb0fcc45a3bcaf9580b910ba4083dd885cb2847b566732cbd60e7231152505',
    'v03': '95d2c2407a7dce8aade40ef87ae9a667edd7b01e1ebbda9e9e26b1eaec153d69',
    'e11': 'fb03e0e67e2016288b96ce1f137b1f7c6b59e5eee065e47997ca5ce479a12330',
    'e12': '5840e75c6211f86fee03b1bedf8982f7c0f6eddfc0f8f952b87114c38ae54a7f',
    'e13': '0b292428b00e3763af8de8a3ffd240551ab26905974c26f9fc140ae0d08d2b61',
    'e21': '0174ca79852245779cfaa248316b92a71dd22cb39b9bec207482631d4da56d15',
    'e22': '013edba802b692f0ee2174841ed7d391d3bccbc6bb70f59c390434790f45d18d',
    'e23': 'ea73e040f2a92b980765480a90fd82c20968ea47cdf6d12b2a593a781fcff7c5',
    'e31': '623e5db78c81d2eac86503630998fe3a28bb9cefaef91423a2142dbc022aaf95',
    'e32': '31e5088b4791464814f138d9e121ab7c65335c4f6285053f75734895f6046677',
    'e33': 'f2b526c7ff92edf6627d7f80b3b1168be845d047918c54a52adfc1f6d8f7199e',
    'c01': '106d5db8d389018b71900cdeaacefc8b6f945dfb80eda7be7a967e3d148ba662',
    'c02': '561865e0764a0d6769812b64c1eef47a9abad598898f1ffd69e5b9a5a0bddf5f',
}
