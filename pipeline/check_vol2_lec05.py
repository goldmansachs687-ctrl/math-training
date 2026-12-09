"""第 2 期第 5 讲。以原分式、精确数、定义域与独立恒等式逐问核对。"""
import json
import re
from hashlib import sha256
from pathlib import Path

import sympy as sp
from sympy.parsing.sympy_parser import (
    convert_xor,
    implicit_multiplication_application,
    parse_expr,
    standard_transformations,
)

from check_vol2_lec05_extra import verify_workbook_extra

x, y, z, a, b, c, m, n, k, t = sp.symbols('x y z a b c m n k t', real=True)
Q = sp.Rational
REALS = sp.S.Reals
SYMBOLS = {symbol.name: symbol for symbol in (x, y, z, a, b, c, m, n, k, t)}
OPERATIONS = {name: getattr(sp, name) for name in ('Integer', 'Symbol', 'Add', 'Mul', 'Pow')}
OPERATIONS['__builtins__'] = {}
TRANSFORMS = standard_transformations + (convert_xor, implicit_multiplication_application)
PARTS = {
    'h01': 3, 'h02': 2, 'h05': 2, 'h07': 3, 'h13': 2,
    'w06': 6, 'w07': 2, 'w08': 2, 'w09': 3, 'w13': 3, 'w14': 3,
    'c01': 2, 'c02': 2,
}


def formulae(text):
    return re.findall(r'\$([^$]+)\$', text)


def innermost_fraction(match):
    first, second = (piece.strip('{}') for piece in match.groups())
    return f'(({first})/({second}))'


def expression(formula):
    plain = formula.replace(r'\left', '').replace(r'\right', '').replace(r'\cdot','*')
    simple = r'(\{[^{}]+\}|[0-9a-z])'
    previous = None
    while plain != previous:
        previous = plain
        plain = re.sub(r'\\frac\s*'+simple+r'\s*'+simple, innermost_fraction, plain)
    plain = plain.replace('{','(').replace('}',')').replace('[','(').replace(']',')')
    if '**' in plain or not re.fullmatch(r'[xyzabcmnkt0-9+*/^()\s-]+', plain):
        raise ValueError(f'答案中包含未支持的表达式：{formula}')
    return parse_expr(plain, local_dict=SYMBOLS, global_dict=OPERATIONS, transformations=TRANSFORMS)


def assert_equal(left, right):
    assert sp.cancel(left-right) == 0, (left, right)


def answer_formulas(questions, qid, part=1):
    rows = questions[qid]['answer'].split('\n')
    assert 1 <= part <= len(rows), (qid, part)
    return formulae(rows[part-1])


def exact_answer(questions, qid, *expected):
    for part, value in enumerate(expected, 1):
        try:
            (actual, *_) = answer_formulas(questions,qid,part)
            assert_equal(expression(actual.removeprefix('x=')), value)
        except (AssertionError, ValueError) as error:
            raise ValueError(f'{qid} 第 {part} 问的答案与独立验算不一致：{error}') from error


def zeros(factors, variable):
    return sp.Union(*(sp.solveset(factor, variable, domain=REALS) for factor in factors))


def handout(questions):
    first = ((a*a-b*b)/(a*a+2*a*b+b*b)+2/(a*b)/(1/a+1/b)**2)*2/(a*a-b*b+2*a*b)
    second_denominators = (x**3+2*x*x+2*x+1, x**3-2*x*x+2*x-1, x*x-1)
    second = (x**3-1)/second_denominators[0]+(x**3+1)/second_denominators[1]-2*(x*x+1)/second_denominators[2]
    third = sum((p*p-(q-r)**2)/((p+r)**2-q*q) for p,q,r in ((a,b,c),(b,c,a),(c,a,b)))
    assert zeros(second_denominators,x) == sp.FiniteSet(-1,1)
    assert sp.factor(a*a+2*a*b+b*b) == (a+b)**2
    assert sp.factor((a+c)**2-b*b) == (a+b+c)*(a-b+c)
    exact_answer(questions,'h01',*(sp.cancel(value) for value in (first,second,third)))

    first = (x-1)**2/(x*x-1)+x*x/(x+1)
    first_roots = sp.solve(x*x-2,x)
    assert all((x*x-1).subs(x,root)!=0 for root in first_roots)
    first_values = {sp.simplify(first.subs(x,root)) for root in first_roots}
    assert len(first_values)==1
    second_den = (x*x-2*x*y+y*y)*(x+y)*(x-y)
    assert sp.factor(second_den.subs(x,y/2)) == -3*y**4/16
    second = ((2*x)/(x*x-2*x*y+y*y)*(x*x-y*y)/(x+y)+2*y/(x-y)).subs(x,y/2)
    exact_answer(questions,'h02',next(iter(first_values)),sp.cancel(second))

    denominators = (x*x+3*x+2,x*x+5*x+6,x*x+7*x+12)
    assert zeros(denominators,x) == sp.FiniteSet(-4,-3,-2,-1)
    exact_answer(questions,'h03',sp.cancel(sum(1/denominator for denominator in denominators)))

    source = sum((2*p-q-r)/(p*p-p*q-p*r+q*r) for p,q,r in ((a,b,c),(b,c,a),(c,a,b)))
    exact_answer(questions,'h04',sp.cancel(source))

    demo = sp.Poly(m*(x-1)+n*(x+1)-(1-5*x),x)
    assert sp.solve(demo.all_coeffs(),(m,n)) == {m:-3,n:-2}
    source_1 = sp.Poly(m*(x-2)-n*(x+2)-(x-8),x)
    source_2 = sp.Poly(a*(x-2)+b*(x+2)-4*x,x)
    for part, symbols, polynomial in ((1,(m,n),source_1),(2,(a,b),source_2)):
        expected = sp.solve(polynomial.all_coeffs(),symbols)
        actual = [expression(item.split('=',1)[1]) for item in answer_formulas(questions,'h05',part)]
        assert actual == [expected[name] for name in symbols]
    assert zeros((x*x-4,),x) == sp.FiniteSet(-2,2)

    reciprocal = sp.linsolve((a+b-3,b+c-4,c+a-5),(a,b,c))
    (rv,) = reciprocal
    original = dict(zip((a,b,c),(1/value for value in rv)))
    scheduled = [p*q/(p+q) for p,q in ((a,b),(b,c),(c,a))]
    assert [quantity.subs(original) for quantity in scheduled] == [Q(1,3),Q(1,4),Q(1,5)]
    exact_answer(questions,'h06',(a*b*c/(a*b+b*c+c*a)).subs(original))

    known = ((a,a*a-5*a+1,(a**4+a*a+1)/a**2),
             (x,x*x+4*x+1,(x**4+19*x*x+1)/(2*x**3+19*x*x+2*x)),
             (x,x*x-8*x+1,x*x/(x**4+x*x+1)))
    evaluated = []
    for variable, equation, target in known:
        roots = sp.solve(equation,variable)
        assert len(roots)==2 and all(root!=0 for root in roots)
        values = {sp.simplify(target.subs(variable,root)) for root in roots}
        assert len(values)==1 and not values & {sp.zoo,sp.nan}
        evaluated.append(next(iter(values)))
    exact_answer(questions,'h07',*evaluated)

    reciprocal = x+1/x
    divisor_n = x*x+x**-2-x-x**-1+3
    divisor_d = x*x+x**-2-2*x-2*x**-1+3
    source = reciprocal**2-(reciprocal-1/(1-reciprocal))**2/(divisor_n/divisor_d)
    assert_equal(divisor_d,(reciprocal-1)**2)
    assert_equal(divisor_n,(reciprocal-Q(1,2))**2+Q(3,4))
    assert zeros((x*x-x+1,),x) == sp.EmptySet
    exact_answer(questions,'h08',sp.cancel(source))

    left = (b-c)**2+(c-a)**2+(a-b)**2
    right = (b+c-2*a)**2+(c+a-2*b)**2+(a+b-2*c)**2
    assert sp.expand(right-3*left)==0
    assert left.subs({a:1,b:0,c:0}) != right.subs({a:1,b:0,c:0})
    ratio = (b*c+1)*(c*a+1)*(a*b+1)/((a*a+1)*(b*b+1)*(c*c+1))
    exact_answer(questions,'h09',ratio.subs({b:a,c:a}))

    divisor = (1-a*a)/(a*a+a)
    source = (a-(2*a-1)/a)/divisor
    assert zeros((a,a*a+a,1-a*a),a) == sp.FiniteSet(-1,0,1)
    exact_answer(questions,'h10',sp.cancel(source))
    assert source.subs(a,2) == -1 and '$a=2$' in questions['h10']['answer'] and '$-1$' in questions['h10']['answer']

    triplet = [(p-q)/(p+q) for p,q in ((a,b),(b,c),(c,a))]
    exact_answer(questions,'h11',sp.cancel(sum(triplet)+sp.prod(triplet)))
    positive = sum((q-r)/(p*p-p*q-p*r+q*r) for p,q,r in ((a,b,c),(b,c,a),(c,a,b)))
    negative = 2/(a-b)+2/(b-c)+2/(c-a)
    exact_answer(questions,'h12',sp.cancel(positive-negative))

    source = (2*x*x+x-11)/(x*x*(x-1))
    decomposed = sp.apart(source,x)
    coefficients = (sp.limit((x-1)*source,x,1),sp.limit(x*x*source,x,0),sp.limit(sp.diff(x*x*source,x),x,0))
    assert_equal(decomposed,coefficients[0]/(x-1)+coefficients[1]/x**2+coefficients[2]/x)
    second = (x-1)/(x*x+3*x+2)-6/(x*x-x-2)-(x-10)/(x*x-4)
    assert zeros((x*x+3*x+2,x*x-x-2,x*x-4),x) == sp.FiniteSet(-2,-1,2)
    exact_answer(questions,'h13',sum(coefficients),sp.cancel(second))

    f = lambda value: 2*value**2/(1+value**2)
    assert_equal(f(a)-f(b),2*(a-b)*(a+b)/((1+a*a)*(1+b*b)))
    assert sp.solveset(f(x)-x,x,domain=sp.Interval.open(0,sp.oo)) == sp.FiniteSet(1)
    assert f(sp.Integer(1))==1 and '(a,b,c)=(1,1,1)' in questions['h14']['answer']
    assert f(sp.Integer(0))==0 and f(-sp.Integer(1))==1  # 零解被排除；非零迭代进入正实数。

    numerator = 2*a**4-3*x*a*a+2
    denominator = a**3+2*x*a*a-a
    condition = a*a-a-1
    assert sp.rem(denominator-a*a*(1+2*x),condition,a)==0
    cleared = sp.rem(112*numerator+93*denominator,condition,a)
    assert_equal(cleared,-15*(a+1)*(10*x-51))
    expected_x, = sp.solve(cleared,x)
    for root in sp.solve(condition,a):
        assert root not in (0,-1)
        assert sp.simplify(denominator.subs({a:root,x:expected_x}))!=0
        assert sp.simplify((numerator/denominator).subs({a:root,x:expected_x}))==-Q(93,112)
    exact_answer(questions,'h15',expected_x)

    source = ((y-x)*(z-x)/((x-2*y+z)*(x+y-2*z))
              +(z-y)*(x-y)/((x+y-2*z)*(y+z-2*x))
              +(x-z)*(y-z)/((y+z-2*x)*(x-2*y+z)))
    exact_answer(questions,'h16',sp.cancel(source))

    u,v,w=sp.symbols('u v w',real=True)
    # 用 Gröbner 基独立消去条件 u+v+w=1、(1/u+1/v+1/w)uvw=0。
    basis=sp.groebner((u+v+w-1,u*v+u*w+v*w),u,v,w)
    assert basis.reduce(u*u+v*v+w*w-1)[1]==0
    assert all(value!=0 for value in (Q(2,3),Q(2,3),-Q(1,3)))
    assert sum((Q(2,3),Q(2,3),-Q(1,3)))==1
    assert sum(1/value for value in (Q(2,3),Q(2,3),-Q(1,3)))==0
    exact_answer(questions,'h17',sp.Integer(1))


def workbook_basics(questions):
    terms=(1/a,x-2,6/m,b/sp.pi,z/(x-y),(a+6)/(2*b),Q(2,5)*m*n,(x*x+2*x+1)/7,(a-b)/(a+b))
    classified=[term for term in terms if sp.denom(term).free_symbols]
    assert len(classified)==5 and 'B，5 个' in questions['w01']['answer']
    listed, = answer_formulas(questions,'w01')
    assert list(map(expression,listed.split(',')))==classified

    assert zeros((x-3,x-4,x+2),x)==sp.FiniteSet(-2,3,4)
    assert answer_formulas(questions,'w02')==[r'x\ne-2',r'x\ne3,4']
    outer=1+1/(1+x)
    assert zeros((x+1,sp.numer(sp.cancel(outer))),x)==sp.FiniteSet(-2,-1)
    assert answer_formulas(questions,'w03')==[r'x\ne-1',r'x\ne-2']
    assert sp.discriminant(x*x+2*x+c,x)==4-4*c
    assert sp.solve_univariate_inequality(sp.discriminant(x*x+2*x+c,x)<0,c,relational=False)==sp.Interval.open(1,sp.oo)
    assert answer_formulas(questions,'w04')==['c>1']
    assert sp.expand(a*a+b*b+c*c-a*b-b*c-a*c-((a-b)**2+(b-c)**2+(a-c)**2)/2)==0
    assert questions['w05']['answer']=='等边。'

    zero_inputs=((x+1,x),(x*x-1,x+1),(sp.Abs(x)-3,x-3),(x*x+3,x+7),(x*x+2*x-3,x-1),(x*x-4,x*x+2*x))
    for part,(numerator,denominator) in enumerate(zero_inputs,1):
        computed=zeros((numerator,),x)-zeros((denominator,),x)
        in_answer=answer_formulas(questions,'w06',part)
        if computed==sp.EmptySet:
            assert not in_answer and '无实数解' in questions['w06']['answer'].split('\n')[part-1]
        else:
            assert computed==sp.FiniteSet(expression(in_answer[0].removeprefix('x=')))

    assert sp.solve_univariate_inequality((x-1)/(x*x+5)>0,x,relational=False)==sp.Interval.open(1,sp.oo)
    assert sp.solve_univariate_inequality((x+1)/(x-2)<0,x,relational=False)==sp.Interval.open(-1,2)
    assert [answer_formulas(questions,'w07',part) for part in (1,2)]==[['x>1'],['-1<x<2']]

    fractions=((x+1)/(x*(x-1)),x/(x*x-1),2/(x*x-2*x+1))
    cycle=(1/((a-b)*(a-c)),1/((b-c)*(b-a)),1/((c-a)*(c-b)))
    for part, originals in enumerate((fractions,cycle),1):
        written=answer_formulas(questions,'w08',part)[:3]
        assert len(written)==len(originals)
        for formula, source in zip(written,originals,strict=True):
            assert_equal(expression(formula),source)
        denominators=[re.search(r'\}\{(.+)\}$',formula)[1] for formula in written]
        assert len(set(denominators))==1

    first=((x*x-y*y)/(x*y))**2/(x+y)*(x/(x-y))**3
    second=a/(a*a-2*a)+1/(3-a)/((2-a)/(9-a*a))
    third=(2/(3*x)-2/(x+y)*((x+y)/(3*x)-x-y))/((x-y)/x)
    assert zeros((a*a-2*a,3-a,2-a,9-a*a),a)==sp.FiniteSet(-3,0,2,3)
    exact_answer(questions,'w09',*(sp.cancel(value) for value in (first,second,third)))


def original_drills(questions,extensions):
    assert_equal((x*x-4)/(x-2)/((x+2)/(x-1)),x-1)
    assert zeros((x-2,x-1,x+2),x)==sp.FiniteSet(-2,1,2)
    exact_answer(questions,'v01',x-1)
    telescope=sum(2/((x+2*j)*(x+2*j+2)) for j in range(1,5))
    exact_answer(questions,'v02',sp.cancel(telescope))
    root_equation=x*x-3*x+1
    roots=sp.solve(root_equation,x)
    assert len(roots)==2 and all(root!=0 for root in roots)
    target=(x**4+2*x*x+1)/(x**3+x)
    assert {sp.simplify(target.subs(x,root)) for root in roots}=={3}
    exact_answer(questions,'v03',sp.Integer(3))

    exact_answer(questions,'e11',sp.cancel(1/(1-1/(x-2))))
    assert zeros((x-2,x-3),x)==sp.FiniteSet(2,3)
    positive=sp.solve_univariate_inequality(x+3>0,x,relational=False)-sp.FiniteSet(3)
    assert positive==sp.Union(sp.Interval.open(-3,3),sp.Interval.open(3,sp.oo))
    assert answer_formulas(questions,'e12')==[r'(-3,3)\cup(3,+\infty)']
    numerator, denominator = (x*x-5*x+6)/(x-2),(x-3)/(x-4)
    simplified=sp.cancel(numerator/denominator)
    assert zeros((simplified,),x)-zeros((x-2,x-4,x-3),x)==sp.EmptySet
    assert questions['e13']['answer']=='无实数解。'

    sources=(1/((x-1)*(x+2)),(3*x+1)/(x*x-1),(x*x+4)/(x*x*(x-2)))
    for number,source in enumerate(sources,1):
        exact_answer(questions,f'e2{number}',sp.apart(source,x))
    values=((x,x*x-4*x+1,x*x+x**-2),(a,a*a-2*a-1,(a**4+5*a*a+1)/a**2),
            (x,x*x-5*x+1,(x**3+x**-3)/(x*x+x**-2)))
    for number,(variable,equation,target) in enumerate(values,1):
        answers={sp.simplify(target.subs(variable,root)) for root in sp.solve(equation,variable)}
        assert len(answers)==1 and not answers & {sp.nan,sp.zoo}
        exact_answer(questions,f'e3{number}',next(iter(answers)))

    extension_ids={item['id']:item for item in extensions}
    assert extension_ids.keys()=={'ext01','ext02','ext03'}
    assert zeros((x*x-4,),x)-zeros((x-2,),x)==sp.FiniteSet(-2)
    assert r'\{-2\}' in formulae(extension_ids['ext01']['example'])
    assert_equal(expression(formulae(extension_ids['ext02']['example'])[-2]),sp.apart((5*x+1)/((x-1)*(x+2)),x))
    assert {sp.simplify((x**3+x**-3).subs(x,root)) for root in sp.solve(x*x+3*x+1,x)}=={-18}
    assert 'x^3+x^{-3}=-18' in formulae(extension_ids['ext03']['example'])
    for degree in range(1,8):
        assert_equal((x+1/x)*(x**degree+x**-degree),x**(degree+1)+x**(-degree-1)+x**(degree-1)+x**(1-degree))


def challenges(questions):
    source=(x*x-1)/(x-1)/((x+1)/(x-k))
    assert_equal(source,x-k)
    assert zeros((x-1,x-k,x+1),x)==sp.FiniteSet(-1,1,k)
    for sample in (2,1,Q(1,2),4):
        witness=min(sp.sympify(sample),sp.S.One)/2
        assert 0<witness<sample and witness not in (-1,1,sample)
        assert source.subs({x:witness,k:sample})<0
    positive_real=sp.Interval.open(0,sp.oo)
    for sample in (-1,0):
        domain=positive_real-sp.FiniteSet(-1,1,sample)
        satisfying=sp.solve_univariate_inequality(source.subs(k,sample)>0,x,relational=False)
        assert satisfying.intersect(domain)==domain
    assert answer_formulas(questions,'c01',1)==['F_k(x)=x-k',r'\mathbb R\setminus\{-1,1,k\}']
    assert answer_formulas(questions,'c01',2)==[r'k\le0']

    u=sp.symbols('u',positive=True)
    range_form=(u+2)**2/u
    assert_equal(range_form-8,(u-2)**2/u)
    assert sp.minimum(range_form,u,sp.Interval.open(0,sp.oo))==8
    original=(x*x+x**-2+2)/(x+x**-1-2)
    assert_equal(original,range_form.subs(u,x+1/x-2))
    solutions=sp.solve(x*x-4*x+1,x)
    assert solutions==[2-sp.sqrt(3),2+sp.sqrt(3)]
    assert all(root>0 and root!=1 and sp.simplify(original.subs(x,root))==8 for root in solutions)
    assert sp.Interval.open(0,sp.oo).contains(u)==sp.true
    assert sp.limit(range_form,u,0,dir='+')==sp.oo and sp.limit(range_form,u,sp.oo)==sp.oo
    for desired in (8,9,20,100):
        steps=sp.solve(u*u-(desired-4)*u+4,u)
        assert steps and all(positive>0 and sp.simplify(range_form.subs(u,positive))==desired for positive in steps)
    assert answer_formulas(questions,'c02',1)==['8',r'x=2-\sqrt3',r'x=2+\sqrt3']
    assert answer_formulas(questions,'c02',2)==[r'[8,+\infty)']


def verify(data):
    if not __debug__:
        raise RuntimeError('请启用数学断言运行验算。')
    questions={question['id']:question for question in data['questions']}
    expected=({f'h{n:02}' for n in range(1,18)} | {f'w{n:02}' for n in range(1,20)}
              | {f'v{n:02}' for n in range(1,4)} | {f'e{i}{j}' for i in range(1,4) for j in range(1,4)} | {'c01','c02'})
    assert len(data['questions'])==len(questions) and questions.keys()==expected
    for qid, parts in PARTS.items():
        labels=[f'（{part}）' for part in range(1,parts+1)]
        for field in ('stem','answer','level3_solution'):
            assert re.findall(r'^（\d+）',questions[qid][field],flags=re.MULTILINE)==labels,(qid,field)
    reviewed=[[key,questions[key]['stem'],questions[key]['answer'],questions[key]['level3_solution']] for key in sorted(questions)]
    assert sha256(json.dumps(reviewed,ensure_ascii=False).encode()).hexdigest()==REVIEWED_TEXT,'已审校题干、答案或解析发生变化'
    handout(questions)
    workbook_basics(questions)
    verify_workbook_extra(questions)
    original_drills(questions,data['extensions'])
    challenges(questions)
    subparts=sum(PARTS.get(qid,1) for qid in questions)
    print(f'第 2 期第 5 讲：{len(questions)} 题、{subparts} 小问及 3 个拓展示范独立验算通过。')


REVIEWED_TEXT='325a74c9e8527878a8e03359eba76733c507d88d6a3972e8dc6b3eced3d55810'

if __name__=='__main__':
    filepath=Path(__file__).resolve().parents[1]/'data'/'vol2'/'lec05.json'
    verify(json.loads(filepath.read_text(encoding='utf-8')))
