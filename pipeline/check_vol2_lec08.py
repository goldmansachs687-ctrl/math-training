"""第 2 期第 8 讲。从原条件独立核算根式、符号、参数端点和裂项首尾。"""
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

Q = sp.Rational
x, y, a, b, c, p, q, u, v, w = sp.symbols('x y a b c p q u v w', real=True)
OPERATIONS = {name: getattr(sp, name) for name in ('Integer', 'Symbol', 'Add', 'Mul', 'Pow')}
OPERATIONS['__builtins__'] = {}
TRANSFORMS = standard_transformations + (convert_xor, implicit_multiplication_application)
PARTS = {'h01': 2, 'h03': 3, 'h07': 2, 'w01': 2, 'w02': 2, 'w04': 2, 'c01': 2, 'c02': 2}


def formulas(text):
    return re.findall(r'\$([^$]+)\$', text)


def answer_formulas(questions, qid, part=1):
    return formulas(questions[qid]['answer'].split('\n')[part-1])


def exact_number(formula):
    atom = r'(\{[0-9]+\}|[0-9])'
    latex = re.sub(r'\\sqrt\s*'+atom,
                   lambda match: 'sqrt('+match[1].strip('{}')+')', formula)
    fraction_atom = r'(\{[^{}]+\}|[0-9])'
    latex = re.sub(r'\\frac\s*'+fraction_atom+r'\s*'+fraction_atom,
                   lambda match: '(('+match[1].strip('{}')+')/('+match[2].strip('{}')+'))', latex)
    if not re.fullmatch(r'(?:sqrt|[0-9+*/^()\s-])+', latex) or '**' in latex:
        raise ValueError(f'未支持的数值答案：{formula}')
    return parse_expr(latex, local_dict={'sqrt': sp.sqrt}, global_dict=OPERATIONS, transformations=TRANSFORMS)


def check_number(questions, qid, expected, part=1):
    actual, = answer_formulas(questions,qid,part)
    value = exact_number(re.sub(r'^[a-z]=', '', actual))
    assert sp.simplify(value-expected)==0,(qid,part,actual,expected)


def check_vector(questions, qid, names, expected, part=1):
    actual = answer_formulas(questions,qid,part)
    assert len(actual)==len(names)==len(expected),(qid,part)
    for formula, name, value in zip(actual,names,expected,strict=True):
        left, right = formula.split('=',1)
        assert left==name and sp.simplify(exact_number(right)-value)==0,(qid,part,formula)


def adjacent_radical_sum(start, stop, step):
    """从首项和末项下标核算：最后一项的第二个根对应 stop+step。"""
    assert start>0 and step>0 and stop>=start and (stop-start)%step==0
    j, d = sp.symbols('j d', positive=True)
    source_denom = (j+d)*sp.sqrt(j)+j*sp.sqrt(j+d)
    difference = (1/sp.sqrt(j)-1/sp.sqrt(j+d))/d
    assert sp.simplify(source_denom*difference)==1
    return (1/sp.sqrt(start)-1/sp.sqrt(stop+step))/step


def smallest_integer_above(m, n):
    root = sp.sqrt(m*m-1)
    large, small = m+root, m-root
    assert 0 < small < 1 < large
    assert sp.simplify(large*small)==1
    total = sp.expand(large**n+small**n)
    assert total.is_Integer and total-1 < large**n < total
    return total


def verify_handout(questions):
    incomplete = questions['h01']
    given = Q(1,2)*(1+sp.sqrt(1994))
    assert formulas(incomplete['stem'])[0] == r'x=\frac{1+\sqrt{1994}}2'
    assert '原书未写出待求量' in incomplete['answer']
    assert '编校说明：' in incomplete['level3_solution']
    name, value = answer_formulas(questions,'h01')
    assert name=='x' and sp.simplify(exact_number(value)-given)==0
    given_a = -1/(2+sp.sqrt(5))
    original = (9-6*a+a*a)/(a-3)+sp.sqrt(a*a-2*a+1)/(a*a-a)
    assert given_a < 0 and sp.simplify(given_a*(given_a-1)*(given_a-3))!=0
    check_number(questions,'h01',sp.simplify(original.subs(a,given_a)),2)

    first = (sp.sqrt(3)-sp.sqrt(2))/(sp.sqrt(3)+sp.sqrt(2))
    second = 1/first
    assert sp.simplify(first*second)==1 and sp.simplify(first+second)==10
    check_number(questions,'h02',sp.simplify(second/first**2+first/second**2))

    values = (2*sp.sqrt(3-2*sp.sqrt(2))+sp.sqrt(17-12*sp.sqrt(2)),
              1/(4+sp.sqrt(59+30*sp.sqrt(2)))+1/(3-sp.sqrt(66-40*sp.sqrt(2))),
              sp.sqrt(8+sp.sqrt(63))+sp.sqrt(8-sp.sqrt(63)))
    for part, original in enumerate(values,1):
        check_number(questions,'h03',sp.simplify(sp.sqrtdenest(original)),part)
    assert sp.sqrtdenest(3-sp.sqrt(66-40*sp.sqrt(2))) == 7-5*sp.sqrt(2) != 0
    check_number(questions,'h04',smallest_integer_above(2,4))

    constant = 2014
    r = sp.sqrt(x*x-constant)
    assert sp.expand((x-r)*(x+r))==constant
    condition = x*x-constant
    cases = sp.solve(condition,x)
    assert cases==[-sp.sqrt(constant),sp.sqrt(constant)]
    target = 3*x*x-2*y*y+3*x-3*y-2013
    for setting in cases:
        assert ((x-r)*(y-sp.sqrt(y*y-constant))).subs({x:setting,y:setting})==constant
        check_number(questions,'h05',target.subs({x:setting,y:setting}))

    inner = sp.sqrt(10+2*sp.sqrt(5))
    assert 0<inner<4
    square_of_sum = 8+2*sp.sqrt((4-inner)*(4+inner))
    expected = sp.sqrtdenest(sp.sqrt(sp.simplify(square_of_sum)))
    check_number(questions,'h06',expected)

    m,n = sp.symbols('m n',positive=True)
    compare = sp.expand((sp.sqrt(m)+2*sp.sqrt(n))**2-2*(sp.sqrt(m)+2*sp.sqrt(n)))
    assert compare==m+4*sp.sqrt(m*n)-2*sp.sqrt(m)-4*sp.sqrt(n)+4*n
    t=sp.symbols('t',positive=True)
    roots=sp.solveset(t*t-2*t-3,t,domain=sp.Interval.open(0,sp.oo))
    assert roots==sp.FiniteSet(3)
    (positive_root,)=roots
    assert compare.subs({m:1,n:1})==3
    check_number(questions,'h07',(positive_root-8)/(positive_root+2002))
    condition = (u*u-1)+(v*v-1)+(w*w+2)-2*u-4*v-6*w+14
    assert sp.expand(condition-((u-1)**2+(v-2)**2+(w-3)**2))==0
    expected = tuple(value.subs({u:1,v:2,w:3}) for value in (u*u-1,v*v-1,w*w+2))
    brute = a+b+c-2*sp.sqrt(a+1)-4*sp.sqrt(b+1)-6*sp.sqrt(c-2)+14
    assert brute.subs(dict(zip((a,b,c),expected)))==0
    check_vector(questions,'h07',('a','b','c'),expected,2)

    k = sp.symbols('k',integer=True,positive=True)
    known = sp.solve(1-1/sp.sqrt(k+1)-Q(2,3),k)
    (last,)=known
    assert adjacent_radical_sum(1,last,1)==Q(2,3)
    check_number(questions,'h08',last)

    squared = a*a+1/b**2+a*a/(a*b+1)**2
    inside = a+1/b-a/(a*b+1)
    assert sp.cancel(squared-inside**2)==0
    assert inside.subs({a:0,b:-1})==-1 and squared.subs({a:0,b:-1})==1
    assert answer_formulas(questions,'h09')==[r'b\ne0',r'ab+1\ne0']

    assert sp.expand((u-v)*(u*u+u*v+v*v)-(u**3-v**3))==0
    for sample in (1,3,99,999):
        terms = ((sample+1)**2,sample*sample-1,(sample-1)**2)
        denominator = sum(sp.real_root(term,3) for term in terms)
        difference = sp.real_root(sample+1,3)-sp.real_root(sample-1,3)
        assert denominator>0 and sp.simplify(denominator*difference)==2
    check_number(questions,'h10',(sp.real_root(1000,3)-sp.real_root(0,3))/2)

    source = x**6-2*sp.sqrt(2)*x**5-3*x**4-x**3+2*sp.sqrt(5)*x*x-4*x+sp.sqrt(5)
    check_number(questions,'h11',sp.simplify(source.subs(x,sp.sqrt(5)+sp.sqrt(2))))
    actual_a = sp.real_root(4,3)+sp.real_root(2,3)+1
    check_number(questions,'h12',sp.simplify(3/actual_a+3/actual_a**2+1/actual_a**3))
    radical = sp.sqrt(2*(6-2*sp.sqrt(3)-2*sp.sqrt(5)+sp.sqrt(15)))
    check_number(questions,'h13',sp.sqrtdenest(radical))

    assert sp.expand((a*v+b*u)**2+(u*v-a*b)**2-(a*a+u*u)*(b*b+v*v))==0
    assert sp.expand((1-a*a)*(1-b*b)-a*a*b*b)==1-a*a-b*b
    assert (a*sp.sqrt(1-b*b)+b*sp.sqrt(1-a*a)).subs({a:Q(3,5),b:Q(4,5)})==1
    assert (a*sp.sqrt(1-b*b)+b*sp.sqrt(1-a*a)).subs({a:1,b:Q(1,2)})<1
    assert answer_formulas(questions,'h14')==['a^2+b^2=1']

    radicands = (20+14*sp.sqrt(2),20-14*sp.sqrt(2))
    assert all(value>0 for value in radicands)
    product_of_roots = sp.real_root(sp.expand(sp.prod(radicands)),3)
    candidates = sp.solveset(x**3-3*product_of_roots*x-sum(radicands),x,domain=sp.S.Reals)
    (sole_root,) = candidates
    check_number(questions,'h15',sole_root)
    known_expression = (b/a+a/b+5/(a*b)-4/b-2/a)*a*b
    assert sp.cancel(known_expression-((a-2)**2+(b-1)**2))==0
    settings={a:2,b:1}
    denominator=sp.sqrt(3*b+2*sp.sqrt(a)).subs(settings)
    assert denominator>0
    check_number(questions,'h16',(b+sp.sqrt(a)).subs(settings)/sp.sqrtdenest(denominator))

    assert sp.expand(a*a-(a+1)**2*(8*a-1)/27-((1-2*a)/3)**3)==0
    assert sp.expand((x-1)*(x*x+x+2*a)-(x**3-(1-2*a)*x-2*a))==0
    for sample in (Q(1,8),Q(1,2),Q(7,2)):
        offset=(sample+1)*sp.sqrt((8*sample-1)/3)/3
        value=sp.real_root(sample+offset,3)+sp.real_root(sample-offset,3)
        check_number(questions,'h17',value)


def verify_workbook(questions):
    source = x**5+2*x**4-17*x**3-x*x+18*x-16
    check_number(questions,'w01',sp.simplify(source.subs(x,sp.sqrt(17)-1)))
    n = sp.symbols('n',nonnegative=True,integer=True)
    first = sp.sqrt(n+1)-sp.sqrt(n)
    second = sp.sqrt(n+1)+sp.sqrt(n)
    assert sp.simplify(first*second)==1
    normalized = sp.expand(2*first**4+197+2*second**4-1993)
    (root,)=sp.solve(normalized,n)
    assert root.is_integer and root>=0
    check_number(questions,'w01',root,2)

    original=sp.sqrt(14+6*sp.sqrt(5))-sp.sqrt(14-6*sp.sqrt(5))
    check_number(questions,'w02',sp.sqrtdenest(original))
    original_terms=[sp.sqrt(2*j+1-2*sp.sqrt(j*(j+1))) for j in range(1,9)]
    check_number(questions,'w02',sum(sp.sqrtdenest(term) for term in original_terms),2)

    r = sp.sqrt(x*x+2014)
    assert sp.expand((r+x)*(r-x))==2014
    source = x*x-3*x*y-4*y*y-6*x-6*y+58
    assert sp.expand(source.subs(y,-x))==58
    for sample in (-3,0,7):
        assert sp.simplify(((x+r)*(y+sp.sqrt(y*y+2014))).subs({x:sample,y:-sample}))==2014
    check_number(questions,'w03',sp.expand(source.subs(y,-x)))

    numerator=3*x-sp.sqrt(x*y)+y
    denominator=5*x+3*sp.sqrt(x*y)-4*y
    positive=sp.symbols('s',positive=True)
    assert (x-2*sp.sqrt(x*y)+y).subs({x:positive,y:positive})==0
    assert denominator.subs({x:positive,y:positive})==4*positive
    check_number(questions,'w04',(numerator/denominator).subs({x:positive,y:positive}))
    cleared = (u*u+1)+(v*v+2)+(w*w+3)-4-2*u+4*v-2*w
    assert sp.expand(cleared-((u-1)**2+v*v+4*v+(w-1)**2))==0
    triple={a:2,b:2,c:4}
    assert (a+b+c-4-2*sp.sqrt(a-1)+4*sp.sqrt(b-2)-2*sp.sqrt(c-3)).subs(triple)==0
    check_number(questions,'w04',(a*b*c).subs(triple),2)

    j=sp.symbols('j',positive=True)
    target=1+1/j**2+1/(j+1)**2
    root=1+1/j-1/(j+1)
    assert sp.cancel(target-root**2)==0
    assert root.is_positive
    check_number(questions,'w05',2013+1-Q(1,2014))

    scale = sp.symbols('r',positive=True)
    coefficient_roots = sp.symbols('A B C',positive=True)
    given_coefficients = (2012,2013,2014)
    assert all(sp.real_root(value,3)**3==value for value in given_coefficients)
    variables = tuple(scale/root for root in coefficient_roots)
    assert all(sp.cancel(root**3*var**3)==scale**3 for root,var in zip(coefficient_roots,variables,strict=True))
    squares = sum(root**3*var**2 for root,var in zip(coefficient_roots,variables,strict=True))
    total = sum(coefficient_roots)
    assert sp.factor(squares-total**3) == sp.factor(total*(scale-total)*(scale+total))
    check_number(questions,'w06',sp.cancel(sum(1/var for var in variables).subs(scale,total)))

    given_sum = sp.sqrt(3*sp.sqrt(5)-sp.sqrt(2))
    given_difference = sp.sqrt(3*sp.sqrt(2)-sp.sqrt(5))
    assert given_sum>0 and given_difference>0
    x_value,y_value=(given_sum+given_difference)/2,(given_sum-given_difference)/2
    check_number(questions,'w07',sp.simplify(x_value*y_value))

    original_lhs = u*u+1+v*v+2-2*u-4*v
    original_rhs = 3*w-(w*w+3)/2-5
    assert sp.expand(original_lhs-original_rhs-((u-1)**2+(v-2)**2+(w-3)**2/2))==0
    actual_lhs=2+6-2*sp.sqrt(2-1)-4*sp.sqrt(6-2)
    actual_rhs=3*sp.sqrt(12-3)-Q(12,2)-5
    assert actual_lhs==actual_rhs
    check_number(questions,'w08',2+6+12)
    check_number(questions,'w09',adjacent_radical_sum(1,2024,1))
    check_number(questions,'w10',adjacent_radical_sum(1,47,2))

    original = (u*u+v*v+1+w*w+2)-2*(u+v+w)
    assert sp.expand(original-((u-1)**2+(v-1)**2+(w-1)**2))==0
    expected = (1,2,3)
    assert (sp.sqrt(x)+sp.sqrt(y-1)+sp.sqrt(c-2)-(x+y+c)/2).subs(dict(zip((x,y,c),expected)))==0
    check_vector(questions,'w11',('x','y','z'),expected)


def verify_new_questions(questions, extensions):
    expr=sp.sqrt(9+4*sp.sqrt(5))+sp.sqrt(9-4*sp.sqrt(5))
    check_number(questions,'v01',sp.sqrtdenest(expr))
    check_number(questions,'v02',smallest_integer_above(3,3))
    assert sp.expand(u*u+v*v-4*u-6*v+13-((u-2)**2+(v-3)**2))==0
    assert 4+9==4*sp.sqrt(4)+6*sp.sqrt(9)-13
    assert answer_formulas(questions,'v03')==['(u,v)=(4,9)']

    check_number(questions,'e11',sp.sqrtdenest(sp.sqrt(7+4*sp.sqrt(3))))
    check_number(questions,'e12',sp.sqrtdenest(sp.sqrt(12-4*sp.sqrt(5))))
    fractions=1/(3+sp.sqrt(7+4*sp.sqrt(3)))+1/(3+sp.sqrt(7-4*sp.sqrt(3)))
    check_number(questions,'e13',sp.simplify(sp.sqrtdenest(fractions)))
    check_number(questions,'e21',sp.radsimp(1/(sp.sqrt(7)+sp.sqrt(6))))
    check_number(questions,'e22',adjacent_radical_sum(1,15,1))
    check_number(questions,'e23',adjacent_radical_sum(1,13,3))

    card_data = [('e31',(u,),(6,),9,(3,)),('e32',(u,v),(4,2),5,(2,1)),('e33',(u,v,w),(2,4,8),21,(1,2,4))]
    for qid, symbols, coefficients, constant, answers in card_data:
        source = sum(symbol**2-coeff*symbol for symbol,coeff in zip(symbols,coefficients,strict=True))+constant
        squares = sum((symbol-answer)**2 for symbol,answer in zip(symbols,answers,strict=True))
        assert sp.expand(source-squares)==0
        assert source.subs(dict(zip(symbols,answers)))==0
        check_vector(questions,qid,tuple(str(symbol) for symbol in symbols),tuple(value**2 for value in answers))

    by_id={extension['id']:extension for extension in extensions}
    assert by_id.keys()=={'ext01','ext02','ext03'}
    assert exact_number(formulas(by_id['ext01']['example'])[-1])==sp.sqrtdenest(sp.sqrt(11-6*sp.sqrt(2)))
    assert exact_number(formulas(by_id['ext02']['example'])[-1].rsplit('=',1)[1])==adjacent_radical_sum(1,3,1)
    assert sp.expand(u*u+v*v-2*u-4*v+5-((u-1)**2+(v-2)**2))==0
    assert (u*u+v*v-2*u-4*v+5).subs({u:1,v:2})==0
    assert {'u=1,v=4','5'}<=set(formulas(by_id['ext03']['example']))


def verify_challenges(questions):
    m = sp.symbols('m',integer=True)
    alpha,beta=m+sp.sqrt(m*m-1),m-sp.sqrt(m*m-1)
    assert sp.simplify(alpha*beta)==1
    assert all(sp.simplify(root**2-2*m*root+1)==0 for root in (alpha,beta))
    for integer_m in range(2,5):
        results=[smallest_integer_above(integer_m,degree) for degree in range(1,7)]
        from_recurrence=[2,2*integer_m]
        for _ in range(5):
            from_recurrence.append(2*integer_m*from_recurrence[-1]-from_recurrence[-2])
        assert results==from_recurrence[1:]
    assert answer_formulas(questions,'c01',1)==['S_n','S_0=2,S_1=2m,S_{j+2}=2mS_{j+1}-S_j']
    check_number(questions,'c01',smallest_integer_above(2,6),2)

    assert sp.expand((x+sp.sqrt(x*x+p**3))*(x-sp.sqrt(x*x+p**3)))==-p**3
    assert sp.expand((u+v)**3-u**3-v**3-3*u*v*(u+v))==0
    assert sp.expand((v**3+3*p*v)-(u**3+3*p*u)-(v-u)*(u*u+u*v+v*v+3*p))==0
    assert sp.expand(u*u+u*v+v*v-((v+u/2)**2+3*u*u/4))==0
    assert answer_formulas(questions,'c02',1)==['K=3p']
    for constant, setting in ((1,0),(2,Q(7,2)),(2,-Q(7,2))):
        remainder=sp.sqrt(setting**2+constant**3)
        value=sp.real_root(setting+remainder,3)+sp.real_root(setting-remainder,3)
        assert value**3+3*constant*value==2*setting
        assert sp.sign(value)==sp.sign(setting)
    assert answer_formulas(questions,'c02',2)==['S','x>0','S>0','x=0','S=0','x<0','S<0']


def verify(data):
    if not __debug__:
        raise RuntimeError('请启用数学断言运行验算。')
    questions = {question['id']:question for question in data['questions']}
    expected = ({f'h{n:02}' for n in range(1,18)} | {f'w{n:02}' for n in range(1,12)}
                | {f'v{n:02}' for n in range(1,4)} | {f'e{i}{j}' for i in range(1,4) for j in range(1,4)} | {'c01','c02'})
    assert len(data['questions'])==len(questions) and questions.keys()==expected
    for qid, parts in PARTS.items():
        labels=[f'（{part}）' for part in range(1,parts+1)]
        for field in ('stem','answer','level3_solution'):
            assert re.findall(r'^（\d+）',questions[qid][field],flags=re.MULTILINE)==labels,(qid,field)
    reviewed = [[qid,questions[qid]['stem'],questions[qid]['answer'],questions[qid]['level3_solution']] for qid in sorted(questions)]
    assert sha256(json.dumps(reviewed,ensure_ascii=False).encode()).hexdigest()==REVIEWED_TEXT,'已审校的题干、答案或解析发生变化'
    verify_handout(questions)
    verify_workbook(questions)
    verify_new_questions(questions,data['extensions'])
    verify_challenges(questions)
    subparts = sum(PARTS.get(qid,1) for qid in questions)
    print(f'第 2 期第 8 讲：{len(questions)} 题、{subparts-1} 个可计算小问及 3 个拓展示范通过，1 个原书缺文小问保留并注明。')


REVIEWED_TEXT = '37dec1b0fc4dc969c526ac0ef91badd0282693f8759b5adf946ba70ce4b6b272'

if __name__=='__main__':
    filepath=Path(__file__).resolve().parents[1]/'data'/'vol2'/'lec08.json'
    verify(json.loads(filepath.read_text(encoding='utf-8')))
