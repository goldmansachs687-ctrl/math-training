"""第 2 期第 2 讲：独立核对原式、完整分解、拓展示例与参数边界。"""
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

x, y, z, a, b, c, t = sp.symbols('x y z a b c t', real=True)
SYMBOLS = {symbol.name: symbol for symbol in (x, y, z, a, b, c, t)}
OPERATIONS = {name: getattr(sp, name) for name in ('Integer', 'Symbol', 'Add', 'Mul', 'Pow')}
OPERATIONS['__builtins__'] = {}
TRANSFORMS = standard_transformations + (convert_xor, implicit_multiplication_application)

# 独立记录两册原书原式，及原创训练题的待分解多项式。每个列表元素是一道小问。
POLYNOMIALS = {
    'h01': [x**2+2*x*y-3*y**2+3*x+y+2, 3*x**2+4*x*y-4*y**2+8*x-8*y-3],
    'h02': [x**2+2*(a+b)*x-3*a**2+10*a*b-3*b**2],
    'h03': [6*x**2-5*x*y-6*y**2-2*x*z-23*y*z-20*z**2],
    'h04': [1+a+b+c+a*b+a*c+b*c+a*b*c, a*(6*a+11*b+4)+b*(3*b-1)-2],
    'h05': [x**3-a*x**2-2*a*x+a**2-1, 2*a**2*b**2+10*a**2*b+12*a**2-3*a*b**2-15*a*b-18*a-b**2-5*b-6],
    'h06': [a*b*(x**2-y**2)-(a**2-b**2)*(x*y+1)-(a**2+b**2)*(x+y)],
    'h07': [(x**2+x*y+y**2)**2-4*x*y*(x**2+y**2)],
    'h08': [
        (x**2+5*x+2)*(x**2+5*x+3)-12,
        (x+1)*(x+3)*(x+5)*(x+7)-9,
        (x**2+6*x+8)*(x**2+14*x+48)+12,
        16*(6*x-1)*(2*x-1)*(3*x+1)*(x-1)+25,
    ],
    'h09': [(6*x-1)*(2*x-1)*(3*x-1)*(x-1)+x**2, (a+1)*(a+2)*(a+3)*(a+6)+a**2],
    'h10': [(x+1)**4+(x+3)**4-272],
    'h11': [2*x**3-x**2*z-4*x**2*y+2*x*y*z+2*x*y**2-y**2*z],
    'h12': [(a+b)*c**3-(a**2+a*b+b**2)*c**2+a**2*b**2],
    'h13': [(x+y)*(x+2*y)*(x+3*y)*(x+4*y)+y**4],
    'h14': [4*(x+5)*(x+6)*(x+10)*(x+12)-3*x**2, (6*x-1)*(4*x-1)*(3*x-1)*(x-1)+9*x**4],
    'h15': [x**4+x**3-4*x**2+x+1],
    'w01': [
        x**2-y**2+5*x+3*y+4,
        x**2-y**2-2*x-4*y-3,
        2*x**2-7*x*y+6*y**2+2*x-y-12,
        6*x**2-5*x*y-6*y**2+2*x+23*y-20,
    ],
    'w02': [x**2-6*x*y+9*y**2-5*x*z+15*y*z+6*z**2],
    'w03': [2*a**2-b**2-a*b+b*c+2*a*c, a**2*b-a*b**2+a**2*c-a*c**2-3*a*b*c+b**2*c+b*c**2],
    'w04': [(x**2+3*x+2)*(3+8*x+4*x**2)-90],
    'w05': [(2*a+5)*(a**2-9)*(2*a-7)-91],
    'w06': [(a+b-2*a*b)*(a+b-2)+(1-a*b)**2, x*y*(x*y+1)+(x*y+3)-2*(x+y+sp.Rational(1, 2))-(x+y-1)**2],
    'w07': [2*x**2+2*y**2+5*x*y+4*x+5*y+2],
    'w08': [(x**2-x-3)*(x**2-x-5)-3],
    'w09': [a**3+(1-b)*a**2-2*a*b+b**2],
    'w10': [x**4+x**2+2*a*x+1-a**2],
    'v01': [x**2+x*y-2*y**2+5*x+y+6],
    'v02': [a**3-b*a**2-a+b],
    'v03': [(x+1)*(x+4)*(x+6)*(x+9)+36],
    'e11': [x**2-y**2+x-3*y-2],
    'e12': [6*x**2+x*y-y**2+7*x+y+2],
    'e13': [6*x**2+x*y+x*z+7*x-2*y**2+3*y*z-z**2+7*y-4*z-3],
    'e21': [x**2-(a+b)*x+a*b],
    'e22': [x**3-(a+2)*x**2-x+a+2],
    'e23': [x**3-(a+b+c)*x**2+(a*b+a*c+b*c)*x-a*b*c],
    'e31': [(x+1)*(x+2)*(x+3)*(x+4)-8],
    'e32': [(x-3)*(x-1)*(x+1)*(x+3)+16],
    'e33': [(x**2+2*x-2)*(x**2+2*x-5)+2],
}


def formulas(text):
    return re.findall(r'\$([^$]+)\$', text)


def read_polynomial(formula):
    """只读本讲使用的代数字符；解题文字和命令不得进入算式解释器。"""
    plain = (formula.replace(r'\left', '').replace(r'\right', '')
             .replace(r'\frac12', '(1/2)').replace('[', '(').replace(']', ')').strip())
    if not re.fullmatch(r'[xyzabct0-9+*/^()\s-]+', plain) or '**' in plain:
        raise ValueError(f'未支持的代数式：{formula}')
    return parse_expr(plain, local_dict=SYMBOLS, global_dict=OPERATIONS, transformations=TRANSFORMS, evaluate=False)


def multiplicative_factors(expr):
    if isinstance(expr, sp.Mul):
        return [factor for argument in expr.args for factor in multiplicative_factors(argument)]
    if expr.is_number:
        return []
    if isinstance(expr, sp.Pow) and expr.exp.is_Integer and expr.exp > 0:
        return multiplicative_factors(expr.base) * int(expr.exp)
    return [expr]


def verify_factorization(published, polynomial):
    assert sp.expand(published-polynomial) == 0, '所刊因式乘积与原式不同'
    actual = multiplicative_factors(published)
    # SymPy 在有理系数上独立分解。逐个审核从答案读出的实际因式，排除用原式充当答案。
    _, expected_factors = sp.factor_list(polynomial)
    assert len(actual) == sum(power for _, power in expected_factors), '答案尚可继续分解'
    for factor in actual:
        _, decomposition = sp.factor_list(factor)
        assert len(decomposition) == 1 and decomposition[0][1] == 1, '所刊答案含可约因式'


def check_card(question, expected):
    qid = question['id']
    stems, answers = (formulas(question[field]) for field in ('stem', 'answer'))
    assert len(stems) == len(answers) == len(expected), f'{qid} 小问缺失'
    if len(expected) > 1:
        numbers = [f'（{i}）' for i in range(1, len(expected) + 1)]
        for field in ('stem', 'answer', 'level3_solution'):
            assert re.findall(r'^（\d+）', question[field], flags=re.MULTILINE) == numbers, (qid, field)
    for index, (stem, answer, polynomial) in enumerate(zip(stems, answers, expected, strict=True), 1):
        try:
            assert sp.expand(read_polynomial(stem)-polynomial) == 0, '刊出题干与独立原式不同'
            verify_factorization(read_polynomial(answer), polynomial)
        except (AssertionError, TypeError, ValueError) as error:
            raise ValueError(f'{qid} 第 {index} 问校验失败：{error}') from error


def check_challenges(questions):
    q = questions['c01']
    k, u, v = sp.symbols('k u v', real=True)
    trial = (x**2+u*x+v)**2
    source = (x-3)*(x-1)*(x+1)*(x+3)+k
    candidate, *roots = formulas(q['answer'])
    claim = int(re.fullmatch(r'k=(\d+)', candidate)[1])
    assert sp.solve(sp.Poly(trial-source, x).all_coeffs(), (u, v, k), dict=True) == [{u: 0, v: -5, k: claim}]
    assert len(roots) == 2
    root_a, root_b = map(read_polynomial, roots)
    assert sp.Poly(root_a+root_b, x).is_zero
    for root in (root_a, root_b):
        assert sp.expand(root**2-source.subs(k, claim)) == 0
    assert len(sp.factor_list(source.subs(k, claim))[1]) == 1
    assert any(power % 2 for _, power in sp.factor_list(source.subs(k, claim-1))[1])
    assert any(power % 2 for _, power in sp.factor_list(source.subs(k, claim+1))[1])

    q = questions['c02']
    for field in ('stem', 'answer', 'level3_solution'):
        assert re.findall(r'^（\d+）', q[field], flags=re.MULTILINE) == ['（1）', '（2）'], field
    source = x**4+t*x**3+(2*t-2)*x**2+t*x+1
    assert sp.expand(read_polynomial(formulas(q['stem'])[1].removeprefix('P(x)='))-source) == 0
    product = read_polynomial(formulas(q['answer'])[0].removeprefix('P(x)='))
    verify_factorization(product, source)
    quadratic = x**2+(t-2)*x+1
    discriminant = sp.discriminant(quadratic, x)
    assert sp.solve_univariate_inequality(discriminant > 0, t, relational=False) == sp.Union(
        sp.Interval.open(-sp.oo, 0), sp.Interval.open(4, sp.oo))
    assert sp.solve_univariate_inequality(discriminant < 0, t, relational=False) == sp.Interval.open(0, 4)
    assert sp.solveset(discriminant, t, domain=sp.S.Reals) == sp.FiniteSet(0, 4)
    assert sp.solveset(quadratic.subs(x, -1), t, domain=sp.S.Reals) == sp.FiniteSet(4)
    for param, count in [(-1, 3), (0, 2), (2, 1), (4, 1), (5, 3)]:
        assert sp.Poly(source.subs(t, param), x).sqf_part().count_roots(-sp.oo, sp.oo) == count
    assert formulas(q['answer'])[1:] == ['t<0', 't>4', '3', 't=0', '2', r'0<t\le 4', '1']


def check_extensions(extensions):
    cross_source = x**2-x*y-2*y**2-x-7*y-6
    root_source = x**3-(a+1)*x**2+a*x
    pair_source = (x+2)*(x+3)*(x+5)*(x+6)+2
    expected = {'ext01': cross_source, 'ext02': root_source, 'ext03': pair_source}
    assert {row['id'] for row in extensions} == expected.keys()
    for row in extensions:
        source, *steps = formulas(row['example'])
        assert sp.expand(read_polynomial(source)-expected[row['id']]) == 0
        candidates = [text for text in steps if text.endswith(')') and '(' in text and '=' not in text]
        verify_factorization(read_polynomial(candidates[-1]), expected[row['id']])

    m, n, alpha, beta, gamma, delta, offset = sp.symbols('m n A B C D k')
    first, second = x+y, x-2*y
    assert sp.expand((first+m)*(second+n)-(first*second+n*first+m*second+m*n)) == 0
    for multiplicity in range(1, 7):
        quotient = sum(x**(multiplicity-1-i)*a**i for i in range(multiplicity))
        assert sp.expand(x**multiplicity-a**multiplicity-(x-a)*quotient) == 0
    outer, inner = (x+alpha)*(x+delta), (x+beta)*(x+gamma)
    center = (outer+inner)/2
    half_difference = (outer-inner)/2
    assert sp.expand(outer*inner+offset-(center**2-half_difference**2+offset)) == 0
    assert sp.expand(half_difference.subs(delta, beta+gamma-alpha)-(alpha*delta-beta*gamma).subs(delta, beta+gamma-alpha)/2) == 0


def check_reading(readings):
    chapters = {item['id']: item for item in readings}
    rows = [block['text'].split('\n')[-1] for block in chapters['original-collatz']['blocks'] if '\n' in block.get('text', '')]
    assert len(rows) == 2
    full = chapters['original-collatz']['blocks']
    for initial, largest, reach_one in [(26, 40, 10), (27, 9232, 111)]:
        row = next(block['text'].split('\n', 1)[-1] for block in full if '\n'+str(initial)+'，' in block.get('text', ''))
        values = [int(value) for value in re.findall(r'\d+', row)]
        for start, end in zip(values, values[1:]):
            assert (start//2 if start % 2 == 0 else 3*start+1) == end
        assert values.index(1) == reach_one and max(values) == largest


def verify_vol2_lec02(data):
    if not __debug__:
        raise RuntimeError('请启用数学断言运行验算。')
    questions = {item['id']: item for item in data['questions']}
    assert len(questions) == len(data['questions']) == 39
    assert questions.keys() == POLYNOMIALS.keys() | {'c01', 'c02'}
    reviewed = [[key, questions[key]['stem'], questions[key]['level3_solution']] for key in sorted(questions)]
    assert sha256(json.dumps(reviewed, ensure_ascii=False).encode()).hexdigest() == REVIEWED_TEXT, '已审校题干或解析发生变化'
    for qid, expected in POLYNOMIALS.items():
        check_card(questions[qid], expected)
    check_challenges(questions)
    check_extensions(data['extensions'])
    check_reading(data['original_readings'])
    subparts = sum(len(parts) for parts in POLYNOMIALS.values()) + 3
    print(f'第 2 期第 2 讲：{len(questions)} 题、{subparts} 小问及 3 个拓展示范独立验算通过。')


REVIEWED_TEXT = 'ea853c8af14ceee66a128afb8d2291357aa9772751ba14f552f4cbceab37e542'

if __name__ == '__main__':
    path = Path(__file__).resolve().parents[1] / 'data' / 'vol2' / 'lec02.json'
    verify_vol2_lec02(json.loads(path.read_text(encoding='utf-8')))
