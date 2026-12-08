"""以原题的精确多项式、整除条件与对称性验算第 2 期第 3 讲。"""
from hashlib import sha256
import re

import sympy as sp
from sympy.parsing.sympy_parser import (
    convert_xor,
    implicit_multiplication_application,
    parse_expr,
    standard_transformations,
)

x, y, z, a, b, c, l, m, n, k, p, q, A, B = sp.symbols('x y z a b c l m n k p q A B')
SYMBOLS = {str(symbol): symbol for symbol in (x, y, z, a, b, c, l, m, n, k, p, q, A, B)}
Q = sp.Rational
D = (x - y) * (x - z) * (y - z)


def formulas(text):
    return re.findall(r'\$([^$]+)\$', text)


def exact_formula(tex):
    """读取本讲答案使用的四则、括号、整数幂和 LaTeX 分式。"""
    plain = re.sub(r'\\frac\{([^{}]+)\}\{([^{}]+)\}', r'((\1)/(\2))', tex)
    plain = plain.replace('{', '(').replace('}', ')')
    assert re.fullmatch(r'[xyzabclmnkpqAB0-9+*/^()\s-]+', plain), tex
    return parse_expr(plain, local_dict=SYMBOLS,
                      transformations=standard_transformations + (implicit_multiplication_application, convert_xor))


def equation_value(tex, lhs):
    left, right = tex.split('=', maxsplit=1)
    same(exact_formula(left), lhs)
    return exact_formula(right)


def same(actual, expected):
    assert sp.expand(actual - expected) == 0, (actual, expected)


def fully_factored(answer, original):
    value = exact_formula(answer)
    same(value, original)
    for term in sp.Mul.make_args(value):
        if term.is_number:
            continue
        base, exponent = term.as_base_exp()
        assert exponent.is_integer and exponent > 0, term
        _, factors = sp.factor_list(base)
        assert len(factors) == 1 and factors[0][1] == 1, (answer, base, factors)


def factorization_problems():
    """独立录入纯因式分解各小问的被分解式。"""
    return {
        'h01': (x**3 - 9*x**2 + 26*x - 24,
                2*x**3 - x**2 - 5*x - 2,
                3*x**3 + x**2 + x - 2),
        'h02': (x**3 - (a+b+c)*x**2 + (a*b+b*c+c*a)*x - a*b*c,
                (l+m)*x**3 + (3*l+2*m-n)*x**2 + (2*l-m-3*n)*x - 2*(m+n)),
        'h03': (x**4 + x**3 + 2*x**2 - x + 3,),
        'h04': (x**4 + x**3 + x**2 + 2,),
        'h06': (x**5 + x + 1,),
        'h07': (a**3 + b**3 + c**3 - 3*a*b*c,),
        'h08': (x**2*(y-z) + y**2*(z-x) + z**2*(x-y),),
        'h09': ((y-z)**5 + (z-x)**5 + (x-y)**5,),
        'h10': (x**3 - Q(5, 3)*x**2 - Q(11, 3)*x - 1,
                6*x**4 + 5*x**3 + 3*x**2 - 3*x - 2),
        'h12': (x**5 + x**4 + 1,),
        'h13': (a**3 + 2*(b-c)*a**2 + (a-c)*b**2 + (a+b)*c**2 - 3*a*b*c,),
        'h14': ((x+y+z)**5 - x**5 - y**5 - z**5,),
        'h15': ((a**3+b**3+c**3)*(a+b+c)**2 - a*(a+b)**2*(a+c)**2
                - b*(b+c)**2*(b+a)**2 - c*(c+a)**2*(c+b)**2,),
        'w01': (x**3 - 4*x**2*y - 11*x*y**2 + 30*y**3,),
        'w02': (x**4 + 3*x**3 - 4*x**2 - 8*x + 8,),
        'w03': (-24*y**3 + 26*y**2 - 9*y + 1,),
        'w05': (a**4*(b-c) + b**4*(c-a) + c**4*(a-b),),
        'w06': (a**4+b**4+c**4 - (a+b)**4 - (b+c)**4 - (c+a)**4 + (a+b+c)**4,),
        'w07': (9*x**4 - 3*x**3 + 7*x**2 - 3*x - 2,),
        'w09': ((a*b+b*c+c*a)*(a+b+c) - a*b*c,),
        'w10': (x*(y-z)**3 + y*(z-x)**3 + z*(x-y)**3,),
        'w11': (2*(x**2*y**2+y**2*z**2+z**2*x**2) - (x**4+y**4+z**4),),
        'v01': (2*x**3 - 5*x**2 - 4*x + 3,),
        'v02': (x**4 - x**3 + 2*x**2 + x + 3,),
        'v03': ((a-b)**3 + (b-c)**3 + (c-a)**3,),
        'e11': (x**3 - 4*x**2 + x + 6,),
        'e21': (x**4 + 2*x**3 + 3*x**2 + 2*x + 1,),
        'e22': (x**5 - 2*x**2 - x - 1,),
        'e31': (x**3*(y-z) + y**3*(z-x) + z**3*(x-y),),
        'e32': (a**3+b**3+c**3 - (a+b)**3 - (b+c)**3 - (c+a)**3 + (a+b+c)**3,),
        'e33': (x**5*(y-z) + y**5*(z-x) + z**5*(x-y),),
    }


def set_unknown_factors(poly, parameter):
    """规范化两个 x 首一的一次式，比较 5 项系数；二者互换给同一组参数。"""
    p1, p2, r, s = sp.symbols('p1 p2 r s')
    piece = (x + p1*y + r) * (x + p2*y + s)
    systems = sp.Poly(piece - poly, x, y).coeffs()
    results = sp.solve(systems, (p1, p2, r, s, parameter), dict=True)
    assert len(results) == 2 and len({result[parameter] for result in results}) == 1
    return results[0][parameter]


def root_conditions():
    a11, b11 = sp.symbols('a11 b11')
    poly = 2*x**4 - 3*x**3 + a11*x**2 + 7*x + b11
    vals = sp.solve([poly.subs(x, root) for root in (1, -2)], (a11, b11), dict=True)[0]
    assert vals[b11] != 0 and sp.rem(poly.subs(vals), x*x+x-2, x) == 0
    other = x*x + a*x*y + b*y*y - 5*x + y + 6
    vals2 = sp.solve(sp.Poly(other.subs(x, 2-y), y).coeffs(), (a, b), dict=True)[0]
    assert sp.rem(other.subs(vals2), x+y-2, x) == 0
    return vals[a11] / vals[b11], (a+b).subs(vals2)


def check_parameters(answers):
    h05 = x*x - 2*x*y + k*y*y + 3*x - 5*y + 2
    value = set_unknown_factors(h05, k)
    same(equation_value(answers['h05'][0], k), value)
    fully_factored(answers['h05'][1], h05.subs(k, value))

    ratio, total = root_conditions()
    same(equation_value(answers['h11'][0], a/b), ratio)
    same(equation_value(answers['h11'][1], a+b), total)

    w04 = x*x + 7*x*y + m*y*y - 5*x + 43*y - 24
    value = set_unknown_factors(w04, m)
    same(equation_value(answers['w04'][0], m), value)
    fully_factored(answers['w04'][1], w04.subs(m, value))

    cubic = a*x**3 + b*x*x + c*x
    values = sp.solve([cubic.subs(x, root) - 5 for root in (1, -2)]
                      + [cubic.subs(x, Q(1, 2)) - Q(25, 16)], (a, b, c), dict=True)
    assert len(values) == 1
    for formula, symbol in zip(answers['w08'], (a, b, c), strict=True):
        same(equation_value(formula, symbol), values[0][symbol])
    assert sp.rem(cubic.subs(values[0])-5, x*x+x-2, x) == 0
    assert sp.rem(cubic.subs(values[0])-Q(25, 16), 2*x-1, x) == 0

    e12 = x**3 + k*x*x - 19*x + 3
    value, = sp.solve(e12.subs(x, 3), k)
    same(equation_value(answers['e12'][0], k), value)
    quotient, remainder = sp.div(e12.subs(k, value), x-3, x)
    assert remainder == 0
    same(exact_formula(answers['e12'][1]), quotient)

    e13 = 2*x**4 - 3*x**3 + A*x*x + B*x - 2
    values = sp.solve([e13.subs(x, root) for root in (1, -2)], (A, B), dict=True)
    assert len(values) == 1 and sp.rem(e13.subs(values[0]), (x-1)*(x+2), x) == 0
    for formula, symbol in zip(answers['e13'][:2], (A, B), strict=True):
        same(equation_value(formula, symbol), values[0][symbol])
    fully_factored(answers['e13'][2], e13.subs(values[0]))

    e23 = x**5 + p*x*x + q*x + 3
    quadratic = x*x + x + 1
    values = sp.solve(sp.Poly(sp.rem(e23, quadratic, x), x).coeffs(), (p, q), dict=True)
    assert len(values) == 1 and all(number.is_integer for number in values[0].values())
    for formula, symbol in zip(answers['e23'][:2], (p, q), strict=True):
        same(equation_value(formula, symbol), values[0][symbol])
    quotient, remainder = sp.div(e23.subs(values[0]), quadratic, x)
    assert remainder == 0
    same(exact_formula(answers['e23'][2]), quotient)


def check_challenges(rows, answers):
    quadratic = x*x + x + 1
    reflected = quadratic.subs(x, -x)
    assert sp.gcd(quadratic, reflected) == 1
    eighth_degree = x**8 + a*x**6 + b*x**4 + c*x*x + 1
    squares = (quadratic*reflected)**2
    values = sp.solve(sp.Poly(sp.rem(eighth_degree, quadratic**2, x), x).coeffs(), (a, b, c), dict=True)
    assert len(values) == 1
    for formula, symbol in zip(answers['c01'], (a, b, c), strict=True):
        same(equation_value(formula, symbol), values[0][symbol])
    same(eighth_degree.subs(values[0]), squares)
    assert sp.rem(squares, quadratic**2, x) == sp.rem(squares, reflected**2, x) == 0
    # 任一非零偶式可除以首项系数；首一六次的四个余式系数给出不相容方程。
    sixth_degree = x**6 + a*x**4 + b*x*x + c
    assert not sp.solve(sp.Poly(sp.rem(sixth_degree, quadratic**2, x), x).coeffs(), (a, b, c), dict=True)
    assert '（2）不存在' in rows['c01']['answer']

    all_monoms = sorted(sp.itermonomials([x, y, z], 4), key=sp.default_sort_key)
    coeffs = sp.symbols(f'd:{len(all_monoms)}')
    generic = sum(coefficient*monomial for coefficient, monomial in zip(coeffs, all_monoms, strict=True))
    swaps = ({x:y, y:x}, {y:z, z:y})
    equations = [coefficient for swap in swaps
                 for coefficient in sp.Poly(generic+generic.xreplace(swap), x, y, z).coeffs()]
    matrix, _ = sp.linear_eq_to_matrix(equations, coeffs)
    assert len(matrix.nullspace()) == 2
    family = exact_formula(answers['c02'][0].split('=', maxsplit=1)[1])
    same(family, D*(A+B*(x+y+z)))
    for swap in swaps:
        same(family.xreplace(swap), -family)
    assert sp.Poly(family.subs(B, 0), x, y, z).total_degree() == 3
    assert family.subs({A:0, B:0}) == 0
    values = sp.solve([family.subs({x:2, y:1, z:0})-6, family.subs({x:2, y:-1, z:0})-6], (A, B), dict=True)
    assert len(values) == 1
    fully_factored(answers['c02'][2], family.subs(values[0]))


def check_extensions_and_reading(data):
    extensions = {item['id']: formulas(item['example']) for item in data['extensions']}
    assert extensions.keys() == {'ext01', 'ext02', 'ext03'}
    poly = x**3 + a*x - 6
    value, = sp.solve(poly.subs(x, 2), a)
    same(equation_value(extensions['ext01'][5], a), value)
    fully_factored(extensions['ext01'][-2], poly.subs(a, value))
    fully_factored(extensions['ext02'][-2], sum(x**i for i in range(6)))
    fully_factored(extensions['ext03'][-1], (a+b+c)**3-a**3-b**3-c**3)

    reading = next(item for item in data['original_readings'] if item['id'] == 'reading01')
    source_text = '\n'.join(block['text'] for block in reading['blocks'] if 'text' in block)
    before = (2**18-2, 2**18-4)
    assert [number.bit_count() for number in before] == [17, 16]
    assert all(f'{number:b}' in source_text for number in before)
    assert before[1] == sum(2**i for i in range(2, 18)) and 2**17 == 131072


def verify(data):
    polynomial_rows = factorization_problems()
    parameter_rows = {'h05', 'h11', 'w04', 'w08', 'e12', 'e13', 'e23'}
    rows = {question['id']: question for question in data['questions']}
    expected = polynomial_rows.keys() | parameter_rows | {'c01', 'c02'}
    assert rows.keys() == expected and len(rows) == len(data['questions'])
    assert rows.keys() == REVIEWED.keys()
    for qid, question in rows.items():
        text = '\n'.join(question[key] for key in ('stem', 'level3_solution'))
        assert sha256(text.encode()).hexdigest() == REVIEWED[qid], f'{qid} 题干或解析已变更，须对照原图和逐问验算'
    answers = {qid: formulas(row['answer']) for qid, row in rows.items()}
    for qid, expressions in polynomial_rows.items():
        for stem, answer, original in zip(formulas(rows[qid]['stem']), answers[qid], expressions, strict=True):
            same(exact_formula(stem), original)
            fully_factored(answer, original)
    check_parameters(answers)
    check_challenges(rows, answers)
    check_extensions_and_reading(data)
    print(f'第 2 期第 3 讲：{len(rows)} 题、逐问答案、二试特例与拓展示范通过独立验算。')


# 与原图逐页对读、用上述算式逐问校验后登记。
REVIEWED = {
    'h01': '6758dd07e70757fb1deae2c8e3c7f35696b29c80228cca137b40c724fadf1cee',
    'h02': '6051d1378637a644a0b31e208b294ad39a6099e38c4f57131c1630c6da236335',
    'h03': '5864163bb281d398cabf750d9ca7831b74bcb27800722afd5b46318f871bca94',
    'h04': '95a3875fc61c2ef17a07304be2482b5ea996e3ea2db438d9ea7b4e4600bc7962',
    'h05': '6d95943301fc17a529b83cf34216f747a46a8a7ea4486e1d3a9f26eb43f23012',
    'h06': '3bacb09ef105458f3cafab1c8494de13c727ef8d4e949114fbbcf2fcea226f60',
    'h07': 'bed7c1b2df09e2dc8ae141f07d2c907b1b7be3ce88e1ec2008d1e2b070daae81',
    'h08': 'b8fa0f6575f07ff248efe3ca420056bfb8609c85a1d547688238ce950ce872e2',
    'h09': 'c76ede2e227b5ce8aed277bcef7229d9e257cb2c1e3821d7a8e480e1b50abd63',
    'h10': 'f2f7bcb84324b73a49316b896d10201da62519232cb340f66a0fa4ae860de472',
    'h11': '7175988bd9fb56354e742a2d6583d25ef0a6cd8b62cd60a4e3000e46c8477bc2',
    'h12': '9cf47ba5d36c013d0505af67d54a954018a6bbb0270c035bd05998c53cbc7531',
    'h13': '662396776036612a4c21362650f942b37af33437da89f11df520639db7aa8ee9',
    'h14': '5b48c5efa9be6eb58db939154dfc807c77de247087cc1fd52af1a6a30f7442d0',
    'h15': 'e8d647642c307cf0b4914ab0e06475509a3d7910ec97d20a285586af9595d52a',
    'w01': '251829ec2174bf62dc4a05e8c6a76c76bca1cac5db33f6fa3f74163f5ff88384',
    'w02': 'b0d3f6db6c9a93dfa750e1a510532096718b7bfeccc05f1a0cb6133cdc64fb00',
    'w03': 'a5be2245ffc80d1369ce67387ba9be777fcd6a6b157a422b1db19fb9d5f55ab7',
    'w04': '23ceeb72334874eea8959b5b785a31c49a5cfcd7e7978da3c932cc04c45c6400',
    'w05': 'd7d17d9f3f04f47306d2db5eda04c5393435a5efade90dd4cd3172d3bf8e3598',
    'w06': 'eeaf968bb07a329230851122e0bfe90ef64fd0d4d51f309593b72e74f658f4a3',
    'w07': '2dc72b2e91d321edf38085328d657c3323b4e9cd0462c92ad57d3a6e3165034b',
    'w08': '0a52de37dea5d0120ef735ddfa66587391467d280bd3b63735a18d861001584f',
    'w09': '0fa4cdc4e89872b877a1eedc9e088b5ffda587f3fe7bc9534da70b1d1d90d95c',
    'w10': 'eb6bc3496e826ff18ec9b64723763a2494600d0381d1091a15b3597a04dd1fec',
    'w11': 'b23f2f8ad129223116237927de03e386ab39fe9c43bcb3f5af87831eb32aa4c0',
    'v01': '0a0c7272d733086c36868c0e68b9ef63459805117ade2c1bff2a1a6ec29b7e08',
    'v02': '02c9afb98f6fe1f75d3aa7dd4b2a5203eb42d2fd1c055c8107ef18b8a4bdb713',
    'v03': '5cb76d9cf9c6835959f8c15cf0436687d0927bfc7b136fe78fd860423e9ccbb1',
    'e11': 'a8180332149dcbb01de10c79e136cb9e4d118fbbc7695fafce67bc302913cfb7',
    'e12': '0bf7db66d9bcb5f9ccc7a4fd24bd634d776024a4b9461b4c9178f0d8d3f63eee',
    'e13': '6fb6e655f488d659adb80a7e669a43346104f88c37a3f2348327f65618b1b4b2',
    'e21': '5b0f07b10ddf60f42612f2eddabc65b45793581c0dccdff2ccfef6cf6a9727d7',
    'e22': 'def17731e25c444cfbe27bc98dd0675c59c62651557f8a3be2dd76f314960d2e',
    'e23': '37fe1a22e1bad452ed7ac47c383a8379268fbc2971a96dfe2d7649217db43046',
    'e31': 'e306f5a2b8933ba9a2c343e5667a19e4fbf4c4d6ba8036f7a0e5bc52d40f3e45',
    'e32': '5e66d7a89877e48129eefa518e9d40d706f3cf114cb83a5c8940d9e5f46bed0f',
    'e33': '91d4ac4591698082138a625f551b3c93ff308b59684ec5a6f4e8940c9d850c0a',
    'c01': 'f7e8d0f0ca082957e683fe0b4849dc3114cbde5c4ff0f59df2ce45df0294223d',
    'c02': '79141173103bb44863397f4d9654b3d6ed37dddcaae3e688d27002b4b7244f7d',
}
