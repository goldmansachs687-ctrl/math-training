"""独立复核第 10 讲的每个选项、原题小问与分解恒等式。"""
from hashlib import sha256

import sympy as sp

Q = sp.Rational
a, b, c, x, y, z, p, m, n = sp.symbols("a b c x y z p m n")


def eq(left, right):
    return sp.expand(left - right) == 0


def checks():
    yield "h01", (
        eq(3*a*b*(a+b),3*a*a*b+3*a*b*b),
        not (1+2/x).is_polynomial(x),
        eq(a*a-4*b*b,(a+2*b)*(a-2*b)),
        eq(3*x*x-6*x*y+3*x-3*x*(x-2*y),3*x),
    )
    yield "h02", eq((b**3+2)*(2-b**3),4-b**6) and sp.expand((x+1)*(x-2)) == x*x-x-2
    yield "h03", (
        eq(8*x**3*y*y+12*x*y**3*z,4*x*y*y*(2*x*x+3*y*z)),
        eq(2*a*(b+c)-3*(b+c),(2*a-3)*(b+c)),
        eq(12*a*b*c-9*a*a*b*b,3*a*b*(4*c-3*a*b)),
        eq((x+3)**2-(x+3),(x+3)*(x+2)),
    )
    k = sp.symbols("k", integer=True, nonnegative=True)
    left = x*(a-b)**(2*k)+y*(b-a)**(2*k+1)
    right = (a-b)**(2*k)*(x-y*(a-b))
    yield "h04", (
        eq((x+y)**2-3*(x+y),(x+y)*(x+y-3)),
        sp.simplify((-1)**(2*k+1)) == -1 and all(eq(left.subs(k,i),right.subs(k,i)) for i in range(1,6)),
        eq(x*(m-x)*(m-y)-m*(m-x)*(m-y),-(m-x)**2*(m-y)),
        eq(m*(x+y)+n*(x+y)-x-y,(x+y)*(m+n-1)),
    )
    yield "h05", (
        eq(4*a*a-9,(2*a+3)*(2*a-3)),
        eq((x+m)**2-(x+n)**2,(2*x+m+n)*(m-n)),
        eq(4*x*x+12*x+9,(2*x+3)**2),
        eq(-a*a+4*a*b-4*b*b,-(a-2*b)**2),
        sp.factor(x**3-2*x*x*y+x*y*y) == x*(x-y)**2,
        eq(x**3-x*y*y,x*(x+y)*(x-y)),
        eq(27*x*x+18*x+3,3*(3*x+1)**2),
    )
    yield "h06", (
        eq(4*b*b*c*c-(b*b+c*c)**2,-(b+c)**2*(b-c)**2),
        eq(16*m**4-72*m*m+81,(2*m+3)**2*(2*m-3)**2),
        eq(-(a+1)**2-2*(a*a-1)-(a-1)**2,-4*a*a),
    )
    yield "h07", sp.factor(x**4-1) == (x-1)*(x+1)*(x*x+1)
    yield "h08", (
        eq(a**3-10*a*a+25*a,a*(a-5)**2),
        eq(x*x+2*x+1-y*y,(x+1+y)*(x+1-y)),
        eq(25*(m+n-3)**2-9*(3*m-2*n)**2,(14*m-n-15)*(-4*m+11*n-15)),
    )
    yield "h09", eq(a**4-2*a*a*b*b+b**4,(a+b)**2*(a-b)**2)
    yield "h10", (
        eq((x+a)*(x-a),x*x-a*a),
        eq(x*x-4*x+3,x*(x-4)+3),
        eq(x**3-8*x*x,x*x*(x-8)),
        not (1+y/x).is_polynomial(x,y),
    )
    yield "h11", (
        sp.solve(sp.Poly(x*x-a*x-1-(x-2)*(x+b),x).all_coeffs(),(a,b)) == {a:Q(3,2),b:Q(1,2)},
        sp.Poly((x+a)*(x+b),x).nth(0) == a*b,
    )
    def T(j):
        return 1+x+sum(x*(x+1)**i for i in range(1,j+1))
    yield "h12", (
        eq(T(0),x+1),
        all(eq(T(j),(x+1)*T(j-1)) and eq(T(j),(x+1)**(j+1)) for j in range(1,9)),
        eq((1+x)+x*(x+1),(1+x)**2),
        eq((x+1)**2*(x+1),(x+1)**3),
        2011+1 == 2012,
    )
    expr = Q(2,3)*a*(a-b-c)+b*(Q(2,3)*c-Q(2,3)*a+Q(2,3)*b)+c*(2*b+2*c-2*a)/3
    yield "h13", eq(expr,Q(2,3)*(b+c-a)**2) and eq(expr.subs(a,b+c+2),Q(8,3))
    yield "h14", (
        eq(4*a*a-9*b*b,(2*a+3*b)*(2*a-3*b)),
        eq((1+x)+x*(1+x),(1+x)**2),
        eq(x*x*y-4*x*y+4*y,y*(x-2)**2),
    )
    yield "h15", eq(a*a*(a*a-1)-a*a+1,(a*a-1)**2) and sp.solve((a*a-1)**2,a) == [-1,1]
    yield "h16", (
        eq(9*(a-b)**2+12*(a*a-b*b)+4*(a+b)**2,(5*a-b)**2),
        eq((4+x*x)*(2+x)*(2-x),16-x**4),
    )
    yield "w01", eq((a*a+b*b-1)**2-4*a*a*b*b,(a+b+1)*(a+b-1)*(a-b+1)*(a-b-1))
    yield "w02", eq(x*x*(y*y-1)+2*x*(y*y-1)+(y*y-1),(y+1)*(y-1)*(x+1)**2)
    yield "w03", eq((a*a+b*b+c*c)/2-b*c+c*a-a*b,(a-b+c)**2/2)
    yield "w04", eq(a**3-8*b**3,(a-2*b)*(a*a+2*a*b+4*b*b))
    yield "w05", eq(x**6-y**6,(x-y)*(x+y)*(x*x+x*y+y*y)*(x*x-x*y+y*y))
    yield "v01", eq(18*x*x-24*x*y+8*y*y,2*(3*x-2*y)**2)
    yield "v02", eq(p*(x-y)**2+(y-x)**3,(x-y)**2*(p-x+y))
    yield "e01", eq(x**4-81,(x*x+9)*(x+3)*(x-3))
    yield "e02", eq(a**4-b**4,(a*a+b*b)*(a+b)*(a-b))
    yield "e03", sp.factor(x**8-1) == (x-1)*(x+1)*(x*x+1)*(x**4+1)
    yield "c01", (
        all(eq((x-1)*sp.prod(x**(2**j)+1 for j in range(k)),x**(2**k)-1) for k in range(1,6)),
        eq(x*x-1-(x-1)**2,2*(x-1)),
        all((i-1)**2 < i*i-1 < i*i for i in range(2,31)),
    )


def verify(data):
    questions = {question["id"]: question for question in data["questions"]}
    cases = dict(checks())
    if len(questions) != len(data["questions"]) or questions.keys() != cases.keys() or questions.keys() != REVIEWED.keys():
        raise ValueError("第 10 讲题号与逐题验算表不一致")
    for qid, result in cases.items():
        if not all(result if isinstance(result, tuple) else (result,)):
            raise ValueError(f"第 10 讲 {qid} 验算失败")
        row = questions[qid]
        text = "\n".join(row[key] for key in ("stem", "answer", "level3_solution"))
        if sha256(text.encode()).hexdigest() != REVIEWED[qid]:
            raise ValueError(f"第 10 讲 {qid} 的题干、结论或解析与校对版本不同")
    assert eq(x**4-16,(x*x+4)*(x+2)*(x-2))
    print(f"第 10 讲：{len(cases)} 道题和拓展示例已独立核算。")


# 对读校验后的题干、答案和解析指纹。
REVIEWED = {'h01': 'dd0fd7c11a098452295f8ebae2796b4f41611ab418edcea7b264a70ecfdc6ff9',
 'h02': '4842619ac695e8a44d077d14acc6b796c872a35da859f55f586f2c59434e398b',
 'h03': '649b877224817b3f1bb5f4f8ccb09e771d7b8168f205dfef8bf00bc011007a94',
 'h04': 'b298d6cfd155c11a6252534d6ad0bae7de37f17268b9c01dbaf8ff77932cc618',
 'h05': 'dfbde71b27188302ca94ea02aea4c518ca558178291b9b4348df4f63c37e9f9a',
 'h06': '0b8ed6025c301a7b3f2e9a40fc871f16837c4efee875f1d07af0adae72d99ca7',
 'h07': '03e83538ac131e9bb7beeac3cbb1df9af19f34d0edf25dbc36259558661d8ddf',
 'h08': 'ad15e8a23316c444aa2a9057d2737d4f72d8d6e5519b4e0b8745c3ae41509a79',
 'h09': '8f5f603dbc648b870e1479df5e586f8e205c99baaa4af9e3cd734dacfacf1893',
 'h10': 'eaff25bb0e0f5413ce1f4de8df41d7a455620159ed983c13a8dae0775f99dabc',
 'h11': '46ed9108d2c83916f346da5a3991c2f9ad7862704084daf475cd66f60abaad94',
 'h12': 'a33f1ef83516e3be5772d329f695921bb6aa016d41491360e57b6191d7ebc5ff',
 'h13': '9b146cbf681be8f3982e09cfdd9b6e970d16d11c6c5507d50dc73c060623031c',
 'h14': '4f1b0c84e4bc81c909cc279e73c4a74741152aa6b14247c171e2c67c65a60a40',
 'h15': '4602f67580b2dfc768155546346fd7e052a544713263a53e5cc2158692921705',
 'h16': 'adc67ed0bdeee85ebbc94cae33418548daa78707c6aa7efab313c1bfa560ccd7',
 'w01': 'e1d88fdb0c74a554aa4a5d8e117f6ce0819c22472a2ff77bc399f15c7b32be9c',
 'w02': 'dbc755e362100bac490e3df33a75e1b65b25680d596c131f3cee15f40b11cf07',
 'w03': 'b90e9c821ecb4d1d5aabe37281a6337aac3e10b2eee02bc67fd5013c4cd8846c',
 'w04': '587852c03ee88b405d466a83740863f8aef9c67c760fcf55a4dbdc8e7ed3e9c9',
 'w05': '01a7e4d4515f704746fa479f64d3c3ded80cde87231d0457b75592cfd0fcf71b',
 'v01': '7845e9cdc20ead6e77054ab8e21e59e18ada1cbcd25ab990c3256b692719d0e1',
 'v02': 'e8e486dea900ac98ecf7f52206af6adc6d1c14a86f6aa8ca48b073e8ab5788ea',
 'e01': '69ad7e3e11e91a4b7bb1101d73a06f687c8f2532b8d85f1f8a2fe63b0e0db518',
 'e02': 'd5f8a8f809da4c61da93fbf2aecb07c52dc270feba89f3e3da250e1604d0c1d1',
 'e03': '3d982f958d3f3bf14c987cca1424e742fbffdeee3fe2725e26893853de5065c2',
 'c01': '8e7842795330dac20f980fac9304c3a2ba8cef9bd1446b46d3cdaca4feebcf48'}
