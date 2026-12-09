"""第 2 期第 1 讲。根据独立抄录的多项式，计算有理系数域内的分解。"""

import re
from hashlib import sha256

import sympy as sp


a, b, c, d, x, y, z, m, n = sp.symbols("a b c d x y z m n")
t, u, v = sp.symbols("t u v")
Q = sp.Rational
SYMBOLS = {s.name: s for s in (a, b, c, d, x, y, z, m, n, t, u, v)}

# 手工对照题图录入算式，顺序与原书小问一致。壳记号 t、u 只用于两条
# 含字母指数的题目，替回后另验幂的符号和整数边界。
POLYNOMIALS = {
    "h01": ["x*y-x-y+1", "5*x^3-15*x^2-x+3", "x*(x-1)-y*(y-1)", "a*x^3+x+a+1", "x^2-4*x*y+4*y^2-1"],
    "h02": ["x*(x+1)+y*(y-1)-2*x*y", "x^2+a*x^2+x+a*x-1-a",
            "4*a^2-b^2+c^2-9*d^2+4*a*c+6*b*d", "x^3+x^2+x-y^3-y^2-y"],
    "h03": ["x^3-9*x+8", "x^4+x^3+4*x^2+3*x+3", "x^3+6*x^2+11*x+6"],
    "h04": ["x^4-3*x^2+1", "x^4-7*x^2*y^2+81*y^4", "x^4+4", "x^2-y^2+2*x+6*y-8",
            "x^3+x^2-2", "a^4+2*a^3*b+3*a^2*b^2+2*a*b^3+b^4"],
    "h05": ["x^4-2*(a^2+b^2)*x^2+(a^2-b^2)^2", "-a^4-b^4-c^4+2*a^2*b^2+2*b^2*c^2+2*c^2*a^2"],
    "h06": ["x^2+5*x+6", "x^2-6*x+8", "x^2-x-6", "-x^2-2*x+8", "x^2-20*x*y+64*y^2"],
    "h07": ["3*a^2-7*a-6", "5*x^2+12*x-9", "-6*x^2-11*x+7", "32-12*x-27*x^2"],
    "h08": ["x^4+7*x^2-30", "(x+y)^2-4*(x+y)-12", "(x^2+4*x+8)^2+3*x*(x^2+4*x+8)+2*x^2"],
    "h09": ["a*b*c*x^2+(a^2*b^2+c^2)*x+a*b*c"],
    "h10": ["x*(x-1)*(x-2)-6", "32*a*c^2+15*c*x^2-48*a*x^2-10*c^3",
            "(x^2+1)^2+x*(x-2)*(x^2+x+1)-x^2", "t^2+t-u^2/9+1/4",
            "(a^2+9*b^2-1)^2-36*a^2*b^2", "x^4+2*x^3+2*x^2+2*x+1",
            "(a+b)^3+(b+c)^3+(c+a)^3+a^3+b^3+c^3", " + ".join(f"x^{k}" for k in range(16))],
    "h11": ["x^4+2*x^3-9*x^2-2*x+8"],
    "h12": ["x^3*(a+1)-x*y*(x-y)*(a-b)+y^3*(b+1)"],
    "h13": ["(x+1)^4+(x^2-1)^2+(x-1)^4"],
    "h14": ["x^4-x^2*(a^2+1)+a^2", "(a-b)*x^2+2*a*x+a+b", "x^2+(a+b+c)*x+(a+b)*c"],
    "w04": ["6*x^2*y^2-4*x^2*y+8*x*y^2+2*x*y"],
    "w06": ["(a-b)*(x-y)-(b-a)*(x+y)"],
    "w09": ["(3*a-b/2)^2-(3*a+b/2)^2", "(x^2+4)^2-16*x^2"],
    "w10": ["x^6-1"],
    "w11": ["7*x^2-3*y+x*y-21*x", "2*(x^2-3*a*b)+x*(4*a-3*b)",
            "(a+b)^2+(a+c)^2-(c+d)^2-(b+d)^2", "-2*x+y^2-x^2-1"],
    "w12": ["x^3+y^3+x^2+2*x*y+y^2", "a*x^2-b*x^2+b*x-a*x+a-b",
            "x^2+y^2-z^2-2*x*y-2*z-1", "(a+2*b)^2-2*a-4*b+1"],
    "w13": ["x^3+3*x^2-4", "a^3-4*a+3", "a^3+3*a^2+3*a+b^3+3*b^2+3*b+2"],
    "w14": ["x^8+x^4+1", "x^4-23*x^2+1", "(1+y)^2-2*x^2*(1+y^2)+x^4*(1-y)^2"],
    "w15": ["x^2-5*x+6", "-x^2+x*y+2*y^2", "3*x^2-8*x-3", "-12*x^2-28*x+5",
            "x^2+144*y^2-25*x*y", "6*x^2-7*x*y+2*y^2"],
    "w16": ["5+7*(a+1)-6*(a+1)^2", "(a-2*b)^2-8*(a-2*b)+12",
            "12*(x+y)^2+11*(x+y)*(x-y)+2*(x-y)^2"],
    "w17": ["a*c^2+b*d^2-a*d^2-b*c^2"],
    "w18": ["1+(b-a^2)*x^2-a*b*x^3"],
    "w19": ["a*(1-b)^2-1+2*b-b^2"],
    "w20": ["-x-12+x^2", "4*x*y-3*y^2-x^2", "12*x^2-11*x-15"],
    "v01": ["x*y-4*x-3*y+12"],
    "v02": ["x^4+64"],
    "v03": ["6*x^2-11*x-10"],
    "e11": ["x*(x+1)-y*(y+1)"],
    "e12": ["(a+x)^2-(b+x)^2+(a+y)^2-(b+y)^2"],
    "e13": ["a*x^3+b*x^3-a*x-b*x"],
    "e21": ["x^4+1+x^2"],
    "e22": ["x^4+324"],
    "e23": ["(a^2+b^2+c^2)^2-4*a^2*b^2"],
    "e31": ["6*x^2+x-2"],
    "e32": ["6*(x+1)^2-17*(x+1)+12"],
    "e33": ["6*(x+y)^2-11*(x+y)*(x-y)+3*(x-y)^2"],
}


def expression(source):
    return sp.sympify(source, locals=SYMBOLS)


def factor_parts(source, replacements=None):
    """把输入化为多项式，精确分解并用回乘核对，并在必要时替回整块幂。"""
    original = expression(source)
    coefficient, factors = sp.factor_list(original)
    product = coefficient * sp.prod(factor**power for factor, power in factors)
    assert sp.expand(product - original) == 0, source
    assert all(sp.Poly(factor).is_irreducible for factor, _ in factors), source
    if replacements:
        product = product.subs(replacements, simultaneous=True)
    return product


def format_factor(product):
    return "$" + sp.latex(product, fold_short_frac=False) + "$"


def expected_factor_parts(key):
    result = []
    for idx, formula in enumerate(POLYNOMIALS[key]):
        replacements = {t: x**n, u: y**(2*m)} if key == "h10" and idx == 3 else None
        result.append(format_factor(factor_parts(formula, replacements)))
    return result


def verify_other(questions):
    w01 = [(a+3)*(a-3), x*(x+1)-5, x*(x+1/x), (x+2)**2]
    assert [sp.cancel(form) for form in w01] == [a**2-9, x**2+x-5, x**2+1, x**2+4*x+4]
    assert w01[2].has(1/x)
    assert questions["w01"]["answer"] == "D。"
    options = [y**2-2*x*y-3*x**2, (y+1)**2-(y-1)**2, (y+1)**2-(y**2-1), (y+1)**2+2*(y+1)+1]
    assert [sp.expand(form.subs(y, -1)) == 0 for form in options] == [False, False, True, False]
    assert questions["w02"]["answer"] == "C。"
    polys = [6*x**3*y**2-3*x**2*y**2+12*x**2*y**3, -2*a**2*b**3*c-6*a*b**2*c**2-4*a**3*b**2*c**2]
    gcds = [sp.gcd_list(sp.Add.make_args(poly)) for poly in polys]
    assert gcds == [3*x**2*y**2, 2*a*b**2*c]
    assert questions["w03"]["answer"] == "（1）$3x^2y^2$。\n（2）$-2ab^2c$。"
    blanks = sp.div(m*(x-2*y)-n*(2*y-x), x-2*y, x)
    assert blanks == (m+n, 0)
    assert questions["w05"]["answer"] == "$m+n$。"
    staged = sp.Symbol("p", positive=True, integer=True)
    assert (-1)**(2*staged) == 1
    formula = 15*a*(a-b)**(2*n+1)-10*a*b*(b-a)**(2*n)
    found = 5*a*(a-b)**(2*n)*(3*a-5*b)
    for exponent in (1, 2, 3, 8):
        assert sp.expand((formula-found).subs(n, exponent)) == 0
    # 2n 为偶数，先用独立底数检验提取后的普通多项式，再核验最小指数 n=2。
    assert sp.expand(15*a*(a-b)-10*a*b-5*a*(3*a-5*b)) == 0
    assert ((2*(staged+1)+1)-((staged+1)+2)).is_positive
    remainder = 4*a**(2*n+1)*b**m-6*a**(n+2)*b**(m-1)
    claim = 2*a**(n+2)*b**(m-1)*(2*a**(n-1)*b-3)
    assert sp.powsimp(sp.expand(claim), force=True) == remainder
    assert sp.expand((remainder-claim).subs({n:2,m:2})) == 0
    assert questions["w07"]["answer"] == r"（1）$5a(a-b)^{2n}(3a-5b)$。" + "\n" + r"（2）$2a^{n+2}b^{m-1}(2a^{n-1}b-3)$。"
    dark, triangle = sp.symbols("dark triangle")
    equation = sp.Poly((a**2+4)*(a+2)*(a-triangle)-(a**4-dark),a)
    assert sp.solve(equation.all_coeffs(),(dark,triangle)) == {dark:16,triangle:2}
    assert questions["w08"]["answer"] == "C。■ 为 16，▲ 为 2。"
    assert sp.expand((n*n-2*n*m+2*m*m)*(n*n+2*n*m+2*m*m)-(n**4+4*m**4)) == 0
    assert sp.expand(n*n-2*n*m+2*m*m-((n-m)**2+m*m)) == 0
    for j in range(1, 8):
        for k in range(1, 8):
            assert sp.isprime(j**4+4*k**4) == ((j,k) == (1,1))
    assert questions["c01"]["answer"] == "只有 $(n,m)=(1,1)$，得到素数 $5$。"


def verify(data):
    questions = {item["id"]: item for item in data["questions"]}
    assert len(questions) == len(data["questions"])
    other_ids = {"w01", "w02", "w03", "w05", "w07", "w08", "c01"}
    assert set(questions) == POLYNOMIALS.keys() | other_ids
    # 计算依照独立录入的算式。若发布题干变动，须重新对读原图和算式。
    for key, question in questions.items():
        assert sha256(question["stem"].encode()).hexdigest() == REVIEWED_STEMS[key], key
    for key in POLYNOMIALS:
        answers = expected_factor_parts(key)
        assert re.findall(r"\$[^$]+\$", questions[key]["answer"]) == answers, key
        if len(answers) > 1:
            markers = [f"（{idx}）" for idx in range(1, len(answers)+1)]
            for field in ("stem", "answer", "level3_solution"):
                assert re.findall(r"（\d+）", questions[key][field]) == markers, (key, field)
    verify_other(questions)
    assert sp.expand((d-a)*(x+y+2*b)-((x+d)*(y+b)-(x+a)*(y+b)+(y+d)*(x+b)-(y+a)*(x+b))) == 0
    assert sp.expand((x*x+9-3*x)*(x*x+9+3*x)-(x**4+9*x*x+81)) == 0
    assert sp.expand((2*x-1)*(3*x+4)-(6*x*x+5*x-4)) == 0
    print(f"第 2 期第 1 讲：{len(questions)} 题及 3 个拓展示范验算通过。")


REVIEWED_STEMS = {
    "h01": "e07502d53b107899b86bfe8a405aa05caea8765d98a2e6fdf17200aed530bab3",
    "h02": "a36be3862ff89e6834a2795eb2f4db96661521f51ea1cea073fd273eab2e576b",
    "h03": "8f217e1169c2d22d028184211b57d00c155012c22c860a3a5eb5d85bdd91141b",
    "h04": "d47a4fb6c38aa09c7cc5e2455813ec78e6e9415d7038a624709d86ea89e0edd1",
    "h05": "d06cd6b77bc90fc4ed7e175dae942ae734be052c6c83166c010a21ff1a30e6db",
    "h06": "30d52dd17eb612a71aab89029e10ab06170595d022144d904902fd0935f2410c",
    "h07": "2cd0eee2d2d2ab6f78cf7e93a2f34e15450b6691d57ce4f478851051bfa66beb",
    "h08": "e71d94f4adf75998cce8ada639280a05dcd0dc1ef7f303504e8d65e1e92e943d",
    "h09": "3d0abb681197aa709f75c5b51c21c047aa2ba874c007cdad996bf3e3e4d76e93",
    "h10": "8fb1149bca6cb2092b2775cd06f0657e28979fa90cad2f603246b2652accb3df",
    "h11": "05d546b6025fee6f92027bbc96e801e7d94ae465b9d08781d12c6fb2042dd91d",
    "h12": "d2f944eb883acc3d600a4e5fa3f04dffb44cb144b7db51670fb27b195beb1bc7",
    "h13": "c0ad89bcdc0d4c2b4b9f47841773da97b9bb1bdef8a4741ab47d10ee0032ba75",
    "h14": "a2c692823a2ef7ab629323d96a99e332d6859d49985beec6ebf980053eacbffc",
    "w01": "440c675de997d86975e7dad441eb6f9c261b2fbd545048de9426464fd8ca561b",
    "w02": "7a10060f9ee9277614670b19bb96b809473cff9784860f83ac31e4ca2b6e37ec",
    "w03": "4fc5ec92fd5a2f2e44391d0a8265afd88157c22f15492c46d761a4343e1a367a",
    "w04": "6842c3598d2a7397eda26600c675fe82e45105473eb61d43857d59126423af3b",
    "w05": "185cc3e9244fbc6eafe47eb0a535d9f10b1464d9a87153960f9c7a5319c4e8d2",
    "w06": "f6f6b3ed457f780d30056cf950fa16fac759b789f1798f3841bcd7f6b65b11c4",
    "w07": "3895c7276645adf4a50a5b62bb5ec5680c464e307bb23c8b948e229a7df75e17",
    "w08": "d7b8faca4ad463cffa4f274237d856bc18051bc4e1fb2adcda93259edcc6867b",
    "w09": "155681595b1122e166f790ff328bd62e1fa4f21ed6115a9328d7bb8663d4647b",
    "w10": "fd608e741a9e3b8cc2a42c2542ea0651dda0620d35306b77e6866860c360fc3a",
    "w11": "7978d0f8b4101db7b37148ee04b57de85c3011d433b4b44f19fcc1dd62c22795",
    "w12": "3847f40d6bde6dd286370be2bb2c132b5fe28c97bab3959c1975678ffe9be20f",
    "w13": "d1034c3bbcf15a51337dc5764b822a4d86b03265079b4b8eb119a4948beb9561",
    "w14": "15ebfd752c37df26f7c732c61518d11c3dcdf6929cd1114d3e987eeaaee17642",
    "w15": "e6b6ae0518c020892beb5bd2e53f943445c70aa028570111745a185a885b2934",
    "w16": "d6ef08ac996e9d2b3320382b262c4bddb0ec37febfceb2b24e366dd44a9b8a10",
    "w17": "c1679fa412c28d8a14749c1988af2d69636925f8b3783cf82754ca6fd3c33faf",
    "w18": "d75731b6d9efbbfcd011e5bb18fac44d865ca2a01e096127cb2a96a6e15e12ee",
    "w19": "4d22429a3b0117393463f990e62bdd37d836a14eac99c707c4eb058abd0e396a",
    "w20": "95b159b1313f8433c74f1d8ddf961375970246ea14a97e9ef05ab1d74bf31ab5",
    "v01": "1f53c11f0b1df5d8532de813968fc95fa38856ad854fc902ff4fc108621fda40",
    "v02": "2cdd7e1e27a9c9328cb6cf02a400df51bad0f803e92a7800dfb7ad8c44fa705e",
    "v03": "c4854bc9632c6e72c416b33b8d914b59899696c6026da66823f6eb8b4e7bbb5d",
    "e11": "d44fec2b195b1c98d568d978016b97d2de4eb52aae820c98b8e2ff4512ea686d",
    "e12": "379c13d500d05987b1eb2d9ff4594042b33d006d5663efaf7c88c17ea7aecc82",
    "e13": "6607aaa24a0b3f2e4d36e2fcf4366c6ff7d7f2a3cd32700bf0fc64a1f718b005",
    "e21": "0ff218be231ac052946510e1477ff3e17a81c5b6e65308862c9f763fc4ae078c",
    "e22": "8c0603989c399a83bcaae9322faaf95a014792b26c5275985bc260c237024015",
    "e23": "d04331966ebaa8f735b4f35eea5c5803cc9dcb3f3c81d95cb32f962b09523b29",
    "e31": "002765fd953502dfb800928f2d39d98391188c6dc977a5a98781506057fc4f1f",
    "e32": "7234bac3354f16010831cc60ebaaa3c1c976f92686f639ffdf22fa291d0e3e7b",
    "e33": "f51db47d3170885488c5d3c2e870cf593387db4c00c79505032d67e770dc3433",
    "c01": "2111045cf99aa634d73fd28200da7a47662d1877dd6b8dbc1b49a43093057380",
}
