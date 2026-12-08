"""用有理数线性消元独立校验第 11 讲。"""
from hashlib import sha256

import sympy as sp

Q = sp.Rational
x, y, z, u, v, m, n, a, b, c, k = sp.symbols("x y z u v m n a b c k", real=True)
X = sp.symbols("x1:8")


def solves(equations, variables, expected):
    """对比独立消元与题解中的结果，每个变量严格按指定顺序比较。"""
    equations = equations if isinstance(equations, (tuple, list)) else (equations,)
    variables = variables if isinstance(variables, (tuple, list)) else (variables,)
    expected = expected if isinstance(expected, tuple) else (expected,)
    return sp.linsolve(equations, variables) == {expected}


def exact_zero(expression):
    return sp.factor(expression) == 0


def handout_checks():
    yield "h01", (
        solves(2*x/Q(".7")-(Q("1.2")-x)/Q(".3")-1,x,Q(21,26)),
        solves((Q(".4")*x+Q(".9"))/Q(".5")-(Q(".1")*x-Q(".5"))/Q(".2")-(Q(".03")+Q(".02")*x)/Q(".03"),x,9),
        solves(x/Q(".7")-(Q(".17")-Q(".2")*x)/Q(".03")-1,x,Q(14,17)),
    )
    yield "h02", (
        solves((((y/2-3)/2-3)/2-3)/2-1,y,58),
        solves((((x+2)/3+4)/5+6)/7/9+Q(8,9)-1,x,1),
    )
    yield "h03", (
        solves(sum((x-1)/Q(i) for i in range(2,6)),x,1),
        solves((2*x-3)/Q(11)+(3-2*x)/Q(19)+2*x/Q(13)-Q(3,13),x,Q(3,2)),
        solves((x-2010)/Q(97)+(x-1)/Q(2009)+(3-x)/Q(2007),x,2010),
        solves(sum((x-i)/Q(j) for i,j in zip(range(20,10,-2),range(3,12,2)))-5,x,23),
    )
    yield "h04", (
        solves([3*x+4*y-16,5*x-6*y-33],(x,y),(6,Q(-1,2))),
        solves([(3*x-2)/Q(4)+(2*y-1)/Q(5)-2,(3*x+2)/Q(4)-(3*y+1)/Q(5)],(x,y),(2,3)),
        solves([(2*x+3*y)/Q(4)+(2*x-3*y)/Q(3)-7,(2*x+3*y)/Q(3)+(2*x-3*y)/Q(2)-8],(x,y),(9,14)),
        9**4+4*9**2*14**2+5*14**4 == 262145,
    )
    yield "h05", (
        solves([23*x+17*y-63,17*x+23*y-57],(x,y),(2,1)),
        solves([2005*x-2006*y-2004,2004*x-2005*y-2003],(x,y),(2,1)),
        solves([323*x+457*y-1103,177*x+543*y-897],(x,y),(2,1)),
    )
    yield "h06", (
        solves([5*x+6*y-8*z-12,x+4*y-z+1,2*x+3*y-4*z-5],(x,y,z),(2,-1,-1)),
        solves([2*x+y+z-2,x+2*y+z-4,x+y+2*z-6],(x,y,z),(-1,1,3)),
        solves([y-2*x,z-3*x,u-4*x,9*x+7*y+3*z+2*u-200],(x,y,z,u),(5,10,15,20)),
    )
    yield "h07", (
        solves([X[i]+X[(i+1)%5]+X[(i+2)%5]-i-1 for i in range(5)],X[:5],(0,2,-1,1,3)),
        solves([sum(X[:5])+X[i]-6*2**i for i in range(5)],X[:5],(-25,-19,-7,17,65)),
        3*17+2*65 == 181,
    )
    yield "h08", (
        solves((1-Q(".5")*x)/Q(".3")-(Q(".2")*x-1)/Q(".3")-Q(".3")*x/Q(".02"),x,Q(5,13)),
        solves((Q(".1")*x-Q(".4"))/Q("1.2")-1-(Q(".2")*x+1)/Q(".3"),x,-8),
        solves((7*x-1)/Q(".024")-(1-2*x)/Q(".018")+(5*x+1)/Q(".012"),x,Q(1,59)),
    )
    yield "h09", (
        solves(1-(1-(1-(1-x)-x)-x)+x-2,x,1),
        solves((x-(x-(x-Q(2,3))/4)/3-Q(3,2))/2-x-Q(3,4),x,Q(-22,9)),
    )
    yield "h10", (
        solves(Q(1,3)-(3*x/Q(5)-7)/2-Q(1,2)+(7-3*x/Q(5))/3,x,Q(34,3)),
        solves(sum((x-i)/Q(j) for i,j in zip([2,3,2,5,1],[3,5,7,9,11]))-18,x,23),
    )
    yield "h11", (
        solves([3*(y-1)-4*(x-4),5*(x-1)-3*(y+5)],(x,y),(7,5)),
        solves([m/3-n/4+1,m/2+n/3-7],(m,n),(6,12)),
        solves([(x+y)/2-(x-y)/3-Q(7,6),(x-y)/2-(x+y)/3+Q(4,3)],(x,y),(Q(-1,2),Q(3,2))),
    )
    yield "h12", solves([2011*x+2013*y-4023,2013*x+2011*y-4025],(x,y),(Q(3,2),Q(1,2)))
    yield "h13", (
        solves([x+y-z-11,y+z-x-3,z+x-y-1],(x,y,z),(6,7,2)),
        solves([8*x+13*y+13*z-154,13*x+8*y+13*z-154,43*x+36*y+67*z-706],(x,y,z),(3,3,7)),
        solves([x/2-y/3,x/2-z/4,5*x+2*y-3*z-8],(x,y,z),(4,6,8)),
    )
    yield "h14", (
        solves([X[i]-X[(i+1)%5]+X[(i+2)%5]-i-1 for i in range(5)],X[:5],(0,6,7,3,-1)),
        6*7*3 == 126,
    )


def workbook_checks():
    yield "w01", (1+5+7==13, solves(y/2-7-2,y,18), solves(2*x-3*x-1,x,-1), solves(x+y-5,x,5-y))
    yield "w02", (solves(-x/3-Q(2,3),x,-2),solves(3*x-2-(2*x+2),x,4),
                  solves(2*x-3-3*x,x,-3),solves(3*x-5-7,x,4))
    equations = [3*x+2-(5*x-1), Q(-1,2)**2+Q(3,4)-1, None, y*y-1-2*y,
                 x+4-(4+x),1/x-2,x-4-(4-x),2*sp.Abs(x)-3,x*x+x-x*(x+2)-3,x-1/x-x]
    yield "w03", (
        [i for i,e in enumerate(equations,1) if e is not None and i != 2] == [1,4,5,6,7,8,9,10],
        [i for i,e in enumerate(equations,1) if e is not None and sp.sympify(e).is_polynomial(x,y)
         and sp.Poly(e,x,y).total_degree() == 1] == [1,7,9],
    )
    yield "w04", [j for j,e in enumerate((4*x-8,4*x+8,8*x-4,2*x-4),1) if e.subs(x,2)==0] == [1,4]
    yield "w05", solves(2-(m-1)/3-2,m,1) and solves(x-3-2-1,x,6)
    yield "w06", sp.solve(3-2*k-1,k) == [1]
    yield "w07", [i for i in sp.solve(m*m-4,m) if i-2 != 0] == [-2]
    yield "w08", (
        solves(x/2-7-5-x,x,-24),
        solves(3*(y-7)-2*(9-4*(2-y))-22,y,-9),
        solves((2*x+1)/4-(x-3)/3-5,x,Q(45,2)),
    )
    expressions = (2*x-3*y-5,x*y-3,None,3*x-y+2*z,x*x+y-6,x+3-7,
                   a+b,3*a+4*u-9,x*y-1,x+y+z-4,x*x+y-6-2*x)
    yield "w09", [i for i,e in enumerate(expressions,1) if e is not None and len(e.free_symbols)==2
                  and sp.Poly(e,*e.free_symbols).total_degree()==1] == [1,7,8]
    systems = ((x+5*y-2,x*y-7),(2*x+1/y-1,3*x-4*y),(3*x-5*y,x/4+y/3-Q(4,3)),
               (x-2*z-8,x+3*y-12),(x-1,x-5*y+1),(a-2,b-5))
    yield "w10", [i for i,system in enumerate(systems,1)
                  if len(set.union(*(e.free_symbols for e in system)))==2
                  and all(e.is_polynomial(*e.free_symbols) and sp.Poly(e,*e.free_symbols).total_degree()==1
                          for e in system)] == [3,5,6]

    original = sp.Matrix(2, 2, sp.symbols("a1 b1 a2 b2"))
    scale = sp.diag(Q(3, 5), Q(2, 5))
    transformed = original * scale
    yield "w11", (
        scale * sp.Matrix([5, 10]) == sp.Matrix([3, 4]),
        sp.expand(transformed.det() - Q(6, 25)*original.det()) == 0,
        solves([3*x/5-3,2*y/5-4],(x,y),(5,10)),
    )
    yield "w12", (
        solves((Q(".1")*x-Q(".02"))/Q(".002")-(Q(".1")*x+Q(".1"))/Q(".05")-Q(".3"),x,Q(41,160)),
        solves((x-4)/Q(".3")-(x+2)/Q(".5")-Q("1.7"),x,Q(571,40)),
        solves((x+3)/Q(".5")+((x+4)/3)/Q(".125")-5*x-19,x,-7),
    )
    yield "w13", (
        solves(3*(x+1)-(x-1)/3-2*(x-1)+(x+1)/2,x,-5),
        solves(sum((y+i)/Q(i+1) for i in range(1,2010))-2009,y,1),
        solves((x-a-b)/c+(x-b-c)/a+(x-c-a)/b-3,x,a+b+c),
        solves((x+667)/Q(2007)-(x+1338)/Q(2010)+(669+x)/Q(2013),x,2),
    )
    coeff1 = sum(Q(1,i*(i+1)) for i in range(1,2009))
    coeff2 = sum(Q(2,i*(i+1)) for i in range(1,2010))
    yield "w14", solves(coeff1*x-2008,x,2009) and solves(coeff2*x-2009,x,1005)
    yield "w15", (
        solves([7*x/9-3*y/2+Q(37,9),Q("3.6")*x-Q("2.3")*y+Q("5.1")],(x,y),(Q(1,2),3)),
        solves([u+2*v/3-1,u/2+v],(u,v),(Q(3,2),Q(-3,4))),
        all(ex.subs({x:Q(5,3),y:Q(-1,6)}) == 0
            for ex in [1/(x-1)+2/(6*y-3)-1,1/(2*x-2)+1/(2*y-1)]),
        solves([3*x+5*(x+y)-36,3*y+4*(x+y)-36],(x,y),(2,4)),
        solves([107*x+40*y-147,170*x+271*y-441],(x,y),(1,1)),
    )
    yield "w16", (
        solves([2*u-v-3,3*u+2*v-8],(u,v),(2,1)),
        solves([u+y-3,2*y+u-4],(u,y),(2,1)),
        [(i,j) for i in range(-3,4) for j in range(-3,4) if 2*abs(i)-abs(j)==3 and 3*abs(i)+2*abs(j)==8]
        == [(-2,-1),(-2,1),(2,-1),(2,1)],
        [(i,j) for i in range(-3,4) for j in range(-3,4) if abs(i)+j==3 and 2*j+abs(i)==4]
        == [(-2,1),(2,1)],
    )
    w17_solution, = sp.linsolve([x/Q(91)+y/Q(243)-1,x/Q(189)+y/Q(341)-1],(x,y))
    yield "w17", sum(w17_solution) == 432
    j1,j2,j3,j4,j5,j6,j7 = X
    yield "w18", (
        solves([2*x-3*y,4*y-5*z,x+y+z-66],(x,y,z),(30,20,16)),
        solves([j1+j4+j6+j7-39,j2+j4+j5+j7-49,j3+j5+j6+j7-41,
                j4+j7-13,j5+j7-14,j6+j7-9,sum(X)-9],X,(-67,-62,-66,97,98,93,-84)),
    )


def supplementary_checks():
    yield "v01", solves((3*(2*x-1)+5)/4-8,x,5)
    yield "v02", solves([7*x+4*y-17,7*x-2*y-5],(x,y),(Q(9,7),2))
    pair, = sp.linsolve((3*x+y-11,x+3*y-13),(x,y))
    yield "e01", sum(pair) == 6
    yield "e02", solves([2*x+y+z-11,x+2*y+z-12,x+y+2*z-13],(x,y,z),(2,3,4))
    j = sp.symbols("j")
    solution, = sp.linsolve([a+b+c+j+2*t-i for t,i in zip((a,b,c,j),(10,12,16,22))],(a,b,c,j))
    yield "e03", solution[0]+3*solution[-1] == 18

    matrix = k*sp.eye(3)+sp.ones(3)
    yield "c01", (
        exact_zero(matrix.det()-k*k*(k+3)),
        matrix.subs(k,0).columnspace() == [sp.Matrix([1,1,1])],
        matrix.subs(k,-3).rank() == 2,
        (sp.ones(1,3)*matrix.subs(k,-3)).is_zero_matrix,
    )


def verify(data):
    questions = {question["id"]: question for question in data["questions"]}
    cases = dict((*handout_checks(),*workbook_checks(),*supplementary_checks()))
    if len(questions) != len(data["questions"]) or questions.keys() != cases.keys() or questions.keys() != REVIEWED.keys():
        raise ValueError("第 11 讲题号与逐题验算表不一致")
    for qid, result in cases.items():
        if not all(result if isinstance(result, tuple) else (result,)):
            raise ValueError(f"第 11 讲 {qid} 验算失败")
        row = questions[qid]
        text = "\n".join(row[key] for key in ("stem", "answer", "level3_solution"))
        if sha256(text.encode()).hexdigest() != REVIEWED[qid]:
            raise ValueError(f"第 11 讲 {qid} 的题干、结论或解析与校对版本不同")
    assert solves([2*x+y-8,x+2*y-7],(x,y),(3,2))
    print(f"第 11 讲：{len(cases)} 道题和拓展示例已独立核算。")


# 对读校验后的题干、答案和解析指纹。
REVIEWED = {'h01': 'a31385cbbdc53f7e8f39368bb01ebdb31894f25de6d9cd7122344e305a9ef71e',
 'h02': '77b8c030ff9deaff045346fa8b3666e51e04cbcefe0a7f74c43f88957d4e9ba2',
 'h03': '0f097e362531691292057b38dbe4272ac158103b9ecc873e3ef977973e933fa8',
 'h04': '7adc8c943267000b9d45cb4e86da25f0a781e5ff9313a17c00e7c44d2694cf2b',
 'h05': '1507f768972d14161e76eeeebbb38c11a0bbdc2614166afe91a47da5f023dea3',
 'h06': '27700f65d49a5705d1c4aea3d78a9a08bdb59301df959892bfaa2de94f2e6761',
 'h07': '53972d0eba926622e40e698344f94febdecd7f879cbd0dc638d18f5cb8ee2f00',
 'h08': '4e154bb38c0cb8f7f83e072d707c5188f6917a95ab10b4e38b2e6fb0efce34cd',
 'h09': 'bc1c77caf6c279deae21e58960dad188b9c15b96b59bad646e91e6239862c3b1',
 'h10': 'c4fc752c77ccc2da283d85c28242d6a64077495b8d409fd775e405b6d1c5edb1',
 'h11': '80e23a32325222c785c969a6a995254579bf6607074b5a4a6f2823de7ca51459',
 'h12': '2ac1dde358e33b4a2b47df5a85bc8937880c3132cd3927df326069274076cf31',
 'h13': 'e66375d45088b02a61259d7dea4ce6643053c1a74a06b5a58a8ed8536bdaf843',
 'h14': 'bbeb9b7c3ee3ec7336e7417820856191219a4fae833037f4a6a0b37ab90ab631',
 'w01': 'a500456c7f167bebdcc9edf51f688cba600d017247de0f10904e7ff19448d513',
 'w02': '96796d58c7722ee064ff42910131756c94de0ed5a36215ff3051f7bfad18f458',
 'w03': 'f0ea4884c46f4b2dd8d15d472879a117d7df4dfb37e1844ba2879261cce9589d',
 'w04': '218f27a3d104940a6c7dacef99482c3cf9ca974ddc5d0ea795b195f503f357ef',
 'w05': 'c3d80f11f571c1300d3204a770d4d24dc834ba7ba01f54c67ab852c09978b079',
 'w06': '077caf11a88002a0cd78fc5353502de3ad39df22ed7135b33d850125bcedc86f',
 'w07': '284edd3dc267d1e7c2d03c3777eff55e39be0221ccd7725077b3b8f18a691d64',
 'w08': 'a47c3625764716ad559991e58bdb410616bee569d57fd3815cf5b2b548da187a',
 'w09': '8840c6bc65d13768320d8a288ad8988aa5ed50af1f3f6eea28a8c1fae33d2f8d',
 'w10': 'fc6b40b8e9c7f485ad4ded4ea7b97456ec086991500a7282dabbc40373ed8ca5',
 'w11': 'd55bb2914e97127d2286a0a08dcf8c81df2fc874860d8882d8cdc9ed47778a1a',
 'w12': '0cd4411ee3243d76081519b29b727aa18349397ef1ce904ef9f440b63d0933e2',
 'w13': '5cb8c20533566b11ce85a25193d820a019eba743d4119bc4a63ae5d2a595ea44',
 'w14': '999f0437b86d3f1e094caccdee66e33ce7805e3fbc3d7707f3786159ff1cef43',
 'w15': '63caf5567f37c534215ec0a10509c75f5bf3ed7503ddf880940e222758cfa9c3',
 'w16': '0c6a1ed0402e24e167c519a5abe2dd796eec1d130996bf45cb4cfb36300edbd5',
 'w17': '446c18d7c86029ab532f74fe75605375883a83139ad6a19578b5d6d84dc92934',
 'w18': 'ebe251b43045353a3eee5f32b70265269bf63e787394ad48f0343a928463221d',
 'v01': '9f31f419c4de78b5874fabc646c7f80110cf81f428f57b1fd5bd74f8ddeaf22c',
 'v02': 'f78195a27c72555b6f73fc0fe8993d57e3d19b3f72e6b4c19276c658dd35f5dd',
 'e01': '50ead14c4acc9d1e2ef93834e3a92674297cfe7258a047e15b440d747b589833',
 'e02': '56ebbb44e3f11b3ac4c5ebfd341ebc8b09f072b8fecba6ae0f3d222410781683',
 'e03': '7987961797aa9a33b2af3967e4547c8c720a4022dd64637e99987971bb60604d',
 'c01': 'bd9d7f4710d6479584608d35d2494d8f2e1c976529b41906dd8bd99cc779d037'}
