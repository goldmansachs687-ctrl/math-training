"""第 6 期上册第 5 讲的独立符号、数值与分类复算。"""

import sympy as sp


R = sp.Rational
pi = sp.pi
sin, cos, tan, cot = sp.sin, sp.cos, sp.tan, sp.cot
x, u, p = sp.symbols("x u p", real=True)


def degree(number):
    return number * pi / 180


def equal(actual, expected, label):
    difference = sp.sympify(actual) - sp.sympify(expected)
    if difference.free_symbols:
        okay = sp.simplify(sp.trigsimp(difference)) == 0
    else:
        okay = abs(complex(difference.evalf(40))) < 1e-26
    if not okay:
        raise ValueError(f"{label} 独立复算不符：{actual}，预期 {expected}")


def verify_lec05(data):
    answers = {question["id"]: question["answer"] for question in data["questions"]}
    publication = {
        "h01": "51^", "h02": "1560", "h03": r"3-\sqrt6", "h04": "20^", "h05": r"\sqrt7",
        "h06": r"-\frac34", "h07": r"\frac32", "h08": "-1", "h09": "60^", "h10": r"\frac75",
        "h11": "1/2", "h12": "4", "h13": "125", "h14": "45^", "h15": r"[-\sqrt2,0)",
        "h16": r"\frac\pi3", "h17": r"\cos\beta\ne0", "h18": r"\frac{5\pi}{12}",
        "w01": r"-5\pi/3", "w02": r"\sqrt5/5", "w03": r"\sin A<\tan A", "w04": r"5\sqrt6",
        "w05": r"\frac{89}{2}", "w06": r"\sin\alpha+\cos\alpha", "w07": r"-\frac34",
        "w08": "1", "w09": r"\sqrt3+2", "w10": "错", "w11": r"\frac{12}{13}", "w12": "6",
        "w13": "13", "w14": r"\frac{12}{13}", "w15": r"(x-\sqrt2)^2", "w16": r"-\frac{\sqrt7}{2}",
        "w17": r"\sqrt5", "w18": r"-\frac45", "v01": "335", "v02": "2", "v03": "9/10",
        "e11": "第三、第四象限", "e12": r"-17\pi/6", "e13": r"13\pi/4", "e21": "7/25",
        "e22": "31/2", "e23": "8", "e31": "11/50", "e32": "3/5", "e33": "49", "c01": r"23\pi/12",
        "c02": "8 根",
    }
    assert set(answers) == set(publication)
    for label, text in publication.items():
        assert text in answers[label], f"{label} 刊出答案未匹配独立结论"

    s, c = sin(x), cos(x)
    s30, c30, s45, c45, s60, c60 = (fn(degree(n)) for n in (30, 45, 60) for fn in (sin, cos))
    values = {
        "h01.1": ((-1028*60-32) % (360*60), 51*60+28),
        "h02.1": ((2*pi/3)/degree(1), 120),
        "h02.2": (degree(-315), -7*pi/4),
        "h02.3": (R(1,2)*260, 130),
        "h02.4": (6*260, 1560),
        "h03.1": (2*c30**2-2*s60*c45, (3-sp.sqrt(6))/2),
        "h03.2": (c45**2-1/c60+1/sin(pi/2)+c30**2+s45**2, R(3,4)),
        "h03.3": (cot(pi/6)+tan(pi/4)+cos(pi/2)+2*s60, 1+2*sp.sqrt(3)),
        "h03.4": (sin(degree(62))**2+tan(degree(54))*tan(pi/4)*tan(degree(36))+sin(degree(28))**2, 2),
        "h03.5": (3*tan(pi/6)+cot(pi/4)+c30+2*s60-2*tan(pi/4), 5*sp.sqrt(3)/2-1),
        "h04.1": (sin(degree(60)/2), R(1,2)),
        "h04.2": (2*cos(degree(20+10)), sp.sqrt(3)),
        "h05.1": (2-(sp.sqrt(2)/2)**2, (sp.sqrt(6)/2)**2),
        "h05.2": (3**2-2, 7),
        "h05.3": (3/(1+sp.Integer(3)**2), R(3,10)),
        "h05.4": (sp.sqrt(R(7,16)*(1-R(7,16))), 3*sp.sqrt(7)/16),
        "h06.1": (sin(degree(390)), R(1,2)),
        "h06.2": (cos(degree(225)), -sp.sqrt(2)/2),
        "h06.3": (sin(25*pi/6), R(1,2)),
        "h06.4": (sin(-17*pi/3), sp.sqrt(3)/2),
        "h06.5": (sin(4*pi/3)*cos(25*pi/6)*tan(5*pi/4), -R(3,4)),
        "h06.6": (sin(degree(1992)), -tan(-14*pi/15)/sp.sqrt(1+tan(-14*pi/15)**2)),
        "h07.1": (sin(degree(420))-cos(degree(750))+tan(degree(-315))+sin(degree(540)), 1),
        "h07.2": (cos(-11*pi/3)+2*sin(19*pi/3)-3*tan(13*pi/6)+cot(17*pi/4), R(3,2)),
        "h07.3": (2*(1-u**3-(1-u)**3),3*(1-u*u-(1-u)**2)),
        "h09": (2*sin(pi/3)**2-5*cos(pi/3)+1, 0),
        "h10.1": ((R(2)-1)/(R(2)+1), R(1,3)),
        "h10.2": ((2*2**2-R(2)+1)/(2**2+1), R(7,5)),
        "h11": (p+2/p-2-R(25,4), (1-4*p)*(8-p)/(4*p)),
        "h12": ((-2*s/c)*(-2*c/s), 4),
        "h13.1": (8/R(2,5)**2+27/R(3,5)**2, 125),
        "h13.2": (4/u+9/(1-u)-25, (2-5*u)**2/(u*(1-u))),
        "h14.1": (2*sin(pi/4), sp.sqrt(2)),
        "h14.2": (-sin(pi/4)**2, -R(1,2)),
        "h15": (s**3+c**3, (s+c)*(1-s*c)),
        "h16.1": (sin(pi/6)**8+cos(pi/6)**8, R(41,128)),
        "h16.2": (sin(pi/3)**8+cos(pi/3)**8, R(41,128)),
        "h17": (tan(pi-x)+tan(x), 0),
        "h18.1": (16*cos(pi/12)**2-4*cot(pi/12), 0),
        "h18.2": (16*cos(5*pi/12)**2-4*cot(5*pi/12), 0),
        "w02.1": (sp.sqrt(3*3+4*4), 5),
        "w02.2": (sp.sqrt(1-R(3,5)**2), R(4,5)),
        "w02.3": (1/sp.sqrt(1+2**2), sp.sqrt(5)/5),
        "w02.4": (cos(pi/2-degree(40)), sin(degree(40))),
        "w02.5": (6*cos(degree(46-16)),3*sp.sqrt(3)),
        "w04.1": (2*s30/(4*c60-1)+1/(s45*c30)-sp.sqrt(3)*c45/2+tan(pi/12)*tan(5*pi/12),2+5*sp.sqrt(6)/12),
        "w04.2": (2*s30-3*tan(pi/4)*cot(pi/4)+4*c60, 0),
        "w05.1": (sum(sin(degree(n))**2 for n in range(1,90)), R(89,2)),
        "w05.3": (sp.sqrt(tan(degree(50))**2+cot(degree(50))**2+2),tan(degree(50))+cot(degree(50))),
        "w06.1": ((s+c)/(1-(s/c)**2)+s*s/(s-c),s+c),
        "w06.2": (s*s*(s/c)+c*c*(c/s)+2*s*c-c/s,s/c),
        "w08": ((cos(pi-x)*cot(3*pi/2+x)*cot(-pi-x))/(sin(-3*pi/2+x)*cot(pi+x)*tan(-pi-x)),1),
        "w09": (-sp.sqrt(3)/3-(1-R(1,3)),-(sp.sqrt(3)+2)/3),
        "w10.3": (cos(degree(75))**2+cos(degree(15))**2,1),
        "w10.5": (tan(degree(12))*tan(degree(78)),1),
        "w11": (sp.sqrt(5**2+12**2),13),
        "w12.1": (sp.prod(tan(degree(n))*tan(degree(90-n)) for n in range(1,45)).evalf(40),1),
        "w12.3": (sp.sqrt(tan(degree(40))**2+cot(degree(40))**2-2),cot(degree(40))-tan(degree(40))),
        "w13": (3*(1+2*p)**2+6*(1-2*p)+4*(1-3*p*p),13),
        "w14": (R(12,13)*R(5,13),R(60,169)),
        "w15": ((x-sp.sqrt(2))**2,x*x-2*sp.sqrt(2)*x+2),
        "w17.1": (-(-sp.sqrt(1-R(2,3)**2))/R(2,3),sp.sqrt(5)/2),
        "w17.2": (sp.sqrt(1-2*sin(pi+2)*cos(pi+2)),sin(2)-cos(2)),
        "w18": (-sp.sqrt(1-R(3,5)**2),-R(4,5)),
        "v01.1": (degree(-745),-149*pi/36), "v01.2": (-745%360,335),
        "v02": (sin(degree(510))+cos(degree(-420))+tan(degree(225)),2),
        "v03.1": (R(9,1+9),R(9,10)), "v03.2": (R(3,1+9),R(3,10)),
        "e21": (sp.sqrt(7**2+24**2),25),
        "e22": (sum(sin(degree(n))**2 for n in range(0,91,3)), R(31,2)),
        "e23": (tan(pi/12)+cot(pi/12)+tan(5*pi/12)+cot(5*pi/12),8),
        "e31.1": ((R(6,5)**2-1)/2,R(11,50)),
        "e31.2": (sp.sqrt(2-R(6,5)**2),sp.sqrt(14)/5),
        "e32": ((2/sp.sqrt(5))**2-(-1/sp.sqrt(5))**2,R(3,5)),
        "e33": (9/u+16/(1-u)-49,(3-7*u)**2/(u*(1-u))),
        "c02": (1/u+4/(1-u)-9,(1-3*u)**2/(u*(1-u))),
    }
    for label, (actual, expected) in values.items():
        equal(actual, expected, label)

    assert {(2*a)%360 for a in (200,225,250)} == {40,90,140}
    assert {(R(a,2))%360 for a in (200,560)} == {100,280}
    assert {(2*a)%360 for a in (110,135,160)} == {220,270,320}
    assert {(R(a,2))%360 for a in (110,470)} == {55,235}
    assert [n for n in range(-18,6) if (n-7)%12==0 and -18<n<6] == [-17,-5]
    assert [n for n in range(16) if n%8 in (5,) and cos(n*pi/2)==0] == [5,13]
    assert [n for n in range(-12,12) if n%12==2] == [-10,2]
    assert sp.solve(2*(1-u*u)-5*u+1,u) == [-3,R(1,2)]
    assert {v for v in sp.solve(u*(1-u)-R(63,256),u) if 0<v<R(1,2)} == {R(7,16)}
    assert {v for v in sp.solve(1-4*p+2*p*p-R(41,128),p) if 0<v<=R(1,4)} == {R(3,16)}
    assert sin(degree(53))>cos(degree(53)) and sin(degree(30))<tan(degree(30))
    assert not sin(pi/4)>1 and cos(degree(29))<sin(degree(63)) and tan(pi/3)>1
    for n in range(-3,4):
        numerator = sin(n*pi-x)*cos(n*pi+x)
        denominator = sin((n+1)*pi+x)*cos((n+1)*pi-x)
        equal(numerator,-denominator,"h08/h07.4 半周相对符号")
    for A,B in ((1,-1),(-1,1),(sp.sqrt(7)/2,R(1,2)),(-sp.sqrt(7)/2,R(1,2))):
        sv, cv = (A+B)/2,(A-B)/2
        equal(sv**2+cv**2,1,"w16 单位圆")
        equal(sv**2-cv**2-sv,-B**2,"w16 两类候选")
    assert [n for n in range(24) if 4*sin(n*pi/6)**2==1 and sin(n*pi/12)+cos(n*pi/12)>0] == [1,5,7,23]
    for parameter, expected in ((8,0),(9,1),(10,2),(35,2)):
        candidates = sp.solve(parameter*u*u+(3-parameter)*u+1,u)
        assert sum(bool(0<z<1) for z in candidates) == expected
    print(f"第 6 期上册第 5 讲：{len(answers)} 题，三角值、角域、定义域与根数分支通过独立复算。")
