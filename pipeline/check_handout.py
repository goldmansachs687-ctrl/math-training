"""用精确算式和定义域内的符号恒等式校对每道讲义原题的全部小问。"""
from hashlib import sha256
import sympy as sp

Q = sp.Rational
I = sp.Integer
k, n = sp.symbols("k n", positive=True, integer=True)
u, v, w = sp.symbols("u v w", positive=True)


def increasing(*values):
    """相邻各差在参数允许范围内恒正。无法证明也使检查失败。"""
    for left, right in zip(values, values[1:]):
        gap = sp.factor(sp.together(right-left))
        if gap.is_positive is not True:
            raise AssertionError(f"未能证明严格递增：{left}, {right}")


def h01():
    first = -2**2-abs(-3**2)+(-1-Q(1,3))**3+5-abs(Q(2,(-3)**2))
    bracket = 1+Q(1,4)+Q(109,144)
    second = -(40+Q(1,2))*bracket/Q("0.5")/Q(3,4)*Q(4,3)-Q(4,3)*((-2)**2-2**2)
    third = (285+Q(6,7)+181+Q(10,11)+153+Q(12,13))/(Q(1,7)+Q(1,11)+Q(1,13))
    assert bracket == Q(289,144)
    assert (first, second, third) == (Q(-286,27),-289,2001)
    return r'（1）$-\frac{286}{27}$；（2）$-289$；（3）$2001$。'


def h02():
    alternating = sum(I(j)*(-1)**(j-1) for j in range(1,101))
    signs = (1,-1,-1,1)
    grouped = sum(I(j)*signs[(j-1)%4] for j in range(1,2015))
    assert (alternating,grouped) == (-50,-1)
    return '（1）$-50$；（2）$-1$。'


def h03():
    assert sum(I(3)**j for j in range(2014)) == (I(3)**2014-1)/2
    reciprocal = sp.summation(1/(k*(k+1)), (k,1,2011))
    assert reciprocal == Q(2011,2012)
    assert sp.cancel(1/k-1/(k+1)-1/(k*(k+1))) == 0
    assert sp.expand((k+1)*(k+2)*k-(k-1)*k*(k+1)-3*k*(k+1)) == 0
    assert sp.simplify(sp.summation(k*(k+1), (k,1,n))-n*(n+1)*(n+2)/3) == 0
    return r'（1）$\frac{3^{2014}-1}{2}$；（2）$\frac{2011}{2012}$；（3）$\frac{n(n+1)(n+2)}{3}$。'


def h04():
    assert sorted([5,Q('-3.5'),Q(1,2),Q('-1.5'),4,0,Q('2.5')]) == [Q('-3.5'),Q('-1.5'),0,Q(1,2),Q('2.5'),4,5]
    a,b=-u,u+v
    increasing(-b,a,-a,b)
    # 正参数 u 遍历正实数时，u/(1+u) 恰好遍历 (0,1)。
    a = -u/(1+u)
    increasing(1/a,a,-a**2,a**2,-a,-1/a)
    # 平移数轴不改变坐标差。
    c,b,a = I(0),u,u+v
    increasing(1/(b-a),1/(c-a),1/(b-c))
    return r'（1）$-3.5<-1\frac12<0<\frac12<2.5<4<5$；（2）C；（3）$\frac1a<a<-a^2<a^2<-a<-\frac1a$；（4）B。'


def h05():
    fractions = [-Q(1997,1998),-Q(97,98),-Q(1998,1999),-Q(98,99)]
    assert sorted(range(4),key=fractions.__getitem__) == [2,0,3,1]
    a,b,c,d = Q(19961995,1995),Q(19951996,1996),Q(19951996,1995),Q(19961995,1996)
    increasing(b,d,c,a)
    a = -3-u
    increasing(a/(a+1),(a+1)/(a+2),(a+2)/(a+3))
    t,a,b = u,u+v,u+v+w
    increasing((a-t)/(b-t),a/b,(a+t)/(b+t))
    return r'（1）B；（2）D；（3）C；（4）$\frac{a-k}{b-k}<\frac ab<\frac{a+k}{b+k}$。'


def h06():
    a,b,c = (-Q(2005*j,2006*2007*2008//j) for j in (2006,2007,2008))
    increasing(c,b,a)
    A,B = Q(2000,2001)-Q(1999,2000),Q(1999,2000)-Q(1998,1999)
    assert (A,B) == (Q(1,2000*2001),Q(1,1999*2000))
    increasing(A,B)
    return r'（1）A；（2）$A<B$。'


def h07():
    a = sp.Symbol('a',real=True)
    coords=[a+i for i in (0,3,4,7)]
    first = sp.solveset(sum(coords)+2,a,domain=sp.S.Integers)
    second = sp.solveset(abs(a)+coords[1]-7,a,domain=sp.S.Integers)
    assert (first,second) == (sp.FiniteSet(-4),sp.FiniteSet(2))
    for solutions, index in ((first,2),(second,0)):
        distances=[abs(x.subs(a,next(iter(solutions)))) for x in coords]
        assert [i for i,d in enumerate(distances) if d==min(distances)] == [index]
    return '（1）C 点；（2）A 点。'


def h08():
    count = sp.floor(Q('1999.9'))-sp.ceiling(Q('-1999.1'))+1
    m = sp.Symbol('m',integer=True)
    # 非整数左端点的两端均位于下列相邻整数之间。
    increasing(m,m+u/(1+u),m+1)
    increasing(m+2014,m+2014+u/(1+u),m+2015)
    maximum=(m+2014)-m+1
    minimum=(m+2014)-(m+1)+1
    coordinate=8-Q(4,5)*3
    nearest=sp.floor(coordinate+Q(1,2))
    assert coordinate == Q(28,5)
    assert (count, minimum, maximum, nearest) == (3999,2014,2015,6)
    return '（1）$3999$；（2）至少 $2014$，至多 $2015$；（3）$6$。'


def h09():
    # 外角处圆与接触法线都转 pi/2，在相对角位移中抵消。
    angle = (2014-3)*2*sp.pi/4 + sp.pi/2
    relative_quarters = sp.simplify((angle-sp.pi/2)/(sp.pi/2))
    assert (2-relative_quarters)%4 == 3
    return '数字 $3$。'


def h10():
    first=(1+Q(5,99)+3+Q(5,33)+9+Q(5,11))/(1+Q(1,99)+3+Q(1,33)+9+Q(1,11))
    assert first == sum(Q(104,j) for j in (99,33,11))/sum(Q(100,j) for j in (99,33,11))
    second=sum(I(j)*(-1 if j%4==1 else 1) for j in range(1,2014,2))
    third=sum(I(j)*(1 if j%4 in (1,2) else -1) for j in range(1,2012))
    assert (first,second,third)==(Q(26,25),-1007,0)
    return r'（1）$\frac{26}{25}$；（2）$-1007$；（3）$0$。'


def h11():
    assert sp.summation(1/I(2)**k,(k,0,100)) == 2-Q(1,2**100)
    assert sp.cancel((1/k-1/(k+2))/2-1/(k*(k+2))) == 0
    total=sp.summation(1/(k*(k+2)),(k,1,98))
    assert total == (1+Q(1,2)-Q(1,99)-Q(1,100))/2 == Q(14651,19800)
    return r'$2-\frac1{2^{100}}$，$\frac{14651}{19800}$。'


def h12():
    a,b = -u,-u-v
    increasing(b,a,I(0))
    assert (a*b).is_positive and (a+b).is_negative
    a,b,c = -u/(1+u),v/(1+v+w),(v+w)/(1+v+w)
    for value in (-a,c-b,c+a):
        increasing(value,I(1),-1/a)
    b=1+v
    increasing(1/a,a,1/b,b)
    return r'（1）A；（2）D；（3）$\frac1a<a<\frac1b<b$。'


def h13():
    values=[-Q(1999,2000),-Q(1998,1999),-Q(998,999),-Q(999,1000)]
    assert sorted(range(4),key=values.__getitem__) == [0,1,3,2]
    a,b,c=sp.symbols('a b c',positive=True)
    d1=a/(b+c)-c/(a+b)
    d2=b/(c+a)-a/(b+c)
    assert sp.cancel(d1-(a-c)*(a+b+c)/((b+c)*(a+b))) == 0
    assert sp.cancel(d2-(b-a)*(a+b+c)/((c+a)*(b+c))) == 0
    assert ((a+b+c)/((b+c)*(a+b))).is_positive
    assert ((a+b+c)/((c+a)*(b+c))).is_positive
    r,b,d=1+u,v+w,v
    increasing(b+r*d,r*b+d)
    return r'（1）A；（2）$c<a<b$；（3）$a+d>b+c$。'


def h14():
    a = sp.Symbol('a',integer=True)
    assert sp.solveset(a+3-2*a-4,a,domain=sp.S.Integers)==sp.FiniteSet(-1)
    matches=[label for label,i in zip('ABCD',(0,3,5,8)) if abs(I(2)-i)==3*abs(I(6)-i)]
    assert matches == ['C','D']
    return '（1）B；（2）C 或 D。'


def h15():
    start,end=I(-1),I(-2014)
    markings=(0,2,3,1)
    assert markings[(start-end)%4] == 2
    return '数字 $2$。'


CHECKS = {fn.__name__:fn for fn in (h01,h02,h03,h04,h05,h06,h07,h08,h09,h10,h11,h12,h13,h14,h15)}

# 题干与解析逐条对照过扫描图和上面的代数模型。改题时同步复核后更新指纹。
REVIEWED = {
    "h01": "ba87210977351f50042027db0300a6ed5f077f467ddb74a30679550bb23b2e1d",
    "h02": "557fcb1d2120a75da995c8986f124a37116f2154f97a640847a3aa3e86908c3e",
    "h03": "86c42a9dc7198b88229f7da25cee379c7ae4a04dba74195135e512fbddd2903a",
    "h04": "b4a1e1b3154aa0aea39f8dab3a694d4b63172e7934270659ffaee0ab743aab8a",
    "h05": "f26e61b5dd1457eac4d3031f3065c9f54630f390eeeeb903b10260cc34202d00",
    "h06": "662be95ff9ed8c33e258d80cdf2285aa50829d40c2e71dbd9d10a04536e1caf8",
    "h07": "664f4a84cbd038ef32377141503c0ef344249a28b32dbfd13897cc715f9594fd",
    "h08": "e452872a1be9f85e147caa61dd62fc794c6f216fff08d093f08ff61e291e83ef",
    "h09": "f12e98963e56a7657f60008a2599c3abc4b23933a5991bc2c4f0a13eb5f2de79",
    "h10": "2d573a5006e03b387d61a2295198f002bda408d5b21d77d2ca30e083729cff7c",
    "h11": "9ae6e99857e9c3345b987ef271b6d1de4078574f0bf2de8d0282912da1bc3b28",
    "h12": "d3a37bf6c6b0f081429195cef5f5f19c37767903a5e12d7e1667c3b3d66b3f27",
    "h13": "714d8ca66a6c0dc74fc0b76011fd17de0d5068e00f7820d150dba309120fff4b",
    "h14": "2dd25bc763a804abe8cc40e5f14fbddc4e1c109fa48c7bd268396f4238d07c2b",
    "h15": "1e73ddbfb6c951e32589f8030d6c64dd3e396bf51bfaac0de855bc13e90ea6ed",
}


def verify(q):
    qid = q['id']
    proof = q['stem']+'\n'+q['level3_solution']
    if sha256(proof.encode()).hexdigest()!=REVIEWED[qid]:
        raise ValueError(f'{qid} 题干或解析已改变，请重新校对原图与验算模型')
    expected = CHECKS[qid]()
    if q['answer']!=expected:
        raise ValueError(f'{qid} 的计算或排序与所存答案不符：{expected}')
    return True
