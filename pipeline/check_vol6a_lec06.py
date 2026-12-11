"""直角三角函数、正弦/余弦定理、形状和面积的精确复算。"""


import sympy as sp

from check_vol3_lec03_04 import det, equal, length2, point
from check_vol5_lec02_03 import check_reviewed

R = sp.Rational
SQ = sp.sqrt
PI = sp.pi


def cosine_opposite(opposite, first, second):
    opposite,first,second=map(sp.sympify,(opposite,first,second))
    return sp.simplify((first**2+second**2-opposite**2)/(2*first*second))


def assert_triangle(a,b,c):
    assert min(a,b,c)>0 and a+b>c and b+c>a and c+a>b


def test_handout():
    assert SQ(2-1)==1 and SQ(3+1)==2
    equal(sp.atan(SQ(3)),PI/3)
    assert (6*R(2,3),SQ(36-16))==(4,2*SQ(5))
    assert 3/R(3,2)==2 and SQ(3**2+2**2)==SQ(13)
    a,b=6*SQ(2),2*SQ(6)
    equal(a*b/2,12*SQ(3))
    equal(a/b,SQ(3))
    equal(SQ(a*a+b*b),4*SQ(6))
    # h02：两组合法垂足方向、第二问两距离和四边形投影。
    h=5*SQ(3)/2
    a=point(h,h)
    for sign,result in ((-1,SQ(19)),(1,7)):
        u=h+sign*R(5,2)
        d,c=point(u,0),point(u+3,0)
        assert 0<d[0]<c[0]
        equal(length2(a,d),25)
        equal((a-d).dot(c-d)/15,-sign*R(1,2))
        equal(length2(a,c),result**2)
    for t in (4,14):
        assert length2(point(9,12),point(0,0))==225
        assert length2(point(9,12),point(t,0))==169
    b,c=point(-2,-2),point(8,-6)
    assert length2(b,c)==116
    alpha=sp.symbols('alpha',real=True)
    equal(2*sp.expand_trig(sp.sin(alpha+PI/6)),SQ(3)*sp.sin(alpha)+sp.cos(alpha))
    a,d,c=point(4*SQ(2),4*SQ(2)),point(8*SQ(2),0),point(6*SQ(2),-2*SQ(6))
    equal((a-d).dot(a),0)
    equal(c.dot(c-d),0)
    equal(det(a-d,c-d)/2,8*(SQ(3)+1))
    assert R(9,2)*R(2,3)/6==R(1,2)
    assert 4**2+6**2-2*4*6*sp.cos(PI/3)==28
    assert sp.acos(R(1,2))==PI/3
    # h05 投影身份通过余弦公式独立化简，含钝角。
    a,b,c=sp.symbols('a b c',positive=True)
    equal(b*cosine_opposite(c,a,b)+c*cosine_opposite(b,a,c),a)
    equal(a*cosine_opposite(c,a,b)+c*cosine_opposite(a,b,c),b)
    equal(a*cosine_opposite(b,a,c)+b*cosine_opposite(a,b,c),c)
    a,b,c=SQ(7),1,3
    assert cosine_opposite(a,b,c)==R(1,2)
    equal(a/c,SQ(7)/3)
    cos_b,cos_c=cosine_opposite(b,a,c),cosine_opposite(c,a,b)
    equal(cos_b/SQ(1-cos_b**2)+cos_c/SQ(1-cos_c**2),14*SQ(3)/9)
    x=sp.symbols('x',real=True)
    short=sp.reduce_inequalities((x>2-SQ(3),x<=2,4>3+x*x),x).as_set()
    long=sp.reduce_inequalities((x>2,x<2+SQ(3),x*x>7),x).as_set()
    assert short.union(long)==sp.Interval.open(2-SQ(3),1).union(sp.Interval.open(SQ(7),2+SQ(3)))
    c=(SQ(2)+SQ(6))/2
    assert_triangle(SQ(2),1,c)
    equal(cosine_opposite(1,SQ(2),c),SQ(3)/2)
    # h09：独立取四种三边，从余弦生成余切，精确检验乘积与倒数平方。
    for sides in ((3,4,5),(4,5,7),(5,5,8),(6,6,6)):
        a,b,c=sides
        cos=[cosine_opposite(i,j,k) for i,j,k in ((a,b,c),(b,a,c),(c,a,b))]
        sin=[SQ(1-value*value) for value in cos]
        cot=[u/v for u,v in zip(cos,sin)]
        t=sum(cot)
        equal(sp.prod(t*v-u for u,v in zip(cos,sin)),1)
        equal(1+t*t,sum(1/v**2 for v in sin))
    # h10：不用角函数，直接用笛卡尔坐标验证两条公式。
    a,m,n,d=sp.symbols('a m n d',real=True)
    A,B,C,D=point(a,d),point(0,0),point(m+n,0),point(m,0)
    equal((length2(A,D)+m*n)*(m+n),n*length2(A,B)+m*length2(A,C))
    D=point((m+n)/2,0)
    equal(4*length2(A,D),2*length2(A,B)+2*length2(A,C)-(m+n)**2)
    a,b,c,d,e=point(10,0),point(0,0),point(R(32,5),R(24,5)),point(4,3),point(4,0)
    assert (a-c).dot(b-c)==0 and length2(b,c)==64
    equal(length2(c,d),length2(d,e))
    equal(length2(c,e),R(144,5))
    assert SQ(10)>SQ(3)+1
    assert cosine_opposite(SQ(10),SQ(3)-1,SQ(3)+1)==-R(1,2)
    equal(sp.sin(5*PI/12)/sp.sin(PI/4),(SQ(3)+1)/2)
    a,c=sp.symbols('a c',positive=True)
    b=2*a*c/(a+c)
    equal(cosine_opposite(b,a,c)-R(1,2),
          ((a-c)**2+a*c*(a-c)**2/(a+c)**2)/(2*a*c))
    # h15–h18：角恒等式、等边构造、半径和连续整数条件。
    a,b=sp.symbols('a b',real=True)
    equal(sp.sin(2*a)+sp.sin(2*b),2*sp.sin(a+b)*sp.cos(a-b))
    for a,b,c in ((PI/2,PI/3,PI/6),(PI/4,PI/2,PI/4)):
        equal(sp.sin(2*a)+sp.sin(2*b),sp.sin(2*c))
    assert sp.sin(PI/3)**2==R(3,4) and (2+2+2)*(2+2-2)==3*2*2
    a,b,c=3,4,5
    s=R(a+b+c,2)
    area=R(a*b,2)
    radius=R(a*b*c,4)/area
    inradius=area/s
    assert R(1,a*b)+R(1,b*c)+R(1,c*a)==1/(2*radius*inradius)
    assert sp.solve((x+2)**2-x*(2*x+1),x)==[-1,4]
    assert cosine_opposite(6,5,4)==R(1,8) and cosine_opposite(4,6,5)==R(3,4)


def test_workbook():
    assert SQ(16*6+16*3)==12 and SQ(5**2+48)!=12
    x=sp.symbols('x',real=True)
    assert sp.solve((1-x)/(1+x)-R(1,5),x)==[R(2,3)]
    assert 6-6*R(2,3)==2
    equal(SQ(2**2+(2*SQ(2))**2-2*2*2*SQ(2)*sp.cos(PI/12)),SQ(6)-SQ(2))
    assert sp.acos(-R(1,2))==2*PI/3
    assert cosine_opposite(1,SQ(2),(SQ(2)+SQ(6))/2)==SQ(3)/2
    assert (SQ(2)+1)/(SQ(2)+1)==1
    assert (2-2*R(1,3)-1)/(2*R(1,3))==R(1,2)
    assert sp.reduce_inequalities((x>1,(x+2)**2>x*x+(x+1)**2),x).as_set()==sp.Interval.open(1,3)
    altitude=(2*SQ(3)+2)/(1+1/SQ(3))
    equal(altitude*(2*SQ(3)+2)/2,6+2*SQ(3))
    assert cosine_opposite(7,3,5)==-R(1,2)
    assert sp.solve(x*(10-x)-25,x)==[5]
    assert (cosine_opposite(14,6,10),R(6*10,2)*sp.sin(2*PI/3))==(-R(1,2),15*SQ(3))
    assert sp.solve(x*x-16*x+60,x)==[6,10]
    f=x*(4-x)
    assert sp.maximum(f,x,sp.Interval.open(0,4))==4
    assert SQ(16-3*4)+4==6
    b=x+1
    a=2*x-5
    bounds=sp.reduce_inequalities((a>0,b>0,a+b>4,a+4>b,b+4>a,b*b>a*a+16),x).as_set()
    assert bounds==sp.Interval.open(R(10,3),4)


def test_training():
    assert (10*sp.cos(PI/6),10*sp.sin(PI/6))==(5*SQ(3),5)
    for c in (6,10):
        assert length2(point(c,0),point(8,6))==40
    assert 25+49-70*sp.cos(2*PI/3)==109
    equal(R(5*7,2)*sp.sin(2*PI/3),35*SQ(3)/4)
    assert [SQ(a*a+b*b) for a,b in ((3,4),(5,12),(8,15))]==[5,13,17]
    assert [a*a+b*b-a*b for a,b in ((3,5),(5,7),(7,8))]==[19,39,57]
    for a,b,lower,upper in ((3,4,5,7),(5,12,13,17),(8,15,17,23)):
        assert SQ(a*a+b*b)==lower and a+b==upper
        c=R(lower+upper,2)
        assert_triangle(a,b,c)
        assert cosine_opposite(c,a,b)<0
        assert cosine_opposite(lower,a,b)==0
    x=sp.symbols('x',real=True)
    roots=sp.solve(x*x-8*SQ(3)*x+15,x)
    assert roots==[4*SQ(3)-SQ(33),4*SQ(3)+SQ(33)]
    for i,c in enumerate(roots):
        assert_triangle(7,8,c)
        equal(cosine_opposite(7,8,c),SQ(3)/2)
        assert [cosine_opposite(8,7,c)<0,cosine_opposite(c,7,8)<0]==[i==0,i==1]
    for b in (5,6,8,9,10,12,13):
        c=18-b
        if abs(b-c)>=10:
            continue
        assert_triangle(10,b,c)
        semiperimeter=14
        area2=semiperimeter*(semiperimeter-10)*(semiperimeter-b)*(semiperimeter-c)
        assert 16*area2==224*(100-(b-c)**2)
        assert R(2*(b*b+c*c)-100,4)>=56
    assert sp.solve(x*(18-x)-72,x)==[6,12]
    equal(SQ(14*4*8*2),8*SQ(14))


def verify_lec06(data):
    test_handout()
    test_workbook()
    test_training()
    check_reviewed(data, REVIEWED_06)
    print('第 6 期上册第 6 讲：44 题，正弦、余弦、三边范围、面积及斯台沃特定理均通过独立验算。')


# 逐题复核的题干、短答案及分步解析的指纹。
REVIEWED_06 = {
    'h01': '19f8c6fd8e748f76e96d1c0aace20b1feb3dfb7a9b629bdade3f2cbbf9e2b714',
    'h02': 'e389675d918766d87f8ab5198924223ca5449cbeabf535056fa91d22f27d9c66',
    'h03': '959f7b98f515eb4654be738c1f53da4efbad4bd18a11d624d616611676ef7151',
    'h04': 'd2aba5161f599ddda8c3c4f1d9904af6ecaec9c57c577c12e5ee06d6ea2724c2',
    'h05': '8e9059196d96855f2bdb7d693f08c1bb734aacde60602a87ef1049d5579791db',
    'h06': '55dffd9cf1626d48bd901e37a7e906c9ac9e185b2868d58c0dbe5be52e7cb39f',
    'h07': 'f665922244f5754b82bd87c9c335a642e5ad685bbada005d8fc61e9f3ff70925',
    'h08': '7ce31fafabf73ee51599eef7afb8b2281676ac9cddc2eda767b0003b36d7452e',
    'h09': '525a7b067e10c99ea164b09a57dd3fe4c0e516582ecc85bcd339eb4ab141a6c8',
    'h10': '40d59a9aba97585d5c8925a655e424f003c520abeb635fe79f37702663316bc3',
    'h11': 'cec7db433836e5d17b27dd505115ac0b7bc493194758b52e8173acd1b8c40843',
    'h12': '18da57b33f8283b90b7052832dfdc00913e33928324f4d7ec009d2c393f39068',
    'h13': '7bb31cdbae54de023d08230bebbaeaad778d3187a842738af00fe05b19024742',
    'h14': '4f8b337c97b3d1b5a8eafad81a5eb26b7f6be7ea56b901e67aa7852f7b14f348',
    'h15': '93fce56e28f9c0cc8415a2bc3695e3ede5859dea38a291e6cdf1f3753a4eed76',
    'h16': 'd4f0db4536ad9730189c160ffc977b3f5063d5d1de9be2dcb30d60ead8451fa8',
    'h17': '3248b4cc4bfe0fdbf0d9cef428e3be144a451acb694ce4059e56048e8b612fef',
    'h18': '8104151dbb575f1f8f52cc4946a8ea0653c6eb5450c71a898e5ac2bbe51b4f78',
    'w01': '646fb6e15868f26d314df1a8d3dcec179707076ae772311e23e8034e27c9fe5e',
    'w02': '929013b9d9b71bc6307183e386d54b753605050d82a146f172c02f1a38c7c326',
    'w03': 'e4fa3efc4da4334383390bd4a2bc4c3709e15e0a12e003a36a91a2900e12c505',
    'w04': '5961aece0e4b5950f7563396ef2d600171a4d6ee9c59063a3cdfac6af8986fff',
    'w05': 'ea6c55f0606dfeb139f1dea1ed6143b323538f3a1e6b37d2746d27a138ec24c5',
    'w06': 'b73d4409bf87e7cfb17620e344081be0039b40ab9210bfe5fe5bf759be49f486',
    'w07': 'e2570c06b309d953dc8451081c9d23791d55d532f80054eac590f7a22b39cb6f',
    'w08': 'e5622806e5aaf05700b7a88220b388cc178f67742dbe58439b73184232d6dc94',
    'w09': '0deded8b7ee4ae957cd2355ba4d99b1f5512ceee32956d1990090b25688d061f',
    'w10': '8e1a7968ac2acf2bcfa5f1e88cdac9b6da37a4c7be8db27f59bec802c08f4751',
    'w11': '198d4284ef34f9537ac28132e4101150edfc6d684a6ff647628d1ee01b4a54ee',
    'w12': 'd7586840f58408dc47c28a855a9d00c4b5634bb62048b61151aacec2c286d4c0',
    'v01': 'ba0aa7384456eda1930c86d2ece3e5a918bd6ca70c6780cdc6334a2c790d0acc',
    'v02': 'b986dab210f18f1e9a0f57f5c5d722a8d03b5643e8f4e7616df73cbf7e77d381',
    'v03': '58b6d2c04ddceccfe59aeb72b25c5c5bef9952d3b0571105fd72b2246ebb22c7',
    'e11': 'f68b37d8fa5b499f831569f9e5ab40e30673bc3a93c4d748a3571b1b8a52656f',
    'e12': 'cb73041d54e8251dfb34941d6d82a207911b8ed3df1cf8a0faab9bfae8d20b14',
    'e13': 'b3a252df76d3c9206f25b4e01285d29426018ff291bf1bd9f1848599d2daebe9',
    'e21': '4ba1247023fe61c70b4fd07bd5d3ca6509a4a782ca0558a958effc2c885e5bb8',
    'e22': 'f9d2a884fd0d62f31b3267684402e400d84d993e690e8f5928c094e6b7584277',
    'e23': '416de1a3beee8f11f9b6bf1e8c30c799150aace72ef7cdf95298426f20ec32da',
    'e31': 'e7098fb71e94beedf1c749dde196c5113efa49a439df48701e30533b02ddb66d',
    'e32': 'eb901644defcbd26735ad0938fe5691be804a3f8b8a2015fe82908c74fc7ffa2',
    'e33': '741d4b836bd2323bb24295d17f24dcd166391d114150dae5a19f6286c38e2148',
    'c01': '518ce0fa83ad7fc3701f6dbc2aacd966c0b66e6c2d59481a8fb568fb7b6a1983',
    'c02': '24e41d49f0b25147b548d30777d1adbea9ea6d51bd6b2b1c8d59cd7632677845',
}
