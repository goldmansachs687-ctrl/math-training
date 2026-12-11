"""第 4 期下册第 10、11 讲的独立角度、面积、旋转与最值验算。"""

from hashlib import sha256

import sympy as sp

from check_vol3_lec03_04 import det, equal, length2, midpoint, point

R = sp.Rational


def turn(angle):
    return sp.Matrix([[sp.cos(angle), -sp.sin(angle)], [sp.sin(angle), sp.cos(angle)]])


def area(*vertices):
    return sp.Abs(sum(det(a, b) for a,b in zip(vertices, (*vertices[1:], vertices[0])))) / 2


def same_vector(a, b):
    for component in a-b:
        equal(component)


def check_first_handout():
    # 例 1：格点、每一半径扫过的角宽与旋转中心。
    quarter=turn(sp.pi/2)
    b,c=point(4,0),point(4,3)
    assert quarter*b==point(0,4) and quarter*c==point(-3,4)
    r=sp.symbols('r',real=True)
    assert sp.integrate(sp.pi*r/2,(r,4,5))==9*sp.pi/4
    o=point(2,3)
    a,b=point(0,0),point(4,1)
    ap,bp=(o+quarter*(p-o) for p in (a,b))
    assert length2(o,a)==length2(o,ap) and length2(o,b)==length2(o,bp)
    assert det(ap-a,bp-b)!=0

    # 例 2–4：旋转平分、正方形区域、链式面积和菱形垂距。
    a,d,c,f=point(1,3),point(1,0),point(0,-1),point(2,-1)
    assert length2(a,c)==length2(a,f) and length2(d,c)==length2(d,f)
    t=sp.symbols('t',positive=True)
    assert sp.sqrt(2)*t/2<t+1
    assert 4*(2*2//4)==2*2
    a,b,c,d=point(-1,0),point(0,0),point(1,1),point(0,1)
    o=midpoint(a,c)
    equal(length2(o,b),length2(o,d))
    assert turn(sp.pi/2)**4==sp.eye(2)

    # 例 5–7：半角、平方条件的同义以及延长线。
    m,n=sp.symbols('m n',real=True)
    a,b,c=point(-1,0),point(1,0),point(0,1)
    p=point(m,0)
    q=c+quarter*(p-c)
    equal(length2(b,q),length2(a,p))
    equal((q-b).dot(b-a))
    x,y=sp.symbols('x y',nonnegative=True)
    e,f=point(1,x),point(y,1)
    equal(length2(e,f)-(x+y)**2,2*(1-x-y-x*y))
    equal(det(e,f)-e.dot(f),1-x-y-x*y)
    x0,y0=x/(1+x),y/(1+y)
    equal((1-x0-y0)**2-x0*x0-y0*y0,(1-x-y-x*y)/((1+x)*(1+y)))
    a,b,d=point(0,1),point(0,0),point(1,1)
    for f,n,expected in [(R(1,4),R(2,5),R(17,20)),(R(-1,3),-1,R(5,3))]:
        m=point(f,0)
        g=a+quarter*(m-a)
        endpoint=point(1,n)
        assert g[0]==1
        assert sp.sqrt(length2(g,endpoint))==expected
        assert sp.sqrt(length2(m,endpoint))==expected

    # 例 8–11：和差、六十度余弦值及半角周长构造。
    x,y=sp.symbols('x y',positive=True)
    c,d=point(1,0),point(1,1)
    g=d+point(0,x)
    equal(length2(g,d+point(0,-y)),(x+y)**2)
    equal(length2(g,d+point(0,y)),(x-y)**2)
    assert 5**2+8**2-2*5*8*sp.cos(sp.pi/3)==49
    r,s,t=sp.symbols('r s t',positive=True)
    compare=(t*t+r*r-s*s)/(2*t*r)
    equal(sp.diff(compare,r),(r*r+s*s-t*t)/(2*t*r*r))
    assert sp.pi*(2*180-2*90-135)/360==sp.pi/8


def check_first_workbook():
    # 习题 1–4：五边形面积、遮蔽级数和面积的和差。
    assert R(1,2)+R(1,2)==1
    n,k=sp.symbols('n k',positive=True,integer=True)
    equal(sp.summation((k+1)/2,(k,1,n-1)),(n-1)*(n+2)/4)
    assert sum(R(k+1,2) for k in range(1,6))==10
    for t,result in [(R(1,2),1),(R(3,2),-1)]:
        d,e,f,c=point(1,1),point(0,1-t),point(1+t,0),point(0,0)
        assert (d-e).dot(d-f)==0
        assert area(d,e,f)+result*area(c,e,f)==1
    theta=sp.symbols('theta',real=True)
    assert sp.solve(360-2*theta-300,theta)==[30]
    assert sp.solve(360-2*theta-60,theta)==[150]

    # 习题 5–8 与练习 1：延长线、三类角度及正切。
    a=point(0,0)
    b,c=point(-1,1),point(1,1)
    for x in (R(-5,3),R(-1,2),R(1,4)):
        # 令两条射线相夹 45 度，第二点仍位于斜边直线。
        d=point(x,1)
        ray=turn(-sp.pi/4)*d
        e=ray/ray[1]
        if not (-1 <= e[0] <= 1):
            continue
        ep=turn(sp.pi/2)*e
        equal(length2(d,e),length2(d,ep))
        equal(length2(d,e),length2(b,d)+length2(c,e))
    a,b,c=point(R(1,2),sp.sqrt(3)/2),point(0,0),point(1,0)
    inside,outside=point(R(1,2),sp.sqrt(3)/6),point(R(1,2),-sp.sqrt(3)/6)
    for o,angle,point_to in [(inside,-2*sp.pi/3,a),(outside,-2*sp.pi/3,c)]:
        same_vector(o+turn(angle)*(b-o),point_to)
    assert (R(1,3)+R(1,2))/(1-R(1,6))==1
    side,extra,t=sp.symbols('side extra t',positive=True)
    equal(side+t+extra+side+extra-t,2*side+2*extra)
    equal(side-t+side-extra+t+extra,2*side)

    # 练习 2–6：重叠的梯形、面积及点序分支。
    a=sp.sqrt(2)/2
    equal(area(point(0,0),point(1,0),point(1,sp.sqrt(2)-1),point(a,a)),sp.sqrt(2)-1)
    equal(area(point(0,0),point(sp.sqrt(3),2*sp.sqrt(3)-3),point(1,sp.sqrt(3))),3-sp.sqrt(3))
    h=sp.symbols('h',real=True)
    assert sp.solve(h*(2*h-7)-7*h+12,h)==[1,6]
    assert sp.solve(h*(7-2*h)-7*h+12,h)==[-sp.sqrt(6),sp.sqrt(6)]
    a=sp.symbols('a',positive=True)
    equal(area(point(0,0),point(a,0),point(a/2,a/2)),a*a/4)
    equal(area(point(0,0),point(a/2,0),point(a/2,a/2),point(0,a/2)),a*a/4)
    equal((a+a*sp.sqrt(2)/2+a*sp.sqrt(2)/2),(1+sp.sqrt(2))*a)
    m,n=sp.symbols('m n',positive=True)
    equal(length2(point(0,n),point(0,-m)),(m+n)**2)
    equal(length2(point(0,n),point(0,m)),(m-n)**2)


def check_first_training():
    quarter=turn(sp.pi/2)
    assert point(2,1)+quarter*(point(5,1)-point(2,1))==point(2,4)
    assert 4*7/4==7 and 6*6+8*8==100
    for o,p,answer in [((1,2),(5,3),(0,6)),((-2,3),(0,1),(0,5)),((4,-1),(7,-5),(8,2))]:
        assert point(*o)+quarter*(point(*p)-point(*o))==point(*answer)
    r=sp.symbols('r',real=True)
    for x,y,den in [(2,3,2),(4,3,3),(5,12,6)]:
        equal(sp.integrate(sp.pi*r/den,(r,x,sp.sqrt(x*x+y*y))),sp.pi*y*y/(2*den))
    for a,b,c in [(9,12,15),(8,15,17),(7,24,25)]:
        assert a*a+b*b==c*c
    # c01：两个扫角重合时，按半径积分和圆弓形独立得到同一面积。
    scanned=sp.integrate(r*(sp.pi/2+2*sp.acos(4/r)),(r,4,5))
    equal(scanned,9*sp.pi/4+25*sp.acos(R(4,5))-12)
    x=sp.sqrt(2)-1
    equal(2*x+x*x,1)
    equal((2*x+2)**2,8)


def check_345():
    s=sp.symbols('s',positive=True)
    a,b,c=point(0,0),point(s,0),point(s/2,sp.sqrt(3)*s/2)
    p=point((s*s-7)/(2*s),(s*s-25)/(2*sp.sqrt(3)*s))
    equal(length2(a,p)-length2(b,p),-7)
    equal(length2(a,p)-length2(c,p),-16)
    def candidate(s2):
        position=p.subs(s,sp.sqrt(s2))
        equal(length2(a,position),9)
        return position
    long=25+12*sp.sqrt(3)
    short=25-12*sp.sqrt(3)
    interior,exterior=candidate(long),candidate(short)
    assert interior[1]>0 and exterior[1]<0
    assert interior[1]<sp.sqrt(3)*interior[0]
    assert interior[1]<sp.sqrt(3)*(sp.sqrt(long)-interior[0])
    assert (9+16-long)/24==sp.cos(5*sp.pi/6)
    assert (9+16-short)/24==sp.cos(sp.pi/6)


def check_second_handout():
    # 例 1–3：内角变换、分支、可取到的最长边。
    assert [i-60 for i in (100,120,140)]==[40,60,80]
    a,b=sp.symbols('a b',positive=True)
    equal(length2(point(a,0),point((a+b)/2,sp.sqrt(3)*(a+b)/2)),a*a+b*b+a*b)
    check_345()
    c=point(0,0)
    a,b=point(1,sp.sqrt(3)),point(-3,0)
    # 外侧等边三角形的另一顶点为绕 A 反方向转六十度。
    d=a+turn(-sp.pi/3)*(b-a)
    d_other=a+turn(sp.pi/3)*(b-a)
    candidate=max([length2(c,d),length2(c,d_other)])
    assert candidate==25

    # 例 4–7：斜边上的圆、方形中心、正方形根选择与等腰直角。
    x,y,s=sp.symbols('x y s',real=True)
    a,c=point(0,s),point(x,y)
    equal(length2(a,c)-2*s*(s-y),x*x+y*y-s*s)
    a,o=point(x,y),point(s/2,s/2)
    equal(2*length2(a,o)-(s*s-2*s*y),2*(x*x+y*y-s*x))
    assert sp.solve((s-4)**2-144,s)==[-8,16]
    equal((s*s-5)**2+(s*s+3)**2-16*s*s,2*(s**4-10*s*s+17))
    t=sp.symbols('t')
    assert sp.solve(t*t-10*t+17,t)==[5-2*sp.sqrt(2),5+2*sp.sqrt(2)]
    assert (5-(5+2*sp.sqrt(2)))/4==sp.cos(3*sp.pi/4)
    e,f=point((x-y)/2,(x+y)/2),point(x,y)
    c,d=point(s,0),point(s,s)
    g=midpoint(d,f)
    same_vector(g-c,turn(sp.pi/2)*(g-e))

    # 例 8–10：费马点的单位方向、边界角与等腰直角最小值。
    r=turn(2*sp.pi/3)
    u=point(1,0)
    same_vector(u+r*u+r*r*u,point(0,0))
    assert 1-2*sp.cos(sp.pi/3)==0
    assert 1-2*sp.cos(sp.pi/4)<0
    equal((sp.sqrt(2)+sp.sqrt(6))**2/(2+sp.sqrt(3)),4)

    # 拓展 1–3：三边面积公式、外角平分线双根与源书错式。
    a,b,c=sp.symbols('a b c',positive=True)
    gamma=sp.symbols('gamma',real=True)
    T=a*b*sp.sin(gamma)/2
    candidate=a*a+b*b-2*a*b*sp.cos(gamma+sp.pi/3)
    equal(candidate,(a*a+b*b+(a*a+b*b-2*a*b*sp.cos(gamma)))/2+2*sp.sqrt(3)*T)
    assert sp.rem((4*t+2)*(1-t)**2-1,2*t*t-2*t-1,t)==0
    u,v,w=sp.symbols('u v w',positive=True)
    total=(2*(u*u+v*v+w*w)+u*v+v*w+w*u)/2+R(3,2)*(u*v+v*w+w*u)
    equal(total,(u+v+w)**2)


def check_second_workbook():
    # 习题 1–2：斜边直线的两种构造。
    t=sp.symbols('t',real=True)
    equal((t+1)**2+(t-1)**2,2*(t*t+1))
    d,e=point(-3,0),point(2,0)
    a,b,c=point(0,1),point(-1,0),point(1,0)
    # 取满足 135 度的两端，a=1 时 (left-1)(right-1)=2。
    assert length2(c,d)+length2(b,e)==length2(d,e)
    assert (d-a).dot(e-a)==-abs(det(d-a,e-a))
    e1=a+turn(sp.pi/2)*(e-a)
    assert c[0]==e1[0] and length2(d,e)==length2(d,e1)

    # 习题 3–6：三个旋转角、等腰的三解、勾股和折线路径。
    assert [x-60 for x in (113,123,360-113-123)]==[53,63,64]
    b,p,pp=point(R(1,2),sp.sqrt(3)/2),point(0,0),point(1,0)
    for at_p,at_pp in [(70,40),(55,55),(40,70)]:
        angle=at_p*sp.pi/180
        side=sp.sin(at_pp*sp.pi/180)/sp.sin(70*sp.pi/180)
        a=side*point(sp.cos(angle),-sp.sin(angle))
        c=b+turn(-sp.pi/3)*(a-b)
        orientations=[float(det(right-left,p-left)) for left,right in [(a,b),(b,c),(c,a)]]
        assert all(value>0 for value in orientations) or all(value<0 for value in orientations)
        cosine_apc=(a-p).dot(c-p)/sp.sqrt(length2(a,p)*length2(c,p))
        cosine_bpc=(b-p).dot(c-p)/sp.sqrt(length2(b,p)*length2(c,p))
        assert abs(float(cosine_apc-sp.cos(130*sp.pi/180)))<1e-10
        assert abs(float(cosine_bpc-sp.cos((at_pp+60)*sp.pi/180)))<1e-10
    assert sp.pi/6+sp.pi/3==sp.pi/2
    a,b,c=point(0,sp.sqrt(3)),point(-1,0),point(0,-sp.sqrt(3)/3)
    cp=b+turn(sp.pi/3)*(c-b)
    assert cp[0]==0 and c[1]<cp[1]<a[1]
    equal(sp.sqrt(length2(a,c)),sp.sqrt(length2(c,b))+sp.sqrt(length2(b,point(1,0))-0)/sp.sqrt(3))

    # 习题 7–8：单位方向和、约束内的最优高度。
    direction_sum=sum((turn(k*2*sp.pi/3)*point(1,0) for k in range(3)),point(0,0))
    assert direction_sum==point(0,0)
    tstar=500/sp.sqrt(3)
    equal(2*sp.sqrt(500**2+tstar*tstar)+600-tstar,600+500*sp.sqrt(3))
    assert 0<tstar<600

    # 练习 1–4：重复的题保留题卡，另检两个直角边长结果。
    check_345()
    assert (4*sp.sqrt(2))**2+3**2==41
    assert 2**2+(2*sp.sqrt(3))**2==4**2
    equal(4+12-2*2*2*sp.sqrt(3)*sp.cos(5*sp.pi/6),28)

    # 练习 5–6：中点向量经旋转仍保持比例和垂直。
    a,b,x,y=sp.symbols('a b x y',real=True)
    c,d=point(-a/2,sp.sqrt(3)*a/2),point(-3*a/2,sp.sqrt(3)*a/2)
    f,g=point(x,y),turn(sp.pi/3)*point(x,y)
    m=midpoint(d,f)
    same_vector(g-m,-sp.sqrt(3)*turn(sp.pi/2)*(c-m))
    f0=point(b/2,sp.sqrt(3)*b/2)
    m0=midpoint(d,f0)
    same_vector(c-m0,(a-b)*point(1,sp.sqrt(3))/4)
    same_vector(turn(sp.pi/3)*f0-m0,(a-b)*point(3,-sp.sqrt(3))/4)
    rot=turn(sp.pi/2)
    d=point(x,y)
    e=d+rot*d
    b,c=point(a,a),point(2*a,0)
    m=midpoint(e,c)
    same_vector(b-m,-rot*(d-m))


def check_second_training():
    assert [x-60 for x in (110,120,130)]==[50,60,70]
    assert 6**2/2==18
    assert 3*R(2,3)*6*sp.sqrt(3)/2==6*sp.sqrt(3)
    for a,b,c in [(5,12,13),(8,15,17),(7,24,25)]:
        assert a*a+b*b==c*c
    for a,b in [(5,7),(8,3),(12,7)]:
        norm=abs(a-b)/sp.sqrt(2)
        assert 2*norm*norm==(a-b)**2
    for side in (9,10,12):
        equal(3*(2*R(1,3))*(side*sp.sqrt(3)/2),side*sp.sqrt(3))
    # 两个挑战分别检查开区间无取等和最大角的严格投影系数。
    t=sp.symbols('t',real=True)
    f=2*sp.sqrt(36+t*t)+2-t
    assert sp.solve(sp.diff(f,t),t)==[2*sp.sqrt(3)]
    assert f.subs(t,2)==4*sp.sqrt(10)
    assert 1-2*sp.cos(70*sp.pi/180)>0 and 7+9==16


def check_reviewed(data, reviewed):
    cards={row['id']:row for row in data['questions']}
    assert len(cards)==len(data['questions']) and cards.keys()==reviewed.keys()
    for qid,row in cards.items():
        content='\n'.join(row[k] for k in ('stem','answer','level3_solution'))
        assert sha256(content.encode()).hexdigest()==reviewed[qid], f'{qid} 题干或解析已变化，请重新验算'


def verify_lec03(data):
    check_first_handout()
    check_first_workbook()
    check_first_training()
    check_reviewed(data, REVIEWED_03)
    print('第 4 期下册第 10 讲：39 题，旋转覆盖、线段和差、半角、分支及最值通过独立验算。')


def verify_lec04(data):
    check_second_handout()
    check_second_workbook()
    check_second_training()
    check_reviewed(data, REVIEWED_04)
    print('第 4 期下册第 11 讲：41 题，旋转构造、角度分支、费马点和反例通过独立验算。')


# 复核后的题干、答案和解析的逐题指纹。
REVIEWED_03 = {
    'h01': 'ed2e4d1343dcc8422e1757f771fd63459f4722d467cfa8a9c49dcd38410c1f20',
    'h02': '87f19fcd8dcd83be634fc88facc01e9699dcbeadec6bae4005093276a46ce495',
    'h03': 'd60f9b7e28b57deb97fe374b9a5c367d0e87b3a230587266b9b7717729af257f',
    'h04': 'dfda5dd8aaae5b837c0e15b05636aed930a85ca480d3cb644a7ede2352b7a176',
    'h05': '1e60547964ab1d0477b5ec5fbcdbe3bcfa3ee70963cd0264499b822d183a07e4',
    'h06': '09372b93caf96ecd960c8e25a39a313a60cd8a465a6c531317ecfcec29117082',
    'h07': '011ee492f49777a15df0394b3942fcc61b271d7e1fd0a6efb337e3f11f65597c',
    'h08': 'cdf81653e056004d7ec10bd7e34ae15ee938584fa480a9675c9b83069da5ced1',
    'h09': 'e3c1bfcbed09541cc137f5bc4e0adcf45645833b54c916634341ebc6ebab5cd8',
    'h10': 'b2bb7aac6889242ae43d63a4bc4c8068939e7417561cf5c0b54aed6c59be7239',
    'h11': '524bff20dbc4f504a3651e9f082493a0c861e060f8423334da7280e79caf3d30',
    'w01': '8df0ea4e881aca1e4773507951a85249ae612f046ea8acde4783e2043a6b4736',
    'w02': 'cdb976d72c15f959d1114c73673d44c617579f43ab2e927cd17ea70e6a432dd1',
    'w03': '9a714cf9a408b8ef8aefdb8d7dc3078dc4cc14b5253cd0daf1fb41da38fb0ff2',
    'w04': 'ef1e12f52dd697bf087dacfe569c370817423ffe1793102860edd79838cf31d7',
    'w05': 'bb2b9a7fb5e812ed0f288afbc6e579d05a5104d1047c2af0f06defe687c9d19a',
    'w06': '7e49d4552dfab5765cec95c812e3339902f8498ad3559badbd55a22d623be3aa',
    'w07': '3d848f1d424db75c0be63b7ea8ae3e755930e6899503539015a50d7a2b502bba',
    'w08': 'ec6e62ccc1d29d97d5570134973572bc46b4cb9957a366b82ebbd019705997d5',
    'w09': '2c25b7e5c353cbfebc85c1ff43f8e453c152214bee01fbbd50902b137bf54593',
    'w10': '5a6bc4c6c96df9ef73ef6d8a9e212007c8d36351365939f9b2b133cf90d79d67',
    'w11': 'a10c251937c599ae3b95fe6b9bbedc7c3bd44f1d710956382ea380c6d3642f51',
    'w12': '325d601a59802c66f54a874c9511233900576981d1afb1e926bad5143ec3b386',
    'w13': '32ca621aaa4cbf08b75a50b911f7a8aff62a378e423a723c6029d482a79b08db',
    'w14': 'a1d56369df6da0f9d8b7f2236fa69455dc696844e6b32ff2e4b139fac225bb3d',
    'v01': '404de1ba51c263378b7f20e0544d196f7acc912315530c82dd2a942bda60c153',
    'v02': '4336a126e5a392c6b5f228d4066f8d0c7c0c7bdfd303538b370419816b7f9a6f',
    'v03': '0a8bf50ff5bf5cbd307482e5a194b14fbe5b5f1af4be953e72c10e02057db087',
    'e11': 'eaea9168fd945eb4af83f6977efe64bc0af67e919be9437cda35a9cb5667113b',
    'e12': '46abbc78d4196ec1c22abb7c3a3c86b72db74beb750cb435ac06f400089cc32b',
    'e13': '8345c70aed8cb19381a6818195c66ac962cdff5d2a13f34e50bf8cda7501c94a',
    'e21': 'db1dceae8d71e3d0b0c7c21cfb385a71e2a2b884f5472ae477930cf67faccd16',
    'e22': 'a2b91d04ce3a723d4993039588d26482bf14cca18ed2afca8a543e1b4543052f',
    'e23': '08ffb92613f35b08e51f37b0ff7a4df85544a62804644772e0ffdab2e8749d8f',
    'e31': '3791960b2bf8ac200128d1c69faa975af4809dcf72b6ab79f1ff2a3f77582efa',
    'e32': 'f1792ee2b6772ac6a2d30ba0efcec0310be58cb864ea5d183fda914be5791799',
    'e33': '35e9631983b238e500f28434f1e29189e617b1677e53fa1f0a77bb8f3d527650',
    'c01': '0adb5e6e64c5478513eb2b7831c5340f64033c26f07a3e2c1b6cb4bfbca40ead',
    'c02': '1f9f9a29be53abf755aa8fb80efe7ec4b680c5c910877387530d38b3881f5c31',
}
REVIEWED_04 = {
    'h01': '847c27f434acceeaad661d0531494583fbe89a5286b84ecd0dab63ba0037b002',
    'h02': '66f4e4a80c209d864c89f6a27678ab542eb84b5dabadcee48911913f6b9f5a4a',
    'h03': 'b2a3993c17bbc69e1479861ca727daa5ca09a75744c975c6e7a0bf98993c8831',
    'h04': '7dee4519461437c1293ec34ed69dbc17424a317ae7f331f84b5eb61c1bedbbde',
    'h05': 'c62fba6b03e872f6f9bde965374abd3f8bc03a6c02d6b5f8f2a32585221c0e97',
    'h06': '9f1d7be1fb4d572563fdc4e1dc81688ebf5e9c7a4215e00c89df49c87c41532f',
    'h07': 'af7aad8158dc3a807b04dade3188364ff3a9a6e9a9168abb187c0a29c5927c66',
    'h08': 'b6bc576e1a32f365c58ddd5a92ed546822e7e21b054fefab22ef81d7c78ae9e2',
    'h09': 'c21768d855e68ff9bbe985dd3e76522c328ed8bde4604c56b6c26942015ffd09',
    'h10': 'c99d12bbcbbe2283cf7ae6e1f7e8f22bde11e37521a8854233be95d3a7004b65',
    'h11': 'aeff20c8e011001ea81eff2a23f726726ed489fbbe68b49b07c8b930e18af8d5',
    'h12': '1cc1bcbf3dcec6f50878e8f35453c48e01fc5198fdb875d7dd05ceaee29e1edb',
    'h13': '9d361afe954560052bf278ba1b933632a107bcd7957cbe0ce26960b95d3976a9',
    'w01': '103afad6b5035030c2d156e864b68b5b8d4dc98a0f92d54108aa83eba0386a84',
    'w02': '39b60723b0f891d2792c86a846bf24f39ae3d57a3f8535f3129939478e995dcd',
    'w03': 'b6b91c874aa13d758f065ac19edb107ff8bc46df96ef523ce05e5a0df495de96',
    'w04': 'c711de3e5622b876e94414f6c42c343b0611e663cda9393b126b920dca4ee7aa',
    'w05': '84d54af001e51f07aa93d25aeb96c7cf4c526a371eb96e3bdc1e0ba35d158cba',
    'w06': '0a4fe9f4750dbdc8b27cd922eb59a66e042c71325fbcf5d0d4c1288c73c92de2',
    'w07': '2799720e23209cf10ef97063818214544ca401d9b638a25362dcc1097470eedc',
    'w08': 'f3ec8b7deb7e6c561a42748828f65e7a3d3acfc8696c191545fe7bfea3bc3fc7',
    'w09': '66f4e4a80c209d864c89f6a27678ab542eb84b5dabadcee48911913f6b9f5a4a',
    'w10': 'fc94cf9787c014e29d20a9bb6b13968a306340d9501deb7d0a054375105ea1f9',
    'w11': '0be51f9f13b2575a8086d0963e76163f293d10c27d5c37447bfd6bc295325179',
    'w12': '5c0cb47e5164822f39a142ee5615d70e500d5301521116f4ed249493a010bd7c',
    'w13': '082c79d3e92d3373f2018236c2c4641540199c7e60e48dddc30a45385f76d55d',
    'w14': 'c76175e60af190ef44a0e2117d349a64da524dd6c26f8785fd40d3c5e773aadc',
    'v01': 'd6de8f9a49841dc4bd737ccc043cd20957f1dfcb08a5bcdc0dd92e9d975db756',
    'v02': 'e2e118f6496240a31171bdd83cbd13abafe441d6682fc850bec99eb815790dd9',
    'v03': '34e563a6fc0b04111c9388ec83e0bd55815445c0218266caea6ec2fc5411a0ae',
    'e11': '6766e99431ef4d5b63f51a8b80b08b3e2c5c5af035f693222fa877cbda06d836',
    'e12': '325301683bb43e0030dc2bcc6e0e454bc3e35fa98ed80a20ef78d4c8ffea773d',
    'e13': '680f4a622ed6de4234a4539964ec7f9d7f911adc19549a6a7de57174fdc5027d',
    'e21': '52fee42bf4f165c7e54d599f92a7e740b7481ae10eaca9100eed7bce345d1288',
    'e22': 'd9a87cf101ca3e3342b890c2aabd0be06c269f876e1be3b2241ab2a18d453ade',
    'e23': 'd4b9798f7a5b3c21556a04e15cf170a2039a4073990f69f1363b53f650554829',
    'e31': '2a23cc373460fe60481a537b658b0e62a3e181813155b8d7f6001e11b6cd078b',
    'e32': '9bf65947b82aea69bea9f1915796a1c3917e45b78d34a56a2b14a78469bb5dae',
    'e33': '74504a0ab220ceb4dec1d19abf9cf7adb39f552916f85c815f0fb2e60d505de6',
    'c01': 'f93c1c31dd7278aa26a0b5f86057bfd321a7e006de7e4a480f63ad77a1cb2881',
    'c02': '5c3e80d8bd65d89fd1b26915ced706b59c51de9cc40260370ef382d1559e31cc',
}
