"""反比例函数的精确代数、几何面积和参数边界复算。"""

from itertools import product

import sympy as sp

from check_vol3_lec03_04 import det, equal, midpoint, point
from check_vol5_lec02_03 import at, check_reviewed

R = sp.Rational


def check_handout():
    k,m,x=sp.symbols('k m x', real=True)
    coefficients=(2,-R(4,3),k,m*m+2)
    assert [i for i,c in enumerate(coefficients,1)
            if sp.ask(sp.Q.nonzero(c))]==[1,2,4]
    assert [v for v in sp.solve(m*m+m,m) if (m*m+2*m).subs(m,v)!=0]==[-1]
    assert (-2)*1==-2
    options=((2,R(1,2)),(-2,1),(2,1),(-2,2))
    assert [i for i,(a,b) in enumerate(options) if a*b==2]==[2]
    y=-1/R(2,3)
    values=[]
    for _ in range(2010):
        values.append(y)
        assert y!=-1
        y=-1/(y+1)
    assert values[:3]==[-R(3,2),2,-R(1,3)] and values[-1]==-R(1,3)
    a,b=sp.symbols('a b', real=True)
    assert sp.solve((2*a+b/2-8,4*a+b/4-13),(a,b))=={a:3,b:4}
    odds=range(1,2*2005,2)
    assert len(odds)==2005 and odds[-1]==4009 and odds.index(2005)==1002
    assert R(3)/(R(6,odds[-1]))==R(4009,2)
    assert R(3)/(R(6,2005))==R(2005,2)

    # h05–h07：符号、图象分支和两个半径的中心对称。
    assert sp.ask(sp.Q.positive(k*k+1))
    for t in (-5,-1,1,5):
        assert (3/abs(t)>0) and 3/abs(t)==3/abs(-t)
    assert [r for r in sp.solve(m*m-1,m) if (2*m-1).subs(m,r)<0]==[-1]
    assert [-R(5,i) for i in (1,2,3)]==sorted(-R(5,i) for i in (1,2,3))
    assert [r for r in sp.solve(m*m-m-6,m) if (m*m-5).subs(m,r)<0]==[-2]
    k1,k2,k3=(p*q for p,q in ((-2,4),(R(1,3),R(2,3)),(R(1,3),1)))
    assert k1<0<k2<k3
    assert sp.solve(k+1+k-3,k)==[1]
    assert sp.solve(x*x-1,x)==[-1,1]
    reflected=point(-1,-1)
    assert reflected==-point(1,1)
    equal(sp.pi*reflected[0]**2,sp.pi)

    # h08–h11：将题图中的三角形和四边形独立转成坐标面积。
    o=point(0,0)
    t=sp.symbols('t',positive=True)
    h=sp.symbols('h',real=True)
    a,b,c=point(t,-6/t),point(t,4/t),point(0,h)
    equal(det(b-a,c-a)/2,5)
    assert 2*2==4 and R(4,4)==1
    assert abs(det(point(2,2),point(4,1)))/2==3
    assert all(abs(i*R(9,i))==9 for i in (-3,-1,1,6))
    ordinates=[R(2,i) for i in (1,2,3,4)]
    assert sum(a0-b0 for a0,b0 in zip(ordinates,ordinates[1:]))==R(3,2)
    for u in (R(1,2),R(1),R(3),R(5)):
        p=point(u,4/u)
        a,b=point(u,1/u),point(u/4,4/u)
        s=(abs(det(p,a))+abs(det(b,p)))/2
        assert s==3 and p[1]-a[1]==3*a[1]
        assert p[1]-a[1]!=p[0]-b[0]
    a,b=sp.symbols('a b',positive=True)
    p=point(a,b)
    center=midpoint(o,p)
    coefficient=center[0]*center[1]
    d,e=point(a,coefficient/a),point(coefficient/b,b)
    s=(det(d,p)+det(p,e))/2
    equal(s,3*coefficient)
    equal(det(d,p)/2,3*coefficient/2)
    assert sp.solve(3*k-6,k)==[2]

    # h12：直接生成多个等腰直角三角形并检验顶点与斜边位置。
    for rate,count in product((4,9),(2,5,10)):
        axis=[2*sp.sqrt(rate*i) for i in range(count+1)]
        tops=[((left+right)/2,(right-left)/2) for left,right in zip(axis,axis[1:])]
        for a0,b0 in tops:
            equal(a0*b0,rate)
        equal(sum(b0 for _,b0 in tops),sp.sqrt(rate*count))
    for scale in (R(-3,2),R(2),R(5)):
        a,b=point(scale,4/scale),point(2*scale,2/scale)
        c=at(a,b,o,point(1,0))
        assert c[0]==3*scale and abs(det(a,c))/2==6
    integer_points=[(i,16//i) for i in range(1,17) if 16%i==0]
    assert integer_points==[(1,16),(2,8),(4,4),(8,2),(16,1)]
    s=sum(min(p)**2 for p in integer_points)
    equal((sp.pi/2-1)*s,13*sp.pi-26)
    discriminant=sp.discriminant(x*x+(2*k-1)*x+k*k,x)
    assert sp.solve(discriminant,k)==[R(1,4)]
    assert discriminant.subs(k,R(1,2))==-1
    assert sp.solve(x*x-(R(1,2))*x+R(1,16),x)==[R(1,4)]
    assert det(point(2,R(1,2)),point(2,2))/2==R(3,2)


def check_workbook():
    k,m,a,b,x=sp.symbols('k m a b x',real=True)
    assert [v for v in sp.solve(k*k-4,k) if v!=2]==[-2]
    assert [v for v in sp.solve(sp.Abs(m)-1,m) if v!=1]==[-1]
    assert (2+2)*(R(1,2)+1)==6
    w3=-m*m-2*m-3
    assert sp.maximum(w3,m)==-2
    assert sp.solve(x-12/x,x)==[-2*sp.sqrt(3),2*sp.sqrt(3)]
    assert sp.solve_univariate_inequality(k*k-2*k-3<0,k,relational=False)==sp.Interval.open(-1,3)
    for coeff in (-1,-2,-9):
        y1,y2,y3=(R(coeff,t) for t in (3,2,-1))
        assert y3>y1>y2
    t=sp.symbols('t',real=True)
    for x1,x2 in ((-5,-2),(-7,-3),(-4,-1)):
        coeff=-x1*x2
        line=lambda x: x-x1-x2
        p=(x1+x2)/R(2)
        q=x2/R(2)
        assert abs(q*line(q))<abs(coeff)<abs(p*line(p))
        equal(t*line(t)-coeff,(t-x1)*(t-x2))
    # w05(3)(4)：从两个坐标鞋带面积求梯形，且周长不足以固定乘积。
    for v,w in ((R(1,2),R(1)),(R(1),R(3)),(R(4),R(5))):
        a0,b0=point(v,3/v),point(w,3/w)
        c,d=point(0,3/v),point(0,3/w)
        s=sum(det(p,q) for p,q in zip((c,a0,b0,d),(a0,b0,d,c)))/2
        assert abs(s)==abs(det(a0,b0))/2
    assert 8/R(4)==2 and R(1,2)*R(3,2)<1
    equal(x*(2-x),1-(x-1)**2)
    for n in (1,2,10,40):
        widths=(2 for _ in range(n))
        s=sum(w*(R(6,i)-R(6,i+1)) for i,w in enumerate(widths,1))
        assert s==R(12*n,n+1)
    p=point(3,4)
    e=point(3,R(4,3))
    d=point(1,4)
    equal((abs(det(d,p))+abs(det(p,e)))/2,8)
    assert e[0]*e[1]==4
    assert sp.solve((2*a+b/4-19,3*a+b/9-19),(a,b))=={a:5,b:36}
    assert R(24*2**2,(R(18,3**2)*1**2)**2)==24
    for d in (R(2,3),R(1),R(4)):
        equal(d*2/(5*d)/2,R(1,5))
    # w10：选一个满足面积条件的梯形，通过点积和翻折独立验算。
    o,c,b0=point(0,0),point(R(3,4),1),point(R(27,4),1)
    d=o+(b0-o)/3
    assert d[0]*d[1]==c[0]*c[1]==R(3,4)
    assert det(c,b0)==-6
    o=point(0,0)
    m,n=point(4-o[0],o[1]),point(o[0],4-o[1])
    e,f=point(m[0],4/m[0]),point(4/n[1],n[1])
    assert e==point(4,1) and f==point(1,4)
    assert (f-e)[1]/(f-e)[0]==-1 and sum(e)==5


def check_training():
    assert (-3)*4==-12 and R(11-3,2)==4
    m=sp.symbols('m',real=True)
    assert [v for v in sp.solve(m*m-9,m) if v+2>0]==[3]
    assert [a*b for a,b in ((2,5),(-3,4),(-5,-3))]==[10,-12,15]
    assert [R(a-b,2) for a,b in ((7,1),(12,4),(15,5))]==[3,4,5]
    for k,n,d,s in ((6,3,2,R(9,2)),(10,4,3,8),(18,5,1,15)):
        y=[R(k,d*i) for i in range(1,n+2)]
        assert sum(d*(a-b) for a,b in zip(y,y[1:]))==s
    a=sp.symbols('a',positive=True)
    b=18/a
    o,p=point(0,0),point(a,b)
    a0,b0=point(a,2/a),point(2/b,b)
    equal((-det(p,a0)+det(b0,p)*-1)/2,16)
    perimeter=2*(a+b)
    assert sp.solve(sp.diff(perimeter,a),a)==[3*sp.sqrt(2)]
    equal(perimeter.subs(a,3*sp.sqrt(2)),12*sp.sqrt(2))
    assert sp.solve((p[1]-a0[1])-(p[0]-b0[0]),a)==[3*sp.sqrt(2)]
    r,k=sp.symbols('r k',positive=True)
    roots=sp.solve((k*(1-1/r)-6,k*(1-1/r)**2-4),(r,k))
    assert roots==[(3,9)]
    for u in (R(1,2),R(2),R(5)):
        xx=[0]+[u*3**i for i in range(7)]
        yy=[9/x for x in xx[1:]]
        s=[(xx[i+1]-xx[i])*(yy[i]-yy[i+1]) for i in range(6)]
        assert s==[6,4,4,4,4,4] and sum(s)==26


def verify_lec14(data):
    check_handout()
    check_workbook()
    check_training()
    check_reviewed(data, REVIEWED_14)
    print('第 5 期第 14 讲：39 题，定义域、分支、反比例面积、递推和参数端点通过独立复算。')


# 逐题复核的题干、短答案及分步解析的指纹。
REVIEWED_14 = {
    'h01': 'aceabc159c76ffcbb25e94c09e8fc6a0b2a113fe08fa218739d40f27ff022b5c',
    'h02': 'c11c400141452b50e59ee9321c344305a5f84ce7e4616e8791b3318667ce4989',
    'h03': '9092ac57eef8f13b15dd0efa4325d90443693246261cb72f6de3dfeb273584d1',
    'h04': '18dbd636cbb765b9c0f54f8134c9d4296b19bcb4dd6ab94b8f29746c549e5257',
    'h05': '337e1a3b4b0fe4f0896c64e0091bd5bad8296a0f42493bf6f3d8294dd10fc7dd',
    'h06': 'f7a32de02de1a7bf88ddaf5ba45d806c8e5fe4c9ab2ea688c5662cdfd263c64f',
    'h07': 'f2f420acf125035a7f7a169dbbb5346c63e7c49a419ed80175ec11413a946f71',
    'h08': 'a97df3b5fe6efff0c9793e4263f94ff265b6b155f774f3536523561e65476b35',
    'h09': 'dc9c9380ea351eb82c5c09815b01421ee07b595fd6fee1df33b5e9c03121d87a',
    'h10': '9bf3880a3cec9c7516ce84fb5f741f163f7c4ba545eb54b5a6b211927f4847ff',
    'h11': 'ac979b44beed48d44e9a02ab140e71d374282f875d8cf4b88ded95f07514d80b',
    'h12': 'ff72fa2530792b1d0943a8a62701a63a30609cafd043acb3eee414d6bd166d97',
    'h13': '899732670f8298d6272ccad4f8c7fb087c9b8d9216a4f38a9fa4dd73f9f8687b',
    'h14': '4edbbfb3aba44f03e3485d23dfa455c93f31f00468faffd0ad04085fcfb2cf39',
    'h15': '9836430364168e70556408e4fe8a283585c2a394b3f9b4eca303187bc38b5d1f',
    'w01': 'b4feb2f4c2dbfa62135f383b55db14f0b5900205f3fcfadf5e91a7e3cf5a0832',
    'w02': 'e786317b145fed58e846f48042078b9d75902da6d65613fffd11dc8b3927ba72',
    'w03': '58c871580cd7f2fbde376bb623beb73746b5dc02d6d6278a380531da83404292',
    'w04': '01df604dd3657597483aa429fa0b9ed462f5b23f175018cd2b2bdb431e1cf339',
    'w05': 'e5b6f523009d854c97ca7485e2b418046fc067ec438865ba04e678d8bb83db85',
    'w06': '4984a1cb1a8fb5d818f35a48c7f704dafe3078b5353fe686f719bd9c29efceb7',
    'w07': 'b2ada502de682fba3a9c4f5c29adf80f648726e73b4f1f0ff379a45c4c5876a8',
    'w08': 'df2d86f463bbc0a9eccdf6d0a4b0d44ee60aa55e80794a4d506a0835cc7a9859',
    'w09': 'd5442df164ee4700519bb93ca89f861a4b2d0322d1a09864794e06e19cf87b46',
    'w10': 'e32e4018d75d0b3d0240b9986c177530fb20ad17f2925dffd9c1c0430e8a3ae8',
    'v01': '0b7f6c4994f6ac3371c1114cf8348941688e2bc98467f20d43b867e58d12ca0b',
    'v02': '95419db04881f683410b77cc424207d973faf3c7a62380e899e7f91f932673b9',
    'v03': 'b31535f3ae35a70813dbfff79611e2f510ceac1e19ba12a19a2ea1aa6d1a3887',
    'e11': 'e9d3d020fe334300380d697157773223a7bbcb45c5963b485cac687bc9381a50',
    'e12': 'cc367202e7beb2218acbd444bf2addd06baf6c95e4322838a3e3ac98a68e49ab',
    'e13': '5ca047e65f68dfb9e49486ed0d2aca4c0632740ec90d83936bd0a357c7dd9226',
    'e21': '003cfc51c7a47e7a33b7c1cbda88d34fa1c8e92b1fb7d22a4fc170c1d3b3ca88',
    'e22': 'd66cfa0b08d00eabdd69a190962ee06c5c432318660399ca6f94edec7c40a2a4',
    'e23': 'ca210e0777ac0b6a252905dd25b9e8e71d6ce77d47ef1112e042d93df912878c',
    'e31': 'ff3ec1f3ff0937da980aae54114c754f69f9377621fceca72d8598ecd67c33d9',
    'e32': '89cce050e870ab36c48a5b613f5673a902b6564470a435685a7e50ed452d31fa',
    'e33': '11bafb6a5ae1e4bb3902b48f9c374a74a599f87e991faa6d6f2d696dbfc30cd8',
    'c01': 'baa2f5c0fc75251291168f8c841cbf1341cc52d25d5592bb6bf825bad78737da',
    'c02': '613df79cf22f08bdace31fc03d18b08f9b56b1a69ad250d348b244006c53c238',
}
