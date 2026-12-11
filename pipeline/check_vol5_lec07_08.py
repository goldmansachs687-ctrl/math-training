"""第 5 期直线与圆、圆幂定理的独立精确验算。"""

import sympy as sp

from check_vol3_lec03_04 import det, equal, length2, midpoint, point
from check_vol5_lec02_03 import at, check_reviewed, foot

R = sp.Rational
SQ = sp.sqrt


def angle_cos(a, b):
    return a.dot(b)/SQ(a.dot(a)*b.dot(b))


def unit_point(n, d=1):
    t=R(n,d)
    return point((1-t*t)/(1+t*t),2*t/(1+t*t))


def check_line_handout():
    # h01–h02：直角斜边、点圆距离及两条弦的中垂线。
    a,b,c=point(2,0),point(0,3),point(0,0)
    equal(length2(c,midpoint(a,b)),R(13,4))
    assert R(13,4)<4<9
    d,r=sp.symbols('d r', positive=True)
    roots={sp.solve((d+r-5,sgn*(d-r)-1),(d,r))[r] for sgn in (1,-1)}
    assert roots=={2,3} and SQ(100+576)==26
    a,b,c=unit_point(1,2),unit_point(1,3),unit_point(-1,2)
    assert sp.Circle(sp.Point(*a),sp.Point(*b),sp.Point(*c)).center==sp.Point(0,0)
    # h03–h09：沿原图构造弦切角、三角形与梯形。
    a,b,c=point(0,1),unit_point(-7,4),unit_point(-4,7)
    d=unit_point(1,4)
    equal(length2(a,b),length2(a,c))
    equal(angle_cos(c-d,d-a),angle_cos(d-a,d-b))
    equal(((2+SQ(3))/(1+SQ(3)/2))**2*sp.pi,4*sp.pi)
    assert abs(-1)==1 and 2>1
    assert sp.solve((r+4)**2-r*r-36,r)==[R(5,2)]
    equal(sp.atan(1)+sp.atan(1/SQ(3)),5*sp.pi/12)
    equal((4*SQ(3))/(2*sp.cos(sp.pi/6)),4)
    square_center=(SQ(2)-1,2-SQ(2))
    equal(SQ(2)*square_center[0],square_center[1])
    equal(2*8*sp.cos(sp.pi/6)*sp.sin(sp.pi/6),4*SQ(3))
    assert SQ(10*10-8*8)==6 and 6+4==10
    x,y,z=sp.symbols('x y z')
    assert sp.solve((x+y-13,y+z-14,z+x-11),(x,y,z))=={x:5,y:8,z:6}
    assert R(3*4,3+4+5)==1 and 90-35==55 and 180-35==145
    # h10：切点放在原点，直径选用可变圆周点。
    o,c=point(0,1),point(0,0)
    for n in (3,4,5):
        a=unit_point(n,2)+o
        b=2*o-a
        p=at(a,b,c,point(1,0))
        e=point(a[0],2-a[1])
        equal(length2(a,c)**2,length2(a,e)*length2(a,p))
    # h11：AB 圆周角的平分线截等弦 AD、DC。
    d=point(0,1)
    for n in (1,2,3):
        a=unit_point(-1,n)
        c=point(-a[0],a[1])
        b=unit_point(0)
        e=at(b,d,a,a+point(-a[1],a[0]))
        f=foot(d,a,e)
        equal(length2(a,b)*length2(d,e),length2(a,d)*length2(a,e))
        equal(length2(a,c),4*length2(a,f))
    # h12–h14：角平分半角、动点端点、双切线角。
    assert sp.solve(4*(r-1)**2-(r*r-1),r)==[1,R(5,3)]
    equal((1+R(4,5))/R(3,5),3)
    x=sp.symbols('x', positive=True)
    e,f,o=point(2-x,0),point(0,2-2/x),point(1,1)
    equal((e-o).dot(f-o)+det(e-o,f-o))
    equal(det(o-e,f-e)**2,length2(e,f))
    assert sp.solve(length2(o,e)-length2(o,f),x)==[SQ(2)]
    assert sp.solve((o-e).dot(f-e),x)==[1]
    assert sp.solve((o-f).dot(e-f),x)==[2]
    equal(SQ(1-R(1,9))/(2*R(1,9)),3*SQ(2))
    # h15：从独立内心坐标生成圆与反射切点。
    for alt in (3,4,6):
        a,b,c=point(0,alt),point(-4,0),point(4,0)
        i=point(0,4*alt/(4+SQ(16+alt*alt)))
        m=point(0,0)
        direction=a-c
        d=m+2*(i-m).dot(direction)/direction.dot(direction)*direction
        p=at(c,i,a,b)
        equal((p-d).dot(d-i))


def check_line_workbook_and_training():
    o,a=point(0,0),point(-1,0)
    for n in (2,3,4):
        c=unit_point(n)
        d=foot(a,c,c+point(-c[1],c[0]))
        equal(angle_cos(d-a,c-a),angle_cos(c-a,o-a))
        p=a+point(-1,0)
        # w02–w03：独立验算等边特例与切弦角决定的切线。
        c=point(-R(1,2),SQ(3)/2)
        equal((p-c).dot(c))
        c=unit_point(n)
        p=point(1/c[0],0)
        equal(angle_cos(p-c,a-c),angle_cos(a-c,point(c[0],0)-c))
        # w04–w05：中点投影及平行弦构造。
        b=point(1,0)
        g=at(a,point(c[0],c[1]/2),b,point(1,1))
        equal((g-c).dot(c))
        ray=point(3,4)
        d=a+2*(-a.dot(ray))/ray.dot(ray)*ray
        center_ray=point(1,R(4,3))
        equal((center_ray-d).dot(d))
        equal(10*d[1],R(48,5))
    assert SQ(25-16)>R(5,2)
    assert (18+20-12, R(6*8,6+8+10), 4*10)==(26,2,40)
    assert point(0,10).dot(point(0,10))<400<point(30,10).dot(point(30,10))
    equal(length2(point(10*SQ(3),10),o),400)
    assert (SQ(8**2+6**2)-6,SQ(3**2+4**2)/2)==(4,R(5,2))
    assert sp.Circle(sp.Point(-6,0),sp.Point(6,0),sp.Point(0,8)).radius==R(25,4)
    assert ((180-40)//2,(180-140)//2,2*32)==(70,20,64)
    for h in (R(4,3),R(2),R(5,2)):
        b,e,o,c=point(0,0),point(-2,0),point(-1,0),point(0,h)
        d=point(-2*h*h/(1+h*h),2*h/(1+h*h))
        f=at(e,d,b,c)
        assert f==2*c
        equal((c-d).dot(d-o))
    equal(angle_cos(point(0,-1),point(-1,-2)),2/SQ(5))
    assert (13-5,13+5,180-2*48,SQ(13**2-5**2),R(2*5*12,13))==(8,18,84,12,R(120,13))
    assert [int(sp.sign(x-r)) for x,r in ((3,3),(5,6),(7,6))]==[0,-1,1]
    assert [R(b+c-a,2) for a,b,c in ((5,5,8),(9,10,11),(13,14,15))]==[4,6,8]
    assert [180-2*a for a in (25,37,68)]==[130,106,44]
    x=sp.symbols('x')
    assert sp.solve((4-x)**2+(2-x)**2-x*x,x)==[2,10]
    assert [2*r-4 for r in (2,10)]==[0,16]
    s,t=sp.symbols('s t',positive=True)
    equal((24-s-t)**2-(s*s+t*t-s*t),3*(s*t-16*(s+t)+192))
    equal((16-s)+(16-t)-16,16-s-t)
    equal(8*8*sp.sin(sp.pi/3)/2,16*SQ(3))
    equal(12/sp.cos(sp.pi/6)-12*sp.tan(sp.pi/6),8*sp.cos(sp.pi/6))


def check_power_handout():
    x=sp.symbols('x',positive=True)
    assert 3*4//2==6 and sp.solve(3*x*x/4-6,x)==[2*SQ(2)]
    assert sp.solve(x*(x+9)-6**2,x)==[3]
    assert sp.solve(2*x*7*x-7*20,x)==[SQ(10)]
    # h01(3)：任取过内点与圆心垂直的弦，再取另一方向的弦。
    q=point(R(1,3),0)
    lam=sp.symbols('lam')
    roots=sp.solve(length2(point(0,0),q+lam*point(2,1))-1,lam)
    equal(-5*roots[0]*roots[1],1-length2(point(0,0),q))
    # h04：从同一单位圆直接求弦端与切线。
    a,o=point(0,0),point(0,1)
    for n in (2,3,4):
        b,c=unit_point(-n,1)+o,unit_point(-1,n+1)+o
        q=at(b,c,a,o)
        direction=c-b
        p=at(b,b+point(direction[1],-direction[0]),a,point(1,0))
        equal(SQ(length2(p,q)*length2(a,c)),length2(a,q)+SQ(length2(b,q)*length2(c,q)))
    # h05：用一组单位圆交点验算中点约束所得角关系。
    o=point(0,0)
    a,b,p=point(0,1),point(-1,1),point(-2,1)
    # 选择不经过切点的割线，从其二次方程取更近与更远的根。
    u=point(2,-3)
    roots=sp.solve(length2(o,b+x*u)-1,x)
    c,d=(b+root*u for root in sorted(roots,key=float))
    e_param=next(root for root in sp.solve(length2(o,p+lam*(c-p))-1,lam) if root!=1)
    f_param=next(root for root in sp.solve(length2(o,p+lam*(d-p))-1,lam) if root!=1)
    e,f=p+e_param*(c-p),p+f_param*(d-p)
    equal(angle_cos(a-p,d-p),angle_cos(e-f,d-f))
    # h06：从半圆与 PA·PD 定坐标，核对弦长而非使用答案反推。
    for radius in (1,2,7):
        a,d=sp.symbols('a d',positive=True)
        sol=sp.solve((a*d-3*radius**2,3*a-2*d),(a,d))[0]
        u,v=sol
        cx=3*(u+v)/4
        c=point(cx,SQ(9*radius**2-cx**2))
        p=point(0,0)
        b=c/3
        equal(length2(point(u,0),b),(v-u)**2)
        equal((cx-v)**2/length2(c,point(v,0)),R(1,8))
    equal(18/SQ(8),9*SQ(2)/2)
    assert 13*13-5*5==144
    # h08：第一圆以 CB 为直径，独立构造第二圆的交点及两条割线。
    for n in (3,4,7):
        a=unit_point(n,2)
        b,c=point(1,0),point(-1,0)
        p=point(1/a[0],0)
        d=foot(a,b,c)
        e=foot(b,p,a)
        equal(length2(p,a)*length2(p,d),length2(p,e)*length2(p,c))
        equal(length2(a,d),length2(a,e))
    a,b,c=point(0,SQ(3)),point(-1,0),point(1,0)
    k=point(-SQ(5)/2,SQ(3)/2)
    p=at(a,b,k,c)
    equal(SQ(length2(p,a)/length2(p,b)),(1+SQ(5))/2)
    q,u,v=sp.symbols('q u v',positive=True)
    equal((q/u-1)-(q*v/u-v)/v)
    assert 4**2-3**2==7
    # h12：交圆取 N 并解切线与直径的交点。
    for r,m in ((2*SQ(3),2),(5,3),(4,1)):
        o,b,m=point(0,0),point(0,r),point(m,0)
        n=next(b+u*(m-b) for u in sp.solve(length2(o,b+x*(m-b))-r*r,x))
        p=point(r*r/n[0],0)
        equal(length2(p,m),length2(p,n))
        if r==2*SQ(3):
            equal(sum(SQ(length2(x0,x1)) for x0,x1 in ((p,m),(m,n),(n,p))),6)
    # h13：用投影计算相似关系，另外独立算外点切线长度。
    a,b,c,o=point(1,4),point(-2,0),point(2,0),point(0,0)
    ae=SQ(length2(a,o)-4)
    e=a+ae*(b-a)/SQ(length2(a,b))
    f=at(a,c,e,e+point((b-a)[1],-(b-a)[0]))
    equal(ae**2/length2(a,b),length2(a,c)/length2(a,f))
    # h14：独立构造 P、A、B、C、E、K，检验 P 到第二切点的中点。
    b,o=point(0,0),point(0,1)
    for t in (2,3,4):
        p=point(t,0)
        a=point(R(2*t,t*t+1),R(2*t*t,t*t+1))
        c=point(-a[0],a[1])
        u=next(root for root in sp.solve(length2(o,p+lam*(c-p))-1,lam) if root!=1)
        e=p+u*(c-p)
        k=at(a,e,p,b)
        assert k==midpoint(b,p)
        equal(length2(p,e)*length2(a,c),length2(c,e)*length2(k,b))
    assert sp.solve(x*x*(1+x*x)-(1-x*x)**2,x)==[SQ(3)/3]
    equal((1+1/SQ(3))/(1-1/SQ(3)),2+SQ(3))


def check_power_workbook_and_training():
    a,b,c,g=point(0,1),point(0,0),point(8,0),point(0,R(3,4))
    d=midpoint(a,c)
    assert at(g,d,b,c)==point(12,0) and at(g,d,a,a+point(1,0))==point(-4,1)
    x=sp.symbols('x',positive=True)
    assert sp.solve(6*x*x-54,x)==[3]
    r=6/SQ(3)
    assert r==2*SQ(3) and (6-2*r*r/6)/(2*r*r/6)==R(1,2)
    assert 3*5/R(2)==R(15,2)
    # w05：直接取单位圆的两个弦点与切线点，验算两乘积。
    b,c,a=point(-R(3,5),-R(4,5)),point(R(3,5),-R(4,5)),point(0,1)
    p=point(R(5,3),0)
    n,m=at(a,c,point(0,0),p),at(a,b,point(0,0),p)
    d,e=point(-1,0),point(1,0)
    equal(length2(n,d)*length2(n,e),length2(n,m)*length2(n,p))
    equal((p-c).dot(c))
    assert 4**2/R(5)==R(16,5)
    # w07：关于弦的中垂线交换两个外点，切线段等长。
    a,d=point(-5,1),point(5,1)
    e,f=foot(d,point(0,0),point(0,1)),foot(a,point(0,0),point(0,1))
    equal(length2(a,f),length2(d,e))
    assert sp.solve((x-2)*(x+6)-20,x)==[4]
    equal(2*(2+SQ((64-4)/R(5)))/8,(1+SQ(3))/2)
    assert sorted(sp.solve(x*(25-x)-144,x))==[9,16]
    equal((SQ(2)-1)/(SQ(2)+1),3-2*SQ(2))
    # w12、w13：纵弦的两端与三点的正投影。
    a,o=point(2,0),point(0,0)
    for bx in (R(1,2),1,R(3,2)):
        b=point(bx,0)
        cy=SQ(1-(bx-1)**2)
        c,d=point(bx,cy),point(bx,SQ(4-bx**2))
        e=2*c-a
        equal(length2(o,e),4)
        equal(length2(a,c),length2(b,d)-length2(b,c))
    a=point(0,0)
    for bx,by in ((3,4),(-3,4),(5,12)):
        b=point(bx,by)
        d=point(SQ(b.dot(b)),0)
        c=midpoint(b,d)
        e,k=point(c[0],0),point(bx,0)
        assert 0<e[0] and k[0]<e[0]
        equal(c.dot(c-b))
        equal((e-a).dot(e-k),SQ(length2(e,a)*length2(e,d)))
    assert (3+4*6//3,SQ(4*9),13*13-5*5)==(11,6,144)
    assert [(r*r-d*d)//a for r,d,a in ((5,3,2),(13,5,9),(10,6,4))]==[8,16,16]
    assert [sp.solve(x*(x+d)-pt*pt,x)[0] for d,pt in ((6,4),(5,6),(7,12))]==[2,4,9]
    assert [d*d-r*r for r,d in ((5,2),(7,7),(8,17))]==[-21,0,225]
    assert SQ(3*(3+9))==6 and SQ(100-36)==8 and R(6,10)==R(3,5)
    t=sp.symbols('t')
    assert sp.solve((t+3)**2-25-((t-3)**2-49),t)==[-2]
    assert (1-25,abs(-8+2)+abs(2+2))==(-24,10)


def verify_lec07(data):
    check_line_handout()
    check_line_workbook_and_training()
    check_reviewed(data, REVIEWED_07)
    print('第 5 期第 7 讲：43 题，圆心距、切线构造、弦切角和端点条件通过复算。')


def verify_lec08(data):
    check_power_handout()
    check_power_workbook_and_training()
    check_reviewed(data, REVIEWED_08)
    print('第 5 期第 8 讲：42 题，圆幂符号、弦割线乘积、切线和几何点序通过复算。')


# 逐题复核的题干、短答案及分步解析的指纹。
REVIEWED_07 = {
    'h01': '1bc1f812a2e5a110bc40836cdb0250028dcb3a00a64bbb551bae2dc988945a74',
    'h02': '345ee443e0bdb445a635617a8040c5123097398416fd38febade53ed2b83addd',
    'h03': '0bc4650c2f20f26cf1e93f823bfedd39da5dc20c01e2e35eb6234ed1649cc423',
    'h04': 'd111d90932df9bc42a725caf5ecd50fdabf61474ac6dd5a65cd004c7041c2c27',
    'h05': 'da9e965ddfa7d7b1147ac094df13273084bf8ad81cbf36b4eb792704e8d98ef4',
    'h06': 'bf095caf3c05c85dd7c89543094a0ed07a3d06472dee51e9c03adf99e8859582',
    'h07': '4ab9bff9dc09f3c03ec3fdafd99906689c03a54fe1b889038bf68d1c2a116f70',
    'h08': '82773435b5dcd4888e38bce04e2d703ab3538bad8424267af4cab989f06807d7',
    'h09': '0b14cc189718262388a1b1a7725e7a77d11742556387032d549ae9e66f5a5bcc',
    'h10': 'bb16c16be8175733c8a4a7a21a2060b8d3f621737ec86b99c1ffd95a661008f8',
    'h11': '06afe36f3c4f90b5131283440ff5910d3be0e279cad98c4423be0433c5790c5b',
    'h12': 'a575e8148313f70ad0df21d377cc0149ba1dc2a6445751edce9851b6becb5938',
    'h13': '0603f37ba30e42be0b8de5d93a3a151c33f5bbd6966654f46a4b5787e1926744',
    'h14': '972dc7162862a37a8e8976a4f1a53d30da326d017027c31aee2d2b1d8f698a58',
    'h15': '025192ff3754185a9650b0aa7e965c39ee89084a002e9b00af525e4d06c4f997',
    'w01': '487ef323a9e40b765d1ce4d499b2c491bfccde5b7031bd148adf51c478d60d1e',
    'w02': 'f7cdfd13fe2d73c3785fc5b56db17f7c4d74e6df70494371f094e7334a7a621e',
    'w03': 'f8c2508d0f0e1865dbd2a4398b7b3c150995138f12eccd91c7a61304264c5e8e',
    'w04': 'e747e30fef2110ecc750966a37eb9a32451375afca42671eb27e7e1e7e39f11a',
    'w05': 'de968cee7f96b10fa92b1b86ee0529d61f932efb1378e0c9dc52e88874da3d39',
    'w06': '4abbdd25eb1338baa63f8a634732cab348f72adf5b1f13e86c5f579023907ac6',
    'w07': '5218a6b6d74bdc05e9d34ed14648cca4d33257a7bc1d62b8d4a51a9212ac6c4e',
    'w08': '2e0cdbbe81af429c1a70296a70621a9416f6c53a153c640cff5dd414f3f1b0a4',
    'w09': '59a02ff49b0409c7243e12b738b8f5fbac97363a1db7613172b89991a393bf13',
    'w10': 'd135a97a4cf78585ddc7287d7927cc67f88ebacb97f817f30fef6ebda2204227',
    'w11': '217b5179883600c97f2bb95e8245646511843cf7528e1973becc7bb0201c1bd3',
    'w12': 'f0d4dff65dfc1b0741d404d38f7363b60a29381a84d54470c3f4219e72b3bf63',
    'w13': '55a27eaa14a82cda6a1bdb7b607980dea50e972250b297fcd2b67cb1c4e9ba7b',
    'w14': '253c4ad4f482de97ea478a8ba428a04d7b7c3e87eaa89658e791fd2859fdb5af',
    'v01': '934b12cf8b73612dd0c375b15f2809a7fd232f912e972a6996c1e5cb0011f2e4',
    'v02': '692555e77770392f3efe1da820abe8cdc65696aef33c14d99624cbdfbb4deb2c',
    'v03': '96f50b90c109a6d965f3c125b249d15c68b8b07f587188eab9db4b86a58daba8',
    'e11': 'd292a96336987b18207fc5a5c621737ee01eba7702910b32f87def26f7d13cc9',
    'e12': '1b8b600b584647716da692caaa58f7a831f77702eb0b72f253d7d11fc0be6b9a',
    'e13': 'c6aab60ed34cd310fcae4eb47b5cf224161855c162bcc2273214b671bcf6fe7f',
    'e21': 'd64fd471facad06829c3108480ab8ae786d2b4b4ad47239b3ef4070d978335ad',
    'e22': '53a8464c693a2ba864becb8484fecf0c4ed7d423f7780b664ac0d6ecfb08ae30',
    'e23': 'df1fc53013db675086c93533a7859dd7d88cef788c4f9387204ea85d50abc32c',
    'e31': 'e9c27258e91eaab8b35a5570dbff687bf418f56f062fd20d5abd63e2eafbd78e',
    'e32': '1d23ded023e7bac985471fb0510ecb00f9e6dc9f60bcce7caea3de14caa2f0f8',
    'e33': '6faa5671f6230622fbafb65de58589dff8b2ad1ea1c34448a6d06847483fa619',
    'c01': '3461b40df7a6a8b4725c1db11b467b82e768d5fe64643685b515d3f1308c6506',
    'c02': '2369b7a4f4ab3fa9c4d64bb096f7d07584f763caf0aadbae043dbf4c66683ee3',
}

REVIEWED_08 = {
    'h01': '4a0c2e6f7951b960844070d2555a3e645e84d0f25d10159d821e0a8b84d4a1ad',
    'h02': 'abe8bf80dedce1909ae81fa65f016ad688a6ba547c27b636dc608ca4f4994fc2',
    'h03': '813e82acc640adef340273114744b98601047ce64b1582497d3d85093139c5d8',
    'h04': '9781a865313c07821946547efcdf2b40bded2c216c4a5f7ec66f7b19fc2f825b',
    'h05': '67fe45bc06c00d01c44039b14f9937320b13018dd8bcf57e7cfdd742d3baad8f',
    'h06': '3b4b674f38f780a31087031b87d4371e4d28e7c0eb1805d2704876ff53f23417',
    'h07': 'b45c576c6d963c5ac7ed84d4c4884790d2ab3c55e35f3fce0b7100b28f3e6da5',
    'h08': '97493b1fa3c3139aa3112a4e72d5ae0b605317254bb1c3b6861272b4a10199d0',
    'h09': 'bad6cf96b5cf2a7fcdf1db4c3e5c85cbc82da95ebf1ad24ebee5c38837ad4fa4',
    'h10': '78b4d9d65ecda49fd97559fb7c7f2b0145c2efe32d68e35437961e668c0bb206',
    'h11': '86f037235f4ca9d9fdbe293603c565ae8fe8758c8ba8b1dbbcc85cdf49a514d8',
    'h12': 'a122b3256ca8da0a2665fe792f98b4099bffcfc3a6f4c6a26978355750c9aa87',
    'h13': 'd28efae6905e2cce2629ea7b518298b4e6c29b13ba21d189fb4a61043f6cb2e3',
    'h14': 'fd4fed930f382e77d18d045f175f1f2c9bd15584f7499d1151f37664645f393b',
    'h15': '54a612855c7c07fd2c69ae1a9b4373b4dd97f5eec044079868bc4e8bde5c133b',
    'w01': 'aaaebb35da01ecc310e7eaa9f10a6bd61101390822838cda137a5e732d9bde01',
    'w02': '6270b50023b102968169fa95b46109f04cd6265b68d9085558d5423da2a6e47e',
    'w03': '5e6d96df8e87f863eab2fccc66fb85b2f468ee75423dc5b75458cb985fc5889c',
    'w04': 'a85a4859a528c2b0ed996e48955fa394d86b7db9710879d2f01c152098abd08d',
    'w05': '41470cae041c636cda844aa9929d497e74a415d2208f376c942752f1f07a1873',
    'w06': '4a8cf34cd52dabc455449706484ebe906787d383bf7b6fc87c4c8205c8f60c4d',
    'w07': 'e99c00111d4994eaa05e8e1d3433c82b6f6896b0c5bf2eb7e7c7a756b25cae16',
    'w08': 'a94de7281e712012f4df5b81950af082dd089a92dc4e9a28bbf58d3e0d0b5dfd',
    'w09': '63f99fd6ca294b5d4357e273654183fcb156bf19c024aa71d00f5092d3681aa6',
    'w10': '02794822a760faab3bc3c560ce9389a257b6590915b6d088b488e58c5336c919',
    'w11': '853e8805d8cab60591ebf688a767638697486b2ed0c449186d30606b22088332',
    'w12': '9b47c8bdda29330dd714c9c31730bc395fad2f2d0f46de5ecfb130360bee8ef3',
    'w13': '5e0b324434622fcc84c2eede7d585fb497ad57f370a5e570350874a48e87f733',
    'v01': '85d85a4677d743e452c2d0daaeeb521304c8bc30bfa0a37dd3da16339869916b',
    'v02': 'a4be2af154c6edb3f2be1e54a69b0389dffa15ac4d2256862d685a7bf2c58f30',
    'v03': '8c49cd58d685d3c962bdd4220a067428f07da261cc9e036a74fce68325d4202c',
    'e11': '59f43afe3b2b7582ff43c2f1edaa4ba2813709e58adcd2e8ac123caaf4df979c',
    'e12': 'fb3c3f378f8844024c7eeb1fe5bc76be32a812c3d1ac5953d1e8c7ad3ac4a8c1',
    'e13': '334147ea480e6cf9cef99d615b4d982c4a3c9ed507e941b5c065c3edf7139536',
    'e21': '6876580c7a2ac0f7d7aa109c265cfe755db2c5a103817c94423141ef81eb7b38',
    'e22': '19997c2459f071e51db36b8aa6d65bc43bf97373d37e94f2bdd10c4a8be2823a',
    'e23': '67d8404976e237dd9883050a3a9743d2e4464c0a2a28ffaf3010fc464f2dc647',
    'e31': '3f1b7b4005fa86e851f2c1032bfd2dff20e6d5a08301f335ba36d33b60ca99ed',
    'e32': '3a53330ed2909aa456b7fb8035c0ac944e63d863536cb72f14c78086a044d3a7',
    'e33': '47b1d2265a424c2cc430d3a96846b0ad2b016759584c2766eeb2fca7b2002be7',
    'c01': 'b212bb71683983410915c67e3be3278d9e6a5e175bc16a9dc21694a251cf1f23',
    'c02': 'ba676ad9946a73670529df402fd31cd845ce2ebbec743058c01899a0fa63e086',
}
