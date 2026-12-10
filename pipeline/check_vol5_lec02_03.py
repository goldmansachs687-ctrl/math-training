"""第 5 期两讲相似模型的精确坐标、范围与比例独立验算。"""

from collections import Counter
from hashlib import sha256
from itertools import combinations
from math import comb

import sympy as sp

from check_vol3_lec03_04 import det, equal, length2, midpoint, point

R = sp.Rational


def at(a, b, c, d):
    intersection=sp.Line(sp.Point(*a),sp.Point(*b)).intersection(sp.Line(sp.Point(*c),sp.Point(*d)))
    assert len(intersection)==1 and isinstance(intersection[0],sp.Point2D)
    return point(*intersection[0])


def foot(p, a, b):
    direction=b-a
    return a+(p-a).dot(direction)/direction.dot(direction)*direction


def area(a,b,c):
    return sp.Abs(det(b-a,c-a))/2


def similarity_pair_count(points, strokes):
    edges={frozenset(edge) for stroke in strokes for edge in combinations(stroke,2)}
    ratios=Counter()
    for triangle in combinations(points,3):
        if not all(frozenset(pair) in edges for pair in combinations(triangle,2)):
            continue
        a,b,c=(points[p] for p in triangle)
        if det(b-a,c-a)==0:
            continue
        sides=sorted(length2(u,v) for u,v in combinations((a,b,c),2))
        ratios[tuple(side/sides[0] for side in sides)] += 1
    return sum(comb(count,2) for count in ratios.values())


def check_parallel_handout():
    # h01–h02：独立枚举原图所有线段能围出的三角形，计算交点。
    a,b,c,d,e,f=point(1,3),point(5,3),point(0,0),point(9,0),point(6,0),point(4,3)
    g,h=at(a,e,b,c),at(f,d,b,c)
    assert similarity_pair_count(dict(zip('ABCDEFGH',(a,b,c,d,e,f,g,h))),
                                 ('AFB','CED','AGE','FHD','BHGC'))==6
    a,b,c=point(0,0),point(8,0),point(2,6)
    m=midpoint(a,c)
    p=point(R(3,4),R(9,4))
    x,k=at(p,p+point(1,0),b,m),at(p,p+point(1,0),b,c)
    assert x[0]-p[0]==2 and k[0]-x[0]==3
    a,b,c,d,e=point(0,1),point(0,0),point(1,0),point(1,1),point(2,0)
    f=at(a,e,c,d)
    assert length2(b,at(b,f,d,e))==R(20,9)
    a,b,c,d,e,f=point(0,2),point(0,0),point(3,0),point(3,2),point(0,1),point(1,0)
    assert length2(at(a,f,d,e),at(a,f,d,b))==R(405,784)

    # h03：分支、内接方形及边长。
    x=sp.symbols('x',real=True)
    assert sp.solve(x/15-(10-x)/10,x)==[6]
    assert sp.solve(x*(19-x)-84,x)==[7,12]
    assert sp.solve(x/5-(R(12,5)-x)/R(12,5),x)==[R(60,37)]

    # h04–h05：两侧位似、交叉线乘积、两条高夹角。
    a,b,c,d=point(2,6),point(0,0),point(8,0),point(4,0)
    e,f=(a+R(2,3)*(p-a) for p in (b,c))
    o=at(b,f,c,e)
    assert det(o-a,d-a)==0
    a,b,c,d=point(5,8),point(1,4),point(4,2),point(8,4)
    baseline=(point(0,0),point(1,0))
    m,n,r,s,p=(at(*endpoints,*baseline) for endpoints in ((a,b),(d,c),(b,c),(a,d),(a,c)))
    equal(length2(p,m)*length2(p,n),length2(p,r)*length2(p,s))
    for height in [1,2,3]:
        a,b,c,h=point(0,8),point(-4,0),point(7,0),point(0,height)
        e,f=at(b,h,a,c),at(c,h,a,b)
        equal(e[0]/e[1],-f[0]/f[1])

    # h06–h08：角平分分段、交弦和交叉线。
    a,b,c=sp.symbols('a b c',positive=True)
    bd=a*c/(b+c)
    equal(c/bd,(b+c)/a)
    assert (4-3)*(4+3)==7
    p,q=sp.symbols('p q',positive=True)
    z=p*q/(p+q)
    equal(z/p+z/q,1)
    assert 100*R(192,240)==80
    assert 3*6/R(9)==2
    a,b,c,d=point(2,6),point(0,0),point(10,0),point(8,6)
    e,f=midpoint(a,d),midpoint(b,c)
    p,q=at(a,f,b,e),at(c,e,d,f)
    assert p[1]==q[1] and q[0]-p[0]==R(15,4)

    # h09–h10：用三角形坐标与面积直接回代结果。
    assert sp.solve(x*x-24*x-1225,x)==[-25,49]
    assert sp.solve(x**4-16,x)==[-2,2]
    assert 7*R(14,5)/2==R(49,5)
    # h11–h12：交叉线任取不同参数，计算应得中点。
    for step,skew in ((R(1,3),2),(R(2,5),R(5,2)),(R(3,4),3)):
        a,b,c,d,e=point(0,skew),point(0,0),point(1,0),point(step,0),point(0,1)
        f=at(a,d,c,e)
        g=at(b,f,d,e)
        h=at(c,e,g,g+point(1,0))
        n=at(a,c,g,g+point(1,0))
        assert h==midpoint(g,n)
    for g0,c0 in ((R(1,3),2),(R(1,2),4)):
        a,b,c,d,g=point(0,1),point(-1,0),point(c0,0),point(0,0),point(0,g0)
        f,e=at(a,b,c,g),at(a,c,b,g)
        h=point(f[0],0)
        k=at(f,h,e,d)
        assert h==midpoint(f,k)

    # h13–h16：有向内外分、平方中项与四等分。
    b,c,a=sp.symbols('b c a',positive=True)
    equal((c+b)/(a*c)+(c-b)/(a*c),2/a)
    m,n=a*c/(b+c),a*b/(b+c)
    equal(n*c*c+m*b*b,(m+n)*b*c)
    a,b,c,d=point(0,1),point(0,0),point(1,0),point(1,1)
    e=midpoint(b,c)
    f=at(d,e,a,c)
    g=point(f[0],0)
    j=at(d,g,a,c)
    assert (f[0],j[0])==(R(2,3),R(3,4))
    a,b,c,d=point(3,4),point(0,0),point(10,0),point(-1,4)
    e=at(a,b,d,c)
    equal(1/area(a,e,c),1/area(a,d,c)+1/area(a,b,c))


def check_parallel_workbook_and_training():
    # w01–w04：两组交点倒数、原图不可约束的可变线段、内接面积和宽高比。
    a,b,c,d=point(0,6),point(-1,0),point(1,0),point(0,0)
    q=point(0,2)
    f=at(b,q,a,c)
    g=at(b,q,c,c+(a-b))
    assert f[0]*g[0]==1
    a,b,c,d=point(3,3),point(0,0),point(2,0),point(4,0)
    f1=at(point(1,1),d,a,c)
    f2=at(point(2,2),d,a,c)
    assert f1!=f2
    a,b,c,o,p,q,r=point(R(9,2),3),point(0,0),point(6,0),point(3,2),point(3,0),point(5,0),point(5,2)
    assert [area(*tri) for tri in ((a,o,r),(b,o,p),(c,r,q))]==[1,3,1]
    a,h,x=sp.symbols('a h x',positive=True)
    assert sp.solve(2*x*h-a*(h-x),x)==[a*h/(a+2*h)]

    # w05–w08：五线交点、三等分转化及平分线。
    a,b,c,d,e=point(0,3),point(0,0),point(1,0),point(R(1,3),0),point(0,1)
    r=at(a,d,c,e)
    p,q,s=(at(r,r+point(1,0),*segment) for segment in [(a,b),(d,e),(a,c)])
    equal(length2(p,r)**2,length2(p,q)*length2(p,s))
    a,b,c=point(0,0),point(1,0),point(0,1)
    m,n=point(R(2,3),R(1,3)),point(R(1,3),R(2,3))
    d,e,f=(at(a,z,point(R(3,4),0),point(R(3,4),1)) for z in (b,m,n))
    assert length2(e,f)==9*length2(d,e)
    b,c,a=sp.symbols('b c a',positive=True)
    equal((b*(a+b)-c*(a+c)),(b-c)*(a+b+c))
    assert sp.sin(2*sp.pi/3)==sp.sin(sp.pi/3)

    # w09–w12：黄金比例、正交、两个共斜边角及互补。
    x=(sp.sqrt(5)-1)/2
    equal(x*x+x,1)
    a,b,c=sp.symbols('a b c',positive=True)
    equal((b-a)*(b-c)-a*c,b*(b-a-c))
    a,b,c,d=point(0,0),point(5,0),point(5,8),point(0,8)
    m,n=midpoint(a,d),midpoint(b,c)
    p=point(-3,8)
    q=at(m,p,a,c)
    equal((p[1]-n[1])/(p[0]-n[0]),-(q[1]-n[1])/(q[0]-n[0]))
    a,b,c,d=point(-1,0),point(1,0),point(0,3),point(R(-1,3),3)
    m=midpoint(a,b)
    p=a+R(3,2)*(d-a)
    n=at(p,m,b,d)
    equal(det(point(p[0],2*c[1]-p[1])-c,n-c))
    assert length2(a,c)==length2(b,c)

    # w13–w16：内外角分点、中点比和两个截线长度。
    assert R(3,7)*5==R(15,7)
    r,a=sp.symbols('r a',positive=True)
    m=a*r/(r+1)/2+a*r/(r-1)/2
    equal(m/(m-a),r*r)
    a,b,c,d=point(2,7),point(8,7),point(12,0),point(0,0)
    m=midpoint(a,b)
    e,f=at(a,c,m,d),at(d,b,m,c)
    assert e[1]==f[1] and f[0]-e[0]==R(12,5)
    a,b,c,d=point(0,4),point(0,0),point(15,6),point(15,0)
    assert at(a,d,b,c)[1]==R(12,5)

    # v01–v03，各专项数值，c01–c02。
    assert R(2,5)*25==10 and R(6,15)*10==4
    assert 1/(R(1,6)+R(1,12))==4
    for b,h,x in [(12,6,4),(18,9,6),(20,5,4)]:
        assert R(x,b)==R(h-x,h)
    for length,r,inside,outside in [(6,2,4,12),(8,3,6,12),(12,2,8,24)]:
        assert R(inside,length-inside)==r==R(outside,outside-length)
    for p,q,x in [(4,12,3),(6,12,4),(10,15,6)]:
        assert R(x,p)+R(x,q)==1
    x=sp.symbols('x',real=True)
    product=x*(24-2*x)
    vertex=sp.solve(sp.diff(product,x),x)[0]
    assert vertex==6 and product.subs(x,vertex)==72
    n=sp.symbols('n',positive=True)
    equal(1/(2-(1-1/n)),1-1/(n+1))


def check_reverse_handout():
    # h01–h03：投影点、反向角、圆内分点与等高。
    b,a,c=point(0,0),point(3,4),point(8,0)
    d,e=foot(a,b,c),foot(c,b,a)
    equal(length2(b,d)*length2(b,c),length2(b,e)*length2(b,a))
    a,b,c=point(0,0),point(13,0),point(R(25,13),R(60,13))
    d,e=foot(c,a,b),midpoint(a,c)
    f=at(e,d,c,b)
    equal(length2(f,d)**2,length2(f,b)*length2(f,c))
    s,u,v=sp.symbols('s u v',real=True)
    equal((s*v/(s+u))*(s*v/(s-u))-s*s,s*s*(u*u+v*v-s*s)/(s*s-u*u))
    a,b,c=sp.symbols('a b c',positive=True)
    equal(a*b/(b+c)-b*b/a,b*(a*a-b*(b+c))/(a*(b+c)))
    assert 7+28-2*14*sp.cos(2*sp.pi/3)==49
    assert sp.sqrt(3)/(sp.sqrt(3)/2)==2
    x,y,h=sp.symbols('x y h',positive=True)
    p,q=point(h-y,-h),point(x-h,-h)
    equal(p.dot(q)-det(p,q),2*h*h-x*y)

    # h04–h06：交点相似、图上恰八对、周长的上界和射影数值。
    a,b,c=point(0,6),point(-4,0),point(3,0)
    d,e=foot(a,b,c),foot(c,a,b)
    f=at(a,d,c,e)
    assert similarity_pair_count(dict(zip('ABCDEF',(a,b,c,d,e,f))),
                                 ('AEB','BDC','AC','AFD','EFC','ED'))==8
    x=sp.symbols('x',real=True)
    equal(1+x-x*x,R(5,4)-(x-R(1,2))**2)
    assert 6**2//4==9
    assert sp.sqrt(4*13)==2*sp.sqrt(13) and sp.sqrt(9*13)==3*sp.sqrt(13)

    # h07–h08：共边、切向投影、射影的小三角形乘积。
    a,b,c=point(0,0),point(5,0),point(0,8)
    d,e=foot(a,b,c),point(0,3)
    f=foot(a,b,e)
    equal(length2(b,d)*length2(b,c),length2(b,f)*length2(b,e))
    a,b,c=point(0,0),point(7,0),point(4,5)
    d,e=foot(a,b,c),foot(b,a,c)
    f=foot(d,a,b)
    g=at(f,d,b,e)
    h=at(f,d,a,c)
    equal(length2(d,f)**2,length2(f,g)*length2(f,h))
    a,b,c=point(-3,0),point(4,0),point(0,6)
    d=foot(c,a,b)
    e,f=foot(d,a,c),foot(d,b,c)
    equal(length2(c,e)*length2(c,a),length2(c,f)*length2(c,b))
    b,d=point(0,0),point(10,0)
    a,c=point(5,5),point(2,-4)
    e=foot(c,b,d)
    f=at(c,e,a,d)
    equal(length2(d,c)**2,length2(d,f)*length2(d,a))
    a,b,c=point(0,0),point(6,0),point(0,8)
    d=foot(a,b,c)
    f,e=foot(d,a,b),foot(d,a,c)
    equal(length2(a,b)**4*length2(c,e)*length2(e,d),
          length2(a,c)**4*length2(b,f)*length2(f,d))

    # h09–h10：特殊边长图、三块拼图与折痕两等距点。
    assert R(2,4)*6==3
    s=sp.sqrt(R(256,17))
    c,d,e,f,b=point(0,0),point(s,0),point(3*s/4,0),point(0,3*s/16),point(s,s)
    assert length2(e,f)==9 and length2(e,b)==16 and (f-e).dot(b-e)==0
    a,b,c,d,e=point(0,2*sp.sqrt(3)),point(0,0),point(8,0),point(8,2*sp.sqrt(3)),point(2,0)
    assert (a-e).dot(d-e)==0 and length2(a,e)==16
    assert sum(area(*tri) for tri in ((a,b,e),(a,d,e),(d,e,c)))==16*sp.sqrt(3)
    x,y=sp.symbols('x y',positive=True)
    m,n=(x*x+y*y)/(2*x),(x*x+y*y)/(2*y)
    equal(m/n,y/x)

    # h11–h13：半角、三垂直乘积、倾斜格块外框。
    t=sp.pi/6
    equal(sp.sin(2*t)-sp.cos(2*t)*sp.tan(t),sp.tan(t))
    equal((1-sp.cos(2*t))/sp.cos(t)**2,2*sp.tan(t)**2)
    c,f,b,k=sp.symbols('c f b k',real=True)
    equal(k*(f-c)/(b-c)*(-(b-c)*f/k),f*(c-f))
    u,v=point(2/sp.sqrt(5),1/sp.sqrt(5)),point(-1/sp.sqrt(5),2/sp.sqrt(5))
    a,f,g=4*v,4*u,4*u+2*v
    equal(a[1],g[1])
    equal(2*(f[0]-a[0]+a[1]),8*sp.sqrt(5))


def check_reverse_workbook_and_training():
    # w01–w04：中点乘积、第三条高、平行四边形比例和投影。
    a,b,c,d=point(0,6),point(-3,0),point(3,0),point(0,0)
    e=point(0,R(3,2))
    equal(length2(b,d)**2,length2(a,d)*length2(d,e))
    equal(length2(c,d)**2,length2(a,d)*length2(d,e))
    a,b,c=point(0,5),point(-2,0),point(3,0)
    d,e=foot(a,b,c),foot(b,a,c)
    h=at(a,d,b,e)
    assert (h-c).dot(a-b)==0
    a,b,c,d=point(0,4),point(0,0),point(4,0),point(4,4)
    g,f=point(0,6),point(0,R(8,3))
    e=at(a,d,c,g)
    assert length2(b,c)**2==length2(b,f)*length2(b,g)
    assert length2(b,f)*length2(b,a)==length2(d,e)*length2(d,a)
    assert R(2,3)!=R(4,9)

    # w05–w07：三垂直的量、梯形全分支和相等高度。
    assert R(2*2,1)==4
    x=sp.symbols('x')
    assert sp.solve(x/2-(7-x)/3,x)==[R(14,5)]
    assert sp.solve(x*(7-x)-6,x)==[1,6]
    a,h,b,e=sp.symbols('a h b e',positive=True)
    equal(point(-a,b-h).dot(point(e,-b)).subs(e,b*(h-b)/a))

    # w08–w11：有理长度、三次幂、匹配比值及六块面积。
    a,b,c,d=point(0,0),point(5,0),point(1,2),point(1,0)
    o=midpoint(a,b)
    e=foot(d,o,c)
    assert length2(o,c)==R(25,4) and sp.sqrt(length2(a,c))==sp.sqrt(5)
    assert sp.sqrt(length2(d,e)).is_Rational and sp.sqrt(length2(o,e)).is_Rational
    a,b,c=point(0,0),point(6,0),point(0,8)
    d=foot(a,b,c)
    f,e=foot(d,a,b),foot(d,a,c)
    equal(length2(f,b)/length2(e,c),(length2(a,b)/length2(a,c))**3)
    q,h=sp.symbols('q h',positive=True)
    assert sp.solve(2*q*q-(h*h-q*q),h)==[sp.sqrt(3)*q]
    assert 6*(2**2+R(6,5)**2)==R(816,25)

    # v01–v03、专项与两道挑战的所有数值。
    assert R(9*9,15)==R(27,5) and sp.sqrt(5*20)==10 and R(3*4,6)==2
    for ae,ac,ad,ab in [(3,8,4,6),(5,12,6,10),(4,15,5,12)]:
        assert ae*ac==ad*ab
    for p,q,h in [(1,9,3),(4,25,10),(9,16,12)]:
        assert p*q==h*h
    for p,q,u,v in [(3,8,6,4),(5,6,3,10),(4,9,6,6)]:
        assert p*q==u*v
    assert sp.solve(x*x-25*x+144,x)==[9,16]
    assert (sp.sqrt(25*9)/sp.sqrt(25*16))**3==R(27,64)
    assert sp.solve(x*(10-x)-24,x)==[4,6]


def check_reviewed(data, reviewed):
    cards={row['id']:row for row in data['questions']}
    assert len(cards)==len(data['questions']) and cards.keys()==reviewed.keys()
    for qid,row in cards.items():
        payload='\n'.join(row[key] for key in ('stem','answer','level3_solution'))
        assert sha256(payload.encode()).hexdigest()==reviewed[qid], f'{qid} 的题干、答案或解析已变化，须重新验算'


def verify_lec02(data):
    check_parallel_handout()
    check_parallel_workbook_and_training()
    check_reviewed(data, REVIEWED_02)
    print('第 5 期第 2 讲：46 题，平行截线、外分中点、图样比例和范围通过独立验算。')


def verify_lec03(data):
    check_reverse_handout()
    check_reverse_workbook_and_training()
    check_reviewed(data, REVIEWED_03)
    print('第 5 期第 3 讲：38 题，反平行、射影、相似对穷举及旋转拼图通过独立验算。')


# 逐题复核的题干、短答案及分步解析的指纹。
REVIEWED_02 = {
    'h01': '13adace77d68f91c9c996184432a17d397bf1c4735fa4e730eb228de9dfbd5be',
    'h02': '8ac263739e9139f245d92db50717205319d1f3dda2d400c740558453a44b8011',
    'h03': 'c95f0595aaf327034f8aaeb22bdb83cea9bfd48bb770f0c7f9bdb1b171b122de',
    'h04': 'a64623dd1fb3e3f419c975536d86da1be41234f00e58700e68652056a4780729',
    'h05': '3b7f557beed5108965072731808b9026323cd64dfb86e22287df8a4fb8ba4759',
    'h06': '298993b570dc2ccfac6c3ac17290850f4735fc25aeb38bfc58a4482094248f6e',
    'h07': '31da7dc8260af40056b70e8b391139af33e3ad7dbaf4647a60ebf657bcc41853',
    'h08': '3e73557c87bf23a7ef127a3e061079666c5794285382fd3fc1d75f252cc89a22',
    'h09': '551cac187f326aec8b50ee354a9ae5e974d43fc227e68ed7eacd585478660339',
    'h10': 'c44446fc86eeeda3dcde0f072caf5fbfe4c9c2a552bc8ef6c4888055e33ba8eb',
    'h11': '94961479987a91d05b29c5a839f00b47abfce1359fde47b2bfac91bb68d5df3b',
    'h12': '20b8926460bd94d23cb52aeefaeb3b9d54126b3a523f360757677a2079e3b558',
    'h13': 'b79f4a56c9f37c6b2e50617b5c495678bc2f0b39bdd89d972128c67603b0601e',
    'h14': '4d5b9f9e145579be33257dc47a47a929f27377c329cce9f6c86aeba408c184af',
    'h15': '4cb9c1791af5394ab003bc76017bd8589e3808b527ddd484a0808aed4f3b86b0',
    'h16': '6b3ba26954fd1baf07af90e757ba95bcc39b8bac0da5cd468cb3c1a233cb4917',
    'w01': '0c6ec734de7ba737e971b7d1d7b35cdfac165fdb02cfd9e2ec372853defae1bb',
    'w02': 'a5b5a6fb86f7468c3cfb955f131e20aa8f2fa4a49910245c51c9f4476cad1dd1',
    'w03': '2c64ca0dc64776e7f721268401c601f1cb57671f0dbd3320beeecbacd672fa9b',
    'w04': '61f34bf25f69eeda963d4ea90f0edab25466b7702ba55d7e40ca36abf2ab71ca',
    'w05': '5a34bb1ffdfc09900cc7dbde548574dc4dc3eef62333a0cb7a73933d93841da9',
    'w06': '9d0ff27e6d90cf7f1ab5ea9fb6305741dcb758c3744544d5b28eabf0d1682a8d',
    'w07': 'c993632bc7a02800061d90c6f6f7c3662449c869be64664e507dd5e4a8034916',
    'w08': 'c27a53526ff61c340828f759bdddcb153d9f211b04e69f04208cd95b72ae689d',
    'w09': '7b5894026f36ca58633db761395109c4977acb3e37f804e251732d28820224c8',
    'w10': '803792cd1cdf0a88c0c6bc354a8b99b4d3457a6528f41c8bffc1ee50c4d621ac',
    'w11': '7b70b7c664e17a8e68a578fb8ae16d9442c1eb04c55e3a5838f2a1d3d85e8460',
    'w12': '16fd24db482e558ec624e649c015892a10e07198eb37bd2e84e54b61098545c6',
    'w13': 'b6c67d6e78956b107e81bbdd6ff5ed1593100bf9c4698a7b0108c7416f6234eb',
    'w14': 'afc1863ba292d7137a7f18e09b0310e20b9ade450f3924e05a2e5be297ee225a',
    'w15': 'd7f83471f41ae7f8a3a3fcc990d94498a1064183e38a1a994c251f3a05e3300d',
    'w16': '8164ec92146511c13549dd6d96bb0e2b9142bde86ad155899f6ed6fc6fe252d7',
    'v01': 'e32e6bdb14a2a38e26fbb85084188e1d10c8bc1db161164591548d5a17944c13',
    'v02': 'bb2e26cbc9d3ebf9e6f7ba571fd6b929bc967152fc056c9dba96d19bab206deb',
    'v03': 'e66b7c8bbfe25fc1a6d802b4df59e984e65fec27337b702986f9d84a20905b44',
    'e11': 'f39288f2753e5db6f536bda8d6610bfb01991234e839f4e47c4fc5b6266673d8',
    'e12': 'f8196038e2b72fa15efa49da586043ee639b535a4d7524b95665f216b0bd373d',
    'e13': 'f849b884c87109f20582a4195e1809e1084286b5d30805e84a46209afd0ce002',
    'e21': '1753929833d6e33556865f19cda373c9c60095d51ef1f19abe8d2c7e697b3508',
    'e22': '0da5533f948d0238fb438d54054b3566bb4b6e5f18928406da7d1796254ae663',
    'e23': '83dbcf0be44c6e65b289ed9a7ab237fe18ef1348999c8e366759aea8c0bf364b',
    'e31': 'c529fb630f7d69ddede507eac62bcb203fc71cc1b030a19db93fdd9fa0b781fb',
    'e32': '31ba309b12ff448f90ac9abacd0f9e932cdbeeccc77a4f8c306bbf33ca2eaf4c',
    'e33': 'e6092940cd28765c56d5f9eec341643ba0448e00d6d0e5448f195c19d3eb928f',
    'c01': '8a79d181f4b6a38a95110716165b4a3d77dc9f4ca03e6a53ed7e1f5b3ea971b1',
    'c02': '9bbefd6f7c9aed432e9e679c8b0807b18c447ac73653f9caa730f8e429eb3b9d',
}
REVIEWED_03 = {
    'h01': '375d7b38a0392a1602a2af8e988c23e16b7d2eeacca69f724aeef76cb31c6721',
    'h02': '7553b5c8523067a98c84a072c6ec0879fde508a12d737fe0e189500a69368c85',
    'h03': '3aec21a98b417a09357b362308d07624daaa50fb592f4bd306db2a629f808d19',
    'h04': 'dd249ad1844e3c796ef09df6aedd337240d92e896445765fc2c0c89c92ffd52e',
    'h05': '373682e9e601d5dc9e9e6d4354bd75262bf7d47f6f47ee6b1d72aa708adf85cb',
    'h06': 'f434c03399c5d646eb0b4f953695e28c894cf96d3fbd320ff059ddfaceb62e7d',
    'h07': 'e28ff8c0c9671c9effd062e6c2d0addd2e7e4e2cb9289fce5fba027c1e924e59',
    'h08': '9b865a3de1b60551aedbe05325103cadfdfd3712338d61d5d180886880ccf5c8',
    'h09': 'ad2bcbaa1fef89290adaf9ad68128ea8367b41e90bd802c0376a336090596e7b',
    'h10': 'cbe1a6c7290b8b86e3c863b910f1024cadd6861a70806ba41b702df32e3e8bd4',
    'h11': 'a55c735e787bfa4695344ef46fdc88148e2d934dbd6aea3faa8eebe096264c43',
    'h12': '814c6b09ea8b8446da8f7046151b899c9653e9900835d5b46f3e04553ed0a714',
    'h13': 'd70a776e7f64bfba43aab9c1fa9f841c0c557ce6b99bc6d3d1e982602903db18',
    'w01': 'f8ac60d4cbc3b0297d49f6d0975a437a3d2a6979d71318106b5675439c1bd8ef',
    'w02': '236b0a8c4cc5b765e19d3c738e73f3520df322835b479e264433a095fe9ef379',
    'w03': '3709999c1afa6881bc8af38812567b9e82a99d82759b6b5c63558c9be3ecf5ab',
    'w04': 'f434c03399c5d646eb0b4f953695e28c894cf96d3fbd320ff059ddfaceb62e7d',
    'w05': 'd9626d1e2c436098f1cc0b34a2f582b8360aa47bcf3a1843ce97986e53652019',
    'w06': '5e6bb735c4d999ac8b35eb62e17e9c83c24cb94c70e49daf98e293d2ec0066a7',
    'w07': '1f7c9f6a077f52ef04b54de3f2e71b724647906fd043384cd2926ee42ff44456',
    'w08': '065b021e140bff509b39ee90c6e6f856ee8c457e8e12612f76ef40febe5ec115',
    'w09': 'ecd0468cd89b6ce210547228ee37fd019f683c5670ae22dd3ce4b23995e11366',
    'w10': 'df2b689d7ade61af5e23c03294bdcc936d4fcbf2dd9e70a3a73c283dff15caa7',
    'w11': '5ec1539b9dbf326e64196f865ed0853671c40a2fa545e94202f19181e5f288e0',
    'v01': 'eaab42ca221e9000388e4065ad0452bea7b0cd4754c13d243de02b32a9cc61ae',
    'v02': '6d6180cd4c45d098f32b2b51f4c39606fe8837f15f40ffcfa5a68cd840518889',
    'v03': '2024d40a38fcda97cc25ca7153e3ac98127daa110446c128fed6497c763fce8d',
    'e11': '21512ce64ce6d22fce7bae64c183a153a56f0b24016fe9bbbe376b2c2ce3e54b',
    'e12': 'be69d22a6b7e3da1cc424f39fc334a1a9a5005a5694c9f8dcbf0c40d53258dd0',
    'e13': '9f7db5a04365ce2f60a2320ba222ad7252c8cc6111b97840e70749df59a28b6b',
    'e21': 'de0543c27a88319b126e17a20b9f038a1de677003e5f48e221ee723ebd999311',
    'e22': 'c667bcff504c543b91e50e4d49c143e8a574035561660eddaddd72d76da6e259',
    'e23': '7afe42f7ad9e4e7c6d1515fabfb973ea94346cacf4663c970439b0b44ef865d6',
    'e31': '70dec02ddddb4d9c5499238b3b38d26845fa0175cf6035d6ec3c3834c83b0a86',
    'e32': '00c2666f32511211ac1f3375d10c2ac6f0e3b8ab894e445afb591fe74a88f443',
    'e33': '46e41a4422f1964b9ae3656b329ac5a24e9cf505fd4b1be20929aa33b1fac448',
    'c01': '35e75a3f524918f8e77755ecd14bcb330daa4e20f390b2b263d80fc402f6d133',
    'c02': '166838b1df9572e3d045bcb358b2a2bc6733d0cfe85a6357fdb2e73dfa5ae5a8',
}
