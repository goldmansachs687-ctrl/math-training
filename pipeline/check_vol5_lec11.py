"""独立复算第 5 期第 11 讲的坐标、滚动、读图及函数题。"""

from fractions import Fraction
from itertools import product

import sympy as sp

from check_vol3_lec05_06 import area, verify_answers


def isosceles_axis(a, b):
    t = sp.Symbol("t", real=True)
    center_distance = a*a + b*b
    distances = (center_distance, t*t, (t-a)**2 + b*b)
    candidates = set()
    for i, j in ((0, 1), (0, 2), (1, 2)):
        candidates.update(map(sp.simplify, sp.solve(distances[i] - distances[j], t)))
    return candidates - {0}


def quadrant(x, y):
    if x*y == 0:
        return 0
    if y > 0:
        return 1 if x > 0 else 2
    return 4 if x > 0 else 3


def roll(vertices, count):
    vertices = list(vertices)
    for _ in range(count):
        pivot = max(p.real for p in vertices if p.imag == 0)
        vertices = [pivot - 1j * (p-pivot) for p in vertices]
    return vertices


def first_quadrant_walk(minutes):
    point = 0j
    layer = 0
    while minutes:
        layer += 1
        legs = ((1, 1), (1j, layer), (-1, layer)) if layer % 2 else (
            (1j, 1), (1, layer), (-1j, layer)
        )
        for direction, length in legs:
            advance = min(minutes, length)
            point += advance * direction
            minutes -= advance
            if minutes == 0:
                return point
    return point


def check_handout_coordinates():
    # 用复数的线性运算核对图上的对应点、逆向平移及非原点旋转。
    assert (-2+2j)+(5+3j)==3+5j
    assert (2+3j)-(-1-2j)==3+5j
    a=2-4j
    assert (a.conjugate(),-a.conjugate(),-a)==(2+4j,-2-4j,-2+4j)
    m,k=sp.symbols("m k", real=True)
    assert sp.reduce_inequalities([1-m<0,-2-m<0],m).as_set()==sp.Interval.open(1,sp.oo)
    a,b,c,d=-1+2j,1+4j,2+2j,5+3j
    assert (b-a,c-a,d-a)==(2+2j,3,6+1j)
    assert (b,-c)==(1+4j,-2-2j)
    eligible=[i for i in range(-12,13) if quadrant(i+1,1-2*i)==1]
    assert eligible==[0]
    p=-eligible[0]-1+(1-2*eligible[0])*1j
    assert (abs(p.imag),abs(p.real))==(1,1)
    reflected=lambda value: 1j*value.conjugate()
    assert reflected(5+3j)==3+5j and reflected(-2+5j)==5-2j
    a,b=sp.symbols("a b",real=True)
    assert (sp.I*(a+b*sp.I)).expand()==a*sp.I-b
    assert 1+1j-1j*((2+4j)-(1+1j))==4

    assert isosceles_axis(2,1)=={-sp.sqrt(5),sp.sqrt(5),4,sp.Rational(5,4)}
    assert isosceles_axis(1,2)=={-sp.sqrt(5),sp.sqrt(5),2,sp.Rational(5,2)}
    assert area(0,9,7+5j)+area(0,7+5j,2+7j)==42
    a,a1,o,b=-2-2j,-3-1j,0j,4+2j
    shift=a-a1
    assert (shift,o-shift,b-shift,area(a,o,b))==(1-1j,-1+1j,3+3j,2)

    assert first_quadrant_walk(2011)==44+13j
    a,b=1+3j,2+0j
    for _ in range(5):
        a,b=2*a.real+a.imag*1j,2*b.real+b.imag*1j
    assert (a,b)==(32+3j,64+0j)


def check_handout_graphs():
    # 逐题用竖线检测、折点数值与分段重叠长度核对原图选项。
    assert len({y for y in (-1,1) if 0**2+y*y==1})==2
    positive_water_shapes=(
        (Fraction(2,5),Fraction(9,10),Fraction(1,2),Fraction(17,20)),
        (Fraction(2,5),Fraction(9,10),Fraction(1,5),Fraction(17,20)),
    )
    reached=Fraction(3,5)
    for initial, first_peak, first_drunk, second_peak in positive_water_shapes:
        assert 0<initial<reached and first_drunk<reached<min(first_peak,second_peak)
    x=Fraction(2,3)
    drinking_pair=[(x,Fraction(9,10)),(x,Fraction(1,2))]
    assert len({point[1] for point in drinking_pair})>1
    displacement_path=[(0,0),(20,900),(30,900),(45,0)]
    assert displacement_path[-1][0]-displacement_path[-2][0]==15
    assert displacement_path[-2][0]-displacement_path[-3][0]==10
    overlap=lambda u:max(0,min(2,u)-max(0,u-1))
    assert [4-overlap(i) for i in range(4)]==[4,3,3,4]
    assert 4-overlap(Fraction(1,2))==4-overlap(Fraction(5,2))==Fraction(7,2)

    t,s=sp.symbols("t s")
    a=10+sp.Rational(25-10,3)*t
    faulty=sp.Piecewise((15*t,t<=sp.Rational(1,2)),(sp.Rational(15,2),t<=sp.Rational(3,2)),
                        (sp.Rational(15,2)+sp.Rational(35,3)*(t-sp.Rational(3,2)),True))
    assert a.subs(t,0)-faulty.subs(t,0)==10
    assert sp.Rational(3,2)-sp.Rational(1,2)==1
    assert a.subs(t,3)==faulty.subs(t,3)==25
    result=sp.solve([s-a,s-15*t],(t,s))
    assert result=={t:1,s:15} and a==5*t+10


def check_handout_extensions():
    assert len(isosceles_axis(sp.sqrt(3)/2,sp.Rational(1,2)))==4
    assert len(isosceles_axis(sp.Rational(1,2),sp.sqrt(3)/2))==2
    assert len(isosceles_axis(sp.sqrt(2)/2,sp.sqrt(2)/2))==4
    x,y=sp.symbols("x y",real=True)
    irrational=sp.root(2,4)
    difference=sp.expand((x-irrational)**2+y**2+(x+irrational)**2+y**2-2*(x*x+y*y))
    assert difference==2*sp.sqrt(2) and difference.is_rational is False
    a,b,c=0,20000,10000+.25j
    triangle_area=area(a,b,c)
    assert triangle_area==2500
    assert all(2*triangle_area/abs(u-v)<1 for u,v in ((a,b),(b,c),(c,a)))
    assert roll((-1+1j,1j,0j,-1+0j),2009)[0]==2009+1j
    rect=(1j,2+1j,2+0j,0j)
    assert roll(rect,1)[0]==3+2j
    assert roll(rect,2011)[0]==3017+0j

    a,x,k,b=sp.symbols("a x k b",real=True)
    linear=3*x+7
    assert sp.solve(linear.subs(x,linear.subs(x,a))-100,a)==[8]
    assert ((4*x+2).subs(x,x+1)).expand()==4*x+6
    f=k*x+b
    coeff=sp.Poly(f.subs(x,f)-(4*x+6),x)
    assert set(sp.solve(coeff.all_coeffs(),(k,b)))=={(2,2),(-2,-6)}
    triple=4*x+6
    nested=(4*triple+6).expand()
    assert sp.solve(4*nested+6-x,x)==[-2]


def check_workbook_preview():
    assert quadrant(1-(-2),2-(-1))==1
    a=sp.Symbol("a",real=True)
    assert sp.solve(a+3,a)==[-3] and 4-(-3)==7
    A,B,C=1+1j,3+1j,1-3j
    assert ((B-A).conjugate()*(C-A)).real==0 and abs(B-A)!=abs(C-A)
    assert (-1-2j)+((1+3j)-(3+0j))==-3+1j
    assert -(3+4j)==-3-4j
    corners=[-2+3j,3+3j,3-2j,-2-2j]
    assert all(abs(p-q)==5 for p,q in zip(corners,corners[1:]+corners[:1]))
    for center_y,expected_d_y in ((1.5,5),(-5.5,-9)):
        a,c=3+center_y*1j,-4+center_y*1j
        b,d=-.5-2j,complex(-.5,expected_d_y)
        assert (a+c)/2==(b+d)/2
        assert abs(a-c)==abs(b-d)
        assert ((a-c).conjugate()*(b-d)).real==0

    a=sp.Symbol("a",real=True)
    assert sp.reduce_inequalities([a+1>0,2-a>0],a).as_set()==sp.Interval.open(-1,2)
    for value in (Fraction(2001,1000),3,7,100):
        assert quadrant(2-value,2*value-1)==2 and quadrant(value+2,2-5*value)==4
    assert [(n-3,1-n) for n in range(-10,11) if quadrant(n-3,1-n)==3]==[(-1,-1)]
    pairs=list(product((-2,0,2),repeat=2))
    assert {quadrant(x,y) for x,y in pairs if x*y>0}=={1,3}
    assert {quadrant(x,y) for x,y in pairs if x*y<0}=={2,4}
    assert {quadrant(x,y) for x,y in pairs if x*y>=0}=={0,1,3}
    assert {quadrant(x,y) for x,y in pairs if x*y<=0}=={0,2,4}
    assert all(quadrant(x,y)==0 for x,y in pairs if x*y==0)
    assert [(x,y) for x,y in pairs if x*x+y*y==0]==[(0,0)]
    assert all(x==y for x,y in pairs if complex(x,y)==1j*complex(x,-y))
    assert all(x+y==0 for x,y in pairs if complex(x,y)==-1j*complex(x,-y))

    x,y=sp.symbols("x y",real=True)
    second=sp.solve((x+3)+2*x,x)[0]
    first=sp.solve((x+3)-2*x,x)[0]
    assert (2-second,2*second+3)==(3,1)
    assert (2-first,2*first+3)==(-1,9)
    a_value=sp.solve((3*a+5)+(5*a+3),a)[0]
    assert a_value**2009+a_value==-2
    assert ((4+3j)-(2+3j)).imag==0
    assert [p for p in (-2+3j,2-3j,3+2j,-3+2j) if (p-(-3+4j)).real==0]==[-3+2j]
    assert (abs((-3+4j).imag),abs((-3+4j).real),abs(-3+4j))==(4,3,5)
    allowed=sp.solve(sp.Abs(1-a-1)-1,a)
    assert {(2*i+1,1-i) for i in allowed}=={(3,0),(-1,2)}
    assert {(i,j) for i,j in pairs if i!=0 and j!=0}=={(-2,-2),(-2,2),(2,-2),(2,2)}
    axis_points={(i,j) for i,j in product(range(-4,5),repeat=2) if (abs(i),abs(j))==(3,1)}
    assert axis_points=={(-3,-1),(-3,1),(3,-1),(3,1)}

    assert set(sp.solve(y*y-25,y))=={-5,5}
    assert set(sp.solve(sp.Abs(y)-12,y))=={-12,12}
    assert sp.solve(2*x-y-2,y)==[2*x-2]
    recovered=sp.solve(x-(y+3)/(y-2),y)[0]
    assert sp.cancel(recovered-2-5/(x-1))==0
    assert sp.solve((x-1)*y-(2*x+3),y)==[recovered]
    assert 50*2==100 and 12*3==36
    assert 90-24==66
    pipe=sp.pi*(sp.Rational(1,2)*4)**2*3
    assert pipe==12*sp.pi
    assert 100*Fraction(2,1000)*3==Fraction(3,5)
    times=[Fraction(5+i,10) for i in range(6)]
    multipliers=[Fraction(k,100) for k in (25,36,49,64,81,100)]
    assert [time*time for time in times]==multipliers and 5*(2**2)==20


def check_workbook_review():
    assert (-2-3j)+(-1+2j)==-3-1j
    eye_shift=(3+4j)-(-4+2j)
    assert (-2+2j)+eye_shift==5+4j
    assert 0j-(-2+1j)==2-1j
    assert (1+2j)-((3+4j)-(1+2j))==-1+0j
    assert area(1+1j,1+3j,3+5j)==2
    m=sp.Symbol("m",real=True)
    choices=sp.solve(sp.Abs(2*m)-6,m)
    assert {(2*i+1,5-i) for i in choices}=={(7,2),(-5,8)}
    assert area(0,5+7j,11-7j)==56
    assert area(-2+3j,5,7+5j)==41/2
    assert area(-2+1j,5+3j,7-5j)==30
    assert sum(3*(i+1)*(1j**i) for i in range(6))==9+12j
    # 圆周作竖线会得到上下两点，其余候选曲线无回头的竖线分支。
    assert {y for y in (-1,0,1) if 0**2+y**2==1}=={-1,1}
    finish_a,finish_b,distance=2,Fraction(5,2),20
    meeting_x,meeting_y=1,9
    slope_a=Fraction(distance-meeting_y,finish_a-meeting_x)
    slope_b=Fraction(distance-meeting_y,finish_b-meeting_x)
    assert slope_a>slope_b and finish_a<finish_b
    assert 1-Fraction(1,2)==Fraction(1,2)


def check_workbook_supplement():
    a=sp.Symbol("a",real=True)
    assert sp.reduce_inequalities([a+1>0,1-2*a>0],a).as_set()==sp.Interval.open(-1,sp.Rational(1,2))
    left,size=0,1
    for _ in range(5):
        left += 3*size
        size *= 2
    assert [(left,0),(left+size,0),(left+size,size),(left,size)]==[(93,0),(125,0),(125,32),(93,32)]
    chart=[(0,10),(2,8),(8,16),(12,22),(14,24),(24,10)]
    assert max(val for _,val in chart)==24
    assert max(val for _,val in chart)-min(val for _,val in chart)==16
    assert [(begin[0],end[0]) for begin,end in zip(chart,chart[1:]) if begin[1]>end[1]]==[(0,2),(14,24)]
    # 扇形路径直接用“走完的路程”作参数检查随时间的三个阶段。
    radius,arc_length=3,2
    distances=[min(length,radius,2*radius+arc_length-length)
               for length in range(2*radius+arc_length+1)]
    assert distances==[0,1,2,3,3,3,2,1,0]
    rising=Fraction(385,10)+(Fraction(392,10)-Fraction(385,10))/3
    choices=[Fraction(k,10) for k in (378,380,387,391)]
    assert min(choices,key=lambda value:abs(value-rising))==Fraction(387,10)
    # 原图纵向峰值标在约 12 岁；取约 9 岁的两条曲线可排除女总较慢。
    ages=(9,10,11,12,13)
    boys=(5.8,5.9,7.3,8.1,6.6)
    girls=(6.6,6.7,5.8,4.7,2.8)
    assert ages[max(range(len(ages)),key=boys.__getitem__)]==12
    assert girls[0]>boys[0]
    assert abs(boys[2]-girls[2])>1
    x=sp.Symbol("x", positive=True)
    assert sp.diff(6/x,x).is_negative
    assert sp.diff(sp.Integer(3),x)==0
    vertex=sp.solve(sp.diff(x*(6-x)/2,x),x)
    assert vertex==[3]
    t=[0,20,30,45]
    s=[0,900,900,0]
    assert (t[1],t[2]-t[1],t[-1],max(s))==(20,10,45,900)
    assert Fraction(s[-2]-s[-1],t[-1]-t[-2])==60


def check_created():
    assert (2-1j)-1j*((6-3j)-(2-1j))==-5j
    t=sp.Symbol("t", real=True)
    assert sp.solve(9+4*t-10*t,t)==[sp.Rational(3,2)]
    assert 10*sp.Rational(3,2)==15
    assert roll((1j,3+1j,3+0j,0j),5)[0]==12+3j
    large=(2j,4+2j,4+0j,0j)
    assert roll(large,10)[0]==34+0j
    assert roll(large,1)[0]==6+4j and roll(large,29)[0]==90+4j
    for a,b,count in ((1,sp.sqrt(3),6),(sp.sqrt(3),1,6),(3,4,8),(4,3,8),(1,1,8)):
        assert len(isosceles_axis(a,b))+len(isosceles_axis(b,a))==count
    x,k,b=sp.symbols("x k b",real=True)
    f=k*x+b
    cases=sp.solve(sp.Poly(f.subs(x,f)-(16*x+30),x).all_coeffs(),(k,b))
    assert set(cases)=={(4,6),(-4,-10)}
    for coeff,offset in cases:
        function=coeff*x+offset
        composed=function.subs(x,function).subs(x,function)
        assert sp.solve(composed-x,x)==[-2]


def verify_lec11(data):
    check_handout_coordinates()
    check_handout_graphs()
    check_handout_extensions()
    check_workbook_preview()
    check_workbook_review()
    check_workbook_supplement()
    check_created()
    expected = {
        'h01': '依次填$(3,5)$，$(3,5)$。',
        'h02': '（1）四处有效坐标依次为$(2,-4),(2,4),(-2,-4),(-2,4)$。原书的孤立横线无独立作答要求。\n（2）$m>1$。\n（3）$(1,4)$，$(-2,-2)$。\n（4）$k=0$。$P$到$x$轴、$y$轴的距离均为$1$。',
        'h03': "（1）$B'=(3,5),C'=(5,-2)$，位置见解析图。\n（2）$(b,a)$。\n（3）$a>b$，$a<b$。",
        'h04': '（1）$(-b,a)$。\n（2）$(4,0)$。',
        'h05': '共有$8$点：$(\\pm\\sqrt5,0),(4,0),(\\frac54,0),(0,\\pm\\sqrt5),(0,2),(0,\\frac52)$。',
        'h06': '（1）$42$。\n（2）① $O_1=(-1,1),B_1=(3,3)$。② 向右$1$个单位，再向下$1$个单位。③ 面积为$2$。',
        'h07': '$(44,13)$。',
        'h08': '依次填$(32,3),(64,0),(2^n,3),(2^{n+1},0)$。',
        'h09': 'D。',
        'h10': '（1）仅按文字的趋势，第2、第3幅都可。严格按累计石子体积作横坐标时，完整过程不是单值函数。\n（2）从左起第4幅。\n（3）从左起第1幅最接近。面积按$4\\to3\\to3\\to4$分三段线性变化。',
        'h11': '（1）$10$。\n（2）$1$。\n（3）$3$。\n（4）$1$小时，$15$千米。图上$C=(1,15)$。\n（5）$S=5t+10$。',
        'h12': '$6$个。',
        'h13': '$8$个。',
        'h14': '存在。例如取$A=(-\\sqrt[4]{2},0),B=(\\sqrt[4]{2},0),C=(0,0)$。',
        'h15': '存在。例如$B=(20000,0),C=(10000,\\frac14)$，三角形面积为$2500$。',
        'h16': '$2009$。',
        'h17': '依次填$(3,2)$，$(3017,0)$。',
        'h18': '（1）$8$。\n（2）① $f(x)=4x+2$。② $f(x)=2x+2$或$f(x)=-2x-6$。③ $x=-2$。',
        'w01': '（1）B，东北方向。\n（2）$(0,7)$。\n（3）B，直角三角形。\n（4）$(-3,1)$。\n（5）A，$(-3,-4)$。',
        'w02': '（1）$A=(-2,3),B=(3,3),C=(3,-2),D=(-2,-2)$。\n（2）$5$或$-9$。',
        'w03': '（1）$-1<a<2$。\n（2）四。\n（3）$(-1,-1)$。',
        'w04': '（1）第一或第三象限。\n（2）第二或第四象限。\n（3）第一、第三象限或坐标轴。\n（4）第二、第四象限或坐标轴。\n（5）坐标轴上。\n（6）原点。\n（7）直线$y=x$上。\n（8）直线$y=-x$上。',
        'w05': '（1）$(3,1)$。\n（2）$(-1,9)$。\n（3）$(3,1)$或$(-1,9)$。\n（4）$-2$。\n（5）平行。\n（6）D，$(-3,2)$。',
        'w06': '（1）$4,3,5$。\n（2）$(3,0)$或$(-1,2)$。\n（3）$(\\pm3,\\pm1)$，两个符号独立选取。',
        'w07': '（1）① 变量$S,R$，常量$4,\\pi$。② 变量$V,h$，常量$R,\\pi$。\n（2）①不是。②是。③不是。④是。\n（3）$y=2x-2$。\n（4）$y=\\frac{2x+3}{x-1}$，$x\\ne1$。',
        'w08': '（1）依次填$50t$，$s,t$，$50$。\n（2）$y=12x$。变量为$x,y$，常量为$12$。',
        'w09': '（1）$y=90-x$，$0<x<90$，常量90，自变量$x$，因变量$y$。\n（2）$Q=\\frac{a\\pi D^2}{4}$，$D>0$，常量$a,\\pi,1/4$，自变量$D$，因变量$Q$。\n（3）按单利，$y=0.2x$，$x$为非负整数，常量为本金100和月利率$0.2\\%$，自变量$x$，因变量$y$。',
        'w10': '（1）时间$t$是自变量，下落距离$h$为因变量。\n（2）约$20$米。',
        'w11': '$(-3,-1)$。',
        'w12': '（1）$(5,4)$。\n（2）$(m+2,n-1)$。',
        'w13': '$(-1,0)$。',
        'w14': '（1）$2$。\n（2）$(7,2)$或$(-5,8)$。\n（3）$56$。\n（4）$\\frac{41}{2}$。\n（5）$30$。',
        'w15': '$(9,12)$。',
        'w16': 'C。',
        'w17': '（1）正确。\n（2）正确。\n（3）错误。\n（4）错误。\n选B，共$2$个。',
        'w18': '$-1<a<\\frac12$。',
        'w19': '$(93,0),(125,0),(125,32),(93,32)$。',
        'w20': 'D。',
        'w21': 'C。',
        'w22': 'C，约$38.7^\\circ\\text{C}$。',
        'w23': '按原图读，A和D均错。C若把“基本相同”理解为图中曲线交点，亦不准确。',
        'w24': '（1）右图。\n（2）左图。\n（3）中图。',
        'w25': '（1）出发后的时间与离家距离。\n（2）出发$20$分钟后开始，读了$10$分钟。\n（3）外出共$45$分钟，实际步行$35$分钟。\n（4）$900$米。\n（5）$60$米/分钟。',
        'v01': "$P'=(0,-5)$。",
        'v02': '出发后$\\frac32$小时会合，地点距乙的出发点$15$千米。',
        'e11': '$(12,3)$。',
        'e12': '$(34,0)$。',
        'e13': '宽$4$，高$2$。第29次后为$(90,4)$。',
        'c01': '若$\\angle AOX=30^\\circ$或$60^\\circ$，则$N(A)=6$。其余$0<\\angle AOX<90^\\circ$时，$N(A)=8$。',
        'c02': '$f(x)=4x+6$或$f(x)=-4x-10$。两种情况下三次复合的定点都只有$x=-2$。',
    }
    verify_answers(data, expected, "vol5/lec11")


if __name__ == "__main__":
    import json
    from pathlib import Path

    path = Path(__file__).resolve().parents[1] / "data" / "vol5" / "lec11.json"
    with path.open(encoding="utf-8") as source:
        verify_lec11(json.load(source))
    print("vol5/lec11 数学验算通过")
