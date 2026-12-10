"""独立验算第 6 期上册第 4 讲。"""
from itertools import combinations, product
from math import gcd

import sympy as sp


x, m, a, b, c, k = sp.symbols("x m a b c k", real=True)
R = sp.Rational
I = sp.Interval


def require(condition, label):
    if not condition:
        raise ValueError(label)


def roots(expression):
    coefficients = sp.Poly(expression, x).all_coeffs()
    if len(coefficients) == 2:
        return [float(-coefficients[-1] / coefficients[0])]
    if len(coefficients) == 1:
        return []
    leading, linear, constant = coefficients
    delta = sp.simplify(linear**2 - 4 * leading * constant)
    if delta == 0:
        return [float(-linear / (2 * leading))] * 2
    if delta < 0:
        return []
    return sorted(float((-linear + sign * sp.sqrt(delta)) / (2 * leading)) for sign in (-1, 1))


def less(left, right):
    return float(left) < float(right) - 1e-9


def between(value, left, right, closed=False):
    if closed:
        return not (less(value, left) or less(right, value))
    return less(left, value) and less(value, right)


def count(values, left, right, closed=False):
    return sum(between(root, left, right, closed) for root in values)


def samples(points):
    return (points[0] - 3, *points, *((u + v) / 2 for u, v in zip(points, points[1:])), points[-1] + 3)


def check(label, expression, parameter, critical, test, expected):
    for value in samples(list(map(sp.sympify, critical))):
        require(test(roots(expression.subs(parameter, value))) == bool(expected(value)),
                f"{label} 参数 {value} 的根分布")


def check_tables():
    for u, v in combinations(range(-3, 4), 2):
        for leading in (-3, 2):
            midpoint = R(u + v, 2)
            def value_at(point):
                return leading * (point - u) * (point - v)
            for point in range(-4, 5):
                f = value_at(point) / leading
                require((midpoint < point and f > 0) == (v < point), "h02、h03：两根在左")
                require((midpoint > point and f > 0) == (u > point), "h02、h03：两根在右")
                require((f < 0) == (u < point < v), "h02、h03：两根在两侧")
            for l, r in combinations(range(-4, 5), 2):
                left, right = value_at(l), value_at(r)
                require((l < midpoint < r and left / leading > 0 and right / leading > 0) == (l < u < v < r),
                        "h04：两根在同一区间")
                want = (l < u < r < v) or (u < l < v < r)
                require((left * right < 0) == want, "h04：一根在内一根在外")
            for l, r, p, q in combinations(range(-4, 5), 4):
                crossing = value_at(l) * value_at(r) < 0 and value_at(p) * value_at(q) < 0
                require(crossing == (l < u < r < p < v < q), "h04：两区间各有一根")


def verify_lec04(data):
    questions = {q["id"]: q for q in data["questions"]}
    published = {
        "h01": r"[4,6)", "h02": r"f(0)/a<0", "h03": r"f(k)/a<0", "h04": r"f(p)f(q)<0",
        "h05": r"\varnothing", "h06": r"(-3,-1)", "h07": r"[2,\frac83)", "h08": r"\frac14",
        "h09": r"p<-1", "h10": r"\frac{29}{5}", "h11": "m=2,n=1",
        "h12": "至少有一个", "h13": r"-\frac32\le a<-1", "h14": r"3-2\sqrt3",
        "h15": "a=-1,b=-2", "h16": "|c|<4", "h17": r"[\frac2{17},\frac14]",
        "h18": "[-8,1]", "h19": r"x_0\in(0,1)", "h20": "所有实数", "h21": "恰有两个",
        "w01": "-2<a<0", "w02": r"\frac59<a<1", "w03": r"3+2\sqrt2", "w04": "m=6,n=9",
        "w05": "按原文，命题不成立", "w06": r"\sqrt{15}", "w07": r"\{-1\}",
        "w08": r"-\frac12<m<1", "w09": r"3-2\sqrt2", "w10": r"-\frac2{11}",
        "w11": r"-2<m<-\frac12", "w12": r"-2a-4<b\le a^2/4", "w13": r"(-2,-1)\cup(3,4)",
        "v01": r"(-\infty,1)", "v02": "m>2", "v03": r"\{0,1\}", "e11": r"15\le b\le16",
        "e12": "(4,4),(5,5),(5,6),(6,9)", "e13": r"0<k<\frac43", "e21": r"[0,3)\cup\{4\}",
        "e22": r"\{4,5\}", "e23": r"\setminus\{1\}", "c01": "m=1", "c02": r"\frac38",
    }
    require(set(questions) == set(published), "逐题答案索引")
    for label, part in published.items():
        require(part in questions[label]["answer"], f"{label} 刊出答案")

    require([I(4,6,right_open=True), I(-5,7,left_open=True), I.open(-1,6)] ==
            [sp.reduce_inequalities(cond,x).as_set() for cond in [(x>=4,x<6),(x>-5,x<=7),(x>-1,x<6)]],
            "h01 区间端点")
    check_tables()
    for inequality, expected in [
        (2*x*x-3*x-2>0, I.open(-sp.oo,-R(1,2)) | I.open(2,sp.oo)),
        (4*x*x-4*x+1>0, sp.S.Reals-sp.FiniteSet(R(1,2))),
        (-x*x+2*x>3, sp.S.EmptySet), (-6*x*x-x+2<=0, I(-sp.oo,-R(2,3)) | I(R(1,2),sp.oo)),
        (3*x*x-7*x+2<0, I.open(R(1,3),2)), (x*x-5*x+4>0, I.open(-sp.oo,1) | I.open(4,sp.oo)),
    ]:
        require(sp.solve_univariate_inequality(inequality,x,relational=False) == expected, "h05/v01 解不等式")
    f = sp.interpolate([(-3,6),(-1,-4),(0,-6),(1,-6),(2,-4),(4,6)],x)
    require(count(roots(f),-3,-1)==count(roots(f),2,4)==1,"h06 对应值表")

    equation = x*x+(m-5)*x+m-2
    require(sp.factor(sp.discriminant(equation,x)) == (m-11)*(m-3), "h07 判别式")
    for value in samples([0,R(6,5),2,R(8,3),3,11,12]):
        r = roots(equation.subs(m,value))
        two = len(r)==2
        closed = count(r,0,2,True)
        actual = [two and less(0,r[0]), two and less(r[-1],0), two and less(r[0],0) and less(0,r[-1]),
                  two and less(r[-1],-2), two and less(r[0],2) and less(2,r[-1]),
                  count(r,-2,0)==count(r,2,4)==1, count(r,0,2)==2, closed>0, closed==2, closed==1]
        want = [2<value<=3,value>=11,value<2,11<=value<12,value<R(8,3),R(6,5)<value<2,
                R(8,3)<value<=3,2<=value<=3,R(8,3)<=value<=3,2<=value<R(8,3)]
        require(actual == want, f"h07 十组根分布，参数 {value}")
    require(roots(equation.subs(m,3))==[1.0,1.0], "h07 等根分支")

    def straddle(r, point):
        return len(r)==2 and less(r[0],point) and less(point,r[-1])

    low, high = 3-2*sp.sqrt(2), 3+2*sp.sqrt(2)
    top = 3-2*sp.sqrt(3)
    bound = sp.sqrt(15)/3
    secant = x*x+(a-1)*x+1
    h17 = m*x*x-(2*m+1)*x+5*m+1
    checks = [
        ("h08",x*x-11*x+30+a,a,[0,R(1,4)],lambda r:count(r,5,sp.oo)==2,lambda p:0<p<=R(1,4)),
        ("h09",x*x+2*m*x+1,m,[-1],lambda r:straddle(r,1),lambda p:p<-1),
        ("h10",x*x-(2-a)*x+5-a,a,[-R(29,5),-5],lambda r:count(r,0,2)==count(r,4,6)==1,lambda p:-R(29,5)<p<-5),
        ("h13",secant,a,[-R(3,2),-1],lambda r:count(set(r),0,2,True)==2,lambda p:-R(3,2)<=p<-1),
        ("h14",x*x+(a-3)*x+3,a,[-1,-R(1,2),top],lambda r:count(set(r),1,2,True)==1,lambda p:-1<=p<-R(1,2) or p==top),
        ("h17a",h17,m,[0,R(2,17),R(1,5),R(1,4)],lambda r:count(r,1.5,5,True)==2,lambda p:R(1,5)<=p<=R(1,4)),
        ("h17b",h17,m,[0,R(2,17),R(1,5),R(1,4)],lambda r:count(r,1.5,5,True)==1,lambda p:R(2,17)<=p<R(1,5)),
        ("h18",4*x*x-4*x+m,m,[-8,1],lambda r:count(r,-1,1,True)>0,lambda p:-8<=p<=1),
        ("w01",x*x+(a*a-1)*x+a-2,a,[-2,0,1],lambda r:len(r)==2 and less(r[0],-1) and less(1,r[-1]),lambda p:-2<p<0),
        ("w02",a*x*x-2*x+1,a,[0,R(5,9),1],lambda r:len(r)==2 and less(r[0],1) and between(r[-1],1,3),lambda p:R(5,9)<p<1),
        ("w03",x*x-(m-1)*x+m,m,[low,high,6],lambda r:count(r,2,sp.oo)==2,lambda p:high<=p<6),
        ("w06",x*x-4*x+3*a*a-2,a,[-bound,0,bound],lambda r:count(r,-1,1,True)>0,lambda p:-bound<=p<=bound),
        ("w07",secant,a,[-R(3,2),-1],lambda r:count(set(r),0,2,True)==1,lambda p:p<-R(3,2) or p==-1),
        ("w08",(2*m+1)*x*x-2*m*x+m-1,m,[-R(1,2),1],lambda r:straddle(r,0),lambda p:-R(1,2)<p<1),
        ("w09",2*x*x-(m+1)*x+m,m,[0,low,high],lambda r:count(set(r),0,sp.oo)==2,lambda p:0<p<low or p>high),
        ("w10",a*x*x+(a+2)*x+9*a,a,[-R(2,11),0],lambda r:straddle(r,1),lambda p:-R(2,11)<p<0),
        ("w11",(m+2)*x*x-(2*m+4)*x+3*m+3,m,[-2,-R(1,2)],lambda r:straddle(r,1),lambda p:-2<p<-R(1,2)),
        ("w13",7*x*x-(m+13)*x+m*m-m-2,m,[-2,-1,0,2,3,4],lambda r:count(r,0,1)==count(r,1,2)==1,
         lambda p:-2<p<-1 or 3<p<4),
        ("v02",x*x-(m+2)*x+2*m-1,m,[2],lambda r:straddle(r,3),lambda p:p>2),
        ("v03",x*x-2*x+a,a,[0,1],lambda r:sum(less(0,z) and not less(2,z) for z in set(r))==1,lambda p:p in (0,1)),
        ("e11",x*x-8*x+b,b,[15,16],lambda r:len(r)==2 and not less(r[0],3),lambda p:15<=p<=16),
        ("e13",x*x+(k-4)*x+k,k,[0,R(4,3),R(3,2)],lambda r:count(r,0,1)==count(r,2,4)==1,lambda p:0<p<R(4,3)),
        ("e21",x*x-4*x+k,k,[0,3,4],lambda r:count(set(r),1,4,True)==1,lambda p:0<=p<3 or p==4),
        ("e22",x*x-a*x+4,a,[4,5],lambda r:sum(less(1,z) and not less(4,z) for z in set(r))==1,lambda p:p in (4,5)),
        ("c02",m*x*x-(2*m+1)*x+2*m+1,m,[0,R(4,17),R(3,10),R(1,2)],
         lambda r:count(set(r),1.25,4,True)==2,lambda p:R(3,10)<=p<R(1,2)),
    ]
    for case in checks:
        check(*case)
    for start, end, want, label in [(0,1,{(2,1)},"h11"),(1,2,{(6,9)},"w04")]:
        pairs = {(mm,nn) for mm in range(1,4*end) for nn in range(1,4*end**2)
                 if count(roots(4*x*x-2*mm*x+nn),start,end)==2}
        require(pairs==want,label + " 正整数枚举")
    pairs = {(mm,nn) for mm in range(1,8) for nn in range(1,16) if count(roots(x*x-mm*x+nn),1,4)==2}
    require(pairs=={(4,4),(5,5),(5,6),(6,9)}, "e12 正整数枚举")
    for aa,bb in product(range(-8,1),range(-1,20)):
        require((count(roots(x*x+aa*x+bb),2,sp.oo)==2)==(aa<-4 and -2*aa-4<bb<=R(aa*aa,4)),"w12 平移根")

    u, v = sp.symbols("u v",real=True)
    f = a*(x-u)*(x-v)+k*(x-(u+v)/2)
    require(sp.simplify(f.subs(x,u)+f.subs(x,v))==0, "h12 对称端点")
    require({(aa,bb) for aa,bb in product(range(1,10),repeat=2) if aa*(aa+4*bb)==9}=={(1,2)},"h15 负整数枚举")
    f,g = a*x*x+4*x+b,a*x*x+3*x+b
    require(sp.expand(f.subs(x,-2)-g.subs(x,2))==-14,"h15 端点关系")
    f = (x-u)*(x-v)
    require(sp.expand(f.subs(x,2)-f.subs(x,-2))==-4*(u+v),"h16 端点函数值与一次项")
    t, weight = (m+1)/(m+2),1/(m+1)**2
    f = a*x*x+b*x+c
    require(sp.simplify(weight*f.subs(x,0)+(1-weight)*f.subs(x,t)-m*(a/(m+2)+b/(m+1)+c/m))==0,"h19 加权恒等式")
    require(sp.discriminant(x*x-(m-3)*x-m,x)==sp.expand((m-1)**2+8),"h20 判别式")
    f = 3*a*x*x+2*(-a-c)*x+c
    require([sp.expand(f.subs(x,i)) for i in (0,R(1,2),1)]==[c,-a/4,a-c],"h21 端点和中点")
    require(0 in roots(x*x+x) and 0 in roots(-x*x+x) and count(roots(x*x/2+x),0,0)==0,"w05 原题反例")
    f = a*x*x/2+b*x+c
    require(sp.expand(f.subs(x,u).subs(c,-a*u*u-b*u))==-a*u*u/2 and
            sp.expand(f.subs(x,v).subs(c,a*v*v-b*v))==3*a*v*v/2,"w05 改读点值")
    require(sp.cancel((x*x-(k+1)*x+k)/(x-1))==x-k,"e23 约分")
    original = (m-1)*x*x-(3*m-2)*x+2*m
    require(sp.cancel(original/(x-2))==m*x-m-x,"c01 约分")
    for value in samples([0,1,R(3,2),2]):
        allowed = [z for z in roots(original.subs(m,value)) if less(z,2) or less(2,z)]
        require(bool(allowed)==(value not in (1,2)),"c01 无解条件")
        require((count(allowed,0,3,True)>0)==(value<=0 or value>=R(3,2) and value!=2),"c01 闭端点及孔点")
    require({R(p,q) for q in range(1,9) for p in range(1,q)
             if gcd(p,q)==1 and R(3,10)<=R(p,q)<R(1,2)}=={R(1,3),R(2,5),R(3,7),R(3,8)},"c02 分母枚举")
    print(f"第 6 期上册第 4 讲：{len(questions)} 题，实根分布、退化、分式定义域及整数筛选通过独立复算。")
