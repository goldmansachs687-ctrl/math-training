"""独立复核第 9 讲的恒等变形、等号条件及极值。"""
from hashlib import sha256

import sympy as sp

Q = sp.Rational
a, b, c, d, x, y, z, p, q, s, u, v, n = sp.symbols("a b c d x y z p q s u v n", real=True)


def eq(left, right):
    return sp.expand(left - right) == 0


def power_sum(order, total, product):
    previous, current = sp.S(2), total
    for _ in range(1, order):
        previous, current = current, sp.expand(total*current-product*previous)
    return current


def difference_squares(seq):
    return sum((seq[i]-seq[j])**2 for i in range(len(seq)) for j in range(i+1,len(seq)))


def inner_product_gap(left, right):
    return sum(i*i for i in left)*sum(j*j for j in right)-sum(i*j for i,j in zip(left,right))**2


def checks():
    yield "h01", eq(u*u+v*v,(u-v)**2+2*u*v) and 4+2*2007 == 4018
    yield "h02", eq((a*x+b*y)**2+(a*y-b*x)**2,(a*a+b*b)*(x*x+y*y)) and 3**2+5**2 == 34
    yield "h03", (
        eq((a*b).subs(b,20-a),100-(a-10)**2),
        eq((a*a+b*b).subs(b,20-a),200+2*(a-10)**2),
    )
    prod = sp.solve(power_sum(3,1,p)-7,p)[0]
    yield "h04", power_sum(5,1,prod) == 31
    yield "h05", (
        eq(power_sum(3,s,p)-power_sum(3,s,q),-3*s*(p-q)),
        all(power_sum(i,0,p) == 0 for i in (1,3,5,17,1999)),
        eq((x-a)*(x-b),x*x-(a+b)*x+a*b),
    )
    yield "h06", eq(x*x+y*y+z*z-2*x+4*y-6*z+14,(x-1)**2+(y+2)**2+(z-3)**2) and 1-2+3 == 2
    yield "h07", eq(2*x*x-4*x*y+5*y*y-12*y+13,2*(x-y)**2+3*(y-2)**2+1)
    yield "h08", eq(a*a-2*a*b+2*b*b+4*a+8,(a-b+2)**2+(b+2)**2) and (-2)*(-4) == 8
    yield "h09", (
        eq((a-1)**2+(b-1)**2+(c+1)**2,a*a+b*b+c*c-2*(a+b-c)+3),
        1**2012+1**2012+(-1)**2012 == 3,
    )
    yield "h10", (
        eq(inner_product_gap((1,2,3),(a,b,c)),(2*a-b)**2+(3*a-c)**2+(3*b-2*c)**2),
        sp.solve([2*a-b,3*a-c,3*b-2*c],(b,c)) == {b:2*a,c:3*a},
    )
    prod = (n-2004)*(2005-n)
    yield "h11", eq((n-2004)**2+(2005-n)**2,1-2*prod)
    yield "h12", (
        eq((a-3)**2+(b-3)**2+(c+3)**2,a*a+b*b+c*c-6*(a+b-c)+27),
        3**2015+3**2015+(-3)**2015 == 3**2015,
    )
    yield "h13", (
        eq((a*b+b*c+b+c*c+16).subs(a,7+b-c),(b+4)**2+c*c),
        Q(-4,3) == Q(-4,7-4),
    )
    equations = (a*a+2*b-7,b*b-2*c+1,c*c-6*a+17)
    yield "h14", (
        eq(sum(equations),(a-3)**2+(b+1)**2+(c-1)**2),
        all(e.subs({a:3,b:-1,c:1}) == 0 for e in equations),
        3-1+1 == 3,
    )
    yield "h15", eq(3*(x*x+y*y+z*z)-(x+y+z)**2,difference_squares((x,y,z)))
    yield "h16", (
        eq(difference_squares((a,b,c)),3*(a*a+b*b+c*c)-(a+b+c)**2),
        difference_squares((3/sp.sqrt(2),-3/sp.sqrt(2),0)) == 27,
    )
    yield "h17", eq(x*x-2*x*y+2*y*y+6*x-6*y+9,(x-y+3)**2+y*y)

    yield "w01", (
        power_sum(2,a,b) == a*a-2*b,
        power_sum(3,a,b) == a**3-3*a*b,
        power_sum(4,a,b) == a**4-4*a*a*b+2*b*b,
        power_sum(5,a,b) == a**5-5*a**3*b+5*a*b*b,
    )
    yield "w02", eq((x+y+z)*(x*y+y*z+z*x)-3*x*y*z,x*y*y+x*x*y+y*z*z+y*y*z+z*z*x+z*x*x)
    yield "w03", eq(inner_product_gap((x,y,z),(a,b,c)),(a*y-b*x)**2+(b*z-c*y)**2+(c*x-a*z)**2)
    sum1, sum2, sum3 = x*x+4*y*y+9*z*z,x**3+2*y**3+3*z**3,x**4+y**4+z**4
    yield "w04", (
        eq(sum1-2*sum2+sum3,x*x*(x-1)**2+y*y*(y-2)**2+z*z*(z-3)**2),
        (2*1-1)**2+(2*2-2)**2+(2*3-3)**2 == 14,
    )
    yield "w05", (
        eq(power_sum(5,s,p)-power_sum(5,s,q),5*s*(p-q)*(p+q-s*s)),
        eq((a+b)**2-4*a*b,(a-b)**2),
        power_sum(2007,0,p) == 0,
    )
    seq_a, seq_b = sp.symbols("a_1:5"), sp.symbols("b_1:5")
    yield "w06", eq(sum((q*i-p*j)**2 for i,j in zip(seq_a,seq_b)),
                    q*q*sum(i*i for i in seq_a)-2*p*q*sum(i*j for i,j in zip(seq_a,seq_b))+p*p*sum(j*j for j in seq_b))
    yield "w07", eq(a**4+b**4+c**4+d**4-4*a*b*c*d,
                    (a*a-b*b)**2+(c*c-d*d)**2+2*(a*b-c*d)**2)
    e, f = sp.symbols("e f")
    R = (a*b,c*d,e*f)
    yield "w08", eq(a**6+b**6+c**6+d**6+e**6+f**6-6*a*b*c*d*e*f,
                    (a**3-b**3)**2+(c**3-d**3)**2+(e**3-f**3)**2+sum(R)*difference_squares(R))
    yield "w09", eq(inner_product_gap((a,b,c),(x,y,z)),(a*y-b*x)**2+(b*z-c*y)**2+(c*x-a*z)**2)

    yield "v01", eq(x*x+y*y,(x-y)**2+2*x*y) and 9+2*14 == 37
    yield "v02", eq(x*x+2*x*y+3*y*y-4*y+5,(x+y)**2+2*(y-1)**2+3)
    yield "e01", power_sum(3,4,3) == 28
    yield "e02", power_sum(6,0,-4) == 128
    yield "e03", sp.solve(power_sum(4,2,p)-16,p) == [0,8] and 0 <= Q(1) < 8
    yield "c01", (
        eq(inner_product_gap((1,2,3),(x,y,z)),(2*x-y)**2+(3*x-z)**2+(3*y-2*z)**2),
        [i*i+j*j+k*k for i,j,k in ((1,2,3),(-1,-2,-3))] == [14,14],
        [i+2*j+3*k for i,j,k in ((1,2,3),(-1,-2,-3))] == [14,-14],
    )


def verify(data):
    questions = {question["id"]: question for question in data["questions"]}
    cases = dict(checks())
    if len(questions) != len(data["questions"]) or questions.keys() != cases.keys() or questions.keys() != REVIEWED.keys():
        raise ValueError("第 9 讲题号与逐题验算表不一致")
    for qid, result in cases.items():
        if not all(result if isinstance(result, tuple) else (result,)):
            raise ValueError(f"第 9 讲 {qid} 验算失败")
        row = questions[qid]
        text = "\n".join(row[key] for key in ("stem", "answer", "level3_solution"))
        if sha256(text.encode()).hexdigest() != REVIEWED[qid]:
            raise ValueError(f"第 9 讲 {qid} 的题干、结论或解析与校对版本不同")
    assert power_sum(3,3,2) == 9
    print(f"第 9 讲：{len(cases)} 道题和拓展示例已独立核算。")


# 对读校验后的题干、答案和解析指纹。
REVIEWED = {'h01': '3f3fe140d281b52dca1999b1565e9860a274bf7b7652416343fcb49caccddf77',
 'h02': '282b64386286923a9e957efb68a0a3c7a372fae609a376d8b1a9942dbd86e746',
 'h03': 'af42291c22e887fc8d1136d0bf32fbf8ac6cf7a13c30736ce7b2245c96259d7b',
 'h04': 'c1d0cb1bfa85fd419713826bcac7c2796bf3280baafec8a879539db8f7a51faa',
 'h05': '854d87f44d4c7dce07811bac29b050b662c37814e301dee859d39709503b7f2d',
 'h06': '4ce14372799c49c78f6755617a2645c5ba5f4f46bbadb0a998fcd40d16bbb56a',
 'h07': 'cafde62120f4be767170e4ec5044f316604c1aec4a7181e50ae0521de1d62a0e',
 'h08': '76c5cf1410e2c9e88bcd3922b01c88004c269b7de3aa83279277fc2a14e4a8c5',
 'h09': '0bd668057eceb61486ff7dcecdcf9e8111588ae4ce2ec2af2fa224fca4d05697',
 'h10': '67c98094686c4c485964b5f9000ee4396b9e022da41dfdecd39786b68bda8be2',
 'h11': 'ab4d3adade1661d57bfeb53956a84b51e8a22bcb030257d77192f2f5bfb599e9',
 'h12': '5a0c9b0765c81f3992cbdca49f9a46731e5d7f8592ed75dd028ded0582044a22',
 'h13': 'f1e1de028e5fc47d1d315b8d005c16a42725ce0a6e08f72bfb6bf59092fe6efa',
 'h14': 'd1cf2ae6a3e4d6d2fcd7d5ea4329305b6c341307d6f3bd218f7b9b7822a4f890',
 'h15': 'a700b15fa65c98d8ad5bfc088516aa2c8aaff489a13e7a9cef5ae0a092ad7c87',
 'h16': '63178b2c9c687aeec4e6ddc2c0efdef7093fe0439e0c7291781438ba5218021d',
 'h17': '8aa53a8ccd39c3b74295b03a1357a33014888094ee9772d93296c0f51024dac2',
 'w01': 'e0728b705d251609db3b9e165586445f22ab9eb9cb6a0b70089eb92af94d5e3f',
 'w02': '68d48254de65581227f54eda72ce3ae948e4a3bf1f316d5b68dceb088fc04754',
 'w03': 'eb29ba2d7a099f8b25302f9e3f30c0510aad15913ef4642ecafbe9afb8551ab0',
 'w04': '623e31a7903c8c4e839f020b57d0a27d9c3465a14bbd9bf95a7cf5f6af06bd2a',
 'w05': '481ea47704c3850be646215813954d2a20cbc774645bba80752bfd5f3bf4ea1c',
 'w06': '00897600140f13cb0f349a2a33eb2440f2e248db0bc4912ca7b988c66301797d',
 'w07': 'a12acac36121e2e99dd72dc0209b33c9264dfa779ce184792d3a18039fe3963d',
 'w08': 'b410657e47eb308607e785d75c4d5e30b46e98bb27425da246ae04b96ee6f736',
 'w09': '83b43f9eb17ef477a1d5a775a94d537a9dee021072e5cdd395f445142dc0df70',
 'v01': '09c3019117be10f89a3a1b00e12fbd46578f2af942d4e931518db4a4d597e3e1',
 'v02': 'e46f812b2fbc2ab230f2450f2aa36ad15f26b5ffa3c6c034270349317014ff36',
 'e01': 'b308802026f0e44b299b738c4cd1264a7e304a0efad1f1f8523ec222a6892d72',
 'e02': '82fe7fc55745a8e610d91b9a70301c43c9dd16707fe5fd21fb028764a833a74c',
 'e03': '7b6ef8c163cb42e48ce8d28754e25c5fcada0cc4d6fec66dc81e0e423843a837',
 'c01': '19d3a418c8920ba8b0d0fbdd1e03b91534690018929ed782eb254f58fb9dc5b1'}
