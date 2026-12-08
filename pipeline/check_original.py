"""Independent exact checks for the authored problems in volume 1, lesson 1."""
import hashlib
import re

import sympy as s

from check_league import CHECKS as LEAGUE_CHECKS

R = s.Rational
k, n = s.symbols("k n", integer=True, positive=True)


def equal(left, right):
    if s.simplify(left - right) != 0:
        raise ValueError(f"等式未通过：{left} ≠ {right}")


def fraction_tex(value):
    return "$" + s.latex(value) + "$"


def numerical_answer(question, value):
    """Compare the actual displayed answer, allowing TeX's one-token fraction arguments."""
    tex = question["answer"].strip("$")
    tex = re.sub(r"\\frac(\d)(\d)", r"\\frac{\1}{\2}", tex)
    if tex != fraction_tex(value).strip("$"):
        raise ValueError(f"{question['id']} 答案与计算值 {value} 不符")


def v01(q):
    total = s.summation((-2)**k, (k, 0, 9))
    equal(3*total, 1-(-2)**10)
    numerical_answer(q, total)


def v02(q):
    term = (2*k-1)*(2*k+1)*(2*k+3)
    four_factors = term*(2*k+5)
    equal(four_factors-four_factors.subs(k, k-1), 8*term)
    closed = ((2*n-1)*(2*n+1)*(2*n+3)*(2*n+5)+15)/8
    equal(s.summation(s.expand(term), (k,1,n)), closed)
    assert q["answer"] == r"$\frac{(2n-1)(2n+1)(2n+3)(2n+5)+15}{8}$。裂项系数为 $8$。"


def v03(q):
    x = s.Symbol("x", real=True)
    values = [1/x,x,x**2,-x]
    domain = s.Interval.open(-1,0)
    for left,right in zip(values,values[1:]):
        allowed = s.solve_univariate_inequality(left < right, x, relational=False)
        assert domain.is_subset(allowed)
    assert q["answer"] == r"$\frac1x<x<x^2<-x$"


def v04(q):
    a,b = R(4033,6050),R(4053,6080)
    equal(R(2,3)-a, R(1,18150))
    equal(R(2,3)-b, R(1,18240))
    assert a < b
    assert q["answer"] == r"$\frac{4033}{6050}<\frac{4053}{6080}$"


def v05(q):
    domain = s.Interval.Ropen(0,1)
    length = R(18,5)
    # For a fixed integer j, j is covered iff t lies in [j-length, j].
    sets = [domain.intersect(s.Interval(j-length,j)) for j in range(-1,6)]
    assert sets == [s.EmptySet, s.FiniteSet(0), domain, domain, domain,
                    s.Interval.Ropen(R(2,5),1), s.EmptySet]
    assert (domain - sets[1] - sets[5]) == s.Interval.open(0,R(2,5))
    assert q["answer"] == r"$3$ 个对应 $0<t<\frac25$；$4$ 个对应 $t=0$ 或 $\frac25\le t<1$。"


def v06(q):
    elapsed, left, right = R(4053,2), -2, 4
    length = right-left
    p_rem, q_rem = elapsed % 6, elapsed % 4
    equal(p_rem,R(9,2))
    equal(q_rem,R(5,2))
    def location(t,speed,start_left):
        travelled = (t*speed) % (2*length)
        advance = length - abs(length-travelled)
        return left+advance if start_left else right-advance
    p,other = location(elapsed,2,True),location(elapsed,3,False)
    equal(p,1)
    equal(other,-R(1,2))
    dt = (p-other)/(2+3)
    equal(dt,R(3,10))
    assert dt < min((p-left)/2,(right-other)/3)
    equal(location(elapsed+dt,2,True),location(elapsed+dt,3,False))
    assert q["answer"] == r"$P=1,\ Q=-0.5$，再过 $0.3$ 秒相遇。"


def e11(q):
    term = 6/(k*(k+2))
    equal(term, 3*(1/k-1/(k+2)))
    total = s.summation(term, (k,1,8))
    equal(total,3*(1+R(1,2)-R(1,9)-R(1,10)))
    numerical_answer(q, total)


def e12(q):
    term = 4/(k*(k+1)*(k+2))
    equal(term, 2*(1/(k*(k+1))-1/((k+1)*(k+2))))
    total = s.summation(term, (k,1,10))
    equal(total, 2*(R(1,2)-R(1,132)))
    numerical_answer(q, total)


def e13(q):
    term = (2*k+3)/((k+1)*(k+2))
    equal(term,1/(k+1)+1/(k+2))
    total = s.summation((-1)**(k-1)*term, (k,1,12))
    equal(total,R(1,2)-R(1,14))
    numerical_answer(q, total)


def e21(q):
    values = [R(i,i+7) for i in (6991,6994,7000)]
    assert values[0] < values[1] < values[2]
    a,b,t = s.symbols("a b t", positive=True)
    equal((a+t)/(b+t)-a/b, t*(b-a)/(b*(b+t)))
    assert q["answer"] == r"$\frac{6991}{6998}<\frac{6994}{7001}<\frac{7000}{7007}$"


def e22(q):
    a,b = R(31,25),R(37,31)
    equal(b-a, -R(36,775))
    assert a>b and -a < -b
    assert q["answer"] == r"$\frac{31}{25}>\frac{37}{31}$，$-\frac{31}{25}<-\frac{37}{31}$。"


def e23(q):
    a,b = R(5,12), R(8,19)
    mid = R(a.p+b.p,a.q+b.q)
    assert a < mid < b and mid.q == a.q+b.q
    p,h = s.symbols("p h",integer=True)
    equal(19*(12*p-5*h)+12*(8*h-19*p), h)
    # Test existence of an interior integer numerator for every denominator up to 31.
    candidates = [(i,j) for j in range(1,mid.q+1)
                  for i in range(s.floor(a*j)+1,s.ceiling(b*j))]
    assert candidates == [(13,31)]
    numerical_answer(q,mid)


def repeating(digits):
    return R(int(digits),10**len(digits)-1)


def e31(q):
    a,b,c = [repeating(x) for x in ("18","27","6")]
    assert (a,b,c)==(R(2,11),R(3,11),R(2,3))
    numerical_answer(q, (a+b)/c)


def e32(q):
    digit = s.Symbol("d", integer=True)
    x = (2+(10*digit+4)/s.Integer(99))/10
    equal(495*x,101+5*digit)
    choices = [i for i in range(10) if (495*x.subs(digit,i)) % s.lcm(7,9)==0]
    assert choices == [5]
    equal(x.subs(digit,5),R(14,55))
    assert q["answer"] == r"$d=5,\ x=\frac{14}{55}$"


def e33(q):
    a,r = repeating("27"),-R(1,10)
    total = s.summation(k*a*r**(k-1),(k,1,s.oo))
    equal(total,a/(1-r)**2)
    # Verify the finite identity first by induction; taking limits then loses no tail.
    F = a/(1-r)*((1-r**n)/(1-r)-n*r**n)
    equal(F.subs(n,1),a)
    equal(F.subs(n,n+1)-F,(n+1)*a*r**n)
    equal(s.limit(n*abs(r)**n,n,s.oo),0)
    numerical_answer(q,total)


CHECKS = {fn.__name__: fn for fn in (v01,v02,v03,v04,v05,v06,e11,e12,e13,e21,e22,e23,e31,e32,e33)}

# Sign the reviewed mathematical statements, so changing a printed number, endpoint
# convention, hypothesis, or intermediate step requires review of the independent check.
# Metadata, links, and tags can be edited without invalidating the mathematical proof.
def review_key(item, fields):
    return hashlib.sha256("\n".join(item[name] for name in fields).encode()).hexdigest()


def verify(question):
    id = question["id"]
    fields = ("stem","level1_hint","level2_hint","level3_solution","answer")
    if review_key(question,fields) != REVIEWED[id]:
        raise ValueError(f"{id} 的题面或解答发生变动，需复核其数学验算与展示内容")
    if id in LEAGUE_CHECKS:
        LEAGUE_CHECKS[id]()
    else:
        CHECKS[id](question)
    return True


def verify_extensions(extensions):
    for ext in extensions:
        assert review_key(ext,("derivation","example")) == REVIEWED[ext["id"]]
    a,b,c,d = s.symbols("a b c d",positive=True)
    equal((a+c)/(b+d)-a/b,(b*c-a*d)/(b*(b+d)))
    equal(c/d-(a+c)/(b+d),(b*c-a*d)/(d*(b+d)))
    equal((2*k+1)/(k*(k+1)),1/k+1/(k+1))
    equal(s.summation(3/(k*(k+1)*(k+2)),(k,1,4)),R(7,10))
    equal(s.summation((-1)**(k-1)*(2*k+1)/(k*(k+1)),(k,1,3)),R(5,4))
    assert R(7,17)<R(12,29)<R(5,12) and 17*5-7*12==1
    equal(repeating("09"),R(1,11))
    equal((1+repeating("06"))/10,R(7,66))
    return True

REVIEWED = {
    "v07": "9baeef6c24619960ef63db95e03fc444621ad6dad0de8a9809ed4c2354b5ce92",
    "v08": "5ccbe0831aed1950ee0946345ee31723faef173bd29b0bdb4da873b357d2de76",
    "v09": "fbe372b0aa16b854d7e20854fee06eb47f129ac1a8a2af8e3efa029b18b255a4",
    "v10": "a57eb03661ef55940037391bf84f635de39b782e9bc13dc11c3f2dc6651715d8",
    "v11": "e0a04bc795c7e970ac99ff6e0bae92b0c2343592ec2b41d4f917f7136b9f5e2d",
    "c01": "d7065c871c6c78cc2ce3890de45b02a794e0c18812461e83e88c7187a5c20920",
    "c02": "3a293c444eb276947c990975f0c50ded35c64f7bbb0dc164f147a6171722223e",
    "c03": "a0ff31253eae01176e73f98f6b550b824306f7167ae3a544586272400e670691",
    "c04": "af2e6e84e1baf1ddedb4cdc8cf661de31e81bb742d66f35a7a15447bf9518375",
    "c05": "58b90c17af3da417d8675da8fdc0cbbd0114d2d7eba75c570c0def6f9d66db44",
    "v01": "6a7efcb17b86da84984af0b8da65550ed0c50ed3f5da95019a63c33cee7802d2",
    "v02": "361d417898fb0974f3944a4beb715fbdfc109160ebf5bc7639388e7c2e622778",
    "v03": "63cddb94db02275fd94ae9597c4f2769f9c1f16943978e10c5544221c71e0690",
    "v04": "7a3a8cd1cce1b380095e85319a148f5a87192297b3421977c4fff058a79fc7df",
    "v05": "ab1e9d58a6a7327d80e1c87d9f2d7f8939a57f11c14bf02f7bbd2ed70e2f2f5a",
    "v06": "de64db935ba03ccd25a86ca3ec6285b210a382fd993c3d0a21d623142ab1f725",
    "e11": "488b95aff66ac0b51f6a9f3a957974dd03ddabc71413bbeb7a5a110e902ad667",
    "e12": "83e0f3f2eb46e6739c8d298dca2784ea3e4bc59d490feb98e6731e01683d2a06",
    "e13": "9be3fe8e1e06efdb242978b90755e7a1c9c4e5ccc67ef52ceaa1cc6504dc15f8",
    "e21": "323a6b7ab7966af27ae16ee6aae92e5e223c2c979985fa990781c78ac5db81ed",
    "e22": "efd993589001e8b2ec311c3fd540feac651cacde1b2f542110fa8ea54c79940c",
    "e23": "d4776b68bf477c98baa8bc8a563d04aea45cfb0af52f7151a647b4bd0612355a",
    "e31": "d34b5c2bc6afe4ba5488da86fa4edcdec4f4248968853a77677850d8a1c75e61",
    "e32": "06014b4a53c3cec2b78f50f2588717896e7369a757784679d1631a86f139fe43",
    "e33": "640885eb9f593e140da9e080df1fc98977d81dba0de4a6f6c43e49af74cae7a4",
    "ext01": "73efc3aeec089756e05b766126c81864a2f98bdf9c1de13bfe04c2f79e250ba2",
    "ext02": "6bbafbfc6f13d5331c5ec8d333fd42a478f90da65f7b9306fe7457b9bc3640ab",
    "ext03": "b490721773ee65bf74732842063720907b4210168fc6462b9f8b268fe216728a",
}
