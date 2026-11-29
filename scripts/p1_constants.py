"""Self-contained check of explicit constants in the ordinary lower sieve, under GRH."""
from fractions import Fraction
from math import factorial, isqrt, prod
from flint import arb, ctx, fmpz_poly, arb_poly, fmpq

ctx.prec = 384


def aq(q):
    q = Fraction(q)
    return arb(fmpq(q.numerator, q.denominator))


# Grenie and Molteni, Math. Comp. 85 (2016), preprint v5 p. 23, Table 6:
# integers 10^7 a_j, in increasing order j=1,...,80.
TABLE = (
    250548071,
    -40769390315,
    5795175723671,
    -642251894123528,
    54218815728127329,
    -3508878919641771688,
    177001043449933176447,
    -7094015596077453633868,
    230165538494597837675083,
    -6150059294311314135993327,
    137429722146979678372903545,
    -2603418437013270575777900517,
    42312055609004270243526202076,
    -596228700498573506460507915379,
    7352229299660977983271586796428,
    -79991031610893192700264201347849,
    773449451301413812623754497322110,
    -6689469356634480595952166290773419,
    52049469989158830787111938359894141,
    -366215235328303748457085063911062452,
    2340727373433875029268033585654013101,
    -13647569726889979888635481117558851444,
    72856233722227845138595374556506130213,
    -357308755193444577424236430238048816629,
    1614746152052189321203222537039119640756,
    -6742815290893858601169185495146599758906,
    26081651135346560764877059272421175463793,
    -93662343928951334238283477190373026235970,
    312909679670641654646206585298379548969664,
    -974320711195668140488233654168711408974431,
    2832324810202406292456790051806622242980143,
    -7698430960693278611182246394416801692267482,
    19591848109684436395280873748247452691475281,
    -46741161307608105954759866712283645186774375,
    104654143256889695138455737518470291722254806,
    -220128737522779177621064610160993365216868168,
    435354172671749489946963445292948033362127211,
    -810197596515155479177768566395714272810920262,
    1419759138597775056528221649897613967888797952,
    -2344042914614942938251851695053817440107394201,
    3648003867198618158032688666281279907332926401,
    -5353733754976758827081327735207850440805276490,
    7411481592406340412123547436619012373828347148,
    -9680502044407712819603502062322026576945648999,
    11931531864054985817793303920405879163945577143,
    -13877909647596266697860364708436232764310634475,
    15232402120827550086363255671423471322396554451,
    -15775334247682258723942059247603410917983570659,
    15412228661977544619641915478149603219261905955,
    -14200388071264097711591911264486344481572166054,
    12334252439899208072837355489763427886826472535,
    -10094621415908831481370162399779502133799211521,
    7779879804978723458319595088819777701055258725,
    -5642269216814651472704347110867628137752200021,
    3847449822637486914738835007382155275278296082,
    -2464415859390293757851604168538551569779024142,
    1481149204040503957548445332963392835676301519,
    -834221598218683553855012914220968482480130787,
    439683909946941169248931270316639282116138102,
    -216506399095273447319941898397799604643721683,
    99419464389596242263022332671287321846845659,
    -42484842271343000074946235138759717939948915,
    16854882803935701426471290624390658493962917,
    -6191128565930702299565499949693343368179853,
    2099040048795249597742846189024188906401966,
    -654534994786055122946588844807706357840291,
    186947926780001735965997901059271943644593,
    -48675054083574200340006259345314988135384,
    11488195908804597573088392774662830983598,
    -2441545378407438626531756675121759469076,
    463522993226953954733282029125741713819,
    -77845294874645427333933115933295893005,
    11425492896861966116655614216587059464,
    -1443037809175186486864654360574474088,
    153673972446397363248771006965862929,
    -13418974865215897151246028213990153,
    922600572073108333758203469960875,
    -46833786494978206937017577663173,
    1560648037479364896275100707017,
    -25610063982827093894391815027,
)


def certify_positive_axis(poly):
    """Bernstein coefficients on t=x/(1+x); exact dyadic de Casteljau subdivisions."""
    n = poly.degree()
    weights = [int(poly[i])*factorial(i)*factorial(n-i) for i in range(n+1)]
    pending = [(weights,0)]
    leaves = deepest = 0
    while pending:
        row,depth = pending.pop()
        if min(row) > 0:
            leaves += 1
            deepest = max(deepest,depth)
            continue
        assert row[0] > 0 and row[-1] > 0 and depth < 80
        left, right = [], []
        for i in range(n+1):
            left.append(row[0] << (n-i))
            right.append(row[-1] << (n-i))
            row = [a+b for a,b in zip(row,row[1:])]
        pending.append((left,depth+1))
        pending.append((right[::-1],depth+1))
    return leaves,deepest


def triangular():
    unit = 10**7
    x = fmpz_poly([0,1])
    factors = [x+j*j for j in range(2,82)]
    den = prod(factors)
    num = fmpz_poly([])
    for j,(a,f) in enumerate(zip(TABLE,factors),2):
        quotient, rem = divmod(den,f)
        assert not rem
        num += a*j*quotient
    squared = (x+1)*(x+9)*num**2 - (unit*den)**2
    print('kernel numerator and squared difference (leaves, depth):',
          certify_positive_axis(num),certify_positive_axis(squared))
    # The degree-79 polynomial is S(n) after removing n^(-3/2) and the table denominator.
    euler = arb_poly(list(TABLE))
    assert all(a>0 and b<0 and 26500*a*a>b*b for a,b in zip(TABLE[::2],TABLE[1::2]))
    for n in range(2,26500):
        assert euler(1/arb(n).sqrt()) > 0,n
    pairs = [(aq(Fraction(a,unit)), arb(1)+arb(j)/2) for j,a in enumerate(TABLE,1)]
    slope = Fraction(sum(TABLE),unit)
    poles = sum(a*(2/s+2/(s-1)) for a,s in pairs)
    even = sum(a*(s/2).digamma() for a,s in pairs)
    odd = sum(a*((s+1)/2).digamma() for a,s in pairs)
    degree = (even+odd)/2-aq(slope)*arb.pi().log()
    real = (even-odd)/2
    assert slope < Fraction('.5375') and poles < aq('5.3879')
    assert even < aq('-.6838') and odd < aq('-.1567')
    assert degree < aq('-1.0355') and real < aq('-.2635')
    print('GM slope, degree, real places, pole:',slope,degree.str(13),real.str(13),poles.str(13))
    assert aq('5.3879')/6 < aq('1.0355')
    assert aq('.5375')*arb(5).log()+aq('5.3879') < aq('6.254')
    assert (2*arb.pi()).log()+arb.const_euler()-1 < 2
    assert 2+arb.const_euler()-(4*arb.pi()).log() < 1
    # Simple independent sum bound at 2.  Both log(t)/t^2 and t^-2 are decreasing from t=2.
    assert arb(2).log()/4+(1+arb(2).log())/2 < 2
    a = aq('42.83')
    assert 800*(3*a*a+10*a+30) < a*(a/2).exp()


def quadratic():
    alpha, sigma = aq('1.93'),aq('2.43')
    assert alpha**2 < aq('3.75')
    pole = (1/sigma+1/(sigma-1))/alpha
    arch = (sigma/(2*arb.pi())).log()/2-1/(4*sigma)
    assert pole < aq('0.6') and arch < -arb(23)/40
    assert 50/arb(193) > arb(3)/(10*arb(3).sqrt())
    d = sigma-1
    num = sum(arb(n).log()/arb(n)**sigma for n in range(2,7))
    num += arb(6)**(-d)*(arb(6).log()/d+1/d**2)
    denom = sum(arb(n)**(-sigma) for n in range(1,7))+arb(7)**(-d)/d
    single_arch = ((sigma+1)/aq('6.28')).log()/2-1/(2*(sigma+1))
    assert num/denom < aq('.324') and single_arch < aq('-.448')
    assert (aq('.324')-aq('.448'))/alpha < -arb(1)/16
    print('quadratic pole, degree arch, individual Euler fallback, individual arch:',
          *(t.str(13) for t in (pole,arch,num/denom,single_arch)))
    # Each positive-coefficient polynomial times exp(-L) below decreases from L=a.
    a = aq('42.83')
    assert arb(8)/(5*arb(2).log()) < 3
    b1 = aq('6.254')+aq('.3225')*a
    assert (a+10+3*b1)*(-a).exp()+2*(-2*a).exp() < 1
    b2 = aq('.6')+(arb(30)/193)*a
    assert (a+7+5*b2)*(-a).exp()+(a+7+4*b2)*(-2*a).exp()+2*(-3*a).exp() < 1
    assert 800*(3*a*a+30*a+50) < a*(a/2).exp()
    assert 8*arb.pi()>25 and arb(18).exp()>2657
    # Independent bridge computation from the complete inclusion-exclusion proof, Global pp. 5-6.
    small = [3,5,7,11,13,17,19,23,29,31,37,41,43,47,53]
    assert [p for p in range(3,int((arb(65)/16).exp().floor().unique_fmpz())+1,2)
            if all(p%d for d in range(2,isqrt(p)+1))] == small
    logp = arb(prod(small)).log()
    volume = prod(Fraction(p-2,p-1) for p in small)
    assert volume > Fraction('.1803') and logp < 45 and logp+2*arb(243)/16 < 76
    assert 43*(119/arb(2).log()+15)/4 < 2021
    bridge_zero = 50*arb(76)/193+aq('.6')
    assert (43+7+5*bridge_zero)*(-a).exp()+(43+7+4*bridge_zero)*(-2*a).exp()+2*(-3*a).exp() < 1
    assert 50*arb(3).log()/193 > arb(1)/16
    assert 2023 < aq('.00001')*(a/2).exp()
    lower = 1-6*(-a/2).exp()*(2**15*(-arb(1)/16+aq('.00001')+25*logp/193)+aq('.61'))
    assert lower > aq('.99944')
    print('Global full-inclusion bridge lower:',lower.str(18))


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    triangular()
    quadratic()
