"""Independent rational checks of the Eckart energy-quadrature constants."""
from fractions import Fraction as F
from math import factorial, comb


def atan_interval(r):
    terms=[(-1)**k*r**(2*k+1)/(2*k+1) for k in range(41)]
    return sum(terms[:-1]),sum(terms)


def exp_bounds(r):
    if r<0:
        a,b=exp_bounds(-r)
        return 1/b,1/a
    assert r<10
    terms=[r**k/factorial(k) for k in range(100)]
    return sum(terms),sum(terms)+terms[-1]


def exp_up(r):
    return exp_bounds(F(r))[1]


def exp_down(r):
    return exp_bounds(F(r))[0]


a,b=atan_interval(F(1,5))
c,d=atan_interval(F(1,239))
pi_min,pi_max=16*a-4*d,16*b-4*c
KB=F("1.380649e-23")
planck=F("6.62607015e-34")
NA=F("6.02214076e23")
gas=KB*NA/4184
assert F(".001987")<gas<F(".001988")
assert exp_up(F(-3,8)) < F(".5")/(350*gas)
assert exp_down(F(141,32)) > 40/(250*gas)
hscale=2*F("1.007825")*KB*F("1e-20")*(2/planck)**2
hlo,hhi=F("1.66053e-27")*hscale*pi_min**2,F("1.66055e-27")*hscale*pi_max**2
assert F(".04154")<hlo<hhi<F(".04157")
assert exp_up(F(-146,64)) < hlo*250/100
assert exp_down(F(18,64)) > hhi*350*9/100
assert pi_max**2*exp_up(F(18,64))*F(2014102,1007825) < F("5.2")**2
assert exp_up(F(3,256))/2 < F(".51")
print("parameters, mass ratio and Taylor derivative passed")

# Root brackets via sign changes suffice for all eight real zeros by degree.
def p8(x):
    return (6435*x**8-12012*x**6+6930*x**4-1260*x**2+35)/128


def p8_prime(x):
    return (6435*x**7-9009*x**5+3465*x**3-315*x)/16


observed=[(".18343464249564980494",".36268378337836198297"),
          (".52553240991632898582",".31370664587788728734"),
          (".79666647741362673959",".22238103445337447054"),
          (".96028985649753623168",".10122853629037625915")]
for xs,ws in observed:
    x,w=F(xs),F(ws)
    left,right=x-F("1e-20"),x+F("1e-20")
    assert p8(left)*p8(right)<0
    for _ in range(96):
        center=(left+right)/2
        if p8(left)*p8(center)<0:
            right=center
        else:
            left=center
    # On [-1,1], |P8''|<10^5 directly from individual monomials.
    p=abs(p8_prime(left))
    delta=10**5*(right-left)
    low=2/(1-left**2)/(p+delta)**2
    high=2/(1-right**2)/(p-delta)**2
    assert low>w-F("1e-20") and high<w+F("1e-20")
    for l,r,a in ((left,right,x),(low,high,w)):
        y=F(float(a))
        assert max(abs(l-y),abs(r-y))<y*F("1.2e-16")
print("Legendre nodes and weights lie within 1.2e-16 relative error of binary64 values")

# Hyperbolic denominator. On [0,.325] apply alternating Taylor bounds.
v=F(".325")
assert (1-v*v/6+v**4/120)/(1-v*v/2)<F("1.05")
assert (v+F(1,7))*F("1.05")<F(".5")
assert 2*(F(9,8)*exp_up(v))**4 < 4**2
assert 4*F(9,8)**3*exp_up(2+F(1,256))<50
gauss=50*exp_up(3)*F(".501")**16/(17*comb(16,8)**2)
assert gauss<F("1e-11")
assert 257*exp_up(-1)**256<F("1e-108")
assert exp_up(2)/2**56<F("1.1e-16")
print("relative Gauss bound",float(gauss),"and endpoint tail bounds passed")

# Remainders and constants used by the certified implementation.
assert exp_up(F(260,1024))*F(260,1024)**16/factorial(16)<F("9.99e-21")
assert F(7200**181,factorial(362))/(1-F(7200,364*363))<F("9.99e-68")
assert F(2,31*3**31)*F(9,8)<F("9.99e-15")
# log 2 = 2 atanh(1/3).
lo=sum(F(2,j*3**j) for j in range(1,61,2))
hi=lo+F(2,61*3**61)*F(9,8)
for u,v,x in ((pi_min,pi_max,3.14159265358979323846),(lo,hi,.6931471805599453094)):
    assert max(abs(u-F(x)),abs(v-F(x))) < F(x)*F("1.2e-16")
assert (gauss+exp_up(2)/2**56)*exp_up(F("1.1"))/(1-gauss-exp_up(2)/2**56)<F("9.99e-10")
assert 257*exp_up(-1)**256/(1-gauss-exp_up(2)/2**56)<F("9.99e-108")
print("certified interval series and error absorption passed")

# Gaussian tails, narrow clipping and wide cutoffs.
negative_unit = exp_up(-1)
positive_unit = exp_down(1)
assert (16+F(3,16))*negative_unit**128 < F("1e-53")
assert F(141,32) - 32*lo < -17
assert negative_unit**12 < F("6.19e-6")
assert (1-negative_unit**12)**2/2 > F(".499981")
assert positive_unit**5 > 1+4*36
assert exp_up(5) < 150
assert 4*(36+F(3,36))*negative_unit**648 < F("1e-53")
assert 150*126*negative_unit**125 < F("1e-49")
assert F(1.01e-5) > F("1e-5")
assert gas*250*F("1e-5") > F("4.96e-6")
print("outer tail allowances and activation-energy conversion passed")
