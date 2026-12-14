"""Independent directed bounds for the last possible disk in PC-407."""
from fractions import Fraction as Q
from certificate import LOSS, SCALE, Z, enclose, parameters, real, require, span

GRID = 2**20
MICRO = Q(1, 10**6)


def pole(n, scale=GRID):
    d, m = parameters(span(n, n, scale))
    delta, _, _, _, tail = enclose(d, m)
    tail.norm2().strict("localized", upper=1)
    return Z(-d-delta.x, delta.y)


def gap_ticks():
    for tick in (795594, 795595):
        x = pole(tick).x
        print("tick", tick, "1+Re z in units 1e-18:", x.lo+SCALE, x.hi+SCALE)
        ((1+x)*(1 if tick == 795594 else -1)).strict("gap exit", lower=0)
    for n in range(795585, 795595):
        ze = pole(n)
        zm = pole(2*n-1, 2*GRID)
        (1+ze.x).strict("end", lower=0, upper="0.00000315")
        (1+zm.x).strict("midpoint", lower=0, upper="0.00000332")
        for z in ze, zm:
            z.y.strict("imaginary part", lower="-0.05668", upper="-0.05666")
        # A symmetric subinterval of each independent scalar range,
        # centered at the true one-tick midpoint.
        a, b, t = Q(n-1, GRID), Q(n, GRID), Q(2*n-1, 2*GRID)
        for power, rad in [(1, Q("1.04")), (2, Q("1.25"))]:
            lo = -2*b**power/(1+a*a)
            hi = -2*a**power/(1+b*b)
            center = -2*t**power/(1+t*t)
            require(min(center-lo, hi-center) > rad*MICRO, "parameter spread")
    print("PASS 10 candidate endpoints and final one-tick subintervals")


def last_cell():
    d, m = parameters(span(795584, 795594, GRID))
    z = Z(span(-100001,-99999,100000), span(-567,-566,10000))
    m.strict("hopping", lower="0.7306", upper="0.7309")
    p, w = z+d, z+LOSS
    q = p+LOSS
    B = w*w-2*m
    K = p*q+m.squared()
    Dz = 2*w*K+B*(p+q)-2*q-LOSS*m.squared()/49
    Dz.x.strict("real derivative", lower=-336, upper=336)
    Dz.y.strict("imag derivative", lower=-336, upper=-330)
    B.x.strict("real multiplier", upper=-48)
    B.y.strict("imag multiplier", upper="-13.8")
    q.y.strict("shifted imaginary part", lower="6.9", upper=7)
    p.x.strict("real offset", upper="-0.036")
    a, b = Q("1.04")*MICRO, Q("1.25")*MICRO
    kr = 2*Q("0.036")*a-a*a+2*Q("0.7306")*b-b*b
    ki = 7*a
    spread = Q("61.8")*(kr+ki)+Q("13.8")*a
    require(spread > 580*MICRO > 168*Q("3.32")*MICRO, "last disk contradiction")
    print("PASS interval spread > 580 micro, center budget < 557.76 micro at zero offset")
    print("Registered disk test upper bound: 795584/1048576 =", 795584/GRID)


if __name__ == "__main__":
    gap_ticks()
    last_cell()
