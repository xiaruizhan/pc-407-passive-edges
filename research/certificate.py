"""Directed integer interval proof for the physical half-space branch.

Run with Python 3.10+ and no dependencies. All inequalities use exact
integer or rational comparisons.
"""
from dataclasses import dataclass
from fractions import Fraction


SCALE = 10**18


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def ceil_div(x, y):
    return -((-x) // y)


@dataclass(frozen=True)
class I:
    lo: int
    hi: int

    def __post_init__(self):
        require(type(self.lo) is int and type(self.hi) is int and self.lo <= self.hi,
                "Invalid real interval")

    def __add__(self, value):
        if isinstance(value, Z):
            return NotImplemented
        b = real(value)
        return I(self.lo + b.lo, self.hi + b.hi)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __sub__(self, value):
        return self + (-value)

    def __rsub__(self, value):
        return -self + value

    def __mul__(self, value):
        if isinstance(value, Z):
            return NotImplemented
        b = real(value)
        p = (self.lo*b.lo, self.lo*b.hi, self.hi*b.lo, self.hi*b.hi)
        return I(min(p)//SCALE, ceil_div(max(p), SCALE))

    __rmul__ = __mul__

    def squared(self):
        left = 0 if self.lo <= 0 <= self.hi else min(self.lo**2, self.hi**2)
        return I(left // SCALE, ceil_div(max(self.lo**2, self.hi**2), SCALE))

    def recip(self):
        require(self.lo * self.hi > 0, "Zero in denominator")
        return I(SCALE**2 // self.hi, ceil_div(SCALE**2, self.lo))

    def __truediv__(self, value):
        if isinstance(value, Z):
            return NotImplemented
        return self * real(value).recip()

    def __rtruediv__(self, value):
        return value * self.recip()

    def intersect(self, b):
        return I(max(self.lo, b.lo), min(self.hi, b.hi))

    def strict(self, label, lower=None, upper=None):
        msg = (label, self.lo, self.hi, lower, upper)
        if lower is not None:
            require(self.lo > Fraction(lower) * SCALE, msg)
        if upper is not None:
            require(self.hi < Fraction(upper) * SCALE, msg)


def real(x):
    if isinstance(x, I):
        return x
    require(type(x) is int, "Use integers only")
    return I(x*SCALE, x*SCALE)


def span(lo, hi, denominator):
    return I(lo*SCALE // denominator, ceil_div(hi*SCALE, denominator))


@dataclass(frozen=True)
class Z:
    x: I
    y: I

    def __add__(self, value):
        b = box(value)
        return Z(self.x + b.x, self.y + b.y)

    __radd__ = __add__

    def __neg__(self):
        return Z(-self.x, -self.y)

    def __sub__(self, value):
        return self + (-value)

    def __rsub__(self, value):
        return -self + value

    def __mul__(self, value):
        if isinstance(value, Z):
            return Z(self.x*value.x - self.y*value.y, self.y*value.x + self.x*value.y)
        return Z(self.x*value, self.y*value)

    __rmul__ = __mul__

    def norm2(self):
        return self.x.squared() + self.y.squared()

    def conj(self):
        return Z(self.x, -self.y)

    def recip(self):
        return self.conj() * self.norm2().recip()

    def __truediv__(self, value):
        return self * box(value).recip()

    def __rtruediv__(self, value):
        return self.recip() * value

    def intersect(self, b):
        return Z(self.x.intersect(b.x), self.y.intersect(b.y))


def box(x):
    return x if isinstance(x, Z) else Z(real(x), real(0))


LOSS = Z(real(0), real(7))
UNIT = span(-1, 1, 1)


def parameters(t, reciprocal=False):
    """Cover 0 to pi/2 with t=tan(k/2) and pi/2 to pi with t=cot(k/2)."""
    t2 = t.squared()
    den = 1+t2
    d = 2*t / den
    u = (2 if reciprocal else 2*t2) / den
    return d, u


def enclose(d, u):
    delta = Z(UNIT, UNIT)
    u2 = u.squared()
    for _ in range(10):
        R = LOSS + delta
        f = 1 / (R + 2*d - u2/R)
        g = 1 / (LOSS - u2/R)
        delta = delta.intersect(f - u2*g)
    R = LOSS + delta
    f = 1 / (R + 2*d - u2/R)
    g = 1 / (LOSS - u2/R)
    lam = u*(1 + (2*d+delta)*g)
    return delta, R, f, g, lam


def diagnostics(d, u, delta, R, f, g, lam):
    c = 1-u
    u2 = u.squared()
    D = -f*f*(1+u2/(R*R)) + u2*u2*g*g/(R*R)
    K = -f*f*(2*c-2*u*d/R) - 2*u*d*g - 2*u*d*u2*g*g/R
    dot = K / (1-D)
    gp = g*g*(2*u*d/R-u2*dot/(R*R))
    lp = d*(1+(2*d+delta)*g) + u*((2*c+dot)*g+(2*d+delta)*gp)
    mp = 2*(lam.conj()*lp).x
    a = -u*f/R
    gap = 1-lam.norm2()
    norm = 1+f.norm2()+gap*a.norm2()
    imbalance = 1-f.norm2()+gap*a.norm2()
    mixing = (lam*f).x + gap*(a.conj()*f).x
    current = (c*imbalance-2*d*mixing)/norm
    return c+dot.x, mp, current


def check():
    count = 1000
    for i in range(count):
        t = span(i, i+1, count)
        d, u = parameters(t)
        data = enclose(d, u)
        delta, R, f, g, lam = data
        m = lam.norm2()
        slope, mp, current = diagnostics(d, u, *data)
        if i < 900:
            m.strict("inner", upper=1)
        else:
            mp.strict("unique cutoff", lower=1)
        if i < 963:
            current.strict("forward current", lower="0.03")
            slope.strict("forward dispersion", lower="0.03", upper="1.05")
            delta.y.strict("damping", lower="-0.15")
        if i < 580:
            m.strict("central attenuation", upper="0.2704")
            current.strict("central current", lower="0.45")
            slope.strict("central slope", lower="0.49")
            delta.y.strict("central damping", upper="-0.09")
            (d+delta.x).strict("central line-gap window", lower="-0.91", upper="0.91")
        d2, u2 = parameters(t, reciprocal=True)
        enclose(d2, u2)[-1].norm2().strict("outer", lower=1)
    # The positive slope on this part of the branch ensures a unique exit
    # from |Re z| < 1. Localization continues to the separate m = 1 cutoff.
    for endpoint, side in ((7587, -1), (7588, 1)):
        d, u = parameters(span(endpoint, endpoint, 10000))
        delta, _, _, _, lam = enclose(d, u)
        lam.norm2().strict("localized through gap exit", upper=1)
        (side*(d+delta.x-1)).strict("real-part gap endpoint", lower=0)
    for endpoint, side in ((962, -1), (963, 1)):
        d, u = parameters(span(endpoint, endpoint, count))
        m = enclose(d, u)[-1].norm2()
        (side*(m-1)).strict("endpoint sign", lower=0)
    print("PASS 1000 tan(k/2) and 1000 cot(k/2) closed cells, reflected at k=0.")
    print("Unique real-part gap exit in 0.7587 < tan(k_gap/2) < 0.7588.")
    print("Unique localization cutoff in 0.962 < tan(k*/2) < 0.963.")
    print("Physical branch: current > 0.03, slope in (0.03,1.05), decay < 0.15.")
    print("|tan(k/2)| <= 0.58: |lambda| < 0.52, |Re z| < 0.91, decay > 0.09,")
    print("                      current > 0.45, slope > 0.49.")


if __name__ == "__main__":
    check()
