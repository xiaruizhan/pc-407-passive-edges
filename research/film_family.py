"""Independent checks for the variable scalar film in FILM.md.

All exact checks use integer or rational arithmetic. The grid and quadrature
diagnostics use only the Python standard library and no other project files.
"""
from fractions import Fraction as F
from math import exp, fsum, log, sqrt


def check(ok, claim):
    if not ok:
        raise ArithmeticError(claim)


def log_bounds(x, terms=22):
    """Bound log(x) via the odd series for 2 atanh((x-1)/(x+1))."""
    z = (x-1)/(x+1)
    estimate = 2*sum(z**(2*j+1)/(2*j+1) for j in range(terms))
    tail = 2*abs(z)**(2*terms+1)/((2*terms+1)*(1-z*z))
    return estimate-tail, estimate+tail


def rational_checks():
    ll, lu = log_bounds(F(2))
    check(ll > F(2, 3), "log 2 lower bound")
    for e, side in [(F("0.05930054487"), 1), (F("0.05930054489"), -1)]:
        low, high = log_bounds(16*e)
        # Compare A to 2 sqrt(e) by squaring positive rational bounds.
        amin = 1-3*e+2*e*(low-4*lu)
        amax = 1-3*e+2*e*(high-4*ll)
        check(amin > 0 and side*(amin**2-4*e) > 0 and
              side*(amax**2-4*e) > 0, "current threshold enclosure")
    print("0.05930054487 < E_J < 0.05930054489")

    e, d = F(9, 125), F(2, 5)
    check(d*(1+d*d) == 2*(e+d*d), "middle root")
    check(d+F(8, 5) == 2 and F(9, 25)+d*F(8, 5) == 1
          and d*F(9, 25) == 2*e, "factorization")
    check(F(8, 5)**2-4*F(9, 25) == F(28, 25), "outer roots")
    h = 1 + d*d/e
    a2, b2 = (1-e+h*h*e)/2, d*d*(1/e-1)/2
    inverse = (a2-b2)/(a2+b2)
    linear = 2*d*d/(a2+b2)
    check(inverse == F(-3, 29) and linear == F(144, 841), "direct pairings")
    check(1/e > 9 and inverse+linear == F(57, 841), "middle-current bound")

    lo, hi = F(1, 16), F(73, 1000)
    check(F(10, 27)/(hi+F(1, 9)) == F(10000, 4971) > F(201, 100),
          "rectangle upper loss")
    check(F(164, 125)/(lo+F(16, 25)) < F(19, 10), "rectangle lower loss")
    check(1-3*lo-8*lo*ll < F(23, 48), "rectangle numerator")
    check((1+F(16, 25))*(1+9*hi) < 3, "rectangle denominator")
    check((2*F(1, 4)-F(23, 48))/3 == F(1, 144), "uniform bound")
    print("Exact factorization and current bounds passed for the example and rectangle.")

    # Rational stationary points on both the upper and lower folds.
    for d in [F(1, 6), F(1, 3), F(1, 2), F(2, 3), F(4, 5)]:
        g = (1+3*d*d)/(2*d)
        e = d*d*(1-d*d)/(1+3*d*d)
        third = g-2*d
        check(d*d*third == g*e and 2*d*third+d*d == 1 and third != d,
              "double-root factorization")
        h = 1+d*d/e
        a2, b2 = (1-e+h*h*e)/2, d*d*(1/e-1)/2
        check(a2 == b2 and 2*d*d/(a2+b2) == 2*d*d*(1-d*d)/(1+d*d)**2,
              "nonzero critical current")
    print("Five exact fold points passed, including both fold orientations.")


def thresholds(e, a):
    """Endpoints in gamma obtained from two positive solutions in t."""
    def loss(t):
        return sqrt(t)*(1+t)/(e+t)

    if a <= 2*sqrt(e):
        return None
    t = (a+sqrt(a*a-4*e))/2
    return loss(t), loss(e/t)


def reference_roots(g, e):
    """Bracket roots in delta by extrema of the original matching equation."""
    def residual(d):
        return d*(1+d*d) - g*(e+d*d)

    cuts = [0, g]
    if g*g > 3:
        cuts[1:1] = [(g-sqrt(g*g-3))/3, (g+sqrt(g*g-3))/3]
    roots = []
    for left, right in zip(cuts, cuts[1:]):
        start, end = residual(left), residual(right)
        check(start*end != 0, "avoid grid points on a fold")
        if start*end > 0:
            continue
        for _ in range(60):
            mid = (left+right)/2
            if residual(mid)*start > 0:
                left = mid
            else:
                right = mid
        roots.append((left+right)/2)
    return roots


def from_norms(d, e):
    a2 = (1-e+(1+d*d/e)**2*e)/2
    b2 = d*d*(1/e-1)/2
    return (a2+b2)/(a2-b2), (a2-b2-log(e)*d*d)/(a2+b2)


def grid_checks():
    totals = [0, 0, 0]
    for j in range(1, 150):
        e = j/997
        pole_interval = thresholds(e, 1-3*e)
        current_interval = thresholds(e, 1-3*e+2*e*log(e))
        for i in range(1, 181):
            g = i/23
            three = pole_interval is not None and pole_interval[0] < g < pole_interval[1]
            negative = (current_interval is not None and
                        current_interval[0] < g < current_interval[1])
            # Independent integer discriminant multiplied by 23^4 * 997^2.
            disc = ((i*i-4*23**2)*23**2*997**2 - 4*i**4*j*997
                    + 18*i*i*j*23**2*997 - 27*i*i*j*j*23**2)
            roots = reference_roots(g, e)
            check(disc != 0 and three == (disc > 0) and len(roots) == 1+2*three,
                  "count disagrees with discriminant or direct brackets")
            signs = [from_norms(d, e) for d in roots]
            check(sum(1 if slope > 0 else -1 for slope, _ in signs) == 1,
                  "signed spectral flow")
            check(sum(current < 0 for _, current in signs) == int(negative),
                  "current sign disagrees with paired norms")
            totals[int(three)+int(negative)] += 1
    check(all(totals), "all three regions must be sampled")
    print(f"Grid of {sum(totals)} films gave {totals[0]} single crossings, "
          f"{totals[1]} triples with positive currents, "
          f"{totals[2]} triples with a negative current.")


def simpson(f, width, n=16000):
    step = width/n
    return (step/3)*(f(0)+f(width)
                     + 4*fsum(f(step*j) for j in range(1, n, 2))
                     + 2*fsum(f(step*j) for j in range(2, n, 2)))


def kernel_pairings(d, e):
    """Integrate profile norms and the triangular half of exp(-|x-y|)."""
    length = -log(e)/2
    h = 1+d*d/e
    # In the exterior use the distance from the film as integration variable.
    a2 = (simpson(lambda x: exp(-2*x), length)
          + simpson(lambda x: h*h*exp(-2*(length+x)), 30))
    b2 = simpson(lambda x: d*d*exp(2*x), length)
    # Inner integral over y from 0 to x is elementary for each exponential.
    qa = (simpson(lambda x: 2*x*exp(-2*x), length)
          + simpson(lambda x: 2*h*exp(-2*(length+x))*(length+h*x), 30))
    qb = simpson(lambda x: d*d*(exp(2*x)-1), length)
    return (qa+qb)/(a2-b2), (qa-qb)/(a2+b2)


def kernel_checks():
    for e in (9/125, 1/25):
        print(f"E={e:.3f} at gamma=2. Columns are decay, slope, current.")
        roots = reference_roots(2, e)
        check(len(roots) == 3, "three quadrature profiles")
        for index, d in enumerate(roots):
            slope, current = kernel_pairings(d, e)
            theory, flux = from_norms(d, e)
            check(abs(slope-theory) < 1e-8 and abs(current-flux) < 1e-9,
                  "kernel integral against paired norms")
            check((slope < 0) == (index == 1), "slope order")
            check((current < 0) == (index == 1 and e == 1/25),
                  "current sign in positive example and negative control")
            print(f"{2-d:.8f} {slope:.8f} {current:.8f}")


if __name__ == "__main__":
    rational_checks()
    grid_checks()
    kernel_checks()
    print("PASS scalar film family.")
