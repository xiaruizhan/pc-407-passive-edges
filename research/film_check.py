"""Independent quadrature and transfer checks for the passive scalar film."""
from fractions import Fraction
from math import sqrt

import numpy as np


def demand(condition, message):
    if not condition:
        raise ArithmeticError(message)


gamma = 7
E = Fraction(710, 137781)
L = -0.5*np.log(float(E))
sx = np.array([[0, 1], [1, 0]], dtype=complex)
isy = np.array([[0, 1], [-1, 0]], dtype=complex)
sz = np.diag([1, -1])
unit = np.eye(2)
nodes, weights = np.polynomial.legendre.leggauss(72)


def quadrature(lo, hi):
    return lo + (nodes+1)*(hi-lo)/2, weights*(hi-lo)/2


def profile(x, delta):
    height = 1+delta**2/float(E)
    a = np.where(x < L, 1, height)*np.exp(-x)
    b = np.where(x < L, -1j*delta*np.exp(x), 0)
    return np.column_stack((a, b))


def integrate(delta):
    """Apply T_0 and its momentum derivative from the half-line kernels."""
    norm, dual, power, numerator, error = 0, 0, 0, 0, 0
    z = -1j*(gamma-delta)
    for lower, upper in [(0, L), (L, L+40)]:
        positions, measure = quadrature(lower, upper)
        for x, weight in zip(positions, measure):
            v = profile(np.array([x]), delta)[0]
            residual = -sx @ v - (z + (7j if x < L else 0))*v
            derivative = np.zeros(2, dtype=complex)
            # Integrate each smooth interval separately at the film and diagonal.
            cuts = sorted([0, x, L, L+40])
            for lo, hi in zip(cuts, cuts[1:]):
                y, dy = quadrature(lo, hi)
                contribution = (np.exp(-np.abs(x-y))*dy) @ profile(y, delta)
                residual += (sx + (1 if hi <= x else -1)*isy) @ contribution
                derivative += sz @ contribution
            error += weight*np.vdot(residual, residual).real
            norm += weight*np.vdot(v, v).real
            dual += weight*(v @ v)
            power += weight*np.vdot(v, derivative)
            numerator += weight*(v @ derivative)
    return power/norm, numerator/dual, np.sqrt(error/norm)


def evans(z, p):
    s = np.sqrt(1+p*p)
    rotated = (sx-p*sz)/s

    def generator(w):
        return -s*sz + 2*isy @ np.linalg.inv(w*unit+rotated)

    eigenvalues, modes = np.linalg.eig(generator(z+7j))
    transfer = modes @ np.diag(np.exp(L*eigenvalues)) @ np.linalg.inv(modes)
    # The exterior growing component must vanish.
    return ((generator(z)+s*unit) @ transfer)[0, 1]


def verify():
    mid = Fraction(2, 27)
    demand((gamma-mid)*(1+mid**2) == gamma*(1-E), "exact middle root")
    demand((1+3*mid**2-2*gamma*mid)/(1+mid**2) == Fraction(-15, 733),
           "negative inverse slope")
    demand(1/E > 81 and 5680*2-15*733 == 365, "strict current lower bound")
    demand(187**2-4*355 == 33549 and gamma*E == mid*Fraction(355, 729),
           "quadratic factor")
    print("Exact rational middle-root and sign checks passed.")
    print("decay, flux, slope, relative residual")
    for delta, sign in (((187+sqrt(33549))/54, 1), (float(mid), -1),
                        ((187-sqrt(33549))/54, 1)):
        z = -1j*(gamma-delta)
        current, slope, err = integrate(delta)
        demand(err < 1e-10, "integral operator residual")
        demand(abs(evans(z, 0)) < 1e-9, "transfer condition")
        h = 2e-6
        implicit = -(evans(z, h)-evans(z, -h))/(evans(z+h, 0)-evans(z-h, 0))
        demand(abs(implicit-slope) < 1e-4, "transfer slope")
        demand(sign*slope.real > 1 and current.real > 0.007, "slope or flux sign")
        print(f"{-z.imag:.9f} {current.real:.9f} {slope.real:.9f} {err:.3g}")
    print("PASS one unit of spectral flow, three positive currents.")


if __name__ == "__main__":
    verify()
