"""Galerkin check of the continuum film and an exterior truncation artifact.

The matrix uses the unrotated integral kernel. Only the exterior polarization
and exponential decay are imposed. The film profile and the three eigenvalues
are free in the eigensolve. See REVIEW.md for the exterior boundary condition.
"""
import numpy as np
from numpy.polynomial.legendre import leggauss, legvander


GAMMA = 7
L = np.log(137781 / 710) / 2
SX = np.array([[0, 1], [1, 0]])
SZ = np.diag([1, -1])
ISY = SZ @ SX
NODES, WEIGHTS = leggauss(40)


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def lower_kernel(order, s):
    """Matrix of exp(-s*(x-y)) on x>y in the scalar orthonormal basis."""
    def basis(x):
        scale = np.sqrt((2 * np.arange(order) + 1) / L)
        return legvander(2 * x / L - 1, order - 1) * scale

    # Integrate the smooth triangular region 0 < y < x < L.
    x = L * (NODES + 1) / 2
    wx = L * WEIGHTS / 2
    y = x[:, None] * (NODES[None, :] + 1) / 2
    wy = x[:, None] * WEIGHTS[None, :] / 2
    inner = np.einsum("xy,xyj->xj", wy * np.exp(s * (y - x[:, None])), basis(y))
    low = np.zeros((order + 1, order + 1))
    low[:-1, :-1] = basis(x).T @ (wx[:, None] * inner)

    # Integrate the normalized exterior exponential on L < x < infinity.
    low[-1, :-1] = (wx * np.exp(s * (x - L))) @ basis(x) / np.sqrt(2 * s)
    low[-1, -1] = 1 / (2 * s)
    return low


def project(order, p, *, both_exterior_spins=False):
    s = np.hypot(1, p)
    low = lower_kernel(order, s)
    kernel = low + low.T
    H = (np.kron(kernel, (SX + p * SZ) / s)
         + np.kron(low - low.T, ISY) - np.kron(np.eye(order + 1), SX))
    A = H - 1j * GAMMA * np.diag([1] * (2 * order) + [0, 0])
    if both_exterior_spins:
        return A, kernel

    # The exterior decaying spinor lies in ker((SX+p*SZ)/s + i*SY).
    embed = np.eye(2 * order + 2)[:, :-1]
    embed[-1, -1] = -p / (s + 1)
    embed[:, -1] /= np.linalg.norm(embed[:, -1])
    return embed.T @ A @ embed, kernel


def solve(order, p):
    A, kernel = project(order, p)
    values, vectors = np.linalg.eig(A)
    # This window isolates the three branches only at the tested momenta.
    selected = np.flatnonzero(abs(values.real) < 0.4)
    require(len(selected) == 3, "unexpected projected mode count")
    selected = selected[np.argsort(-values[selected].imag)]
    currents = None
    if p == 0:
        # At zero the exterior spinor is (1,0) and T'_0 = kernel * SZ.
        derivative = np.kron(kernel, SZ)[:-1, :-1]
        modes = vectors[:, selected]
        currents = np.diag(modes.conj().T @ derivative @ modes).real
    return values[selected], currents


def matching(z, p):
    """Exact dispersion residual from FILM.md, evaluated after diagonalization."""
    s = np.hypot(1, p)
    return ((s * z - p) * ((z + 1j * GAMMA)**2 - 1)
            - 1j * GAMMA * (1 - np.exp(-2 * s * L)) / s)


def verify():
    decay = np.array([0.145113684, 6.925925926, 6.928960390])
    flux = np.array([0.959674758, 0.007382549, 0.047211042])
    slope = np.array([1.043249479, -48.866666667, 48.823417188])
    h = 2e-8
    for order in (8, 12, 16, 24):
        z, currents = solve(order, 0)
        slopes = (solve(order, h)[0] - solve(order, -h)[0]).real / (2 * h)
        require(max(abs(z + 1j * decay)) < 2e-8, "film decay rates")
        require(max(abs(currents - flux)) < 2e-8, "right-state currents")
        require(max(abs(slopes - slope)) < 1e-3, "finite-difference slopes")
        print(f"order {order:2d}   current {currents}   slope {slopes}")

    for p in (0, 1e-4, 0.02, 0.15):
        z, _ = solve(16, p)
        err = max(abs(matching(z, p)))
        require(err < 1e-9, "dispersion residual")

        # Retaining the second exterior spin creates a projected eigenvalue
        # whose continuum residual has norm 1/s, even at very high film order.
        raw, _ = project(16, p, both_exterior_spins=True)
        levels = np.linalg.eigvals(raw)
        window = levels[abs(levels.real) < 0.4]
        require(len(window) == 4, "missing truncation artifact")
        fake = window[np.argmin(abs(window.imag))]
        fake_err = abs(matching(fake, p))
        require(abs(fake + p / np.hypot(1, p)) < 1e-10, "spurious frequency")
        require(fake_err > 6, "spurious pole escaped the matching test")
        print(f"p = {p:.4f}   matching residual {err:.3g}   extra root {fake_err:.6f}")
    print("PASS Galerkin film check and exterior truncation control.")


if __name__ == "__main__":
    verify()
