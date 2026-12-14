"""Independent numerical checks and negative controls for PC-407.

Requires NumPy. This script uses the original orbital basis, separate polynomial
roots and direct matrix spectra. It does not import certificate.py.
"""
import numpy as np
from numpy.polynomial import Polynomial


SX = np.array([[0, 1], [1, 0]], dtype=complex)
SY = np.array([[0, -1j], [1j, 0]], dtype=complex)
SZ = np.diag([1, -1]).astype(complex)
ID = np.eye(2)


def demand(ok, label):
    if not ok:
        raise ArithmeticError(label)


def closed_form(k):
    d, u = np.sin(k), 1 - np.cos(k)
    x = Polynomial([0j, 1.0])
    R = x + 7j
    L = (R + 2*d)*R - u*u
    M = 7j*R - u*u
    roots = (x*L*M - R*M + u*u*R*L).roots()
    slow = [root for root in roots if abs(root) < 1]
    demand(len(slow) == 1, "wrong number of slow quartic roots")
    delta = slow[0]
    f = R(delta)/L(delta)
    lam = u*L(delta)/M(delta)
    return d + delta, -u/L(delta), f, lam


def state(k, n):
    z, a, f, lam = closed_form(k)
    basis = np.array([[1, 1], [1j, -1j]]) / np.sqrt(2)
    plus = np.concatenate(([a], lam**np.arange(n-1)))
    minus = f*lam**np.arange(n)
    return z, lam, np.column_stack((plus, minus)) @ basis.T


def row_error(k, altered=False, reversed_axis=False):
    z, lam, w = state(k, 9)
    hop = (SZ - (1j if not reversed_axis else -1j)*SX)/2
    onsite = np.sin(k)*SY + (np.cos(k)-1)*SZ
    action = w[:-1] @ onsite.T + w[1:] @ hop.T
    action[1:] += w[:-2] @ hop.conj()
    action[int(altered)] -= 7j*w[int(altered)]
    return np.linalg.norm(action - z*w[:-1])


def matrix(k, size, normal_y=False):
    normal, parallel = (SY, SX) if normal_y else (SX, SY)
    onsite = np.sin(k)*parallel + (np.cos(k)-1)*SZ
    hop = (SZ-1j*normal)/2
    links = np.diag(np.ones(size-1), 1)
    H = np.kron(np.eye(size), onsite) + np.kron(links, hop)
    H += np.kron(links.T, hop.conj().T)
    H[:2, :2] -= 7j*ID
    return H


def finite_checks():
    roots = np.array([-7j, -0.5j*(7+np.sqrt(45)), -0.5j*(7-np.sqrt(45))])
    slopes = np.array([1.0, -7/np.sqrt(45), 7/np.sqrt(45)])
    h = 1e-5
    for normal_y in (False, True):
        signs = 1 if not normal_y else -1
        found = []
        for k in (-h, 0, h):
            levels = np.linalg.eigvals(matrix(k, 10, normal_y))
            idx = [np.argmin(abs(levels-z)) for z in roots]
            found.append(levels[idx])
        demand(np.max(abs(found[1]-roots)) < 1e-11, "crossing frequencies")
        demand(np.max(abs((found[2]-found[0])/(2*h)-signs*slopes)) < 1e-7,
               "crossing slopes")
    print("Both normal directions reproduce three poles and opposite slope signs.")

    errors, currents = [], []
    for k in np.linspace(-np.pi/3, np.pi/3, 17):
        z, lam, v = state(k, 36)
        H = matrix(k, len(v))
        levels, vectors = np.linalg.eig(H)
        idx = np.argmin(abs(levels-z))
        mode = vectors[:, idx].reshape((-1, 2))
        overlap = abs(np.vdot(mode, v))/np.linalg.norm(v)
        demand(overlap > 1-1e-10, "direct orbital eigenvector")
        demand(abs(z.imag + 7*np.linalg.norm(mode[0])**2) < 1e-11, "loss identity")
        derivative = np.cos(k)*SY - np.sin(k)*SZ
        currents.append(np.vdot(mode, mode @ derivative.T).real)
        errors.append(abs(levels[idx]-z))
    demand(max(errors) < 1e-11 and min(currents) > 0.45, "finite projection check")
    print(f"17 finite sections of 36 rows agree within {max(errors):.3g}.")
    print(f"Smallest sampled right-state current is {min(currents):.8f}.")


def bulk_and_boundary_checks():
    axis = 2*np.pi*np.arange(128)/128
    q, k = np.meshgrid(axis, axis, indexing="ij")
    v = np.stack((np.sin(q), np.sin(k), np.cos(q)+np.cos(k)-1), axis=-1)
    dq = np.stack((np.cos(q), np.zeros_like(q), -np.sin(q)), axis=-1)
    dk = np.stack((np.zeros_like(k), np.cos(k), -np.sin(k)), axis=-1)
    length = np.linalg.norm(v, axis=-1)
    area = np.sum(v*np.cross(dq, dk), axis=-1) / length**3
    chern = -np.pi*area.mean()
    demand(abs(chern+1) < 1e-12 and length.min() > 1-1e-12, "bulk check")
    print(f"Bulk 128 x 128 grid gives C = {chern:.12f}, gap = {length.min():.12f}.")

    error = max(row_error(k) for k in np.linspace(-1.53, 1.53, 101))
    demand(error < 1e-11, "half-space orbital residual")
    demand(row_error(0.7, altered=True) > 1, "wrong lossy row escaped detection")
    demand(row_error(0.7, reversed_axis=True) > 1, "reversed hopping escaped detection")
    print(f"101 orbital residuals have maximum {error:.3g}.")
    print("Moving the loss inward or reversing the hopping fails the residual check.")

    k = np.pi/2
    z, _, _, lam = closed_form(k)
    demand(row_error(k) < 1e-11 and abs(lam) > 1 and z.imag > 0,
           "formal extension must fail localization and passivity")
    print(f"Growth control at pi/2 has |lambda| = {abs(lam):.8f}, Im z = {z.imag:.8f}.")


def continuum_checks():
    for a, b in ((7, 7), (7, 5.01), (7, 5), (7, 4), (7, 0), (0, 7)):
        G = -SX - 1j*np.diag([a, b])
        mu, nu = (a+b)/2, (a-b)/2
        eta0 = -mu + np.sqrt(max(nu**2-1, 0))
        margin = max(1-abs(nu), 0)
        sig0 = np.linalg.svd(G - 1j*eta0*ID, compute_uv=False)[-1]
        demand(abs(sig0-margin) < 1e-12, "critical singular value")
        for eta in np.linspace(-10, 10, 201):
            sigma = np.linalg.svd(G - 1j*eta*ID, compute_uv=False)[-1]
            exact = abs(np.hypot(1, eta+mu)-abs(nu))
            demand(abs(sigma-exact) < 1e-12, "film margin formula")
    print("Film threshold and singular values verified for six loss pairs.")

    # Periodic-box illustration of the high-frequency singular sequence.
    # The proof in CONTINUUM.md uses the full-line Fourier transform.
    N, length = 2**15, 16
    x = length*(np.arange(N)/N - 0.5)
    q = 2*np.pi*np.fft.fftfreq(N, d=length/N)
    p = 0.6
    support = (x > 0) & (x < 1)
    env = np.sin(np.pi*x)*support
    env /= np.linalg.norm(env)
    z = -0.5j*(7-np.sqrt(45))
    polar = np.array([1, -7j-z])
    polar /= np.linalg.norm(polar)
    radius2 = q*q+p*p
    symbol = ((1-radius2[:, None, None])*SX + 2*q[:, None, None]*SY + 2*p*SZ)
    symbol /= (1+radius2[:, None, None])
    errors = []
    for Q in (8, 32, 128, 512):
        v = (env*np.exp(1j*Q*x))[:, None]*polar
        hv = np.einsum("nij,nj->ni", symbol, np.fft.fft(v, axis=0))
        residual = np.fft.ifft(hv, axis=0) - z*v
        residual[support, 0] -= 7j*v[support, 0]
        errors.append(np.linalg.norm(residual[x >= 0]))
    demand(np.all(np.diff(errors) < 0) and errors[-1] < 0.005, "film residual trend")
    print("Film residuals for Q = 8, 32, 128, 512 are", *(f"{e:.7f}" for e in errors))


if __name__ == "__main__":
    bulk_and_boundary_checks()
    finite_checks()
    continuum_checks()
    print("PASS independent numerical diagnostics and negative controls.")
