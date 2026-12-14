# PC-407 | Independent checks of the half-space calculations

The local review took place on 2026-12-15 in Shanghai (2026-12-14 UTC). The commands in the [research README](README.md) were run from the K capsule using Python 3.13.0 and NumPy 2.4.6. All four programs exited successfully. The [initial run log](RUN_LOG.md) predates the additional gap-exit test and the Galerkin calculation.

## What the two lattice thresholds measure

The bulk positive-frequency minimum is $1$ at $q=0$ for every $k$. A slow pole with $\Re z=1$ and $\Im z<0$ is still isolated. The disappearance of its decaying tail is a separate event. The directed intervals in [certificate.py](certificate.py) and the monotonicity arguments in [the proof](LATTICE.md) give the following bounds for $k\ge0$. Reflection gives the other endpoint of each interval.

| Threshold | Lower bound on $\tan(k/2)$ | Upper bound on $\tan(k/2)$ |
|---|---:|---:|
| $\Re z=1$ | 0.7587 | 0.7588 |
| $\lvert\lambda\rvert=1$ | 0.962 | 0.963 |

Both real-part tests also verify $|\lambda|<1$ at the bracketing points. The existing $1{,}000$ cells per chart certify the signs of the relevant derivatives across the brackets. The independent orbital calculation reproduced the sign reversal for the other normal axis and the failure of the deliberately growing formal solution at $k=\pi/2$.

## Continuum assumptions and signs

The bounded continuum argument uses a norm-continuous compact coupling that vanishes in norm as $|p|\to\infty$ when joining two half-lines. Fixed-$p$ compactness alone does not give the uniform estimate needed at the two ends of the spectral-flow path. [The proof](CONTINUUM.md) also gives an imaginary frequency shift that preserves passivity along the auxiliary rotation when only the total physical operator and the bulk are known to be dissipative.

For waves $e^{i(qx+py)}$ the normal convolution uses $e^{iq(x-y)}$ in the inverse transform, where $x,y$ denote normal positions. Writing $s=\sqrt{1+p^2}$ gives the nonconstant kernel

$$
 e^{-s|x-y|}\left[\frac{\sigma_x+p\sigma_z}{s}
          +i\,\mathrm{sgn}(x-y)\sigma_y\right].
$$

The tangential displacement $d$ in the current calculation points from the receiving slice to the source slice. The multiplier uses $e^{ipd}$, so inversion in $p$ gives $-i\,\mathrm{sgn}(d)\sigma_z$ in that kernel. These signs give $T'_0(x,y)=e^{-|x-y|}\sigma_z$. The energy flux in the specified coupled-mode norm uses the Hermitian pairing of the right eigenstate with this derivative. The pole slope uses a left-right pairing. The two signs can differ.

## An exterior projection that creates a false crossing

For the scalar film with $\gamma=7$ and $e^{-2L}=710/137781$, [galerkin.py](galerkin.py) uses orthonormal Legendre polynomials of degrees $0,\ldots,m-1$ for each film component and the normalized exterior envelope

$$
 e_s(x)=\sqrt{2s}\,e^{-s(x-L)}\mathbf1_{x>L}.
$$

At $z\ne\pm1$ the decaying exterior solution in [the transfer calculation](FILM.md) has $Y$ proportional to $(sz-p,1)^T$. Since $(zI+D_p)(1,0)^T=(sz-p,1)^T/s$, the rotated exterior spinor is $(1,0)^T$. Undoing the rotation gives the normalized spinor

$$
 v_+=\frac{(1,-a)^T}{\sqrt{1+a^2}},\qquad a=\frac p{s+1}.
$$

The first projection trial kept both spin directions for the same envelope. It produced a fourth, lossless crossing. The extra spinor $v_-=(a,1)^T/\sqrt{1+a^2}$ explains it exactly. Applying the full operator to the state supported only in the exterior gives

$$
 (A_p+p/s)e_s v_-=\big[2(x-L)-1/s\big]e_s v_+.
$$

Indeed the lower triangular kernel integrates $e_s$ over $L<y<x$ and supplies $2(x-L)e_s$ in the first rotated component. The upper triangular kernel annihilates the second rotated component. The constant term supplies $-e_s/s$ in the first component and $-p e_s/s$ in the second.

The right side has norm $1/s$ but is orthogonal to the entire trial space, since the mean of $x-L$ under $e_s^2$ is $1/(2s)$. Projection therefore assigns the state the false eigenvalue $-p/s$ at every film order. Restricting the exterior to $e_s v_+$ removes the artifact. The two-spin trial is retained as a negative control.

## Numerical results and scope

The projection uses 40-point Gauss–Legendre integration on each variable in the triangle $0<y<x<L$ and exact exterior integrals. It diagonalizes the projected unrotated operator without using the dispersion equation to locate roots. The latter is evaluated afterwards. At $p=0$, orders $m=8,12,16,24$ gave the same three current signs. The table shows $m=16$ with the slope taken by centered differences at $p=\pm 2\times10^{-8}$.

| Damping rate | Right-state current | Finite-difference slope |
|---:|---:|---:|
| 0.145114 | 0.95967476 | 1.04324948 |
| 6.925926 | 0.00738255 | −48.86665256 |
| 6.928960 | 0.04721104 | 48.82340303 |

For the three selected modes at $p=0,10^{-4},0.02,0.15$ the largest absolute residual in the scalar matching equation was below $8\times10^{-14}$. The extra projected pole had matching residual above $6$ at all four momenta. The integral quadrature in [film_check.py](film_check.py) separately gave relative eigenfunction residuals below $3\times10^{-13}$. These samples check the implementation. The exact count and sign claims use the analytic proofs.

The [source comparison](SOURCES.md) credits the compact-seam index and distinction between velocity and spectral slope to issue 112. Ma et al. already use the lattice resonance and solve for physical half-space poles at this loss. The quantitative separation of the two lattice thresholds and the local-film calculation are the focus here. The model does not resolve the general unbounded Maxwell problem or establish that a transmission experiment can separate the two deeply damped resonances.
