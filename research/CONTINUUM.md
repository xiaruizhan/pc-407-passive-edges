# PC-407 | Local absorbing layers in a bounded nonlocal continuum

## Result and relation to prior work

Consider a spatially dispersive, energy-normalized continuum after Fourier transformation along a straight interface. The half-line is $x\ge0$, with normal momentum $q$, tangential momentum $p$, and reference line $i\mathbb R$. Shift the frequency origin if necessary. The [accepted PC-407 contribution, issue 112](SOURCES.md) proves a Chern difference formula for bounded regularized continuum symbols and a compact seam that tends to zero at large $|p|$. A nonzero spatial multiplication operator supported in an arbitrarily thin layer on a continuum half-line is noncompact. On any set of positive measure where one column has norm bounded below, disjointly supported normalized inputs in that column have images with no convergent subsequence.

The following extension permits such a local film, including strongly dissipative and polarization-dependent films. It identifies exactly the extra reference-line test at fixed tangential momentum, and gives a sufficient uniform test for the global oriented pole count. The proof uses the prior **uncoated** index theorem only at its last step. The calculation of the additional essential spectrum and the homotopy for the local film are given here. No priority claim is made for the underlying operator methods.

### Hypotheses

* $h(q,p)$ is a bounded continuous complex $N\times N$ matrix on $\mathbb R^2$ with a direction-independent norm limit $B$ as $|(q,p)|\to\infty$. Let $T_p$ denote the compression to $L^2(\mathbb R_+;\mathbb C^N)$ of the Fourier multiplier $h(D_x,p)$. Use waves $e^{i(qx+py)}$. The uncoated action at the wall is truncation of the convolution.
* A bounded matrix function $V(x,p)$ acts by local multiplication. It is uniformly bounded in $(x,p)$, continuous in $p$ in $L^\infty_x$ norm, and tends to zero in essential supremum as $x\to\infty$ at fixed $p$. A separate compact operator $K_p$ is norm-continuous with $\|K_p\|\to0$ as $|p|\to\infty$. Write $A_p=T_p+V_p+K_p$, $G(x,p)=B+V(x,p)$.
* The physical system is passive if the anti-Hermitian parts $(h-h^\dagger)/(2i)$ and $(A_p-A_p^\dagger)/(2i)$ are nonpositive. Taking nonpositive anti-Hermitian parts of $h,V,K$ separately suffices. The index statement itself uses the two margins

$$
 \gamma_b=\inf_{q,p,\eta}\sigma_{\min}(h(q,p)-i\eta)>0,\qquad
 \gamma_f=\inf_{p,\eta}\operatorname*{ess\,inf}_{x\ge0}
       \sigma_{\min}(G(x,p)-i\eta)>0. \tag{1}
$$

The first test includes $B$ by continuity. The second uses the response left at each point of the film in the limit of arbitrarily high normal spatial frequency. A scalar loss $V=-i a(x,p)I$ with $a\ge0$ satisfies the second automatically, since $\eta$ ranges over the entire real line. Matrix-valued loss requires its own test.

### Statement

At fixed $p$ and any $z\in\mathbb C$, $A_p-z$ is Fredholm exactly when

$$
 \inf_q\sigma_{\min}(h(q,p)-z)>0,\qquad
 \operatorname*{ess\,inf}_{x\ge0}\sigma_{\min}(G(x,p)-z)>0. \tag{2}
$$

With (1), the spectrum in the strip $|\Re z|<\min(\gamma_b,\gamma_f)$ consists at each $p$ only of isolated eigenvalues of finite algebraic multiplicity. There are no reference-line crossings for sufficiently large $|p|$. The signed count with increasing $p$ equals $-C_{\rm right}$ against vacuum. Here $C$ is the Riesz lower-sector Chern number on the one-point compactified momentum plane in the $(2\pi i)^{-1}$ convention of [the lattice calculation](LATTICE.md). Count upward real-part crossings positively. At multiple poles count the change in algebraic multiplicities to the right of the line in a local spectral window.

For two such media the count is $C_{\rm left}-C_{\rm right}$, allowing separate matrix films on the two sides. The full coupling between the half-lines must satisfy the hypotheses on $K_p$ above. In particular it must be compact at each $p$, continuous in operator norm and tend to zero in that norm as $|p|\to\infty$. The theorem describes a bounded effective generator with finitely many internal amplitudes. General unbounded Maxwell operators require further domain and boundary analysis.

## Proof

**Two channels at fixed $p$.** Omit $p$ and let $L=T-B$. The full-line symbol of $L$ tends to zero as $|q|\to\infty$. A product of $L$ and multiplication by any bounded matrix tending essentially to zero at spatial infinity is compact in either order. To see it, approximate the symbol uniformly by smooth compactly supported functions and truncate the spatial multiplier to a finite interval. The resulting kernels are Hilbert–Schmidt by Plancherel, with one spatial variable restricted to a set of finite measure.

Under (2), $B-z$ is invertible. The compressed multiplier $T-z$ has a parametrix obtained by compressing $(h-z)^{-1}$. In either order the product error involves passage across the boundary and back. The two symbols differ from constants by functions tending to zero as $|q|\to\infty$. For smooth compactly supported approximants to those differences, a cross-boundary convolution is Hilbert–Schmidt since its kernel $l$ obeys $\int |s|\,\|l(s)\|^2\,ds<\infty$. Constants have no cross-boundary contribution. Norm approximation gives the compact error. Finally

$$
 (T-z)(B-z)^{-1}(G-z)=T+V-z+L(B-z)^{-1}V .
$$

The last term is compact. Multiplication by $G-z$ has a bounded inverse by (2). Hence $A-z$ is Fredholm.

For necessity, a failing bulk test at a finite $q_0$ gives packets of increasing width with carrier $q_0$, unit norm, polarization in $\ker(h(q_0,p)-z)$ and support receding to $x=\infty$. Their Fourier mass concentrates at $q_0$, so the compressed bulk residual tends to zero by continuity and boundedness. Both the film and the compact term vanish on this sequence in norm. If only $B-z$ is singular, the film test already fails because $V$ tends essentially to zero.

For a failing film test choose unit vectors $w_j$ in the half-line space with $\|(G-z)w_j\|<1/j$. Such vectors exist by the essential infimum, for example by restricting to a finite-measure subset and choosing polarizations from a countable dense set. Modulation by $e^{iQx}$ leaves this norm unchanged. For fixed $w_j$ the modulated vectors converge weakly to zero as $Q\to\infty$, and $\|L(e^{iQx}w_j)\|\to0$ by the Fourier shift and dominated convergence applied to the zero extension. Choose $Q_j$ so this norm and the first $j$ weak pairings with a fixed dense test set have magnitude below $1/j$. This produces a weakly null unit sequence with residual tending to zero, including the compact term. A Fredholm operator has a left inverse modulo compacts and therefore admits no such sequence. This proves (2).

**Discreteness.** Singular values decrease by at most $|\Re z|$ on translating from $i\Im z$ to $z$. Thus (1) gives a connected Fredholm strip. At fixed $p$ the index is zero by invertibility for large $|\Im z|$. Analytic Fredholm theory yields the stated discrete spectrum.

**Moving the film to an auxiliary space.** Scaling the film strength to zero can close its gap. Instead add an identical half-line space carrying the constant matrix $B$. For $s\in[0,\pi/2]$ let $U_s$ be the real rotation of the two copies through angle $s$, tensored with the identity on the original space. Use

$$
 \mathcal A_{p,s}=
 \begin{pmatrix}T_p&0\\0&B\end{pmatrix}
 +U_s\begin{pmatrix}V_p&0\\0&0\end{pmatrix}U_s^\dagger
 +\cos^2s\begin{pmatrix}K_p&0\\0&0\end{pmatrix}.
$$

The enlarged bulk is $\operatorname{diag}(h,B)$ and the limiting matrix with the film is $U_s\operatorname{diag}(G,B)U_s^\dagger$. Both retain the same lower margin in (1). The homotopy is norm-continuous. Uniformly in $s$, its distance to multiplication by $U_s\operatorname{diag}(G,B)U_s^\dagger$ is bounded by

$$
 \sup_q\|h(q,p)-B\|+\|K_p\|\longrightarrow0
 \qquad(|p|\to\infty).
$$

For sufficiently large $|p|$, a Neumann series thus excludes the entire reference line, independently of any $p$ dependence of $V$.

Count crossings on a large compact $p$ interval with these endpoints. Spectral flow is constant in $s$. Indeed at each point of the parameter rectangle choose a small positive real cut in the Fredholm strip missing the spectrum there. It continues to miss on a neighborhood by resolvent openness and boundedness. The change in algebraic count between the reference line inclusive and this cut exclusive along a path in that neighborhood is independent of the chosen cut, since the rank between two admissible cuts stays constant. Subdivide the rectangle into sufficiently small cells. The four changes around each cell sum to zero. Interior contributions cancel and the large-$|p|$ sides have zero flow. This argument also treats nonsimple crossings.

At $s=0$ the two blocks are $A_p$ and $B$. At $s=\pi/2$ they are $T_p$ and $G_p$. Both $B$ and $G_p$ have zero flow by the margins. The uncoated $T_p$ therefore has the same flow as $A_p$. The uncoated continuum theorem in [issue 112, index proof](SOURCES.md) identifies it with $-C_{\rm right}$. For a second half-line, use its own auxiliary copy and rotate both sides, multiplying the full compact perturbation including interfacial coupling by the same $\cos^2s$. The norm decay of that perturbation gives the uniform large-$|p|$ estimate above. Reflection changes the sign of the left contribution. This concludes the proof.

**Passivity during the deformation.** The index proof uses the Fredholm strip and the large-$|p|$ estimate throughout. If $h,V,K$ are separately dissipative, every displayed intermediate generator is dissipative too. If only $h$ and the physical $A_p$ are dissipative, an optional common frequency shift gives a passive deformation. Indeed, $B$ and $T_p$ are dissipative by taking a limit and compressing. Testing $A_p$ on $e^{iQx}w$ for fixed $w$ and taking $Q\to\infty$ as in the necessity proof gives $\Im\langle w,G_pw\rangle\le0$. Thus both ends of the rotation are passive. Put

$$
 b(s)=\max\!\left(0,\sup_{p,\ \|w\|=1}
              \Im\langle w,\mathcal A_{p,s}w\rangle\right).
$$

Uniform boundedness of the coefficients makes $\mathcal A_{p,s}$ Lipschitz in $s$ uniformly in $p$, so $b$ is continuous and vanishes at both ends. Subtracting $i b(s)I$ makes each generator dissipative. This translates the spectral parameter along the entire reference line and preserves both margins, the strip and the large-$|p|$ exclusion.

## A quantitative passive example and a sharp failure threshold

Use an energy-normalized, two-amplitude continuum with unit normal and tangential length scales. Take the inverse stereographic map from the momentum plane to the unit sphere and cyclically permute its coordinates. This gives an explicit regularization

$$
 h(q,p)=\frac{(1-q^2-p^2)\sigma_x+2q\sigma_y+2p\sigma_z}{1+q^2+p^2},\qquad B=-\sigma_x .
$$

The texture is equivalent to that of issue 112 up to rotation and an orientation choice, as detailed in [SOURCES.md](SOURCES.md). The local film exposes the additional short-wavelength condition. The regularizing denominator follows from $ (1-r^2)^2+4r^2=(1+r^2)^2 $. The Hermitian bands have frequencies $\pm1$, and $\|h-B\|=2/\sqrt{1+q^2+p^2}$. The north direction along $+\sigma_x$ has the sole preimage $(0,0)$ with positive orientation, so the degree is $+1$ and $C=-1$. A common real carrier shift translates the reference line and can put both bands at positive frequencies.

Put $K_p=0$ and $V=-i\,\mathbf1_{0<x<L}\,\operatorname{diag}(a,b)$ in the $\sigma_z$ basis for any $L>0$, $a,b\ge0$. This bounded, strictly local film dissipates energy at rate $2\int_0^L (a|\psi_1|^2+b|\psi_2|^2)\,dx$. Define $\mu=(a+b)/2$ and $\nu=(a-b)/2$. The limiting matrix in the film has eigenvalues

$$
 -i\mu\ \pm\sqrt{1-\nu^2}.
$$

More precisely the two singular values of $G-i\eta$ are $\left|\sqrt{1+(\eta+\mu)^2}\ \pm|\nu|\right|$, obtained by multiplying the $2\times2$ matrix by its adjoint. The exact film margin is $\max(1-|\nu|,0)$ including the exterior. Thus

* With $|a-b|<2$ the oriented count is $+1$. The film can have arbitrarily large common loss, including $a=b=7$. The estimate $2/\sqrt{1+p^2}<1-|\nu|$ excludes any crossings at that momentum.
* With $|a-b|\ge2$ the film supplies essential spectrum on the reference line for **every** $p$. At equality the limiting matrix is defective. At $a=7,b=0$ its two imaginary frequencies even coincide with the dimer frequencies in the lattice problem. Here arbitrarily rapid normal oscillations fit inside the finite film. They prevent an isolated-pole count on that line. Adding a common strictly positive loss to both bulk and film translates the frequencies vertically and preserves this obstruction.

For a concrete singular sequence take a normalized smooth envelope $b_0$ supported in $(0,L)$ and a normalized eigenvector $e$ of the limiting matrix at one of the obstructing frequencies $z$. The input $e^{iQx} b_0(x)e$ at fixed $p$ has residual bounded above in squared norm by

$$
 \int_{\mathbb R}
 \frac{4|\widehat b_0(s)|^2}{1+p^2+(s+Q)^2}\,ds
 \ \longrightarrow\ 0 .
$$

Use a unitary Fourier transform and extend by zero. The sequence has unit norm and tends weakly to zero. This explicit construction explains why removing a normal-frequency cutoff from a simulation can change the spectral interpretation of a passive layer.

The rotation step also covers films whose straight interpolation fails the test. For $V=\mathbf1_{0<x<L}(2\sigma_x-i a I)$, the frozen matrix is $\sigma_x-i a I$ inside and $-\sigma_x$ outside, with margin one. At half strength the frozen matrix inside is $-i a I/2$ and its line gap vanishes. The rotated two-copy proof avoids that singular intermediate generator.

The result gives a sufficient global criterion and an exact fixed-$p$ obstruction in this bounded continuum class. The equality between an algebraic pole count and a count of forward energy-carrying modes requires a separate current measurement. The lattice model provides one such calculation. Real Maxwell continua with unbounded curl, material resonances, additional boundary conditions or radiation channels need their own control of the unbounded and continuous parts of the spectrum.
