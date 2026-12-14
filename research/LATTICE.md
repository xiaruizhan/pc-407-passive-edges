# PC-407 | A slow chiral pole at a strongly absorbing QWZ boundary

## Scope and conventions

The public [PC-407 record](https://openrsi.foundation/openrsi-physics/#commons/p/PC-407) identifies a Qi–Wu–Zhang half-space against vacuum with $M/t=-1$ and loss $7t$ on its outer row. Here the loss means the term $-7it I$ in the generator. Frequencies are in units of $t>0$, time dependence is $e^{-izt_{\rm phys}}$ in scaled time, momenta use unit lattice spacing, and the zero of real frequency is the line of interest. All statements below use this explicit normalization. The [sources](SOURCES.md) separate public information from local calculations.

Take $q=k_x$ normal to the interface and $k=k_y$ tangential, with plane waves $e^{i(qx+ky)}$. The material occupies $n=x=1,2,\ldots$ with the bond to $0$ removed. Set

$$
 h(q,k)=\sin q\,\sigma_x+\sin k\,\sigma_y+
             (\cos q+\cos k-1)\sigma_z,\qquad
 d=\sin k,\quad u=1-\cos k,\quad c=\cos k .
$$

Write $P$ for the lower bulk spectral projector. We use $C=(2\pi i)^{-1}\int\operatorname{tr}P[P_q,P_k]\,dq\,dk$ and positive spectral flow for increasing $\Re z$ as $k$ increases, as in [the prior solution](SOURCES.md). The bulk eigenvalues are

$$
 E_\pm=\pm\sqrt{1+2(1-\cos q)(1-\cos k)}.
$$

The entire line $i\mathbb R$ has singular-value margin at least 1 since $h$ is Hermitian. Write $h=\mathbf v\cdot\sigma$. The unit vector $\hat{\mathbf v}$ has degree $+1$ because its sole north-pole preimage is $(0,0)$ with positive Jacobian. Substitution of $P=(I-\hat{\mathbf v}\cdot\sigma)/2$ gives $C=-1$. The vacuum has $C=0$. The signed interface count below is $C_{\rm left}-C_{\rm right}=+1$. The alternative Berry convention $i/(2\pi)$ gives $C_{\rm right}=+1$ and the same count from $C_{\rm right}-C_{\rm left}$.

Reversing the tangent coordinate changes the sign of the signed count. Reflecting the material half-line reverses its chirality. For the common geometry with $x$ tangential and $y\ge1$ normal in the same original QWZ model, use $|{-x}\rangle,|{+x}\rangle$ as the two spinors below and replace $d$ by $-\sin k_x$. The formulas then give the opposite slopes, with the same damping, decay moduli and absolute current. Reordering the coordinates in the Chern integral changes its sign. A constant unitary change of spinor basis leaves all spectral statements unchanged.

## Complete crossing census

The coefficient multiplying $\psi_{n+1}$ is $(\sigma_z-i\sigma_x)/2$. In the spinors $|{\pm y}\rangle=(1,\pm i)^T/\sqrt2$ write the components as $a_n,b_n$. Put $z_n=z+7i\,\mathbf1_{n=1}$. The exact equations are

$$
 (z_n-d)a_n=-u b_n+b_{n-1},\qquad
 (z_n+d)b_n=-u a_n+a_{n+1},\qquad b_0=0. \tag{1}
$$

The anti-Hermitian part is negative semidefinite. For every normalized right eigenstate, $-\Im z=7(|a_1|^2+|b_1|^2)$. In the new basis put $\Sigma=\operatorname{diag}(1,-1)$ and $X=\sigma_x$. The Hermitian part $H_0$ obeys $\{H_0,\Sigma\}=2d I$, and the loss commutes with $\Sigma$. Taking a real expectation yields

$$
 (\Re z)\langle\Sigma\rangle=d,\qquad
 (\Re z)\langle X\rangle=\Re\langle S\rangle-u\le1-u,
 \qquad (Sa)_n=a_{n+1}. \tag{2}
$$

Here $S$ acts on both spin components. Thus $\Re z=0$ requires $k=0$ or $\pi$, and the second identity excludes $\pi$. The reference line contains only isolated finite-multiplicity edge poles when it meets the spectrum. For example, compressing the inverse bulk symbol gives a parametrix modulo compact operators, as in the continuum argument below or the cited index proof. The strip $|\Re z|<1$ is Fredholm, has index zero by invertibility far up the line, and has discrete spectrum at fixed $k$ by analytic Fredholm theory.

At $k=0$ the components split exactly into $a_1$, the dimer $(b_1,a_2)$ with matrix $\left(\begin{smallmatrix}-7i&1\\1&0\end{smallmatrix}\right)$, and infinitely many lossless dimers with eigenvalues $\pm1$. Let $r_\pm=(7\pm\sqrt{45})/2$. At this point $u'=0$, so the dimer's first derivatives follow from $(z+7i+d)(z-d)=1$. All three crossings are simple.

| Sector | $z(0)$ | $\partial_k\Re z(0)$ | current per unit norm |
|---|---:|---:|---:|
| outer site | $-7i$ | $+1$ | $+1$ |
| fast dimer pole | $-i r_+$ | $-7/\sqrt{45}$ | $-\sqrt{45}/7$ |
| slow dimer pole | $-i r_-$ | $+7/\sqrt{45}$ | $+\sqrt{45}/7$ |

The full signed count is $+1-1+1=+1$. The slow pole alone contributes $+1$ and has $r_-\simeq0.14589803375$. At the crossing $a_2=1,b_1=-i r_-$ and all other entries vanish. Its outer-row energy fraction is $r_-/7$ by passivity.

With norm squared interpreted as the stored energy of the coupled modes, the integrated along-edge bond current per unit energy is $J=\langle H_0'(k)\rangle=c\langle\Sigma\rangle-d\langle X\rangle$. Indeed each tangential bond $B e^{ik}+B^\dagger e^{-ik}$ has derivative expectation $-2\Im\langle B e^{ik}\rangle$, the outgoing current in the norm continuity equation. Onsite absorption enters the sink only. At $k=0$ the ratio $(1-r_\pm^2)/(1+r_\pm^2)$ gives the two dimer currents. This physical model uses energy-normalized resonator amplitudes. An electromagnetic realization would require checking its energy metric and constitutive reduction.

## Exact half-space eigenvector and uniqueness of the slow branch

For fixed real $k$ put $\delta=z-d$, $R=7i+\delta$ and define

$$
 f=(R+2d-u^2/R)^{-1},\qquad
 g=(7i-u^2/R)^{-1},\qquad
 F(\delta)=f-u^2g . \tag{3}
$$

There is a unique fixed point $\delta=F(\delta)$ in the closed complex unit disk, at every real momentum. Set

$$
 \lambda=u[1+(2d+\delta)g],\qquad A=-uf/R .
$$

The formal solution, in the gauge $a_2=1$, is

$$
 a_1=A,\qquad a_n=\lambda^{n-2}\ (n\ge2),\qquad
 b_n=f\lambda^{n-1}\ (n\ge1). \tag{4}
$$

It is a physical half-line state exactly when $|\lambda|<1$. Powers with exponent zero equal one. No division by $\lambda$ is needed at $k=0$. The residual is **identically zero**. The first row uses $RA=-uf$ and $(R+2d)f=1-uA$. The tail uses $\lambda=ug/f$, $(1-u\lambda)f=\delta$, and $\lambda[1-(2d+\delta)f]=u$. Multiplying these last two equations by $\lambda^{n-2}$ gives both tail equations for every $n\ge2$.

One polynomial form of the same zero-residual certificate uses $L=(R+2d)R-u^2$ and $M=7iR-u^2$. Both are nonzero on the unit disk by the resolvent and denominator bounds below. Then

$$
 Q=\delta LM-RM+u^2RL,\qquad A=-u/L,\quad f=R/L,\quad\lambda=uL/M.
$$

Clearing denominators in the first two equations of (1) gives $-Ru+uR=0$ and $(R+2d)R-u^2-L=0$. The tail residuals at $n=2$ reduce to $Q/(LM)$ and $u[(2d+\delta)R+M-L]/M=0$. At each subsequent row they acquire a common power of $\lambda$. The root is fixed by $Q=0$ and $|\delta|<1$, subject to $|\lambda|<1$ for localization. This distinction matters since a growing formal solution can have zero residual.

To prove contraction, $f$ is a diagonal entry of the resolvent of the Hermitian first-row matrix at $z+7i$. For $|\delta|\le1$ this gives $|f|\le1/6$ and $|f_\delta|\le1/36$. Also $|R|\ge6$, $|g|\le3/19$ and $|g_\delta|\le u^2/(42-u^2)^2$. Hence

$$
 |F|\le1/6+12/19<1,\qquad
 |F_\delta|\le1/36+16/38^2<1/25 .
$$

This proves the claim and analytic dependence near every real $k$. Starting at zero, $j$ iterations err by at most $25^{-j}$ in $\delta$. The exact root remains defined even where the tail grows.

Every isolated pole with $-\Im z\le1$ belongs to this branch. For $u>0$ a real pole would have zero first row by the loss identity and then vanish identically by (1). For $-\Im z\le1$ the same bounds on $R,f,g$ hold by imaginary parts alone. The first-row resolvent fixes $(a_1,b_1)=(A,f)a_2$, so $a_2\ne0$. At each $n\ge2$ the vector $(a_n,b_{n-1})^T$ advances by

$$
 \begin{pmatrix}
 u-(z+d)(z-d)/u &(z+d)/u\\
 -(z-d)/u&1/u
 \end{pmatrix}.
$$

Its determinant is one. An $\ell^2$ solution requires an eigenvalue strictly inside the unit disk, and the initial pair lies on that one-dimensional eigenline. Equation (1) then enforces (3) and (4), with $|\delta|<1$ by the bound on $F$. For $u=0$ the explicit dimer decomposition already gives the only slow isolated pole. The infinite-multiplicity flat bulk levels at $\pm1$ are excluded.

The resulting nonreal pole is isolated since the loss has finite rank relative to a self-adjoint operator. Geometric multiplicity is one. In the chosen basis the generator is complex symmetric, so a Jordan chain would require a vanishing bilinear self-pairing. Yet

$$
 (1-\lambda^2)\psi^T\psi=1+f^2+(1-\lambda^2)A^2,\qquad
 |f|^2+2|A|^2\le1/36+2/18^2<1 .
$$

Thus it is algebraically simple. The same identity proves that the scalar resolvent at port $a_2$ has residue $(1-\lambda^2)/[1+f^2+(1-\lambda^2)A^2]$. It is nonzero throughout the localized interval. For $|\lambda|<0.52$ its magnitude exceeds $0.70$ by the preceding bounds.

## A hand-checkable interval

The central interval $|k|\le\pi/3$ already has useful bounds without any interval software. There $u\le1/2$, $c\ge1/2$ and $|d|<0.867$. The contraction estimates first give $|\delta|\le1/6+3/76<0.21$ and $|R|>6.79$. Repeating the resolvent and denominator bounds gives $|f|<0.148$, $|g|<0.144$ and $|\delta|<0.184$. Thus

$$
 |\lambda|\le\tfrac12[1+(1.734+0.184)\cdot0.144]<0.64,\quad
 |A|<0.011 .
$$

Since $\Re f=|f|^2\Re(1/f)$ and likewise for $g$,

$$
 |\Re\delta|<0.148^2(0.184+1.734+0.25/6.79)
   +0.25\cdot0.144^2\cdot0.25/6.79<0.044.
$$

Consequently $|\Re z|<0.911$. The same bounds give $|1/f|<9$ and $\|\psi\|^2=(1+|f|^2)/(1-|\lambda|^2)+|A|^2<1.74$. The loss identity gives $0.049<-\Im z<0.155$ using $7/(81\cdot1.74)$ and $7(0.148^2+0.011^2)$ as inner estimates.

In the normalized state the total weight on all $b_n$ is at most $|f|^2$. Therefore $\langle\Sigma\rangle\ge1-2|f|^2$ and $|\langle X\rangle|\le2|f|$ by Cauchy–Schwarz. This gives $J>0.21$. From the partial derivative formula below,

$$
 |F_k|<0.148^2(2+0.867/6.79)
       +0.867\cdot0.144+0.25\cdot0.867\cdot0.144^2/6.79<0.18.
$$

Thus $\partial_k\Re z>1/2-0.18/(1-1/25)>0.31$. These estimates prove a uniformly localized simple branch and its chirality. The next calculation tightens the bounds and determines the full localization interval.

## Directed interval certificate

On $[-\pi,\pi]$ the slow branch stays inside the open real-part gap $|\Re z|<1$ precisely for $|k|<k_{\rm gap}$. It remains localized precisely for $|k|<k_*$. The two thresholds obey

$$
 0.7587<\tan(k_{\rm gap}/2)<0.7588,\qquad
 0.962<\tan(k_*/2)<0.963 .
$$

Throughout $|k|<k_*$ the current exceeds $0.03$, the slope belongs to $(0.03,1.05)$, and $0<-\Im z<0.15$. For $k_{\rm gap}\le|k|<k_*$ the pole remains isolated from the real bulk spectrum by its nonzero imaginary part. At $|k|=k_*$ the formal solution has $|\lambda|=1$ and is extended. In fact (1) with a unit-modulus tail multiplier gives a real bulk Bloch eigenvalue. For the compact interval $|\tan(k/2)|\le0.58$, which includes $|k|\le\pi/3$, simultaneous strict bounds are

$$
 |\lambda|<0.52,\quad |\Re z|<0.91,\quad 0.09<-\Im z<0.15,\quad
 J>0.45,\quad \partial_k\Re z>0.49 .
$$

The [verifier](certificate.py) uses the following real and complex interval calculation. Reflection takes $(z,f,g,\lambda)$ at $k$ to $(-\bar z,-\bar f,-\bar g,\bar\lambda)$ at $-k$, so current and slope are even. For $k\ge0$ use $v=\tan(k/2)$ on $[0,\pi/2]$ and $v=\cot(k/2)$ on $[\pi/2,\pi]$. In both cases $0\le v\le1$ and $d=2v/(1+v^2)$. The respective $u$ are $2v^2/(1+v^2)$ and $2/(1+v^2)$. Each coordinate range is covered by 1,000 closed rational cells. Starting with the square $[-1,1]+i[-1,1]$, intersect it ten times with the interval image under $F$. Each intersection still encloses the root by (3). All operations round outward on a $10^{-18}$ grid with integer arithmetic. The code aborts on a denominator containing zero, a disjoint intersection, or an undecided strict inequality.

Let $m=|\lambda|^2$. The first chart gives $m<1$ through $v=0.9$, and $m'_k>1$ from $v=0.9$ to $1$. Two additional point enclosures certify $m(0.962)<1<m(0.963)$ in this chart. The second chart gives $m>1$ everywhere. The current and slope expressions are enclosed on the full first-chart interval through $0.963$ using the analytic formula below, extended slightly past the localization endpoint.

On the first chart the point enclosures at $v=7587/10000$ and $7588/10000$ give $\Re z<1$ and $\Re z>1$, respectively, with $m<1$ at both points. Strictly positive slope on the physical branch gives uniqueness of the positive threshold. Reflection supplies the negative one. The real-part window is the same at every $k$ since the minimum positive bulk frequency occurs at $q=0$ and equals one.

With a dot denoting a total $k$ derivative and subscripts partial derivatives,

$$
\begin{aligned}
 F_\delta&=-f^2(1+u^2/R^2)+u^4g^2/R^2,\\
 F_k&=-f^2(2c-2ud/R)-2udg-2u^3d g^2/R,\qquad
 \dot\delta=F_k/(1-F_\delta),\\
 \dot g&=g^2(2ud/R-u^2\dot\delta/R^2),\\
 \dot\lambda&=d[1+(2d+\delta)g]+u[(2c+\dot\delta)g+(2d+\delta)\dot g],\\
 \dot m&=2\Re(\bar\lambda\dot\lambda),\qquad \partial_k\Re z=c+\Re\dot\delta .
\end{aligned}
$$

Summing the geometric series gives $N=(1-m)\|\psi\|^2=1+|f|^2+(1-m)|A|^2$ and

$$
 J=\frac{c[1-|f|^2+(1-m)|A|^2]-2d\Re[\lambda f+(1-m)\bar A f]}{N}.
$$

The actual current uses $m<1$. Beyond this interval the same rational expression is only a continuation. The analytic argument establishes strict positive damping everywhere on the open physical branch, including arbitrarily near the endpoints where no positive uniform lower bound is possible.
