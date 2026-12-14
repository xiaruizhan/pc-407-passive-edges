# PC-407 | One unit of spectral flow with three forward energy currents

A local scalar absorber of finite thickness can change the number of energy-carrying crossings even when the full oriented pole count is fixed. Here is an explicit example in the bounded continuum of [the local-film theorem](CONTINUUM.md). Its bulk texture is related to the prior [issue 112 example](SOURCES.md) by changes in orientation and spin axes. The local film acts on a continuum of normal positions.

## Model and conclusion

Take the half-space $x\ge0$, Fourier momentum $p$ along $y$, and modes $e^{i(qx+py)}$. In energy-normalized coupled-mode units use

$$
 h(q,p)=-\sigma_x+\frac{2(\sigma_x+q\sigma_y+p\sigma_z)}{1+q^2+p^2},\qquad
 A_p=T_p-i\gamma\,\mathbf1_{(0,L)}I,\qquad
 \gamma=7,\quad E=e^{-2L}=\frac{710}{137781}.
$$

Here $T_p$ is the half-line compression of $h(D_x,p)$. A common real carrier shift translates the separating line. All energies below use zero carrier. The film is passive and has the full frozen short-wavelength margin 1. The bulk Chern number is $-1$ with the $(2\pi i)^{-1}$ convention, and the spectral flow is $+1$.

All three crossings are at $p=0$. Frequencies are $z=-ir$ and $J$ denotes the integrated tangential flux divided by stored energy. The exact signs are proved below. The decimals only illustrate their magnitudes.

| $r$ | $\partial_p\Re z$ | $J$ |
|---:|---:|---:|
| 0.145114 | 1.04325 | 0.959675 |
| 6.925926 | −48.86667 | 0.007383 |
| 6.928960 | 48.82342 | 0.047211 |

Thus summing the slope signs gives one while summing the current signs gives three. For the uncoated generator there is a single crossing with current $+1$. The film changes that second sum at the same bulk invariant. The two fast poles are much more lossy than the slow one. Their mathematical existence alone gives no experimental resolution guarantee.

## All reference-line poles

For any normalized right eigenfunction $\psi$ the real part of its paired equation with $\sigma_z$ gives

$$
 (\Re z)\langle\sigma_z\rangle
 =2p\int_{\mathbb R}
  \frac{\|\widehat\psi(q)\|^2}{1+q^2+p^2}\,dq .
$$

This follows by anticommuting the conservative bulk symbol with $\sigma_z$ and using that the loss commutes with it. The Fourier transform is unitary on the zero extension. Hence every crossing lies at $p=0$. Discreteness on the line follows from the [two-channel Fredholm test](CONTINUUM.md).

At $p=0$ the two off-diagonal entries of the symbol are $-1+2/(1+iq)$ and $-1+2/(1-iq)$. For $\psi=(a,b)^T$ put

$$
 U(x)=2\int_x^\infty e^{x-s}a(s)\,ds,\qquad
 W(x)=2\int_0^x e^{s-x}b(s)\,ds .
$$

With $z=-ir$, passivity gives $0\le r\le\gamma$. Put $d(x)=\gamma\mathbf1_{(0,L)}-r$. The equations reduce to

$$
 i d a=-b+W,\qquad i d b=-a+U.
$$

On an interval of constant $d$ the expressions $a=(U-i d W)/(1+d^2)$ and $b=(W-i d U)/(1+d^2)$ give a first-order system using $U'=U-2a$, $W'=2b-W$. Its coefficients are constant on each side of the film boundary and $U,W$ are continuous. Equivalently differentiation gives $a'=-a$ and $b'=b$ inside each interval. The condition $W(0)=0$ leaves one free amplitude, and square integrability requires $b=0$ outside.

Set $\delta=\gamma-r$ and $H=1+\delta^2/E$. Up to a common factor continuity of $U,W$ at $L$ yields the unique possible profile

$$
 \begin{array}{ll}
 a(x)=e^{-x},\quad b(x)=-i\delta e^x,&0<x<L,\\
 a(x)=H e^{-x},\quad b(x)=0,&x>L .
 \end{array}
$$

The matching conditions are $H e^{-L}=e^{-L}+\delta^2e^L$ and $r H e^{-L}=\delta(e^L-e^{-L})$. These conditions also suffice by direct substitution in the integrals. The second reduces to

$$
 r(1+\delta^2)=\gamma(1-E),\qquad
 \delta^3-\gamma\delta^2+\delta-\gamma E=0 . \tag{1}
$$

For the film specified above the three roots are

$$
 \delta=\frac{2}{27},\qquad \delta=\frac{187\pm\sqrt{33549}}{54}.
$$

They are distinct and in $(0,7)$. For the uncoated case $\gamma=0$, passivity forces $r=0$ and the only profile is $(e^{-x},0)$.

## Spectral slope and current from different pairings

Here the stored energy is the integrated squared amplitude. The power across a transverse cut follows from the bond continuity equation for the Hermitian coupling. In detail let $K_s$ couple a slice at $y+s$ into a slice at $y$. Its full-line normal symbol for $s\ne0$ is

$$
 \left(\frac{\sigma_x+q\sigma_y}{\sqrt{1+q^2}}
       -i\,{\rm sgn}(s)\,\sigma_z\right)e^{-\sqrt{1+q^2}|s|}.
$$

This is the inverse transform in the convention $h=B+\int K_s e^{ips}\,ds$. Compression keeps $\|K_s\|\le2e^{-|s|}$. Summing the pair currents across the cut gives $-2\Im\int_0^\infty s e^{ips}\langle\psi,K_s\psi\rangle\,ds$ because a displacement $s>0$ crosses the cut over a length $s$. This is $\langle\psi,T'_p\psi\rangle$. Local loss contributes only to the sink. Divide by the stored energy to obtain $J$. This current is defined in a positive-energy coupled-mode continuum. A Maxwell material would require its own constitutive energy law.

At zero tangential momentum the derivative is $T'_0=\mathcal K\sigma_z$ where $\mathcal K$ has kernel $e^{-|x-y|}$ on the normal half-line. Put $b=-i B_1$ with $B_1$ real and define

$$
 A_2=\int a^2=\frac{1-E+H^2 E}{2},\qquad
 B_2=\int B_1^2=\frac{\delta^2(E^{-1}-1)}2,\qquad
 N=A_2+B_2,\quad D=A_2-B_2 .
$$

Write $Q(f)=\int\!\!\int f(x)e^{-|x-y|}f(y)\,dx\,dy$ for real $f$. Integrating first over $0<y<x$ and doubling gives $Q(a)=A_2+L\delta^2$ and $Q(B_1)=B_2-L\delta^2$. The right-state current is therefore

$$
 J=\frac{Q(a)-Q(B_1)}{N}
   =\frac{D+2L\delta^2}{N}. \tag{2}
$$

At $p=0$, the integral kernel of $T_0$ is real symmetric under transposition including the two spatial variables, and local scalar loss preserves transposition symmetry. The left row eigenfunctional is therefore $\psi^T$. Its pairing with the right state is $D$. Nonzero $D$ excludes a Jordan chain. With the one-dimensional eigenspace and isolation proved above this gives a simple pole. Analytic perturbation, valid since $h$ is analytic in $p$ near zero uniformly in $q$, gives

$$
 z'(0)=\frac{\psi^T T'_0\psi}{D}
       =\frac{Q(a)+Q(B_1)}{D}=\frac{N}{D}. \tag{3}
$$

## Exact sign check

Equation (1) gives $\gamma E=\delta(1-r\delta)$. For the three nonzero roots the pairings simplify to

$$
 \frac{D}{N}=\frac{1+3\delta^2-2\gamma\delta}{1+\delta^2},\qquad
 J=\frac{D}{N}+\frac{4L\delta^2(1-r\delta)}{(1+\delta^2)^2}.
$$

The numerator of $D/N$ is the derivative of the monic cubic in (1). Its signs at the ordered roots are $+,-,+$, all nonzero. The positive derivative roots therefore carry positive current. The middle root is $2/27$, where $D/N=-15/733$. At this root

$$
 J=-\frac{15}{733}+\frac{5680L}{733^2}
 >\frac{365}{733^2}>0 .
$$

Indeed $L>2$ because $e^4<81<137781/710$. For $\gamma=0$, the direct profile gives $N=D=1/2$ and $J=1$. Thus the sign disagreement is an effect of the local passive film. Simplicity and the strict inequalities imply persistence under sufficiently small changes of thickness or loss within this family.

The count here is over **all** isolated complex poles crossing the reference line as real tangential momentum varies. It does not assert that a real-frequency transmission experiment resolves three channels. In particular, two poles lie deep in the lower half-plane and their separation in damping rate is small.

## Independent dispersion check at general real momentum

The following reduction checks the spectral slopes without the left-state pairing. Put $s=\sqrt{1+p^2}$ and use the real orthogonal rotation of the spinors for which $(\sigma_x+p\sigma_z)/s$ becomes $\sigma_x$ and $\sigma_x$ becomes $D_p=(\sigma_x-p\sigma_z)/s$. It leaves $\sigma_y$ fixed. The kernel of the compressed nonconstant part of $h$ is then

$$
 e^{-s|x-y|}[\sigma_x+i\,\mathrm{sgn}(x-y)\sigma_y].
$$

For rotated components $\phi=(\alpha,\beta)^T$ define
$Y_1(x)=2\int_0^x e^{-s(x-y)}\beta(y)\,dy$ and
$Y_2(x)=2\int_x^\infty e^{-s(y-x)}\alpha(y)\,dy$.
On a layer with shifted frequency $w=z+i\gamma_{\rm layer}$ the equation is $(wI+D_p)\phi=Y$. For $w\ne\pm1$,

$$
 Y'=M(w)Y,\quad
 M(w)=\begin{pmatrix}-s&0\\0&s\end{pmatrix}
       +\begin{pmatrix}0&2\\-2&0\end{pmatrix}(wI+D_p)^{-1},
 \qquad M(w)^2=s^2 I.
$$

The boundary is $Y_1(0)=0$. In the exterior the decaying eigenline of $M(z)$ satisfies $Y_1=(sz-p)Y_2$. The layer propagation matrix is $\cosh(sL)I+\sinh(sL)M(z+i\gamma)/s$. Requiring its second column to be on that eigenline gives

$$
 (sz-p)[(z+i\gamma)^2-1]
   =i\gamma(1-e^{-2sL})/s . \tag{4}
$$

The matching suffices since the two integral definitions follow by solving the first-order equations with $Y_1(0)=0$ and decay at infinity. For $\gamma,L>0$ the excluded values $z=\pm1$ or $z+i\gamma=\pm1$ cannot solve (4). In particular all three crossing poles have neighborhoods where this derivation applies. Setting $p=0$ recovers (1). Differentiating there yields $z'(0)=(1+\delta^2)/(1+\delta^2-2r\delta)$ in agreement with (3).

## Complete classification for variable loss and thickness

Keep the same orientation and generator, now allowing any $\gamma>0$ and $0<E=e^{-2L}<1$. Equations (1)–(4) hold throughout this family. The reference line can only be reached at $p=0$. Each real root of (1) lies in $(0,\gamma)$, since the cubic is strictly negative for $\delta\le0$ and strictly positive for $\delta\ge\gamma$. Every real root gives the square-integrable profile above. The bulk and frozen margins remain one for all these scalar films.

### Number of crossings at fixed loss

Set

$$
 b_\gamma(\delta)=\frac{\delta(1+\delta^2)}{\gamma}-\delta^2,\qquad
 e(d)=\frac{d^2(1-d^2)}{1+3d^2}.
$$

Equation (1) is $b_\gamma(\delta)=E$. Its graph runs from $0$ to $1$ on $[0,\gamma]$ and its derivative is $(1+3\delta^2-2\gamma\delta)/\gamma$. For $\gamma<\sqrt3$ there is exactly one simple crossing. For $\gamma=\sqrt3$ this remains true except at $E=1/9$, where $\delta=1/\sqrt3$ is a triple root. For $\gamma>\sqrt3$ put

$$
 d_c=\frac{\gamma-\sqrt{\gamma^2-3}}{3},\qquad
 d_b=\frac{\gamma+\sqrt{\gamma^2-3}}{3}.
$$

The graph has a local maximum at $d_c$ and a local minimum at $d_b$. Substitution of $2\gamma d=1+3d^2$ yields $b_\gamma(d)=e(d)$ at either stationary point. Thus there are **three simple crossings** precisely for

$$
 \gamma>\sqrt3,\qquad
 \max(0,e(d_b))<E< E_c,\qquad E_c=e(d_c). \tag{5}
$$

The lower bound equals zero for $\gamma\ge2$. Each stationary value in the physical domain gives a double root $d$ and a distinct simple root $\gamma-2d=(1-d^2)/(2d)>0$. Away from these boundaries and the triple root, all other parameters give a single simple crossing. The single simple root outside the three-root region has positive derivative of the cubic and hence positive slope and current.

At a stationary root the bilinear pairing $D$ vanishes and the simple-pole slope formula (3) does not apply. The normalized right-state current still has a finite value

$$
 J_{\rm crit}=\frac{2L d^2(1-d^2)}{(1+d^2)^2}>0 .
$$

Indeed $e(d)>0$ forces $d<1$ and $r d=(1+d^2)/2$. At $E_c$ the third root has positive derivative since the cubic factors as $(\delta-d_c)^2(\delta-\gamma+2d_c)$. Lowering $E$ slightly splits the double root into two real roots, both with positive current by continuity. The third retains positive current. Hence **every $\gamma>\sqrt3$ admits an open interval of film thicknesses with three positive currents and signed flow one**. For $\sqrt3<\gamma<2$ the same conclusion holds on the three-root side of the lower boundary.

The multiple roots here are also algebraically multiple poles of the matching problem. At $p=0$, the integral matching extends to complex $\delta$ near each such root, with $z=i(\delta-\gamma)$. All denominators remain nonzero. The profile, continued in $\delta$, has the transpose pairing

$$
 \psi^T\psi=\frac{\delta(1+\delta^2)(1+3\delta^2-2\gamma\delta)}
                 {2\gamma E}.
$$

This follows by substituting the profile in the bilinear pairing and using (1). Thus all nearby simple roots give algebraically simple eigenvalues, even for complex $\delta$. At fixed $E$, a small generic variation of $\gamma$ separates the roots since the cubic discriminant is a nonzero polynomial in $\gamma$. This changes the operator in norm. On a sufficiently small isolating contour, matching accounts for every enclosed eigenvalue and the total Riesz rank is constant. The double and triple roots therefore have algebraic multiplicities two and three, each with a one-dimensional eigenspace. At those parameters the signed count is defined by spectral flow of the cluster.

### Exact current signs at fixed thickness

Use $t=\delta^2>0$. Solving the cubic for $\gamma$ and simplifying the two pairings gives

$$
 g_E(t)=\frac{\sqrt t(1+t)}{E+t}=\gamma,\qquad
 \frac DN=\frac{P_E(t)}{(1+t)(E+t)},\qquad
 J=\frac{P_E(t)-2Et\log E}{(1+t)(E+t)},\qquad
 P_E(t)=t^2+(3E-1)t+E . \tag{6}
$$

The derivative $g_E'(t)=P_E(t)/[2\sqrt t(E+t)^2]$ determines the slope sign at each simple crossing. For $E\ge1/9$ the function is increasing, with a stationary point only at the triple root for $E=1/9$. For $0<E<1/9$ define

$$
 t_\pm=\frac{1-3E\pm\sqrt{(1-E)(1-9E)}}2 .
$$

Then (5) equivalently reads $g_E(t_+)<\gamma<g_E(t_-)$. The middle root is the only one with $t\in(t_-,t_+)$ and negative slope. Both outer roots carry strictly positive flux because $-2Et\log E>0$.

For a vanishing or negative current the quadratic $t^2-A(E)t+E$ must be nonpositive, with $A(E)=1-3E+2E\log E$. This requires $A(E)\ge2\sqrt E$. Let $E_J$ be the unique solution of $A(E_J)=2\sqrt{E_J}$ in $(0,1/9)$. Uniqueness follows from $A'(E)=-1+2\log E<0$, the limiting value $A(0^+)=1$ and $A(1/9)<2/3$. A rational enclosure in [film_family.py](film_family.py) gives $0.05930054487<E_J<0.05930054489$.

* For $E>E_J$, every crossing carries positive flux.
* At $E=E_J$ the flux vanishes only at the middle root for $\gamma=g_E(\sqrt E)=E^{-1/4}$. It is positive elsewhere.
* For $0<E<E_J$, put $v_\pm=(A(E)\pm\sqrt{A(E)^2-4E})/2$. These roots are strictly between $t_-$ and $t_+$, because $P_E(v_\pm)=2Ev_\pm\log E<0$. The middle flux is negative exactly for $g_E(v_+)<\gamma<g_E(v_-)$. It vanishes at those two boundaries. All remaining currents are positive.

This describes every simple crossing. The bulk count stays one throughout. When all three crossings are simple and all currents nonzero, the sum of current signs is either one or three.

### An explicit parameter rectangle

Set $\gamma=2$ and $E=9/125$. Then $L=\tfrac12\log(125/9)>1$ since $e<3$. The cubic factors as $(\delta-2/5)(\delta^2-8\delta/5+9/25)$. The ordered roots are $(4-\sqrt7)/5,\ 2/5,\ (4+\sqrt7)/5$. At the middle crossing

$$
 \partial_p\Re z=-\frac{29}{3},\qquad
 J=-\frac3{29}+\frac{144L}{841}>\frac{57}{841}.
$$

The outer currents are positive. At this loss the full three-root interval is $0<E<2/27$. In particular every $E_J<E<2/27$ works for three positive currents.

In fact the signs are uniform throughout the closed rectangle

$$
 \frac{19}{10}\le\gamma\le\frac{201}{100},\qquad
 \frac1{16}\le E\le\frac{73}{1000}. \tag{7}
$$

To see this, $g_E(t)$ decreases in $E$. Hence $g_E(1/9)\ge10000/4971>201/100$ and $g_E(16/25)\le(164/125)/(16/25+1/16)<19/10$. The three positive roots in $t$ lie on alternating sides of these two test points. Also $\log 2>2/3$ by the series for $2\operatorname{arctanh}(1/3)$, so $A(E)\le A(1/16)<23/48$. As $t+E/t\ge2\sqrt E\ge1/2$, the numerator of $J$ exceeds $t/48$. For the middle root $1/9<t<16/25$ gives $(1+t)(1+E/t)<3$. Thus **the middle current exceeds $1/144$ throughout (7)**. The scalar film can change the count of forward energy currents on an open set of physical parameters while preserving the oriented spectral flow. Reversing the orientation along the interface reverses every signed slope and current together.
