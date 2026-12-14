# PC-407 | When a passive film changes edge transport

## Results

[The lattice proof](LATTICE.md) treats the public half-space milestone with $M/t=-1$, outer-row loss $7t$ and vacuum termination. With $x$ normal, material at $x\ge1$ and increasing $k_y$, the lower Chern number is $-1$ in the projector convention and the signed flow is $+1$. There are three simple reference-line crossings with signs $+,-,+$. The unique slow pole has $z(0)=-i(7-\sqrt{45})/2$ and an exact geometric tail. It exits the open window $|\Re z|<1$ at $|k|=k_{\rm gap}$ with $0.7587<\tan(k_{\rm gap}/2)<0.7588$. It remains localized up to a second threshold $0.962<\tan(k_*/2)<0.963$. The right-state current stays positive throughout $|k|<k_*$. The proof gives a compact central certificate on $|k|\le\pi/3$. For $y\ge1$ with momentum $k_x$, reverse the slope and current signs.

[The continuum criterion](CONTINUUM.md) extends the uncoated result in issue 112 to spatial multiplication layers in a bounded nonlocal continuum. It identifies the frozen high-normal-frequency response of the coated medium as an additional Fredholm test. In the regularized two-component example a local loss matrix $-i\,\mathrm{diag}(a,b)$ of any positive thickness preserves the count when $|a-b|<2$. At or above that contrast the essential spectrum meets the reference line for every tangential momentum.

[The scalar-film example](FILM.md) gives one unit of oriented spectral flow but three positive energy currents. Its three crossings have exact profiles and analytic fluxes. The negative-slope pole carries strictly positive energy flux. This demonstrates that the bulk integer alone cannot predict the sum of right-state current signs for these passive coatings, even with both short-wavelength margins intact.

## Verification and limits

Run these commands from the K capsule. The interval proof requires Python 3.10 or later and the standard library. The numerical cross-checks add NumPy.

~~~sh
python3 -B explorations/2026-12-15_lossy_edge/research/certificate.py
python3 -B explorations/2026-12-15_lossy_edge/research/independent.py
python3 -B explorations/2026-12-15_lossy_edge/research/film_check.py
python3 -B explorations/2026-12-15_lossy_edge/research/galerkin.py
~~~

[certificate.py](certificate.py) uses directed integer intervals for a whole-zone proof. [independent.py](independent.py) tests a separate polynomial root calculation in the orbital basis, including deliberately incorrect boundaries and a growing formal solution. It also checks the high-frequency obstruction. [film_check.py](film_check.py) tests the exact middle-root sign and compares direct quadrature to a separate transfer calculation. [galerkin.py](galerkin.py) solves for the film modes in a polynomial basis with an exact exterior spinor. The [review](REVIEW.md) explains how an extra exterior polarization can create a false crossing and records the two lattice thresholds. See also [the original run log](RUN_LOG.md) and [sources](SOURCES.md).

These are local results for the stated models. They leave the general question of unbounded dispersive Maxwell media open. They do not establish an official checker verdict, experimental resolvability of the deeply damped poles, or a literature-wide priority claim.
