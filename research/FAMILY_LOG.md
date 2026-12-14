# Film family check, 2026-12-15

The extension of [FILM.md](FILM.md) starts from its integral equations and energy metric. It gives the full simple-pole and current sign regions for the scalar coating. It also treats the stationary roots separately. No additional external data are used.

On 2026-12-14 at 17:44:41 UTC, the following commands ran from the K capsule. Both returned exit code 0.

~~~sh
python3 -B explorations/2026-12-15_lossy_edge/research/film_family.py
python3 -B explorations/2026-12-15_lossy_edge/research/film_check.py
~~~

[film_family.py](film_family.py) uses the Python standard library. The rational checks enclose the threshold by bounding the odd power series for the logarithm. They also verify the example, both types of stationary point and the rectangle estimate. The grid compares the analytic classification with integer discriminants, direct root brackets and norm pairings. Numerical quadrature of the half-line kernel uses the elementary inner integral and Simpson integration of the outer variable. The exterior integral is truncated 30 length units beyond the film. The grid and quadrature are numerical cross-checks of the analytic proof.

~~~text
0.05930054487 < E_J < 0.05930054489
Exact factorization and current bounds passed for the example and rectangle.
Five exact fold points passed, including both fold orientations.
Grid of 26820 films gave 24418 single crossings, 215 triples with positive currents, 2187 triples with a negative current.
E=0.072 at gamma=2. Columns are decay, slope, current.
1.72915026 7.85309649 0.30548017
1.60000000 -9.66666667 0.12180549
0.67084974 2.81357018 0.48700238
E=0.040 at gamma=2. Columns are decay, slope, current.
1.90158055 1.58910289 0.67900599
1.35112802 -4.27528852 -0.06841158
0.74729143 3.68618562 0.36901852
PASS scalar film family.
~~~

The earlier [film_check.py](film_check.py) also passed. Its largest relative integral-equation residual was $2.21\times10^{-13}$ for the original $\gamma=7$ film. The results describe a bounded continuum in the stated energy norm. Spectral flow and flux signs alone do not quantify resolution in a frequency scan.
