# Local research and verification record

All times here are UTC on 2026-12-14. The local date in Shanghai was 2026-12-15. Times mark observed session checkpoints. This is a compact research record, with selected commands and their actual output. The environment used Python 3.13.0 and NumPy 2.4.6 in the K capsule. External sources and their roles appear in [SOURCES.md](SOURCES.md).

## Research checkpoints

| Time | Observation |
|---|---|
| 16:55:34 | Began public data and prior-issue checks. The short identifier PC-407 did not match the data field. The canonical identifier is PC-000407. A public raw-data download timed out after 25 seconds. Retrying the public website and repository data succeeded. |
| 16:58:49 | Confirmed the published checker scope and the separate accepted result. Derived the half-space recurrence, the line-crossing constraints and the three resonant poles. |
| 17:00:40 | A sampled fixed point continued to a growing solution near $\pi/2$. This required a localization check independent of the boundary residual. |
| 17:01:51 | The directed interval certificate passed. The interval sweep covers both rational charts and uses reflection. |
| 17:05:42 | Added the continuum proof with a second Fredholm condition for local layers. A straight deformation of a coating can close this second gap. The proof uses a two-copy rotation instead. |
| 17:06:58 | Independent orbital checks passed. The shifted-loss and reversed-hopping controls failed the physical residual as required. |
| 17:08:30 | Cross-checked the resonance dimer and Green-function formulation in Ma et al. The comparison narrowed the distinct claims. A separate publisher fetch was rate limited. It is not a dependency of the proof. |
| 17:10:17 | Computed the three exact scalar-film roots and compared current and spectral derivatives. The middle root had negative slope and positive flux. |
| 17:13:03 | Numerical quadrature of the film equations and transfer derivatives passed. |
| 17:15:19–17:15:22 | Repeated all three programs from the capsule root. Outputs follow. |
| 17:16:36 | Checked all local links in the six Markdown files. Each target is in the same research directory. |
| 17:17:20 | Added elementary bounds on $-\pi/3\le k\le\pi/3$ and checked their numerical margins. This independent estimate needs no interval program. |

The initial optional symbolic-package probe reported that SymPy was unavailable. The exact proof uses polynomial identities and integer interval arithmetic, with no installation needed. The official machine schema and program were not used in this research run. The analytic result concerns the public scope under the stated conventions.

## Recorded checks

~~~text
$ python3 -B explorations/2026-12-15_lossy_edge/research/certificate.py
PASS 1000 tan(k/2) and 1000 cot(k/2) closed cells, reflected at k=0.
Unique cutoff in 0.962 < tan(k*/2) < 0.963.
Physical branch: current > 0.03, slope in (0.03,1.05), decay < 0.15.
|tan(k/2)| <= 0.58: |lambda| < 0.52, |Re z| < 0.91, decay > 0.09,
                      current > 0.45, slope > 0.49.
Exit code 0
~~~

~~~text
$ python3 -B explorations/2026-12-15_lossy_edge/research/independent.py
Bulk 128 x 128 grid gives C = -1.000000000000, gap = 1.000000000000.
101 orbital residuals have maximum 3.08e-15.
Moving the loss inward or reversing the hopping fails the residual check.
Growth control at pi/2 has |lambda| = 1.04127477, Im z = 0.01068602.
Both normal directions reproduce three poles and opposite slope signs.
17 finite sections of 36 rows agree within 4.8e-15.
Smallest sampled right-state current is 0.48086854.
Film threshold and singular values verified for six loss pairs.
Film residuals for Q = 8, 32, 128, 512 are 0.3395826 0.0639851 0.0156446 0.0039065
PASS independent numerical diagnostics and negative controls.
Exit code 0
~~~

~~~text
$ python3 -B explorations/2026-12-15_lossy_edge/research/film_check.py
Exact rational middle-root and sign checks passed.
decay, flux, slope, relative residual
0.145113684 0.959674758 1.043249479 2.21e-13
6.925925926 0.007382549 -48.866666667 2.45e-14
6.928960390 0.047211042 48.823417188 2.42e-14
PASS one unit of spectral flow, three positive currents.
Exit code 0
~~~

The finite sections, FFT illustration and quadrature give numerical cross-checks. The physical branch selection, singular-sequence construction and sign of the middle current are proved separately in the accompanying notes.
