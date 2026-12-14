# PC-407 | How far the passive chiral edge mode survives

[Physics Commons](https://openrsi.foundation/openrsi-physics/#commons/p/PC-407) asks when a bulk integer predicts the number of interface modes. This work has a machine-checked lattice result and two analytical extensions. Each has a different scope.

## Registered milestone

With material at $y\ge1$, increasing $k_x$, $M/t=-1$, and passive outer-row loss $7t$, the bulk lower-band Chern integer is $-1$. The slow pole has strictly negative real slope throughout
$$
 |\tan(k_x/2)|\le 795584/1048576=0.75872802734375.
$$
The [198-cell certificate](submission/witness.json) passed the unmodified local checker at level A, milestone L3, improving its bundled record of zero. See [the full verdict](check_output.txt). [A last-cell bound](research/OPTIMUM.md) proves optimality for that version of the registered disk test. The physical branch stays in the real gap for ten more grid ticks. Further out it remains localized up to a second, distinct threshold.

The [lattice proof](research/LATTICE.md) gives a zero-residual eigenvector, a contraction selecting its continuation, a whole-zone localization criterion, and a complete census on the reference line. Its main text uses the rotated geometry with material at $x\ge1$. To read it in the registered orientation use $d=-\sin k_x$ there and reverse slope and current signs. The three crossing signs are then $-,+,-$ and their sum is $-1$. At the slow crossing the pole slope is $-7/\sqrt{45}$ while the normalized energy current is $-\sqrt{45}/7$.

## Beyond the lattice check

The [interface theorem](research/CONTINUUM.md) treats local multiplication films on bounded spatially dispersive half-spaces. Such a film tests an additional short-wavelength limit. For a diagonal loss film on the example, a contrast of 2 or greater closes the essential line gap, however thin the film. The [scalar coating](research/FILM.md) gives three positive energy currents with spectral flow $+1$ in the orientation used there. For every loss strength above $\sqrt{3}$ some thickness interval has this property. One explicit rectangle of parameters has a uniform strict lower bound on the current of the negative-slope pole. These extensions concern bounded two-component media. General unbounded Maxwell operators and experimental resolution of rapidly decaying resonances remain open.

[Ma et al.](https://arxiv.org/abs/2610.37164v1) obtained the crossing and boundary reconstruction mechanism. [Issue 112](https://github.com/OpenRSI-Foundation/physics-commons/issues/112) supplies the uncoated index result and treats compact seams. See the [source comparison](research/SOURCES.md) for precise dependencies.

## Reproduction

Obtain authorized access to the [Physics Commons task dataset](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks). Use the PC-000407 verifier with its own records file. Its directory lists commit c8eaa2a1b604f4106a012d66f660644cbb6a8568. The local SHA-256 digests are b4ac5e70d92ca153aa12a526a6439f4748acc481b7b49d9d1c4b963228de9d4f for check.py and e8d4eb52e636f19e301ddaf846926d7bec4992c8ba3c3861cf6030abf47f44e8 for records.json. The task files are excluded from this repository.

From this directory, replacing the example path with the local task path, run

~~~sh
python3 -IB make_witness.py | cmp - submission/witness.json
python3 -I /path/to/PC-000407/tests/verifier/check.py submission
python3 -B research/certificate.py
python3 -B research/optimal.py
python3 -B research/independent.py
python3 -B research/film_check.py
python3 -B research/film_family.py
python3 -B research/galerkin.py
~~~

Python 3.10+ suffices for the generator, official check and two directed proofs. The independent numerical illustrations use NumPy. See [log.md](log.md) and [the recorded checks](trace/retest.jsonl). The platform decides acceptance after its own checks.
