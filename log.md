# PC-407 research record

14 December 2026 UTC, 15 December in UTC+8. The initial analytic and numerical work used the public problem, #112 and Ma et al. [Original run notes](research/RUN_LOG.md), [independent Galerkin and gap checks](research/REVIEW.md) and [film family](research/FAMILY_LOG.md) describe the lattice, continuum and generalization. The earlier lattice work used an increasing normal coordinate x. Read the registered problem with normal y throughout the witness calculation.

## After obtaining the task specification

The registered task gave a quantitative target inside the real gap. We kept the registered inputs separate from the contribution. The file names, fingerprints, execution commands and dependency information are in [README.md](README.md).

- 17:38 UTC. Continued the contraction along the registered orientation and bisected the exit of the real part from the gap. This put the physical exit near 795594.4768 momentum ticks. One-tick estimates of required disk sizes increased toward that edge, while the allowable radius decreased.
- 17:39. Five trial schedules failed continuation where two-tick intervals gave way to one-tick ones. For the first choice the required join exceeded 4975 frequency ticks versus the proposed radius 4350. Carrying half of the previous radius plus 650 ticks across the transition, with a 3600 tick floor, gave a 198-cell proposal. The numerical centers are disposable approximations. The disk test certifies the exact branch.
- 17:40. Generated witness.json with [make_witness.py](make_witness.py), ran the registered Python checker and obtained [the verdict](check_output.txt). Tested the last-tick interval sizes to understand the difference between the observed score and physical gap.
- 17:42 onward. [Independent bounds](research/optimal.py) isolate the gap exit and lower-bound the inevitable width of the final interval computation. [The proof](research/OPTIMUM.md) covers any wider last cell by inclusion. Independent review checked the two sign conventions, the forced width against the available radius, and the original checker result.

The checker decides its scoped branch test. The additional index, coating and current arguments require separate review.

## About the records

[trajectory.jsonl](trace/trajectory.jsonl) is a redacted selection of actual Codex tool inputs and outputs, with the original UTC event timestamps. The primary and research labels distinguish coordinating and specialist work. The export selects task-specific research events and excludes conversations, browser/account actions, other projects, absolute paths and nonpublic inputs. Long events use excerpts. Helper bindings in these excerpts belonged to the research session. Early trials and intermediate constants can differ from the final note. The public scripts are the reproducible implementation. [retest.jsonl](trace/retest.jsonl) separately records fresh verification commands and results. Historical relative commands in the research logs used a dated exploration prefix. Run the commands in [README.md](README.md) from this repository root.
