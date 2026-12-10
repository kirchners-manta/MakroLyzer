# Session summary

Updated: 2026-12-10. Goal: diagnose and reduce slow lignin ensemble 3D construction.

## Findings and implemented change

UFF minimization dominates: a 12-unit prefix spent 20.69/22.02 seconds there;
Repeated growth, placement trials and retries multiply whole-molecule work.

Added optional `[geometry] intermediate_iterations = 500` for automatic ensembles.
It caps each placement/growth minimization, clamped to the builder's maximum.
Seed-only and final relaxation keep the full `--builder-max-iterations` limit
(default 1500). Omission/null retains existing behavior. No force-field terms,
chemistry checks, convergence requirements or geometry acceptance were removed.
Conformations and retry success can change; increase/omit the cap if needed.

Settings persist in archives and are reused on replay. Older version-1 archives
without the field load unchanged. Actual call budgets and intermediate warnings
remain recorded; reports explain configured budgets and required final checks.
Updated packaged TOML example, user guide, both code overviews, module guide
and implementation plan. Changes are uncommitted on master (HEAD 21e5d98,
GitHub merge of Builder is already complete).

## Verification and limits

Same saved 30-unit ensemble, selected candidate unchanged, no search:
full intermediate budget **133.935 s**, 6 attempts/148 optimizer calls;
cap 500 **35.343 s**, 4 attempts/72 calls. Both passed final geometry/chemistry
checks: approximately **3.79×** in these single profiled runs. Cap 100 failed
this case and is not the recommended starting example.

Clarification: the saved 78-unit archive records complete/succeeded. NEW benchmark
replays failed with full intermediate budget (842.367 s) and caps 100/500; these
are not failures of the user's earlier run. Original provenance: Python 3.12.12,
RDKit 2026.9.2; current benchmarks: Python 3.12.13, RDKit 2026.09.1. Cause of the
replay difference is not isolated. Failed replays are not speedup results.
The cap-500 run overlapped regression tests.
Original ligninTests inputs/results and validation archives remain untouched.

**1449 tests passed**, no warnings, 240.47 seconds in Python 3.12.13 Makro;
Sphinx HTML succeeds with two unreachable external inventories; diff checks pass.
Makro editable install and installed-CLI smoke passed.

Measurements/reproduction:
[performance notes](.scratch/lignin-builder/performance/README.txt).
Parallelism discussed, not implemented: independent strands are the first useful
level; placement trials are another option for a single long strand. Growth
steps within a strand remain sequential. Prefer processes for these RDKit calls;
keep deterministic seeds, ordered diagnostics and current validation/budgets.
Benchmark worker count; avoid nested pools. A seed policy needs deliberate design
because current seeds depend on the serial attempt count.
[RDKit threading guidance](https://rdkit.org/docs/RDKit_Book.html#thread-safety-and-the-rdkit).
Planning estimate for 229 units/8 reasonably balanced strands, 3D only:
full budgets: serial ~1–3 h, 4 workers ~20–60 min, 8 workers ~10–40 min;
cap 500: serial ~15–45 min, 4 workers ~5–15 min, 8 workers ~3–10 min.
These are unbenchmarked extrapolations using quadratic-to-cubic work assumptions
from the 30-unit case, not measured promises. Long uneven strands, retries and
candidate fallback can exceed them. Parallel code is not implemented.
Next: benchmark actual strand lengths before implementing multiprocessing.

## Continuity and references

Lignin modules/resources are in builder_modules/lignin/; shared infrastructure
remains in the parent. Native/archive replay, reports, SVGs and diagnostic
explanations are implemented. Preserve user documentation layout.

[Module guide](polymer_analysis/src/MakroLyzer/builder_modules/LIGNIN_MODULES.md),
[plan](.scratch/lignin-builder/automatic-builder-plan.md), [glossary](GLOSSARY.md),
[interview](.scratch/lignin-builder/automatic-builder-interview.md),
[historical proposal](.scratch/lignin-builder/spec.md) (partly superseded),
[beta-1 notes](.scratch/lignin-builder/beta-1-nomenclature.md),
[linker references](docs/source/builders/01Lignin.rst#lignin-linker-references).
[Ralph Fig. 5](https://research.fs.usda.gov/download/treesearch/22070.pdf#page=9)
(dibenzodioxocin), [Rappé et al.](https://doi.org/10.1021/ja00051a040)
(UFF), [RDKit](https://www.rdkit.org) (chemistry/depictions).
