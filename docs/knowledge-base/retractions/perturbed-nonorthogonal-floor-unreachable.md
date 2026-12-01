---
title: "The renderer raises the non-orthogonal correctors to 8 on perturbed meshes"
description: "CORRECTED 2026-12-01 - the floor of 8 non-orthogonal correctors for mesh perturbed did not run from 2026-09-04 (ac77c4aa) to 2026-12-01; no study lost data, because no case that a perturbed study rendered reads the token"
aliases: [perturbed floor, _MIN_PERTURBED_NONORTHOGONAL_CORRECTORS, N_NON_ORTHOGONAL_CORRECTORS floor]
kind: retraction
status: retracted
part: verification
tags: [retraction, part/verification]
date: 2026-12-01
code: [workflow/scripts/materialize.py, workflow/scripts/check_nonorthogonal_floor.py, workflow/README.md]
sources: ["STATUS 11.48", "workflow README, mesh kinds", "CLAUDE.md, A refined mesh is non-orthogonal"]
---
# The renderer raises the non-orthogonal correctors to 8 on perturbed meshes

> CORRECTED 2026-12-01. The claim was "if the case exposes `N_NON_ORTHOGONAL_CORRECTORS`, materialisation also enforces a minimum of 8" on `mesh: perturbed` (workflow README). From 2026-09-04 to 2026-12-01 the code did not do this. Commit ac77c4aa inserted the `REFINE_LEVELS` checks into `materialize()` and lost the header line of the floor block; the block then sat after a `raise` and never ran ([code before the fix, `workflow/scripts/materialize.py` L351-L364](https://github.com/leia-openfoam/leia/blob/ecbccdaf/workflow/scripts/materialize.py#L351-L364)). Scope of the void: none. No case that a `perturbed` study rendered reads the token, so no rendered file changed (STATUS 11.48 item 3).

## The claim, and where it lived

1. The workflow README, in the list of mesh kinds, since 2026-07-30 (d8444292).
2. The comment at `_MIN_PERTURBED_NONORTHOGONAL_CORRECTORS` in `workflow/scripts/materialize.py`: "Never let a general perturbed-mesh study silently inherit the uniform-mesh default of one correction."

## Why it was wrong

An edit inserted a new check between the comment block and the floor block and dropped the line `if mesh == "perturbed" and "N_NON_ORTHOGONAL_CORRECTORS" in tokens:`. Python accepted the dead code after the `raise` without a warning, and no test covered the floor. The defect was found by a read of the code on 2026-12-01 (STATUS 11.47 item 8 (vi)).

## What survives

1. All data. The floor reaches only a case whose templates read the token, because the token grid of a case holds only the tokens that the case reads (`foam_param.build_token_grid`). Six cases read it: `oscISTDroplet2D`, `transISTDroplet2D`, `oscillatingDroplet3D`, `stationaryDroplet3D`, `popinetTranslating2D`, `popinetTranslating3D`. Every workflow study with `mesh: perturbed` on any branch uses `2Dvortex` or a `davof/*` case, and none of them ever read the token (MEASURED with `git log --all -S`).
2. The pressure gates and the correction sweep (`run_pressure_*_gate.py`, `run_nonorthogonal_correction_sweep.py`) render with `mesh "hex"`, perturb the mesh afterwards and keep their own floor of 8; the defect did not reach them.
3. The measurement behind the floor (converged at 8 to 64 correctors on 10 % perturbed meshes, 1 is not enough) is unchanged.

## Propagation (checklist, same commit)

- [x] STATUS.md (11.48)
- [x] METHOD.md: no entry quoted the floor
- [x] the plan document: none quoted it
- [x] the workflow README: the dates of the gap and the new refusal
- [x] every knowledge-base note that quoted it: none; the rule is [[decisions/non-orthogonal-correction-on-refined-meshes]]
- [x] the line in [[retraction-log]]

## Related

[[decisions/non-orthogonal-correction-on-refined-meshes]] - [[concepts/pressure-projection-and-linear-solvers]] - [[concepts/static-local-refinement]] - [[hubs/verification]] - [[retraction-log]]

## Log

### 2026-12-01
Corrected; the header line is restored and the committed check `workflow/scripts/check_nonorthogonal_floor.py` covers the floor (PASS on the fix, 7 FAIL rows on the version before it). Entered in [[retraction-log]].
