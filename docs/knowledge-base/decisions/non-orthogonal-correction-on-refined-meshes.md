---
title: "N_NON_ORTHOGONAL_CORRECTORS: a refined mesh gets the non-orthogonal correction"
description: "Rule of the supervisor (2026-12-01): a refined mesh (static or dynamic), a perturbed mesh and a polyhedral mesh use corrected Laplacian and snGrad schemes and at least one non-orthogonal corrector; the renderer refuses a value below 1 and raises perturbed meshes to 8"
aliases: [N_NON_ORTHOGONAL_CORRECTORS, nNonOrthogonalCorrectors, non-orthogonal correction, refined mesh is non-orthogonal]
kind: decision
status: settled
part: verification
tags: [decision, part/verification]
date: 2026-12-01
date_settled: 2026-12-01
decided_by: ["author decision 2026-12-01"]
code: [workflow/scripts/materialize.py, workflow/scripts/check_nonorthogonal_floor.py, cases/default.parameter, CLAUDE.md, AGENTS.md]
sources: ["STATUS 11.48", "CLAUDE.md, A refined mesh is non-orthogonal", "default.parameter, N_NON_ORTHOGONAL_CORRECTORS"]
---
# N_NON_ORTHOGONAL_CORRECTORS: a refined mesh gets the non-orthogonal correction

> Settled 2026-12-01 (author decision). As soon as a mesh has refinement, the run uses the non-orthogonal correction: `corrected` Laplacian and snGrad schemes and `nNonOrthogonalCorrectors >= 1` in every equation with a Laplacian. This applies to `hexRefined`, `polyRefined`, a dynamic mesh (`DYNAMIC_MESH` other than `staticMesh`), `perturbed` and `poly`. The renderer refuses a case that reads `N_NON_ORTHOGONAL_CORRECTORS` with a value below 1 on such a mesh, and raises the value to 8 on `perturbed` ([[retractions/perturbed-nonorthogonal-floor-unreachable]]). The rule is in `CLAUDE.md` and `AGENTS.md`; the record is STATUS 11.48.

## The question

Does a mesh with refinement need the non-orthogonal correction, although its cells are hexahedra?

## The reason

A refined hexahedron next to a level change is a polyhedron: a coarse cell next to finer cells has four faces (two in 2D) in place of one, and hanging nodes. The vector between the two cell centres is not parallel to the face normal. DERIVED for a 2:1 change on cubes, with the coarse cell size h and the fine cell centre at (3h/4, h/4, h/4) from the coarse cell centre: the angle is atan(sqrt(2)/3) = 25.2 degrees in 3D and atan(1/3) = 18.4 degrees in 2D. An `orthogonal` scheme drops the tangential part of the face gradient on these faces. cfMesh polyhedra reach 54 degrees (`cases/default.parameter`, the comment at the token).

| mesh kind | what the renderer does | since |
|---|---|---|
| `hex`, `staticMesh` | renders the value | — |
| `perturbed` | raises the value to 8 | 2026-07-30; did not run 2026-09-04 to 2026-12-01 |
| `poly`, `hexRefined`, `polyRefined`, a dynamic mesh | refuses a value below 1 | 2026-12-01 |

Inert (MEASURED, STATUS 11.48 item 4): the 124 committed configs of the six cases that read the token have 75 variations on such meshes, and none is below 1.

## What it does not cover

1. The count for refined meshes is not measured. The default 1 holds until a sweep (1, 3, 8 on the stationary droplet with static and dynamic refinement) measures it; the polyhedral sweep (`polyDroplet3D_r13p8_nonOrth`, 1, 3, 6) found the correction converged in the first pass ([[concepts/pressure-projection-and-linear-solvers]]).
2. Templates that do not read the token are not checked by the renderer. Known violations (STATUS 11.48 item 5): `cases/2Dvortex` runs the `-fluxCorrection` projection on `perturbed` with `Gauss linear orthogonal`; the kinematic templates `3Dtranslation`, `3Ddeformation`, `3Dshear`, `3DsphereRotation`, `ellipsoidDroplet3D` have `orthogonal` schemes and 0 correctors and run on `hexRefined` and dynamic meshes ([[concepts/sl-dynamic-amr]]). Which operator of the kinematic solver reads these schemes is OPEN.

## Related

[[retractions/perturbed-nonorthogonal-floor-unreachable]] - [[concepts/static-local-refinement]] - [[concepts/sl-dynamic-amr]] - [[concepts/pressure-projection-and-linear-solvers]] - [[decisions/mesh-family-hexahedral]] - [[hubs/verification]] - [[decision-log]]

## Log

### 2026-12-01
SETTLED by the author: "We also need non-orthogonality correction as soon as we have refinement", written as a rule in `CLAUDE.md` and `AGENTS.md`; the renderer refusal added and checked by `workflow/scripts/check_nonorthogonal_floor.py`. Entered in [[decision-log]].
