# Statements in articles, decks and reports that the claim graph retracts or contradicts (2026-12-31)

`docs/sl-amr/sl-amr-article/ms.tex` (commit 89ad42e2): no retracted statement was found, but ONE sentence contradicts a table of the
same manuscript (entry 1). A miner read the manuscript. I searched it for the retracted claims by key words; I did not read it in full.

Mark: **SEEN** = I read the statement at this line of the file on 2026-12-31. **MINER** = the place or the reason comes only from the
report of a miner. In every entry the replacement comes from the named claims (`kb.py why <id>`); I did not measure it again.
No document was edited.

## The manuscript for arXiv

1. **`docs/sl-amr/sl-amr-article/ms.tex` lines 1038-1039, sec:walls, SEEN.** Statement: "The largest Courant number of the transport tests is
   0.3, and 0.36 in the time-step study of the rotation." The table `tab:kinematic-cfl` (lines 2215-2222) has the shear and the deformation
   flow at Co = 0.6 and 0.9, and line 2171 discusses them. Replacement: "... is 0.3, 0.36 in the time-step study of the rotation, and 0.9 in the
   time-step study of the shear and deformation flows (tab:kinematic-cfl)". The range of the growth analysis in the same paragraph is
   0.1 <= Co <= 0.75 (line 1030), so the analysis does not cover the runs at 0.9. No claim id: this is a contradiction inside the text.

## Semi-Lagrangian documents

| file and line | statement | claim | what replaces it | check |
|---|---|---|---|---|
| `docs/semi-lagrangian-level-set/sl-level-set-article/semiLagrangianLevelSet.tex` 93-95, 196-197, 2812 | equal convergence on hexahedra and arbitrary polyhedra, "mesh-agnostic" | `slls-adv-0180`, `slls-adv-0023` | pMesh polyhedra do not give a stable transport: the step amplifies far more than on hexahedra | SEEN |
| same file 543-550 | the clamp is inactive in smooth regions and keeps the order | `slls-adv-0187`, `slls-adv-0031` | no clip in the method; the global clip costs +30.4 % volume error in the coupled 2D case, N = 64 | SEEN |
| same file 1926-1929 | BDF2 destabilises the droplet at rest, Euler damps it | `slls-cpl-0075`, `common-cpl-0002` | BDF2 against Euler changes nothing beyond noise at rest | SEEN |
| same file 2726-2730 | the interface is advanced once per step | `slls-cpl-0047` | every outer iteration transports psi again | SEEN |
| same file 2514 and 2824-2825, against 2118 and 2131-2132 | the exact curvature lowers the first-step disturbance by 1.3e6, equal within 0.4 % for every speed; the section with the table says 2.2e4 to 7.1e4 (L1) and 0.6 % | `slls-st-0050` | one norm and one number: `slls-st-0050` has 2.15e-3 to 1.69e-9 (a factor of 1.3e6) and 0.6 %. The two factors can belong to two norms; check this before a change | SEEN |
| `docs/linear-semi-lagrangian-level-set/lsl-level-set-article/linearSemiLagrangianLevelSet.tex` 196-214 (sec:recon) and 470-482 (sec:conv3d) | the results belong to a linear least-squares fit (`nestedLSQ`) | `slls-adv-0181`, `slls-adv-0182` | the rows come from `quadraticTaylor` | statement SEEN, reason MINER and review round 03 |
| same file 64-68 and 650-668 | the stencil averaging makes the linear fit stable and convergent | `slls-adv-0185`, `slls-adv-0009` | the linear value fit without a clip runs away under refinement in the 2D vortex | SEEN |
| `docs/sl-amr/sl-amr-technical-report/slAmrTechnicalReport.tex` 589-592 | speed differences up to a factor of 18 between cluster jobs, "The cause is open" | none; STATUS 11.49 item 15 | the slow runs come from the placement of the ranks | SEEN in both files |
| `docs/analysis-amplification-sl/ms.tex` 2551-2562 (sec:improve) | "Keep `inflowOnly`" as the exact rule | `slls-wall-0020`, `slls-wall-0040` | the wall treatment with advected boundary values; `inflowOnly` grows in tangential flow | SEEN |
| same file 1674-1677 (sec:hexagon) | a boundary cell of a box mesh holds on to its quadratic | `slls-wall-0021` | with `inflowOnly` 32 256 of 33 280 wall cells fell back to a linear fit | SEEN |

## Eulerian documents and comparisons

| file and line | statement | claim | what replaces it | check |
|---|---|---|---|---|
| `docs/gradient-controlled-level-set/gcls-level-set-article/gclsLevelSet.tex` 64-67, 752-753, 895-897 | the checkerboard mode times the distance is an exact eigenmode that grows at the rate mu | `slls-adv-0126` | retracted 2026-10-13 (retraction log); the centred estimate fails for another reason, `slls-adv-0116` | SEEN |
| `docs/sdpls-level-set/sdpls-article/sdplsLevelSet.tex` 3173-3178 | the source controls the gradient "without paying for it in volume conservation" | `eulerian-ls-src-0001` | in the 3D shear flow the shape error is 3.7 times and the volume error 18 times larger | SEEN |
| same file, coupled section | the text does not say that the coupled runs kept the density of time zero | `eulerian-ls-cpl-0001`, `eulerian-ls-cpl-0002` | name the defect; whether the runs are void is an open decision | MINER; a search for "frozen" finds no such note |
| `docs/sdpls-level-set/sdpls-presentation/sdpls-level-set.template.html` 213 | the flattening is unchanged under the source R | `eulerian-ls-src-0047` | retracted: an artefact of the branch with the reversed sign (the negative-results deck marks it) | SEEN; found in this check |
| `docs/plan-combined-source-terms.md` 63-76 | `beta` with the explicit form diverges at every CFL; R over-flattens; R controls steepening but not flattening | `eulerian-ls-src-0045`, `eulerian-ls-src-0047` | all three are marked as retracted in the negative-results deck (lines 154 to 157) | SEEN |
| `docs/knowledge-base/models/sdpls-source.md` 27 | "explicit form diverges at every CFL" | `eulerian-ls-src-0045` | as above | SEEN |
| `docs/geometrically-redistanced-levelset/grl-level-set-presentation/geometrically-redistanced-level-set.template.html` 412-414, and the negative-results deck 196 | the redistancing stays rare | `eulerian-ls-red-0004` | the criterion fires in every step | SEEN |
| `docs/method-comparison/method-comparison-article/methodComparison.tex` 42, 203, 232 and its deck 317, 435-439, 1694 | the velocity extension is dominated, 12 to 27 times the cost | reason: report of the miner of D4 | the statement needs the re-opened verdict of 2026-11-12 (retraction log) | statement SEEN, reason MINER |
| `methodComparison.tex` 339 and the deck 474, 562 | SDPLS is the only viable mechanism | `eulerian-ls-src-0001`, `eulerian-ls-ver-0014` | the source costs shape and volume; it is not shown to be the only one | statement SEEN, reason MINER |
| `methodComparison.tex` 131 and the deck 306: table `benchVortex_decision.tex` | the rows with a source term | `eulerian-ls-ver-0014` | void: reversed sign of the source; the repeats of 2026-08-12 are not in the table | table reference SEEN, reason MINER and review |
| `docs/plan-curvature-stabilization.md` 1557-1566 (18.4) | the explicit coupling is the instability | `common-st-0030`, `common-st-0014` | the scheme is neutral: the force uses psi at the new time level | SEEN |
| `docs/velocity-extension/velocity-extension-presentation/velocity-extension.template.html` 3351 (slide "Which extension") | `meshWave` is the robust default | `eulerian-ls-ext-0002` | `meshWave` is first order; the later studies use `projectionBlend` | statement SEEN, replacement MINER |
| `docs/capillary-level-set-research-roadmap.md` 76-92 (Gate 2) | the auxiliary density without a bound | `slls-cpl-0012` | without the bound the translating droplet diverges | MINER; the equation in the file has no bound |
