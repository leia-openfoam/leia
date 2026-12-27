# Roadmap of the semi-Lagrangian level-set line, from 2026-12-27

The supervisor decides the order. Numbers: `STATUS.md` 11.49. This page holds the order of work, the owner and the condition to go on.
Update it in the commit that closes a step.

## Decisions of the supervisor, 2026-12-27

1. The momentum of the mass that the density bound adds (`addedMassMomentum`, item 85) becomes the DEFAULT of every two-phase case.
2. The stationary droplet passes at the order of 1e-8 m/s. A pass is a result equal to or below Basilisk on the same case.
3. The final setup (item 87) runs through the 2D and the 3D method gates on Lichtenberg.
4. A direct comparison of SLLS, Basilisk (latest version) and interFlow with the height function, in ONE container, with the same number
   of MPI ranks. It reports the error metrics, the wall clock, the CPU hours and the number of ranks.
5. The rising bubble is the next case, with the same comparison and the published benchmark.
6. Computational efficiency comes AFTER the physics: only when all cases run physically correctly and SLLS is better than or comparable to
   Basilisk and interFlow. It is skipped where SLLS is already faster.

## Order of work

| Step | Work | Owner | Go on when | State |
|---|---|---|---|---|
| R1 | Default of `addedMassMomentum`; tokens for the final setup; 2D form of the curvature class and of the flux-balance fit | main session | smoke on 4 ranks, 2D and 3D | started |
| R2 | Droplet comparison: stationary, translating, oscillating at 5 and 10 % (item 88) | comparison agent | every solver gives a physically correct run; errors and cost in one table | started |
| R3 | Rising bubble: benchmark, case for the three solvers, hydrostatic and stationary checks, comparison (item 90) | bubble agent | the curves of the published benchmark are met | pre-registered (item 90), smoke runs next |
| R4 | The extension in the kinematic solver, advection regression set | main session | needed by the kinematic arms of the gates | open |
| R5 | Method gate 2D, then 3D, on Lichtenberg | main session | R1, R4 | open |
| R6 | The final setup becomes the default (METHOD.md) | supervisor | R2, R3, R5 | open |
| R6b | The pre-print is finalized with Lamb's oscillating droplet as the LAST case (supervisor, 2026-12-27); since the message of the same day the rising bubble IS in it: one method, same settings, for droplets and bubble | main session | the droplet ladders with the final setup | scope to confirm |
| R7 | Computational efficiency: profile of SLLS against the two solvers, the largest costs first | to assign | R2 and R3 comparable or better; only where SLLS is slower | profile done (item 91, 2026-12-27): the velocity extension takes 62 %; item 92, one search per step in place of three: byte-identical, 23.5 % (uniform) and 18 % (adapted) less time; items 93 A and 94, only updated cells and the place of each point once per step: byte-identical; the three together 39 % (uniform) and 33 % (adapted) less time; next: a new profile |
| R8 | The trace point at the end of the line of grad(psi), own cell-to-cell tracking (item 97): exact test, strain test at a sharp rim, bubble, then the droplets with the same settings | main session; bubble agent for the bubble | the bubble is correct and the droplets are not worse; then it is the one locator of every case | started 2026-12-27 |
| R9 | Larger time step and fewer outer iterations with the final setup (item 98), new profile | main session | all three droplets as accurate as now, one setting for every case; upper bound 12 times less work | started 2026-12-27 |

## Open points that no step above owns

- The capillary source of about 1 1/s that remains in the oscillating droplet (item 86).
- The slow rise of the false velocity in the translating droplet (6e-4 m/s after 20 ms, item 87).
- The effect of the density-bound defect on the coupled runs of the pre-print, and the pre-print text.
- Polyhedral meshes: the curvature class and the point locator need cubic cells.
- The reference rate with air, 5.4 1/s, is from memory and not checked.
