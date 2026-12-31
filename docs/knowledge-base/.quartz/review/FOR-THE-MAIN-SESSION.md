# For the main session: files outside the claim graph that the evidence contradicts

State on 2026-12-31: the main session corrected 1, 2, 3, 4, 5 (the note), 6 and 8 (commit 05c15185). It left the article table of 5,
item 7 (the numbers stand next to the sentence) and item 9 (a move of the blocks would break pointers).

The review does not change these files. Each line names the claim and the place.

1. DONE. **`METHOD.md` 8.1 row `SL_FIT` (line 444)**, `negative-log.md` line 37 and the note `decisions/sl-fit-normal-equations`: "householderQR blows up IDENTICALLY". The run did not
   select QR: no template of a two-phase case renders `SL_FIT`, so both runs used the normal equations; the mesh of the study is void too (tilted wall faces, 2026-09-05).
   Claims `slls-adv-0237`, `slls-adv-0016` (retracted), `slls-adv-0238` (open).
2. DONE. **`METHOD.md` 8 (line 409)** has the shape orders 2.97 and 2.59 from before the fix of the coupled patches of gradU; the present value is 2.84 (2D vortex, CFL 0.5). Claim `slls-adv-0012`.
3. DONE. **`METHOD.md` 8.1 row `GEOMETRY_FIT`**: "NOT for 2D: 5 to 15 % of the curvatures come from the fallback fit". With `SL_FOOT_POINT_REACH forceSupport` no fallback cell is left at rest in 2D
   (STATUS 11.49 item 135). Claims `slls-curv-0072`, `slls-curv-0007`.
4. DONE. **`METHOD.md` 8.1 row `MASS_FLUX_BOUND_RHO`**: "No valid measurement after the fix"; STATUS 11.49 item 84 is later (divergence at step 98 without the bound). Claim `slls-cpl-0051`.
5. DONE. **The note `concepts/linear-semi-lagrangian`, line 41**, and the table of the LSL article: the order 1.070 is given to the linear value fit; the rows are of `quadraticTaylor`
   (`workflow/scripts/make_sl_3d_fig.py`, label "nestedLSQ"). Claims `slls-adv-0182`, `slls-adv-0009`.
6. DONE. **`STATUS.md` 11.49 item 50**: "damps at Lamb's rate only because a capillary source ... cancels". The budget sums to 0.55 1/s and the fit gives 2.70 1/s against 5.24. Claim `slls-st-0038`.
7. LEFT AS IT IS. **`STATUS.md` 11.49 item 185 and the line of the retraction log**: "only where the sheet has 4 cells or more"; the table has one of four cases below 4 cells with 0.94 and 0.68. Claim `slls-adv-0067`.
8. DONE. **`STATUS.md` 11.49 item 208, last line**: `ceil(1/maxCo)`; the run used `floor(1/CFL)` = 3. Claim `slls-amr-0087`.
9. LEFT AS IT IS. **`STATUS.md`: the blocks O to U of section 11.47** stand after the heading 11.48. `kb.py src` finds them; a reader who searches section 11.47 does not.
10. DONE (commit 4a0a4da8). **The note `concepts/linear-semi-lagrangian`**: the `description` in the front matter, the verdict paragraph and the alias `nestedLSQ` still give the order 1.070 to the linear value fit;
   only the row of the table was corrected (found by the cold test of round 05). Claims `slls-adv-0182`, `slls-adv-0009`.
11. DONE (commit 4a0a4da8). **`decision-log.md`, line of 2026-09-05 (`SL_FIT`)**: it still gives "householderQR blows up identically" as the reason, without a mark that the measurement is retracted. Claim `slls-adv-0018`.
12. **The DAVOF comparisons of 2026-12-06 and 2026-12-07** (3D shear and deformation on perturbed and polyhedral meshes) stand on the davof branches only, not on this branch, and no claim holds
   them. Claim `davof-ver-0009` (open) says what was found.
13. **The note `concepts/capillary-time-step`**: the exponent dt^0.35 ("halving the growth exponent costs about seven times the steps") compares runs from before the filter fix f83a1ab with
   runs after it; the plan (`docs/plan-curvature-stabilization.md` section 16.1) voids the older ones. Claim `common-st-0015`.

Done by the main session on 2026-12-31: items 1 to 6, 8, 10, 11 and 13. For item 13 the voiding source is `docs/plan-shannon-parasitic-currents.md`, section "Post-fix results, and what they retract", and not section 16.1 of the other plan. Left as they are: items 7, 9 and 12.
