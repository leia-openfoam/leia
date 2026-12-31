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
