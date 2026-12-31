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

New from round 07 (2026-12-31), open:

14. **`METHOD.md` 8.1 row `MASS_FLUX` (line 455), `STATUS.md` line 240, the note `decisions/mass-flux-rholent` and the header of `config/rhoLENTStationary2D.yaml`**: "volume and shape equal to three digits".
   The table in that header gives, for rhoLENT against geometricFaceDensity at N = 32, 64, 128: volume error -3.3, +9.6, +0.2 %, shape error +1.6, -36, +0.3 %. Only N = 128 agrees to about 0.3 %. The verdict
   "neutral to better" stands. Claim `common-cpl-0007`.
15. **`STATUS.md` 11.49 item 136, paragraph THE PEAKS**: the hypothesis names the upwind cell or the refined region as the cause of the velocity peaks at each cell crossing. The committed table
   `docs/sl-amr/sl-amr-article/data/tables-v2/one_configuration_max_velocity.csv` has the same peaks on the uniform mesh: strongest period after 10 ms 1.50 ms (N = 80) and 2.00 ms (N = 60) on the uniform and on the adapted mesh,
   mean largest velocity 8.9e-6 and 1.04e-5 m/s on both. So refinement is not the cause, for upwind. A reviewer found it and the lead repeated the spectrum. Claim `slls-cpl-0111`.
16. **`docs/semi-lagrangian-level-set/sl-level-set-article/semiLagrangianLevelSet.tex` line 819, tab:viscous**: the row "mu_f interpolated" (7.013e-3) ran with a face viscosity frozen at the start value (between commits 4267d7b7 and 39e59b3a). A fit
   of the later ladder gives about 1.0e-2 at N = 128, that is 0.93 times the framework form and not 0.64; this value is derived, not measured. The row needs a new run or a remark. Claims `common-visc-0014`, `common-visc-0013`, `common-visc-0005`.
17. **`STATUS.md` 11.29 item 1**: "read at T/2 the extensions win in every data set found (bench N = 512: band gradient error 0.87 against 1.67)". This is the run with T = 2. In the run with T = 8 the gradient error at T/2 is equal
   (8.57 against 8.50), and at T/2 the volume error is about 3 times larger with closestPoint in both runs. Claim `eulerian-ls-ext-0013`.
18. **More DAVOF results that stand on `origin/davof-*` only** (extends item 12): the jet in cross flow (commits 2cf0ed70, 5770d664), the 3D dam break against plicRDF (ebc5601d: 0.745 of the execution time), the rules for interface cells
   (e1d11045, bb14d0c5). Neither `STATUS.md` nor the logs of this branch hold them, so `kb.py find` does not either; the claims now name the commits. Claims `davof-cpl-0001`, `davof-rec-0012`, `davof-adv-0031`.

Done by the main session on 2026-12-31, second pass: items 14, 15 and 17. The note and the config header of item 14 record what was thought then and stay. Item 16 needs a new run or a remark in the article. Items 12 and 18 (DAVOF branches) are open.
