# Correctness of the two sets of answers (2026-12-31)

A third reader compared each answer with the sources: `STATUS.md` (11.49, 11.51 to 11.58), `METHOD.md`
sections 0 and 8.1, the three logs, the tables of the pre-print and the skill reference on thin sheets.
Scale: 1 = correct and complete for the question; 0.5 = correct in part, or a material omission; 0 = wrong or not found.
The scores are the judgement of one reader. A difference of 0.5 in the total is not significant.

| question | present tools (A) | claim graph (B) |
|---|---|---|
| 1 failed remedies | 0.5 | 1 |
| 2 one configuration | 1 | 1 |
| 3 cost | 0.5 | 0.5 |
| 4 AMR | 1 | 1 |
| 5 orders and errors | 0.5 | 0.5 |
| 6 harmonic far field | 1 | 1 |
| 7 pressure tolerance | 1 | 1 |
| 8 psi at a wall | 1 | 1 |
| 9 clip and value bound | 1 | 0.5 |
| 10 time order | 1 | 1 |
| **total** | **8.5** | **8.5** |

## Reasons for each score below 1

- **A, question 1:** the answer says that no confidence is recorded. The skill reference gives a confidence for each route.
- **A, question 3:** the ratio 1.9 is 2.5 / 1.35. The value 2.5 includes the diagnostics of the test. Without them the ratio is 1.70 / 1.35 = 1.3. (STATUS 11.49 item 212 also prints 1.9; 11.53 item 13 is later.)
- **A, question 5:** all numbers are correct, but the label "over V0" is wrong. The table divides by the volume of the exact field on the mesh (STATUS 11.49 item 168). At T/2 and N = 32 the deformation flow has 3.50 in the table and 1.73 over V0.
- **B, question 3:** the ratio 5.3 "at equal conditions" is not a fair ratio. The value 7.1 of the turning frame includes the exact data on the inflow faces, which is a cost of the test (STATUS 11.49 item 212). The correct value 1.70 is in the answer, but the answer does not use it for the ratio.
- **B, question 5:** the answer gives the orders to N = 256, but not the four shape errors at N = 256. It does not name the normalisation.
- **B, question 9:** the answer gives one of two retractions. The retracted gain of the value bound (25 to 68 % at N = 64; eikonal order 0.01 to N = 128) is missing.

## The source of each error of B in the claim graph

- **Question 3:** `numbers/slls.csv`, the three rows of the turning frame with 28.7, 17.1 and 7.1. They do not say that the inflow data of the test are in the cost. Claim `slls-cost-0022` has the correct ratio 1.3, and `slls-cost-0026` and `slls-cost-0027` have the two values. The answer says that no claim exists, so the query did not find them.
- **Question 5:** no error in the graph. The four rows for N = 256 are in `numbers/slls.csv` with the mark "older wall class"; the answer left them out. The rows do not name the normalisation.
- **Question 9:** no error in the graph. Claim `slls-adv-0036` has the status "retracted" and the number; the answer does not use it.

## Notes without an effect on the score

- Question 3: the values 1.70 and 1.35 come from different machines, flows and meshes. The ratio 1.3 is an estimate. The value 1.70 is from the first 300 steps.
- B, question 1: two verdicts are missing: a more accurate departure point (`slls-adv-0048`, confidence 40 %) and the two-pass model in the shear flow.
- A, question 4: the runs with a finest cell of 1/256 and 1/512, which did not start, are missing.
- B, question 4: `slls-amr-0089` calls the question of the finest cell open. STATUS 11.49 item 215 already says that a finest cell of 1/512 does not reach the error of plicRDF. The claim names the cost as the reason for the stop; item 215 names the falsified prediction.
- B, question 6: the range "45 to 263 times" starts at 20 for one pad at N = 64 (STATUS 11.57 item 3). The answer does not say that the supervisor must still decide on the closure (item 10).
- A, question 8: three failures are missing: a fixed patch value, the patch value as first value, and `layerBlended`.
- Question 10: both answers omit STATUS 11.53 item 14. At N = 64 the two-pass model still has a part that is first order in the time step (ratio 1.95).
