# Coupled results with one configuration: what changes in the prose of ms.tex

Source: STATUS.md 11.55 (studies `p2*`, `P_RGH_TOLERANCE 1e-09`, second machine; tables in `data/tables-v2/`). State of
2026-12-31, 14:55 UTC. The line numbers are those of `ms.tex` at commit 4c9d3021 (version 19); the manuscript changes, so each
entry starts with the words of the sentence. "Equal" = no change in the printed digits. Nothing here is synced into `ms.tex`.

## A. Sentences that change

| line | sentence (start) | old | new | source |
|---|---|---|---|---|
| 2339 | "The runs of Table (droplets) computed the band in every step and followed (gradient line) with the Runge--Kutta method alone. Both choices only cost time. We have repeated the computations ... is $0.6\,\%$ smaller." | five sentences that explain why the tables come from an older configuration | DELETE all five: the tables are now runs of the method of the two sections (travel band, exact line search) | STATUS 11.55 items 5, 8 |
| 2376 | "At the end, it is $3.8$, $5.8$ and $\SI{8.5e-7}{m/s}$ for $N_f = 60, 80, 104$" | 3.8, 5.8, 8.5e-7 | 3.5, 5.6, 8.6e-7 | `tables-v2/droplets_translating.tex` |
| 2376 | "On the uniform meshes, the velocity error stays below $\SI{4e-7}{m/s}$ in the $L_2$ norm during the whole travel" | below 4e-7 | holds for N_f = 60 and 80 (largest value of the run 3.67e-7 and 2.73e-7); N_f = 104 not finished | `tables-v2/one_configuration_prose_numbers.csv` |
| 2440 | "The translating droplet has the shape, volume and pressure-jump errors of the uniform mesh within $0.3\,\%$, with $31$ to $82\,\%$ of its cells. Its velocity error is $1.2$ to $3.3$ times that of the uniform mesh." | within 0.3 %; 31 to 82 %; 1.2 to 3.3 | within 0.8 % (N_f = 60: volume 0.9920, pressure jump 1.0039; N_f = 80: 0.9997, 1.0013); 45 to 81 % for N_f = 80 and 60; 1.16 and 2.22 times; the N_f = 104 row (present: 31 %, 3.34) is not finished | `tables-v2/droplets_translating.tex` |
| 2450 | caption of the droplet table: "two levels, 16 to 48 processes" | 16 to 48 processes | 16 processes; 8 on the uniform meshes with $N_f = 60$ and $80$ | `tables-v2/one_configuration_runs.csv` |
| 2526 | "The largest velocity on the adapted mesh is $\SI{1.0e-10}{m/s}$ at $\SI{0.2}{s}$ and does not grow." | 1.0e-10 | 8.7e-11 at 0.2 s; between 5.2e-11 and 2.4e-10 after 20 ms; mean over 100 to 200 ms 9.1e-11 against 9.1e-11 over 20 to 100 ms (no growth) | `one_configuration_prose_numbers.csv`, `tolerance_rest.csv` |
| 2777 (table `comparison`, generated) | at rest, this work | 5.5e-12 (L2), 6.8e-11 (largest) | 3.4e-12, 3.8e-11 (uniform, N_f = 80, 8 processes) | `tables-v2/comparison.tex` |
| 2795 | caption of the comparison table: "droplets at $N_f = 80$ ... on uniform meshes" | the row of the 5 % oscillation was an adapted run (6.7562) | the uniform run `p2Osc05UniN80` is still running; until it ends the row keeps 6.8 | STATUS 11.55 item 6 |
| 2531 ff. | paragraph "Pressure tolerance" and its table (written by hand from runs of the cluster) | L2, N_f = 60: 6.30e-12, 6.31e-13, 6.32e-14, 8.22e-15, 4.30e-15 for 1e-9 to 1e-13; N_f = 80: 5.40e-12, 5.44e-13, 5.72e-14, 1.64e-14 (1e-13) | the same study on the second machine, one-configuration runs `t2*`: N_f = 60: 5.95e-12, 6.02e-13, 6.57e-14, 1.79e-14, 1.66e-14; N_f = 80: 5.50e-12, 5.22e-13, 7.21e-14, (1e-12, 1e-13 running); largest velocity, N_f = 60: 7.4e-11, 7.4e-12, 7.4e-13, 1.2e-13, 1.0e-13. The proportionality to 1e-11 is the same; the floor is 1.7e-14 here and 4e-15 to 8e-15 on the cluster (round-off, machine dependent). The series for the diagram: `tables-v2/tolerance_rest_history.csv` | `tables-v2/tolerance_rest.csv` |

## B. Checked and equal (no edit)

- Abstract, highlights, conclusions: "below $\SI{e-6}{m/s}$ in the $L_2$ norm" (largest value of a run 9.1e-7, end values 3.5 to 8.6e-7); "a factor of about $10^3$ or more" (smallest factor: translating against Basilisk, 1.3e3 in L2 and 1.7e3 in the largest velocity, unchanged: 2.0128e-7 and 7.657e-6 for 2.0117e-7 and 7.658e-6; at rest the factor is 2.5e7); "rise velocity within $1.4\,\%$", "volume within $0.1\,\%$".
- Droplet at rest (2365 to 2367): shape error 9.34e-4, 5.43e-4, 3.07e-4 with order 2.02; pressure-jump error 5.13e-5, 6.34e-5, 7.22e-5 ("$6.3\times10^{-5}$" stays). The L2 velocity in the generated table changes (4.82e-12, 3.55e-12, 5.25e-12 for 4.94e-12, 4.98e-12, 1.12e-11); no sentence quotes it.
- Translating (2374 to 2377): "below $2\times10^{-5}$ of the speed of the stream" (1.7e-5); "largest velocity error below $\SI{2e-5}{m/s}$ in every run" (1.65e-5 to 1.82e-5 after 1 ms); "volume error below $6\times10^{-5}$" (3.0e-5).
- Oscillating (2435 to 2437): period error 0.4 % and 0.6 % on the finest mesh; excess of the decay rate from 3.0 to 1.6 1/s; decay rates 8.2, 7.4, 6.9 and 7.3, 6.8, 6.5 1/s.
- Adapted and uniform (2440): "decay rate within $0.1\,\%$ and the period error within $0.2\,\%$" holds for N_f = 60 and 80 (0.9997, 1.0001; 0.9994, 1.0010); "24 to 40 %" of the cells: 40 and 29 % for N_f = 60 and 80 as before; N_f = 104 not finished.
- Rising bubble (2649 to 2651 and the table): every entry equal (N = 32, 48, 64).
- Figure of the kinetic energy: the curve of this work is bit-equal.
- Comparison text (2786 to 2790): 1.3e3, 0.9e3, 1.7e3 unchanged; decay rates 7.4 and 6.8 unchanged.

## C. Not regenerated: these sentences keep their present sources

- Every statement of the section "Upwind scheme and flux correction" and its two tables, the sentences on the runs without the fit, with the start fields of 8 digits, with the kept boundary values (2374: "$\SI{9.0e-5}{m/s}$ ... about 160 times"), with the velocity of the old time level (2650), the N_f = 136 values (2436: "$\SI{5.1}{1/s}$", "$\SI{5.4}{1/s}$"): the variant studies are NOT RUN, by decision (the manuscript loses the variants). Their configs exist (`p2*LU`, `p2*NoFC*`, `p2*NoFit`, `p2*OldLevel*`, `p2*Ascii`, `p2*KeptBoundary`, `p2*N136*`).
- 2441: "$82\,\%$ of the squared velocity error is more than eight cells away" (a field analysis of the N_f = 104 run with `adapted_velocity_error_share.py`): not repeated.
- The two-dimensional runs of 2715 to 2717: not part of this campaign.
- The uniform N_f = 104 rows of the droplet tables, the dotted curve of the rest figure (uniform, N_f = 104) and the last two rows of the tolerance study at N_f = 80: running; `finish15.sh` of the second machine writes them (STATUS 11.55 item 9).
- The picture of the bubble and the opening picture are not rendered again (the fields differ by 2e-3 at most; the slices of the new run are in `data/figures-v2/bubble_slices/`).
