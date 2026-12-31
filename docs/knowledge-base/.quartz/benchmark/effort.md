# Effort ledger of the claim graph (2026-12-31)

Estimate of the main session before the work: phase 1 about 2 to 3 million tokens and 3 to 5 hours;
phase 2 about 10 to 17 million tokens and 1 to 2 days, most of it the chat transcripts.
"Tokens" is the total that the harness reported for the sub-agents of the row. It counts their whole context, not
only new text. The tokens of the coordinating agent are not measured. "Characters read" is the estimate of the sub-agents.

| work package | sub-agents | tokens (thousand) | characters read (thousand) | wall clock | claims | edges |
|---|---|---|---|---|---|---|
| WP 0 baseline | 1 | 174 | 201 | 2 min | 0 | 0 |
| WP 1 tool, schema, tests | 0 | not measured | - | - | 0 | 0 |
| WP 2 and 5 conversion of SLLS (8 units, in parallel) | 8 | 1984 | 1840 | 7 min | 685 | 729 |
| Check of 45 random claims | 1 | 216 | - | 2 min | 0 | 0 |
| Connections between the units | 1 | 220 | 180 | 5 min | 0 | 176 |
| WP 6 benchmark with the graph (2 runs) and the grading | 3 | 404 | 139 | 5 min | 0 | 0 |
| **phase 1** | **14** | **2998** | | | **688** | **908** |
