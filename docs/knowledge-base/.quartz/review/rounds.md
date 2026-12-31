# The review rounds of the claim graph

The procedure is in the skill `method-knowledge-graph`, section "Review rounds". The findings of each reviewer are
`round-NN/reviewer-K.jsonl`; `groups.py round-NN` prints the shares and the weak groups. A "wrong" claim has a wrong detail, no support or
no evidence. The shares are of the claims that the round checked. Tokens are the total of the sub-agents.

| round | claims (all / random part) | wrong | overstated | understated | two facts | missing edges | cold test | tokens, sub-agents |
|---|---|---|---|---|---|---|---|---|
| 01 | 200 / 200, `slls` | 9.0 % | 9.5 % | 1.5 % | 2.5 % | 13 | 9.5 of 10, two defects that mislead | 1.47 million, 6 |

## Round 01 (2026-12-31)

- **Weak groups:** negatives (23 of 66 not correct, 14 of the 19 overstated claims), the part `extension` (12 of 27), ratings of 80 % and more
  (15 of 42). Parts without an error: `coupling`, `process`. Retracted and superseded claims: 0 of 28.
- **Causes:** the confidence was not counted (meshes, implementations, measured mechanism) but taken from the tone of the source; words wider
  than the test; a repaired defect in the present tense; a number that mixes arms or instants; a confounder that a later item had removed; an item
  number without the letter of its block (`STATUS 11.47`).
- **Rules and checks added:** the list "Mistakes that the review rounds found" in `claims/README.md`; `kb.py add` refuses a rating of 80 or more
  without the field `basis`; the validator refuses `supersedes` to a claim that holds, an item number that is ambiguous between lettered blocks, and
  a block or a row that does not exist.
- **Tool changed:** `src` (the lines of the evidence that match the claim), marks `?` and `*`, `history`, `sample`, `CURED` in `route`, the scope of a
  setting in `find`, the missing word in `num`, the open claims of the part in `brief`.
- **Next round:** every negative, every claim of `extension`, and a random rest.
