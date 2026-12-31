# The review rounds of the claim graph

The procedure is in the skill `method-knowledge-graph`, section "Review rounds". The findings of each reviewer are
`round-NN/reviewer-K.jsonl`; `groups.py round-NN` prints the shares and the weak groups. A "wrong" claim has a wrong detail, no support or
no evidence. The shares are of the claims that the round checked. Tokens are the total of the sub-agents.

| round | claims (all / random part) | wrong | overstated | understated | two facts | missing edges | cold test | tokens, sub-agents |
|---|---|---|---|---|---|---|---|---|
| 01 | 200 / 200, `slls` | 9.0 % | 9.5 % | 1.5 % | 2.5 % | 13 | 9.5 of 10, two defects that mislead | 1.47 million, 6 |
| 02 | 240 / 85, `slls` | 9.2 % (random part 7.1 %) | 12.9 % (random part 7.1 %) | 2.5 % | 1.7 % | 8 | 9.5 of 10, no answer wrong; one output that could mislead (the locator) | 1.78 million, 7 |
| 03 | 240 / 240, `slls` | 13.3 % | 5.8 % | 2.1 % | 1.3 % | 12 | 9.5 of 10, no output that misled | 1.82 million, 7 |
| 04 | 240 / 240, `slls` | 3.8 % (8.8 % before the chats could be read) | 3.8 % | 2.1 % | 0.8 % | 10 | 9.5 of 10, no output that misled | 2.35 million, 9 |
| 04, checked before | 40 / 40, `slls` | 7.5 % (3 claims) | 0 % | 0 % | 0 % | 0 | | |
| 04, list of `verify` | 46 | 8.7 % (4 claims; 24 pointers corrected) | 2.2 % | 0 % | 0 % | 0 | | |
| 05 | 240 / 240, the other methods | 10.0 % | 3.3 % | 2.5 % | 0.4 % | 13 | 9 of 10, no output that misled | 2.30 million, 8 |
| 05, checked before | 40 / 40, `slls` | 2.5 % (1 claim) | 0 % | 0 % | 0 % | 1 | | |
| 06 | 240 / 194, all methods | 6.3 % | 2.1 % | 3.8 % | 0.8 % | 6 | 9.5 of 10, no output that misled | 2.09 million, 8 |
| 06, checked before | 40 / 40, all methods | 5.0 % (2 claims) | 0 % | 2.5 % | 0 % | 1 | | |
| 07 | 307 / 307, all methods, every claim that was left | 9.4 % | 1.3 % | 0.7 % | 0.3 % | 20 | not run | 3.9 million characters read, 8 |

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

## Round 02 (2026-12-31)

- The sample held every unchecked negative and every unchecked claim of `extension` (the weak groups of round 01), and a random rest.
- **Weak groups:** ratings of 80 % and more (28 of 54 not correct, 17 overstated), the part `advection` (25 of 50), above all the source-term probes of
  STATUS 11.26. Settings, decisions, open questions and results are good (7 of 91 without a rating not correct).
- **Causes:** a confounder or an overturning test that a neighbour item had already run; ratings of 70 to 95 with one or two meshes and a derived
  mechanism; words wider than the arm (no velocity extension, one locator, one range of the Courant number). New: exact symbols were rated too low.
- **Rules added:** the step 70 (one or two meshes, MEASURED mechanism) and the step 90 to 95 (exact symbol) in the scale of the schema.
- **Tool changed:** `src` takes words and keeps the tables; `find` counts the words of a token name and prints a weak match first; `why` prints the limits first and names claims of the
  same class without an edge; `brief` follows the edges and lists the remedies that exist.
- **Next round:** the claims that no round checked, from every method.

## Round 03 (2026-12-31)

- A random sample of the `slls` claims that no round checked. 89 of the 240 came from slides, articles and chats (added on the same day): 18 % wrong,
  10 % overstated. The 151 from STATUS, METHOD and the logs: 10.6 % wrong, 3.3 % overstated. The overstated share falls; the wrong share does not.
- **Weak groups:** evidence that is only a chat (6 of 8 not correct), claims of July 2026 (5 of 11), ratings of 80 % and more (15 of 30).
- **Causes:** (1) the scope of a setting: "kinematic and coupled solver" for a token that one solver reads, or a config that does not set the token
  (18 claims, all corrected); (2) a number of another arm or another column; (3) an overturning test that already ran; (4) a result of an earlier setup in the present tense.
- **A finding outside the graph:** the polyhedral run with `householderQR` never selected QR (`slls-adv-0237`); `slls-adv-0016` is retracted. The order 1.070 of the
  "linear fit" belongs to `quadraticTaylor` (`slls-adv-0182`). See `FOR-THE-MAIN-SESSION.md`.
- **Checks added:** `check_kb.py` compares the token of a setting with the case templates and with the config that the scope names; the label of a LaTeX section must exist;
  `kb.py verify` lists the claims whose number does not stand in the cited evidence (53 of 1535), and `kb.py add` prints the same for a draft.
- **Tool changed:** `src` prints the section, the slide, the lines or the header that a file pointer names; one line for an unknown command.
- **Next round:** 240 more `slls` claims, one reviewer on 40 claims that an earlier round checked (what a check leaves behind), one on the list of `verify`.

## Round 04 (2026-12-31)

- 240 random `slls` claims that no round checked, most of them from the end of the conversion. 12 of the 21 "wrong" ones had only a chat as evidence, which the reviewers could not open.
  With the text files of the chats (`KB_CHATS`), all 12 were found there; 2 of round 03 also. A chat stays evidence, but only on the machine that has it.
- **What a check leaves behind:** 3 of 40 claims that an earlier round had checked still had an error: a misread config (`slls-wall-0026`, retracted) and two overturning tests that already ran.
- **Causes:** the overturning test that already ran (again the most frequent); two workers wrote the same fact; a pointer to the pre-registration and not to the result.
- The main session corrected METHOD.md and STATUS.md during the round (list `FOR-THE-MAIN-SESSION.md`); the claims that cite the changed rows were compared again (one number changed).
- **Tool changed:** `src` and `verify` read commits and, with `KB_CHATS`, chats; `why` prints the reason of each edge; `find` names the words that a hit lacks and adds partial matches when
  few claims match; an item number that stands in several lettered blocks needs its letter.
- Tokens above 1.5 million: two more reviewers than planned (claims checked before, and the list of `verify`).
- **Next round:** the other methods (`common`, `eulerian-ls`, `vof`, `davof`, `lent`), which no round checked.

## Round 05 (2026-12-31)

- The first sample of `common`, `eulerian-ls`, `davof`, `vof` and `lent`. The wrong share is that of a first check (10 %), the overstated share is below the limit.
- **Weak groups:** redistancing (6 of 9 not correct), surface tension of `common` (8 of 22), evidence that is a chat (7 of 20). Rules and settings: 0 of 47 not correct.
- **Causes:** the overturning test, the confounder or the open question that a later run had already answered (10 of the 24 wrong claims); a number of a group of models given to one model;
  a result of one estimator beside one of another.
- **Claims checked before:** 1 of 40 with an error, no rating more than 5 points off. Over rounds 04 and 05 together 4 of 80 (5 %), 0 overstated.
- The writing rule of the repository changed during the round (Simplified Technical English was dropped); the review never counted style.
- **Tool changed:** `brief` prints the rules of the topic; `src` prints less of chats and whole files; `review/chat_text.py` makes the private text files of the chats for `KB_CHATS`.
- **Next round:** redistancing and surface tension as whole groups, and a random rest of every method.

## Round 06 (2026-12-31)

- Redistancing and surface tension as whole groups, and a random rest of every method. Surface tension: 4 of 28 `common` claims not correct, redistancing 1 of 8.
- **Causes:** words wider than the test (one flow or one arm written as all); an overturning test that already ran (4 claims); a number that mixes two metrics or runs from before and after a repair.
- **Tool changed:** the edge type `limits`; `find` and `route` name the query words that no claim contains and the hits in the other methods; a LaTeX section is read with its subsections.

# Result after six rounds: not converged

The stop rule of the review (six rounds) applies. The rounds made 1566 checks on 1418 different claims: 1400 in the samples, 120 on claims that an earlier round had checked, 46 from the list of `verify`; 307 of 1726 claims are not checked yet.

| criterion | limit | rounds 05, 06 | reached |
|---|---|---|---|
| wrong or without support, new sample | 3 % | 10.0, 6.3 % | no |
| overstated, new sample | 5 % | 3.3, 2.1 % | yes (also round 04: 3.8 %) |
| cold test | 9 of 10, nothing misled | 9, 9.5 | yes (also rounds 03, 04) |
| wrong, claims that were checked before | (no limit was set) | 2.5, 5.0 % (04: 7.5 %) | 6 of 120 = 5 % |

**What does not converge, and why.** Each new sample holds claims that nobody has checked, so its error rate is that of the writers (4 to 13 %), and the review of other claims does not change it. A check
lowers the rate to about 5 %, not to zero. The remaining errors are of one kind: a claim lists as open a test, a confounder or a question that a later part of the record has answered, or
its words are wider than the arm that ran. The machine checks find wrong numbers, pointers, scopes of settings and edges; they do not find this kind. No defect of the schema was found.

**What follows.** Check the 307 claims that are left in one or two more rounds; do not wait for 3 % on unchecked samples. Trust `*` more than `?`, and read the evidence of either before a decision
depends on it. A session that finishes a test should search the claims for it (`kb.py find <class or topic>`) and correct their `overturn` and `confounders` in the same commit: this removes the main cause.

## Round 07 (2026-12-31): the rest of the claims

- Full coverage of the 307 claims that no round had checked, not a sample: 271 correct, 29 with a wrong detail, 0 without support, 4 overstated, 2 understated, 1 with two facts. After it every claim that existed before the round has been compared
  with its evidence once. Three claims are new from this round (`slls-adv-0259`, `slls-adv-0260`, `slls-ind-0020`) and not checked by a second agent.
- The lead compared 28 of the 36 claims that were not correct with the quoted evidence again. All 28 were confirmed in substance; one was narrowed (`common-visc-0014`: the reviewer's extrapolated value stays marked as derived, and the question stays open).
- **Causes:** a question, a confounder or an overturning test that a later run had already answered (11 claims, again the most frequent; `slls-adv-0239` was answered on the day it was written); the instant T/2 or T missing beside a number;
  a summary sentence of the source that its own table contradicts (`common-cpl-0007`); an effect given to one of two changes that ran together (`eulerian-ls-ext-0050`).
- **Good groups:** rules (1 of 64 not correct), the parts `cluster`, `openfoam` and `process`, `amr`, `cost`. **Weak groups:** viscosity of `common` (3 of 7), source terms of the Eulerian line (7 of 33), open questions (12 of 41).
- A mixed number outside the sample was found on the way, in a claim that round 06 had checked (`eulerian-ls-ext-0013`: gradient of the run with T = 2 beside the volume of the run with T = 8).
- **What the check cannot see:** results that stand only on other branches (`origin/davof-*`). Reviewers found them with `git log`, not with the tool.
- **Next:** no round for coverage is needed. Start one when `kb.py check` counts more than 100 unchecked claims again, or after a merge of the DAVOF branches.
