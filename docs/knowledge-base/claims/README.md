---
title: "Claim graph: schema and rules"
description: "How the claims, the edges and the numbers tables are written, checked and queried"
kind: index
status: settled
part: all
tags: [index]
date: 2026-12-31
---
# Claim graph: schema and rules

[[index]] <- back

A claim is one fact with its scope, its evidence and, where it applies, a confidence. An edge
connects two claims. The files are the source of truth. `kb.py` builds the state pages and a
search cache from them.

| path | content |
|---|---|
| `claims/methods.json` | the registry: methods, their parts, groups of methods, the text of the entry pages |
| `claims/<method>/<part>.jsonl` | one claim for each line; the tool gives the id |
| `edges/<method>.jsonl` | one edge for each line, in the file of the method of its `from` claim; `to` can be in another method |
| `numbers/<method>.csv` | `quantity,value,unit,case,mesh,config,date,source`, one value for each row |
| `state/*.md` | GENERATED pages: one for each part, one for each method, one for each group |

## A claim

| field | content |
|---|---|
| `type` | `result`, `negative`, `decision`, `mechanism`, `open`, `setting`, `rule` |
| `text` | one fact, at most 25 words, readable without the source |
| `status` | `holds`, `retracted`, `superseded` (then `superseded_by` names the successor) |
| `confidence` | whole number in percent. Required for `negative` and `mechanism`. A negative below 40 is a hypothesis: write it as `open` |
| `basis` | required for a new `negative` or `mechanism` from 80 % on: the count that gives the confidence (meshes, implementations, flows, how the mechanism was measured) |
| `scope` | object: solver, flow, mesh, config, implementation. Required for `negative` |
| `number` | the measured value with its unit, short |
| `confounders`, `overturn` | list of what was not removed; the cheapest test that would overturn the claim. Required for `negative` |
| `token`, `value` | for a `setting` |
| `by` | for a decision: `supervisor` when the supervisor took it |
| `evidence` | list of pointers: `STATUS 11.57 items 3-10`, `METHOD 8.1 row SL_CLIP`, `negative-log`, `note concepts/x`, `commit <hash>`, `session <date>`, `skill <path>`, or a repository path |
| `note` | the vault note that explains it |
| `key_claim` | `true` for a claim that belongs on the entry page of the method (few) |
| `code` | list of source paths; `kb.py stale` compares their last change with `verified` |
| `date`, `verified` | the date of the fact; the date of the last check |
| `rated_by`, `reviewed` | `agent`, `main-session` or `supervisor`; `true` only after `kb.py rate` with the word of the supervisor |
| `checked` | the last review round (`round-NN`) in which an agent compared the claim with its evidence |
| `history` | written by the tool: the old value of each corrected field, with the date, the reason and the round |

The queries print the state of the check as a mark after the type or the confidence: `?` nobody
checked the claim after it was written, `*` an agent checked it, no mark: the supervisor reviewed it.

## An edge

`{"from", "to", "type", "weight", "why", "resolved_by"}`. Types: `supports`, `contradicts`,
`depends_on`, `confounded_by`, `supersedes`, `tested_by`, `same_mechanism`, `decided_by`, `remedy_for` (`from` removes or reduces the defect that `to` states; the weight is
the part that it removes), `limits` (`from` states where `to` stops being true; both hold). Read it as a
sentence: `from` supports `to`. Weight: a measurement on the same configuration 1.0, on a
neighbouring flow or mesh 0.5 to 0.7, a derivation 0.4, a hypothesis 0.2.

## The scale of the confidence

The confidence is the probability that the claim survives a competent second attempt. 95: an exact
gate or a confirmed derivation, a measured mechanism, two implementations or flows, three meshes.
80: three meshes and a measured mechanism, one implementation; an exact symbol or gate that
names the failure has 90 to 95 without a mesh series. 70: one or two meshes with a MEASURED mechanism. 60: one or two meshes, the mechanism
is derived or a hypothesis. 40: a second difference in the arm, a known defect elsewhere, a first
implementation, or an estimate. One step lower for each of: one mesh only; a reversed flow read at T
only; built and judged in one session; a divergence that was not traced. A rating from old text
without a measured mechanism is 60 or below.

## Mistakes that the review rounds found (check your draft against this list)

- **The confidence follows the tone of the source.** Count first: 80 needs three meshes AND a measured mechanism.
  Two meshes, one session, a prototype, or a cause that the source calls open give 60 or less.
- **The words are wider than the test.** "Another fit", "in 2D", "only", "each", "does not" need the arm, the sampler,
  the mesh and the flow that ran. Write "the two tested fits", "the 2D droplet at rest".
- **A repaired defect in the present tense.** Look at the next items of the source: if the defect was corrected, write
  "until <date>" and add the `remedy_for` edge.
- **A number that mixes arms.** Name the mesh, the arm and the instant (T/2 or T) for each value. Write a ratio as "times",
  never as an error. A value of another method stands with its own mesh and instant.
- **A confounder or an overturning test that already ran** (the most frequent mistake of round 02). Read the RESULT block, the
  neighbour items and every later item with the same class name before you list it as open.
  When you finish a test, search the claims for its class and topic and correct their `overturn`, `confounders` and open questions in the same commit.
- **A summary sentence copied from the source.** Compare it with the table below it; the table wins.
- **A setting without its scope.** Say for which cases it is valid, and name the other value that is in use.
- **Two facts in one claim.** If one can become false alone, write two claims.
- **`supersedes`** only if the older claim is no longer true or no longer in use; set its status too. If it still holds for its
  own method or scope, use `remedy_for`, `limits` or `contradicts`.
- **`by: supervisor`** where the source says "author", "supervisor" or "decision of the user".
- **An item number in a section with lettered blocks** needs the letter: `STATUS 11.47 K item 3` or `STATUS 11.47 K3`.

## How to write

1. Write the draft lines in a file outside the vault. A claim has a local `key` in place of an id.
   Edges of the draft use the keys or existing ids.
2. `log_refs: ["negative-log:207"]` (file and line number) puts the id at the end of that log line.
3. `{"link": "<id>", "log_refs": [...]}` connects a second log line to an existing claim.
   `{"update": "<id>", "set": {...}, "why": "..."}` changes fields, for example the status of an older
   claim; the old values go to `history`, and `null` removes a field.
   `{"edge": ["<from>", "<to>", "<type>"], "set": {...}, "why": "..."}` changes an edge; `"set": null` removes a wrong one.
4. `kb.py add draft.jsonl --dry` validates. `kb.py add draft.jsonl` writes everything or nothing.
5. `kb.py build`, then `check_kb.py docs/knowledge-base`, then the commit, with the result that the claim states.
6. Never delete a claim and never change its text to another fact. Change the status and add an edge.
   A wrong detail of the same fact is corrected with `update` and `why`.
7. Fetch and rebase BEFORE `kb.py add`, then add, build, commit and push at once. If the rebase after the commit conflicts in a
   `.jsonl` file, abort it, reset to the remote state, delete `<draft>.ids.json` and add the draft again.
8. After a rebase that brought new claims, run `kb.py check`. If two claims have one id, take your
   lines out, take the remote file, and run `kb.py add` again.

## A new method

Add an entry under `methods` in `claims/methods.json`: title, role, about, parts (and an
abbreviation under `abbr` for a new part). The first `kb.py add` creates the files.
`kb.py build` writes the pages. Add the method to a group if it shares a page with others.
Prepared, with only a few claims: `lent`, `vof`.
