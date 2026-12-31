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
the part that it removes). Read it as a
sentence: `from` supports `to`. Weight: a measurement on the same configuration 1.0, on a
neighbouring flow or mesh 0.5 to 0.7, a derivation 0.4, a hypothesis 0.2.

## The scale of the confidence

The confidence is the probability that the claim survives a competent second attempt. 95: an exact
gate or a confirmed derivation, a measured mechanism, two implementations or flows, three meshes.
80: three meshes and a measured mechanism, one implementation. 60: one or two meshes, the mechanism
is derived or a hypothesis. 40: a second difference in the arm, a known defect elsewhere, a first
implementation, or an estimate. One step lower for each of: one mesh only; a reversed flow read at T
only; built and judged in one session; a divergence that was not traced. A rating from old text
without a measured mechanism is 60 or below.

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
7. After a rebase that brought new claims, run `kb.py check`. If two claims have one id, take your
   lines out, take the remote file, and run `kb.py add` again.

## A new method

Add an entry under `methods` in `claims/methods.json`: title, role, about, parts (and an
abbreviation under `abbr` for a new part). The first `kb.py add` creates the files.
`kb.py build` writes the pages. Add the method to a group if it shares a page with others.
Prepared and empty: `lent`, `vof`.
