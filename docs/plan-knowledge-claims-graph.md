# Plan: the permanent memory of the project as a claim graph

Date: 2026-12-31. Status: PROPOSAL, nothing of it is built. The supervisor asked for a plan to
refactor the sources of permanent memory and analysis into the form that is cheapest to query
for an agent, with connections of different strength between the pieces of knowledge.

## 1. Goal and the measure of success

A session or a sub-agent must find the present state of a topic, the failed routes with their
confidence, and the evidence, without reading a notebook in time order.

| measure | now (MEASURED 2026-12-31) | target |
|---|---|---|
| text that holds the state | `STATUS.md` 19 096 lines, 2.04 MB (about 510 000 tokens), 117 sections, 695 numbered items | not read at all in a normal session |
| knowledge base | 172 notes, 2.15 MB (about 540 000 tokens); negative log 181 lines, 108 kB (27 000 tokens to read it once) | one query returns at most 40 lines |
| loaded into every session and every sub-agent | `CLAUDE.md` 1040 lines, 64 kB (about 16 000 tokens) | at most 15 kB, the rest by pointer |
| state of one topic at session start | hub note + notes + STATUS sections: 20 000 to 80 000 tokens | at most 1 500 tokens (a generated page) |
| brief of a sub-agent | a fork inherits the conversation: 600 000 to 840 000 tokens for each agent of 2026-12-30/31 | a fresh agent with a generated brief of at most 3 000 tokens |
| copies of one fact | STATUS, knowledge base, METHOD.md, skill, memory | one record, the other places are generated views or pointers |

Acceptance test of the whole refactor (work package 0): ten fixed questions of the kind that
sessions ask ("what failed for thin sheets and how sure are we", "which gate decided the line
search", "what is the cost of one cell step", "what is open in the AMR line") are answered with
the present tools and with the new ones; the tokens read and the correctness are recorded for
both. The refactor passes if the tokens fall by a factor of 10 or more at equal correctness.

## 2. Where the tokens go now

1. `STATUS.md` is a laboratory notebook in time order. The present truth about one topic is
   spread over many items, and superseded items stand next to valid ones.
2. One fact is written in up to five places with different age.
3. The links of the knowledge base have no type and no strength.
4. The logs (decision, retraction, negative) are long prose lines without fields; a query by
   scope or confidence is not possible.
5. Numbers are quoted from prose.
6. `CLAUDE.md` carries the incident stories next to the rules and is loaded everywhere.
7. Sub-agents are forks, because a short and complete brief cannot be generated.

## 3. Target structure

Plain text in git is the source of truth. A cache for queries is built from it.

```
docs/knowledge-base/
  claims/<part>.jsonl        one claim for each line (append-only ids)
  edges/<part>.jsonl         one typed, weighted edge for each line
  numbers/<theme>.csv        quantity, value, unit, case, mesh, configuration, source
  notes ...                  the present notes (prose), each claim points to its note
  state/<part>.md            GENERATED: the present state of one part, at most 60 lines
  .quartz/kb.py              the query tool (extended)
  .quartz/kb.sqlite          GENERATED cache with full-text search (git-ignored)
status/<section>.md          the old STATUS sections, one file each, frozen
STATUS.md                    GENERATED index: section, one line, pointer
```

Four layers and one reading rule: (0) the generated state page, (1) the claims and edges,
(2) the notes, (3) the frozen STATUS sections and the raw data. An agent reads a lower layer only
when a pointer of the layer above sends it there.

### 3.1 A claim

```json
{"id": "adv-0412", "part": "advection", "type": "negative",
 "text": "A harmonic far field next to a transported band loses the exact translation.",
 "status": "holds", "confidence": 85,
 "scope": {"solver": "kinematic", "flow": ["translation", "shear", "deformation"],
           "mesh": "cubic N 32-128", "config": "plain transport, band 6+pad"},
 "number": "edge error reaches the interface layer in about one step for each layer",
 "confounders": ["one implementation", "band transport reads outside cells"],
 "overturn": "a band transport with one-sided stencils at the band edge",
 "evidence": ["STATUS 11.57 items 3-10", "config/slAmr/nb*.yaml", "commit 657ef844"],
 "note": "concepts/sl-marginal-structure-damping",
 "date": "2026-12-31", "verified": "2026-12-31", "rated_by": "agent", "reviewed": false}
```

Types: `result`, `negative`, `decision`, `mechanism`, `open`, `setting`, `rule`.
Status: `holds`, `retracted`, `superseded` (with the id of the successor). Nothing is deleted.
`confidence` is required for `negative` and `mechanism` (scale: the level-set skill, section 8).
`reviewed: false` marks a rating that the supervisor has not seen; a query can list these.

### 3.2 An edge

```json
{"from": "adv-0398", "to": "adv-0405", "type": "confounded_by", "weight": 0.6,
 "why": "the extension model is first order in time in every arm", "resolved_by": "adv-0409"}
```

Types: `supports`, `contradicts`, `depends_on`, `confounded_by`, `supersedes`, `tested_by`,
`same_mechanism`, `decided_by`. Weight from 0 to 1: a measurement on the same configuration 1.0,
on a neighbouring flow or mesh 0.5 to 0.7, a derivation 0.4, a hypothesis 0.2.

### 3.3 Queries (all return a bounded number of lines)

| command | answer |
|---|---|
| `kb.py state <part>` | the generated state page: claims that hold with 80 % or more, open questions, last decisions |
| `kb.py route <words>` | failed routes with scope, confidence, confounders and the overturning test |
| `kb.py why <id> [--depth 2]` | the strongest supporting and contradicting claims along the edges |
| `kb.py num <quantity> [case] [mesh]` | rows of the numbers tables with their source |
| `kb.py brief <topic> --budget 3000` | the text for a sub-agent: constraints, state, rated routes, pointers |
| `kb.py stale` | claims whose evidence is older than the last change of the code they name |
| `kb.py review` | ratings that the supervisor has not reviewed |
| `kb.py since <date>`, `search`, `show`, `open` | as now |

## 4. Work packages, each with its gate

Order: 0, 1, 2, 6 first (they give the benefit for the open campaigns); 3, 4, 5 next; 7, 8, 9
need the supervisor at each step.

| WP | content | gate | effort (estimate, HYPOTHESIS) |
|---|---|---|---|
| 0 | Baseline: the ten questions answered with the present tools; tokens and correctness recorded | the record exists | 1 hour |
| 1 | Schema, validator (`check_kb.py`: fields, ids, dangling edges, confidence on negatives, evidence paths exist), the cache build, the queries `route`, `why`, `state`, `brief`, `review` | unit tests on a toy graph; build under 5 s | 3 hours |
| 2 | The three logs become claims and edges: negative log (181 lines), decision log (115), retraction log (68). One fresh sub-agent for each part of the method, from a generated list; every claim keeps the pointer to its log line; a rating without a measured mechanism starts at 60 % or below; all ratings `reviewed: false` | every log line has exactly one claim id; `kb.py review` lists the ratings for the supervisor | 4 to 6 hours of agent time |
| 3 | Settings: `METHOD.md` table becomes `setting` claims (token, value, deciding gate); `METHOD.md` is generated from them with its prose kept in notes | generated file equals the present table | 2 hours |
| 4 | `STATUS.md`: sections become frozen files under `status/`; `STATUS.md` becomes a generated index. Claims are extracted for the sections of the present method lines first (11.44 to 11.57, about 300 items), older sections only where a note cites them | every item of these sections is reachable from a claim or marked "history"; no text lost (byte count of `status/` equals the old file) | 1 day of agent time |
| 5 | Numbers tables from the curated CSV files that exist under `docs/**/data/tables`, and from the STATUS items of WP 4 | each number quoted in a state page resolves with `kb.py num` | 3 hours |
| 6 | Generated state pages for the hubs; the session start in the guide reads `kb.py state <part>` in place of the hub chain | the ten questions again: tokens and correctness | 2 hours |
| 7 | `CLAUDE.md`: the incident stories move to `decisions/process-operating-rules` as claims of type `rule` with their evidence; the guide keeps each rule in short form with a pointer. Target 15 kB. EVERY moved section is shown to the supervisor before the commit; `AGENTS.md` stays byte-identical | the supervisor's approval for each section; `diff CLAUDE.md AGENTS.md` empty | 3 hours plus review |
| 8 | Skills and memory: the skill keeps the working method; its state files (`method-state.md`, `thin-sheets-and-extension.md`) become pointers to generated state pages or are generated from the claims. Memory keeps preferences of the supervisor and pointers only; entries that repeat a claim are removed after the supervisor's yes | no fact exists in two hand-written places | 2 hours plus review |
| 9 | Sub-agents: fresh agents with `kb.py brief` as the default; a fork only when the task needs the conversation. Measure the tokens of the next campaign | tokens for each agent below 150 000 for a narrow task | with the next campaign |
| 10 | Optional: a local embedding index for fuzzy search, if `search` with full text misses too much | decided after WP 6 from the misses of the ten questions | later |

## 5. Rules after the refactor

1. A result, a decision, a failed route or a retraction is written as a claim in the commit of the
   result. A negative claim has scope, number, confidence, confounders and the overturning test.
2. A new claim that changes an older one gets a `supersedes` or `contradicts` edge; the older
   claim keeps its text and changes its status.
3. A number is written once, in a numbers table or a curated CSV; everything else quotes it.
4. Prose (notes, campaign logs) explains; it is never the only place of a fact.
5. Generated files (`state/*.md`, `STATUS.md`, the settings table) are never edited by hand.
6. `check_kb.py` fails a commit with a claim without evidence, a negative without confidence, a
   dangling edge or a generated file that differs from its source.

## 6. Risks

- **Wrong ratings from the conversion.** An agent rates 180 old negative lines. Remedy: the
  marker `reviewed: false`, a low starting value where the mechanism was not measured, and the
  review list for the supervisor.
- **Loss of information.** Remedy: nothing is deleted; the old files are frozen byte for byte;
  every claim points to its source line.
- **Two truths during the migration.** Remedy: one part of the method at a time; a part is either
  old or new; the generated state page says which.
- **More work for each result.** One line more for each result. The present rules already ask for
  a log line in the same commit.
- **The published site (Quartz).** Claims and state pages are rendered as pages; the 3D graph can
  use the typed edges. To check in WP 1.

## 7. Decisions that the supervisor has to take

1. Go or no go, and the order (proposal: WP 0, 1, 2, 6 now; 3 to 5 after the recomputed tables of
   the pre-print are in; 7 and 8 with review).
2. Whether `STATUS.md` may become a generated index (WP 4) and `METHOD.md` a generated table
   (WP 3).
3. Whether `CLAUDE.md` is shortened as in WP 7.
4. Who reviews the converted confidence values, and in which order of the parts.

## 8. Changes while building (2026-12-31)

1. **Methods.** A claim has `method` and `part`. The files are `claims/<method>/<part>.jsonl` and
   `edges/<method>.jsonl`. `claims/methods.json` is the registry. The supervisor asked that later
   methods (level set / front tracking, Volume of Fluid) use the same system.
2. **Ids** are given by `kb.py add`, not by hand: `<method>-<part>-<number>`. Eight workers wrote
   at the same time, and the tool holds a lock. A draft is written completely or not at all.
3. **New fields.** `key_claim` selects the few claims of the entry page; without it a page of 60 lines
   cannot choose from 110 claims. `token` and `value` make a setting searchable. `by` says that the
   supervisor took a decision.
4. **New edge type `remedy_for`.** A mechanism of a defect did not say which model removes it.
   This was the first miss of the benchmark.
5. **A negative below 40 % is refused.** The scale calls it a hypothesis; the type is then `open`.
6. **A log line can carry two or more ids**, because one line often holds a retracted claim and the
   measurement that overturned it. The gate of WP 2 is therefore "at least one id for each line".
7. **`why` shows one level by default**, `route` shows only the overturning test (`--full` shows the
   scope and the confounders), and `num` prints a mesh ladder on one line. The first form of the
   queries printed 1.5 times more text for the same ten answers.
8. **The gate "factor 10" is NOT reached.** Ten questions: 201 283 characters with the present
   tools, 84 035 with the first form of the queries, 55 196 with the second form: a factor of 3.6 at equal
   correctness (8.5 of 10 for both; `.quartz/benchmark/correctness.md`). The second form was tuned after the
   first run on the same questions. The baseline agent was economical: it cut every
   output. The factor counts what the commands print, not the whole cost of a session.
9. **On the full graph (1711 claims) the ten questions took 93 806 characters**, a factor of 2.1. Two calls of the
   command `src`, which prints the evidence of a claim for a reviewer, made 32 995 of them; without these two calls the sum
   is 60 811 (a factor of 3.3). The answers of this run were not graded. The larger saving is expected in the brief of a
   sub-agent (3 000 tokens in place of an inherited conversation); that is NOT measured yet (WP 9).
10. **Two branches can give one id to two claims.** `kb.py renumber <ref>` repairs the own side before a rebase.
11. **Claims from slides, articles and chats are weaker.** Review round 03: 18 % with a wrong detail, against 10.6 % for claims
   from STATUS, METHOD and the logs; of 8 claims with only a chat as evidence, 6 were not correct. When the mining ended,
   54 claims had only a chat as evidence. Do not base a decision on one of them before a check.

## State on 2026-12-31

Done: WP 0, 1, 2, 6 (target of a factor 10 missed: 2.1 to 3.6), WP 7 (the short guide is in place). In part: WP 3 (settings are claims, `METHOD.md` is not generated), WP 5 (numbers of SLLS only). Not started: WP 4, 8, 9, 10.
