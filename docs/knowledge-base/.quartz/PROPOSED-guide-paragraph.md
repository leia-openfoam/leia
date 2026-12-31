# Proposed text for CLAUDE.md and AGENTS.md (byte-identical), 2026-12-31

Place: section "The knowledge base is the point of reference and the shared memory", after the first
paragraph, before "1. Read `docs/knowledge-base/index.md`". The main session applies it.

---

**Ask the claim graph first.** `python3 docs/knowledge-base/.quartz/kb.py state <method>` prints the
present state of a method on one page (`slls`, `eulerian-ls`; `kb.py methods` lists them), and
`state <method>/<part>` the state of one part. Before you propose a route, run `kb.py route <words>`:
it lists the failed routes with a confidence and the test that would overturn each. `kb.py why <id>`
shows the evidence and the connected claims, `kb.py num <words>` the measured numbers, and
`kb.py brief <topic>` writes the brief of a sub-agent. `85%?` marks a rating that the supervisor has not
reviewed. Read the hub, the notes and `STATUS.md` only where a claim sends you, or for a part that has
no claims yet. **Write a result, a decision, a failed route or a retraction as a claim** (`kb.py add`,
schema in `docs/knowledge-base/claims/README.md`) in the commit of the result, together with its log
line; then run `kb.py build`. A negative claim has a scope, a number, a confidence, the confounders and
the overturning test.
