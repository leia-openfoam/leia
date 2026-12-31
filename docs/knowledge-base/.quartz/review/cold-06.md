# Cold test, round 06: the questions

1. How many ranks does the smoke test of a new algorithm need, and why must one rank have no interface cells?
2. Which time scheme does the momentum equation use in every two-phase study, and what is the evidence for it?
3. Does the velocity extension improve the Eulerian transport in the 3D shear flow? How sure is the graph?
4. What does a DAVOF advection step cost compared with plicRDF, and what is the source of the number?
5. What contradicts or limits the claim that the harmonic far field keeps the maximum principle (`slls-ext-0071`)?
6. What is open in the part `source-terms` of the Eulerian line?
7. Give the brief for a sub-agent that must repair the shape loss of the strain source term. Which routes failed, how sure are we, which test overturns each?
8. Which compiler flags does the project use for the GPU build of the pressure solver?
9. Which rule about a wrong set-up binds a study, and which study was void because of its patches?
10. Which surface tension model gives zero parasitic current with an exact curvature, and where does this stop to hold?

# Scores (compared with the evidence by the leader of the round)

| question | score | remark |
|---|---|---|
| 1 ranks of the smoke test | 1 | |
| 2 time scheme | 1 | |
| 3 extension in the Eulerian line | 1 | |
| 4 cost of DAVOF | 1 | `num` has no DAVOF timing; the claims have it |
| 5 limits of `slls-ext-0071` | 1 | the main limit was a "no edge" line; it has an edge `limits` now |
| 6 open in the source terms | 1 | one command |
| 7 brief, strain source | 0.5 | the brief of the Eulerian line did not mention the probes under `slls`; it names the hits of the other methods now |
| 8 GPU flags | 1 | "not held"; `find` says now which word no claim contains |
| 9 wrong set-up | 1 | |
| 10 exact curvature | 1 | the link to the class name is an inference of the tester |
| **total** | **9.5** | 157 681 characters; no output gave a wrong answer |
