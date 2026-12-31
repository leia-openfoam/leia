# Cold test, round 05: the questions

1. Which source term controls the gradient in the Eulerian line now (token and value), and what decided it?
2. Did the redistancing of psi work in the Eulerian line? Which routes failed, and how sure are we?
3. How accurate is the normal of DAVOF on the sphere, on which meshes, compared with plicRDF?
4. What is open in DAVOF?
5. Which claims contradict or limit `eulerian-ls-ext-0055`?
6. How do I classify the state of a solver log, and which mistake does the rule prevent?
7. Give the brief for a sub-agent that must run a new two-phase study on the cluster. Which rules bind it?
8. Which subgrid model for evaporation at the interface does the project use?
9. Which linear-solver tolerance is safe for the pressure on polyhedral meshes?
10. An older note says that a linear least-squares fit transports the 2D vortex at order 1.07. May I quote it?

# Scores (compared with the evidence by the leader of the round)

| question | score | remark |
|---|---|---|
| 1 source term | 1 | |
| 2 redistancing | 1 | |
| 3 normal of DAVOF | 0.5 | the value of plicRDF on polyhedra is in no claim |
| 4 open in DAVOF | 1 | |
| 5 limits of `eulerian-ls-ext-0055` | 1 | |
| 6 solver log | 1 | |
| 7 brief, cluster study | 0.5 | the brief lacked the rules of the cluster; it has a section "Rules of the topic" now |
| 8 evaporation | 1 | "not held" |
| 9 tolerance on polyhedra | 1 | "not held"; the first line shows 1e-9 with "valid for cubic cells" |
| 10 order 1.07 | 1 | do not quote it |
| **total** | **9** | about 178 600 characters; no output gave a wrong answer |
