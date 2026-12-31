# Cold test, round 03: the questions

1. Which departure-point integrator does the one configuration use (token and value), and what is the evidence against the other integrators?
2. Is a wider source band a remedy for the damage of the gradient source term with the centred estimate? How sure is the graph?
3. How many iterations and how much wall clock does the mass-flux or pressure solver need with the smallest pressure tolerance that was tested, and what does the droplet at rest gain from it?
4. What volume error has bubble case B with the one method at N = 32, 48 and 64, and is case B in the pre-print?
5. Which claims limit or contradict "a velocity extension improves the transport"? Name the flows.
6. What is open in the part `amr`?
7. Give the brief for a sub-agent that must make the curvature work on polyhedral meshes. What is known, what failed, what is open?
8. Which turbulence model does the method use in the two-phase solver?
9. What is the extension band of the Eulerian line (token, value), how was the number derived, and is it final?
10. An older slide says that the band filter of psi works together with the other settings over the wide ladders. May I use this result?

# Scores (compared with the evidence by the leader of the round)

| question | score | remark |
|---|---|---|
| 1 integrator | 1 | "no evidence against rk2" is correct |
| 2 wider source band | 1 | |
| 3 smallest tolerance | 1 | the values stand in the evidence only |
| 4 bubble B | 1 | `num` had case A only; it names claims with a number now |
| 5 against the extension | 1 | nine commands |
| 6 open in AMR | 1 | |
| 7 brief, polyhedral curvature | 0.5 | the brief listed failed transport routes and did not say that no failed curvature route matches; it says so now |
| 8 turbulence | 1 | "not held" |
| 9 band of the Eulerian line | 1 | |
| 10 slide on the filter | 1 | retracted, found with one command |
| **total** | **9.5** | 162 960 characters; no output gave a wrong answer |
