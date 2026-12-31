# Cold test, round 02: the questions

1. Which locator traces the closest points in the one configuration (token and value), and on which measurements was it chosen?
2. How many guard layers has the refinement band of the one configuration, and what did this band save?
3. Does the flux projection cure the volume error of the transport without a clip on polyhedral meshes? How sure is the graph?
4. How many core-microseconds does the harmonic far-field solve cost for each cell and step at N = 64 in the deformation flow, and which iteration count does it need?
5. What contradicts or limits the claim slls-ext-0076?
6. What is open in the part `walls`?
7. Give the brief for a sub-agent that must lower the damping of the oscillating droplet. Which causes are measured, which routes failed, which remedies are in the method?
8. Which spurious velocity does the method have for a droplet of liquid metal (for example mercury or sodium) at rest?
9. Which scheme discretises the convection of momentum, who decided it, and what does the alternative do?
10. Why did the first two-phase runs on a dynamic mesh differ by 0.6 % from the static mesh, and which runs are void because of it?

# Scores (compared with the evidence by the leader of the round)

| question | score | remark |
|---|---|---|
| 1 locator | 1 | `find` returned the extension and not the locator, without a warning; the words of a token name count now |
| 2 guard layers | 1 | |
| 3 flux projection | 1 | |
| 4 cost of the harmonic solve | 1 | only with `src --full`; the claim has the value at N = 64 now |
| 5 limits of `slls-ext-0076` | 1 | `slls-ext-0017` had no edge; the edge is there, and `why` lists claims of the same class without an edge |
| 6 open in walls | 1 | |
| 7 brief, damping | 0.5 | the brief lacked settings and gates that an edge connects; it follows the edges now |
| 8 liquid metal | 1 | "not held" |
| 9 momentum convection | 1 | |
| 10 the 0.6 % | 1 | the void runs had no claim; they have one now |
| **total** | **9.5** | 131 193 characters |
