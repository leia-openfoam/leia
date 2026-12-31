# Cold test, round 01: the questions

1. Which decay rate is the reference for the oscillating water droplet in air, how was it computed, and which earlier value was wrong?
2. Which model computes the viscosity at a face (token and value), and what decided it?
3. Is the transfer of the velocity to a changed mesh exact for a quadratic velocity field? Which claim says so, and what limits or contradicts it?
4. The density mean of a face in the pressure equation (`meanDensity`) was once rejected on the translating droplet. Is it still rejected, and why was it rejected?
5. Which shape error has plicRDF at T/2 of the reversed 3D deformation flow at N = 128, and what is the source of the number?
6. What is open in the part `curvature`?
7. Give the brief for a sub-agent that must change how psi is treated at an outflow wall. Which rules, failed routes and open questions must it know?
8. Which model of the dynamic contact angle does the semi-Lagrangian method use at a wall, with which angle?
9. Which law sets the time step of the coupled runs, with which capillary coefficient, and who decided it?
10. Does a filter of psi in the band belong to the method? Which numbers show its effect at different resolutions?

# Scores (compared with the evidence by the leader of the round)

| question | score | remark |
|---|---|---|
| 1 decay rate | 1 | 5.24 1/s from the exact eigenvalue problem; 5.4 retracted |
| 2 face viscosity | 1 | the claim hid the supervisor and the opposite 2D ranking; both are in it now |
| 3 velocity transfer | 1 | |
| 4 mean density | 1 | the failed route did not show its remedy; `route` prints CURED now |
| 5 plicRDF at T/2 | 1 | "not held" is correct; the number of `slls-adv-0047` put the value at T next to T/2 (corrected) |
| 6 open in curvature | 1 | |
| 7 brief, outflow wall | 0.5 | the brief lacked three claims; the tester found them on the state page. `brief` adds the open claims and the settings of the part now |
| 8 contact angle | 1 | "not held", with the open claim |
| 9 time step | 1 | `find` hid the scope of the setting; it prints "valid for" now |
| 10 filter of psi | 1 | |
| **total** | **9.5** | 56 commands, 123 776 characters; two defects could mislead (questions 5 and 9) |
