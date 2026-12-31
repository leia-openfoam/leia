# The ten questions of the benchmark (WP 0 of `docs/plan-knowledge-claims-graph.md`)

A session that works on the semi-Lagrangian level set (SLLS) asks questions of this kind. A fresh
agent answers them two times: with the tools of 2026-12-31 (baseline), and with the claim graph.
The record of each run is `baseline.md` and `claim-graph.md` in this folder. The questions are
fixed. Do not change them after the baseline run.

1. Which remedies for the thin-sheet error of the deformation flow failed, how sure are we of each,
   and which test would overturn each verdict?
2. Which settings (token and value) form the one configuration of the pre-print, for the transport,
   the departure foot, the velocity extension, the curvature and the pressure coefficient?
3. What does one cell and one step of the kinematic transport cost, and what does plicRDF cost?
4. What is open in the line of dynamic mesh refinement (AMR), and which condition did the
   supervisor set for its use on thin sheets?
5. Which orders and shape errors has the plain transport in the reversed shear flow and in the
   reversed deformation flow in 3D?
6. Is the narrow band with a harmonic far field a closed route? Which variant was not tested?
7. Which pressure tolerance does the method use, who decided it, and how does the velocity of the
   droplet at rest depend on the tolerance?
8. How does the transport treat psi at a wall, and which wall treatments failed?
9. Are the clip and the value bound of psi in the method? Which claim about them was retracted, and
   on which number?
10. Which time order has the extension model `movingClosestPointTrace` where the interface turns,
    what removes the error, and is the effect in the coupled solver measured?

## How the cost is measured

Each command that the agent runs goes through a wrapper that adds the number of printed characters
to a ledger, with the number of the question. One token is taken as 4 characters. The lines and the
files that were read are in the record. The answers are compared with the source text by a third
reader, who gives 1 (correct and complete), 0.5 (correct in part) or 0 (wrong or not found).
