# Which cells carry the extra planes of the kernel row with the alphaOnly rule? (pre-registration, main session, 2026-11-30)

Measured (REPORT-kernel-bounds-tables.md, fb070bd1): K10a has plicRDF's bounds, mass error, cell count and
end normal error on hexahedral and polyhedral shear3D, and loses the state on perturbed hexahedral shear3D
(12748 planes against plicRDF's 2025), deformation3D (38886 against 2755) and shear2D N 128 (1083 against
183). Print-only analysis of the written alpha fields of the rows PLIC, K10, K10a at t = T/4, T/2, 3T/4, T.

Classes of a cell with 1e-8 < alpha < 1 - 1e-8: "sharp" if min(alpha, 1 - alpha) >= 1e-2; otherwise
"wisp". A wisp cell is "attached" if a face neighbour is sharp, otherwise "detached".
PW1: in K10a on the perturbed shear3D mesh at t = T, at least 80 % of the cells in excess of PLIC's count
     are detached wisps.
PW2: the excess exists at t = T/4 already (K10a at least 1.5 times PLIC's count), on the perturbed mesh
     and on deformation3D; in the hexahedral shear3D control K10a stays within 5 % of PLIC at every time.
PW3: the number of sharp cells of K10a is within 10 % of PLIC's at every time on the perturbed shear3D
     mesh (the interface itself is intact; the debris is extra).
PW4: in the PLIC rows wisp cells are at most 10 % of the cells counted, at every time and case.
Thresholds and verdicts are the main session's.
