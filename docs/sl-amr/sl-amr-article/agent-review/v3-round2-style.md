# Pre-print v3, round 2: style review and cuts to 24 pages

Rules: `tomislav-paper-writing/SKILL.md`, `references/corrections-log.md`, `references/notation.md`.
LaTeX comments, TikZ code and the bodies of generated tables are not reviewed as prose.

**Reviewed state.** Both files changed while this review ran (another session applies fixes).
The line numbers refer to these snapshots. Search for the quoted text if the lines moved.

- `ms.tex`: 2003 lines, modification time 2026-12-15 12:58:46. A copy is in the scratchpad
  (`ms_snap2.tex`, path at the end).
- `slAmrTechnicalReport.tex`: 636 lines, modification time 2026-12-15 12:59:16 (`tr_snap2.tex`).

**Page count.** `_build/ms.pdf` (12:42) has 25 pages. A scratch build of the 12:58 state has
**26 pages**: page 25 is a full page of references and page 26 holds two references. The five cuts
in Part C bring the scratch build to **24 pages**, with the last page full (no margin).

**Status of round 1** (`v3-round1-style.md`).

- The fixes hold for: A.2, A.3, A.4, A.6, A.8, A.9, A.10, A.12, A.13, A.24, A.26, A.29 (new
  wording), A.30, A.33 to A.37, A.39 to A.43, A.45 to A.48, A.51 to A.54, A.57, A.61, A.62,
  A.63, A.68, A.70, A.72, A.75, and the cuts B.4 to B.6, B.9, B.11 to B.17, B.21, B.23.
- Not applied, still violations: A.1 (abstract length), A.5, A.7, A.14 to A.17, A.19 to A.23,
  A.25, A.27, A.28, A.31, A.32, A.38, A.44, A.49, A.50, A.55 (partly), A.56, A.58, A.59, A.60,
  A.64, A.73, A.74 (partly: $n_g$, $n_k$, $n_t$ are fixed, $\ell$, $c$, $\omega$ are not).
  They are items 1.13, 1.14, 1.16, 1.24, 1.28 to 1.31 below.
- A.71 (mechanism stated as a fact) moved from the conclusions into Section 9.6 (item 1.20).

Totals: 31 items for the pre-print, 23 for the technical report, 5 cuts = 59.

---

## Part A: pre-print `ms.tex`

### Literal correctness (the most important)

1.1. **Lines 1758-1760 against 1770-1771.** "base meshes with $16$, $32$ and $64$ cells per unit
length, $N_f \in (64, 128, 256)$, and the comparison arm switches the coarsening off on the two
coarser meshes" and, ten lines later, "we have no adapted run at $N_f = 256$".
Rule: literal correctness. The adapted run at $N_f = 256$ did not run (technical report line 343,
appendix row `qvAmrDeformationB64`, "not run"). Table 8 has no row for it.
Correction: "We transport the quadratic sphere with two levels on base meshes with $16$ and $32$
cells per unit length, $N_f \in (64, 128)$, with and without coarsening." Delete "and we have no
adapted run at $N_f = 256$ with the configuration of \cref{tab:method}" in line 1770-1771.

1.2. **Lines 131, 1854-1855, 1956-1957 (and technical report 283-284).** "stays at the tolerance
of the foot-point search", "Its curvature error is at the tolerance of the foot-point search".
Rules: literal correctness, bound every claim, one name per object. Section 9.4 (line 1674) and
Table 6 give a face curvature of the sphere at round-off ($10^{-12}$) with the same evaluation.
The technical report itself writes "$10^{-8}$, against $10^{-11}$ on the static sphere". So the
tolerance does not explain the $10^{-8}$ of the droplet, or the static test uses another
tolerance. No run measures it. Section 6 (lines 1050-1056) calls the procedure "a Newton
projection" and "the iteration", not "the foot-point search".
Correction: "Its curvature error is below $10^{-7}$ on every mesh and does not decrease with the
resolution." In the abstract: "the curvature error of a stationary droplet is below $10^{-7}$". If
the cause is wanted, name it as a hypothesis with the run that decides it (the droplet with a
tighter tolerance of the iteration of \cref{sec:curvature}).

1.3. **Lines 1677-1679 and 1848-1849.** "keeps the error of the ellipsoid below
$3\times10^{-8}$, but it diverges in the coupled runs", "The evaluation at the foot point of each
face center diverges in all three droplets."
Rule: literal correctness. An evaluation does not diverge. The coupled runs diverge.
Correction: "..., but the coupled runs of \cref{sec:droplets} diverge with it." and "The coupled
runs with the evaluation at the foot point of each face center diverge for all three droplets."

1.4. **Lines 1827-1829.** "$\|\v\|_{L_2} := (\sum_c |\Cell{c}|\,\|\v_c\|^2 / \sum_c
|\Cell{c}|)^{1/2}$, which measures the parasitic currents."
Rule: literal correctness. For the translating droplet this norm is about $0.05$ m/s, and Table 9
prints $1.2\times10^{-4}$. The table generator uses `l2MagUPrime`, the deviation from the stream.
Correction: "$\|\v\|_{L_2} := (\sum_c |\Cell{c}|\,\|\v_c - \v_\infty\|^2 / \sum_c
|\Cell{c}|)^{1/2}$, with the stream velocity $\v_\infty$ of the translating droplet and
$\v_\infty = \mathbf{0}$ for the other two droplets". Cut 4 contains this form.

1.5. **Lines 1446-1447, 1684, 1831-1833.** \cref{eq:Epsi} defines $\Ekappa^{L_p}$ as an absolute
error. Table 6 gives it "relative to the mean exact curvature", and Section 9.7 "relative to
$2/R$".
Rule: one symbol, one meaning. Every error measure is defined in its numbered equation.
Correction: define the relative error in \cref{eq:Epsi}, "$\Ekappa^{L_p} := \frac{1}{\bar\kappa^e}
\bigl(\dots\bigr)^{1/p}$, where $\bar\kappa^e$ is the $|S_f|$-weighted mean of $\kappa^e$ over
$F_\Interface$". Then delete "relative to the mean exact curvature" (line 1684) and "relative to
$2/R$" (line 1833).

1.6. **Lines 1837-1838.** "All values are taken at the end of the run."
Rule: literal correctness. The period $T_2$ comes from the zero crossings and the damping rate
from the amplitude over the whole run.
Correction: "The period and the damping rate follow from the whole run, and all other values are
taken at its end."

1.7. **Lines 1676-1677.** "This error converges, with observed orders between $1.6$ and $3.7$ in
the $L_2$ norm on these meshes."
Rules: numbers belong in tables, vague "This", a comma that separates the verb from its
complement. Table 6 has no order column for the curvature, so that the reader cannot check the
numbers.
Correction: add the observed orders of $\Ekappa$ to Table 6 (generator), and write "The observed
order of this error falls from about $3.7$ to $1.6$ on these meshes (\cref{tab:static})."

1.8. **Lines 1394-1395 and 1402-1403.** "on meshes of cubes with the edge length $h = L/N$ in a
domain with the edge length $L$", and "with the finest cell size $h = 1/N_f$".
Rules: one symbol, one meaning ($L$ is the finest level at line 1161), literal correctness (the
domains $[0,2]\times[0,1]^2$ are not cubes, and $h = 1/N_f$ is false for the droplets in a cube
of $\SI{6}{mm}$).
Correction: "on meshes of cubes with $N$ cells per unit length, $h = 1/N$", and "with $N_f$ of
the finest cells per unit length, or per edge of the domain of the droplets". Cut 2 contains it.

1.9. **Lines 1504-1505.** "in a flow that is tangential to the walls and crosses them."
Rule: literal correctness. With $\boldsymbol{\omega} = (1,0,0)$, the flow is tangential to the
walls $x = 0$ and $x = 1$ and crosses the other four walls.
Correction: "in a flow that is tangential to the walls $x = 0$ and $x = 1$ and crosses the other
four walls."

1.10. **Lines 1524-1526.** "Because the fit is exact for this $\ls$, this is the departure-point
error of the top table, which depends on $\dt$ only: the test confirms the wall treatment on
three meshes and gives no order in $h$."
Rules: colon that joins two clauses, vague "this", literal correctness (the bottom table prints
"orders in $h$", and $\dt \propto h$ makes them equal to the orders in $\dt$). Round 1 A.56.
Correction: "Because the fit is exact for this $\ls$, the error of the joint refinement is the
departure-point error of the top table, which depends on $\dt$ only. With $\dt \propto h$, the
order in $h$ of the bottom table equals the order in $\dt$, so that the test confirms the wall
treatment on three meshes and measures no spatial order." In the caption: "Bottom: joint
refinement with $\dt \propto h$, ...".

1.11. **Lines 1518-1521.** "the error does not decrease with the time step, it increases at the
smallest one, and the wall cells carry the largest error. In this run, $97\,\%$ of the wall cells
..."
Rules: two clauses joined by a comma (comma splice), vague referent ("this run": the block has
three runs).
Correction: "the error does not decrease when the time step is refined. It increases at the
smallest time step, and the wall cells carry the largest error. In all three runs, $97\,\%$ of the
wall cells have no datum on their outflow faces, ..." (The set of outflow faces depends on the
velocity and not on $\dt$. Check the log if in doubt.)

1.12. **Lines 1867-1868.** "The prediction of the configuration file, an order of at least $1.5$
for the shape and the curvature, therefore fails."
Rule: do not mix theory with details of use (a configuration file is a detail of use).
Correction: "The pre-registered prediction, an order of at least $1.5$ for the shape error and the
curvature error, therefore fails."

### Terms, symbols and names

1.13. **Lines 1515-1518, Table 4 rows (lines 1546, 1551), line 617.** "the Gauss gradient of the
velocity", "Gauss gradient in the departure point".
Rules: a term of the code without a definition, mathematical terms first (round 1 A.20, open).
Correction at line 617: "... is exact for a linear velocity in every cell, also at a wall. The
Gauss gradient $|\Cell{c}|^{-1}\sum_{f\in F_c}\Sf\otimes\v_f$, with linearly interpolated face
values $\v_f$, is exact for a linear velocity only in the interior of the mesh." In Section 9.2:
"With the Gauss gradient of \cref{sec:transport} in the departure point, ...".

1.14. **Lines 1633-1635 (caption of Table 5).** "The rung $N = 256$ of the shear flow is a run
with the class of the wall treatment that applies to prescribed inflow values only: on $N \in
(32, 64, 128)$ the two classes give equal errors ..."
Rules: a term of the code ("class"), colon that joins two clauses (round 1 A.60, open).
Correction: "At $N = 256$, the shear flow uses the implementation of the wall treatment for
prescribed inflow values only. On $N \in (32, 64, 128)$, both implementations give equal errors
in every printed and stored digit."

1.15. **Lines 1780 and 1880-1881 (captions of Tables 8 and 9).** "The adapted runs ran on the FE
host, the uniform runs on Lichtenberg."
Rules: an undefined name ("FE host" occurs nowhere else in the pre-print), and the sentence
lacks its second verb.
Correction: delete the sentence in both captions. The technical report names the machine of every
run (Cut 2 says so in the opening of Section 9). If the information must stay: "The adapted runs
ran on the node with two AMD EPYC 9655 processors, and the uniform runs ran on the Lichtenberg
cluster."

1.16. **Lines 1661 and 1811.** "the ellipsoid with the half-axes" and "an ellipsoid with the
semi-axes".
Rule: one name per object.
Correction: "semi-axes" in both places.

1.17. **Lines 1842 and 1846.** "is the alternative to the method", "and its parasitic currents
by two".
Rules: precise names ("the alternative" is a value judgement, the comparison arm is meant),
literal correctness ("by two" reads as a factor of two).
Correction: "A signed distance with the parallel-surface correction ... is the comparison arm."
and "and its parasitic currents by two orders of magnitude".

1.18. **Lines 1859-1862.** "The oscillating droplet is damped too strongly. ... four times the
viscous rate $5\nu^-/R^2 = \SI{5}{s^{-1}}$ of \citet{lamb1932}".
Rules: symbol used without definition ($\nu^-$), graded and backed claims ("too strongly" is a
judgement without a reference).
Correction: "The oscillating droplet is damped more strongly than the viscous theory predicts.
... four times the viscous rate $5\nu^-/R^2 = \SI{5}{s^{-1}}$ of \citet{lamb1932}, with the
kinematic viscosity $\nu^- := \mu^-/\rho^-$, ..."

1.19. **Notation, symbols with two or more meanings** (notation rule; round 1 A.74, partly open).
- $\ell$: the Lagrange basis (line 889), the mesh level (line 1158), the length
  $\ell = \SI{0.01}{m}$ (line 1381). Correction: Lagrange basis $\beta_i$, time step
  $\dt = c_t\,(h/h_{\mathrm{ref}})^{3/2}$ with $h_{\mathrm{ref}} = \SI{0.01}{m}$.
- $c$: the cell index and $c = \SI{0.010861}{s}$ (line 1381). Correction: $c_t$.
- $L$: the finest level (line 1161) and the domain length (line 1394). Correction: item 1.8.
- $\boldsymbol{\omega}$ (angular velocity, line 1507) and $\omega$ (Lamb frequency, lines
  1835-1836). Correction: $\omega_2$.
- $n$: the time level ($\tn$) and the mode $n = 2$ (line 1835). Correction: "the mode $2$" or
  "the second mode".
- $d$: the distance to the interface (line 1458), the signed distance $d$ (line 1071) and the
  offset $d_c$ (line 1080). Correction: $d_\Interface$ for the distance in line 1458.
- $\mathcal{O}$: big-O (line 1510) and the observed order defined as a symbol (line 1464).
  Correction: define the observed order as $q := \ln(E_1/E_2)/\ln(h_1/h_2)$ and keep
  $\mathcal{O}$ only as the column head of the tables, as the notation file does.

### Section 9: colons, numbers, vague referents

1.20. **Lines 1764-1773.** "and the error at $T$ grows by $11\,\%$ at $N_f = 128$. The error at
$T$ is the part that the reversal does not cancel, and coarsening adds to it, by $1.4\,\%$ at
$N_f = 64$ and $11\,\%$ at $N_f = 128$. ... We have no coarsening rule that keeps this
information ... because every step adapts the mesh and rebuilds the stencils."
Rules: the same number twice in two sentences, numbers belong in the table (corrections log),
vague "this information", a cause stated as a fact without a measurement (no profile of an
adapted step exists, the technical report also has none).
Correction: Cut 3 (part e) gives the replacement.

1.21. **Lines 1612-1627 (shear flow and deformation flow).** "with observed orders of $2.3$,
$2.1$ and $2.0$ ... the observed orders of $2.7$ to $2.8$ exceed the second order: the reversal
cancels ... which is $48$ times ... orders of $2.9$ to $3.2$ ... three cells ... Hence, the error
at $T$ ..."
Rules: numbers belong in tables (round 1 A.58, open), colon that joins two clauses, "three cells"
against "3.2 cells" in the technical report (line 166), "Hence" does not follow from the sentence
before it.
Correction: Cut 3 (part a) gives the replacement.

1.22. **Lines 1727-1729.** "We have no uniform run of this test, so that the comparison with the
uniform mesh is left to the deformation flow."
Rules: no idioms ("is left to"), literal correctness (the "so that" gives no consequence).
Correction: "This test has no uniform run." (Cut 3, part c.)

### Abstract, contributions, conclusions, data availability

1.23. **Lines 113-134 (abstract).** 320 words. "At the domain boundary, the values of $\ls$ ...
are transported as additional unknowns." "the fit at a change of the cell size and the transfer of
$\ls$ to new cells reproduce a quadratic $\ls$."
Rules: abstract of about 150 to 220 words (round 1 A.1, open), active "we" for what this work
does, bound every claim (the exactness holds away from the walls only, contribution (iii) and
Section 7 say so).
Correction: Cut 1 (part a) gives a 225-word abstract.

1.24. **Lines 215-217, contribution (i).** "It reproduces a quadratic $\ls$, whose translation
is therefore exact, and its gradient and Hessian give the curvature. A numerical evaluation of its
Fourier symbol ..."
Rules: vague referents ("It" and "its" refer to the matrix, which has no gradient and no symbol),
literal correctness ("exact" without the bound of the abstract and the conclusions).
Correction: "The fit reproduces a quadratic $\ls$, so that the translation of a quadratic $\ls$ is
exact up to round-off, and the gradient and the Hessian of the fit give the curvature. A numerical
evaluation of the Fourier symbol of the update finds ..."

1.25. **Lines 230-234, contribution (iv).** "lowers the curvature error against a signed
distance, by four orders of magnitude for a stationary droplet, ... and by a factor of nine for a
translating droplet. The adapted mesh reproduces the errors of the uniform mesh of its finest
cells."
Rule: bound every claim (resolution, comparison arm, tolerance).
Correction: "... lowers the curvature error at $N_f = 80$, against a signed distance with the
parallel-surface correction, by four orders of magnitude for a stationary droplet and by a factor
of nine for a translating droplet. The adapted mesh reproduces the errors of the uniform mesh of
its finest cells within $0.1\,\%$."

1.26. **Lines 944-946 against line 1969.** "At the very small Courant number of a time step
limited by the capillary constraint, a small growth per step remains" and, in the conclusions,
"the droplets run at Courant numbers below the evaluated range".
Rules: no intensifiers (round 1 A.32, open), literal correctness. Section 5 says that the
capillary time step gives $\Co = 0.0164$ (Table 1), the conclusions say that the droplets run
below it, and the pre-print never states the Courant number of the droplets. DERIVED from
Section 8: $\Co = U\dt/h$ with $\dt = c\,(h/\ell)^{3/2}$ gives $0.005$ ($N_f = 60$) to $0.004$
($N_f = 104$) for the translating droplet.
Correction: line 944, "At $\Co = 0.0164$, the smallest Courant number of the evaluation, a small
growth per step remains ...". Section 8, after line 1382: "The Courant number of the translating
droplet is below $0.006$." (Verify against the solver logs before writing it.)

1.27. **Lines 1984-1992 (data availability).** "(branch \path{feature/slls-amr})".
Rule: the data availability statement names the code archive with a DOI and the repository with a
tag or a commit, and the input data, primary and secondary data and post-processing (round 1 A.73,
open). A branch moves.
Correction: "The method is developed in a publicly available git repository \citep{leia_repo}.
The state of this work is the tag \texttt{sl-amr-preprint-v3}. The configuration files, the
post-processing scripts and the secondary data of every table are in the repository, and an
archive of the code, the input data and the primary data is available at \citep{<TUdatalib
DOI>}." Keep the sentences on the patch, the scripts and `psi`. (The technical report, decision
(b), leaves the tag and the DOI open.)

### Open items of round 1 outside Section 9 (grouped)

1.28. **Colons that join two clauses** (round 1 A.14 to A.16, A.21, A.22, A.27, A.28, A.50; three
new). Lines 364 ("positive for a droplet: $\kappa = 2/R$"), 387 ("We do not discretize the
divergence in \cref{eq:normalcurvature}: \cref{sec:curvature} evaluates it"), 394 ("enters the
model: $\chi$, ..."), 653 ("once: the fit of a cell"), 659 ("unique: $\Pc^n = \ls^n$"), 733
("$g_w + \tfrac{h}{2}H_{ww}$: the problem"), 736 ("boundary data}): a prescribed value"), 1163
("one indicator value per cell: a cell with the value $1$"), 1220 ("\emph{wall zone}: every cell
of the zone"), 1360 ("transported unknown: the semi-Lagrangian step"), 1370 ("\citet{liu2023}: the
face density is computed").
Rule: no colons that join two clauses.
Correction: the round-1 texts for the first eight. New: line 1163 "The mesh reads one indicator
value per cell. A cell with the value $1$ is refined, ...". Line 1220 "... therefore form a
\emph{wall zone}, in which every cell takes the highest target level of any cell of the zone."
Line 1360 "... replaces the volume fraction as the transported unknown. The semi-Lagrangian step
of \cref{alg:transport} advances $\ls$, ...".

1.29. **Other open items of round 1.** Line 168, "Alternatively, the transport equation itself is
modified." (A.5, authors as subject: "Other authors modify the transport equation itself.").
Line 191, "In \OF{}, hexahedral cells" (A.7, version and citation at first use). Line 418,
"approximates $\xd$, and the value of $\ls^n$ at $\xd$ by a quadratic polynomial" (A.17). Lines
437, 940-941, "amplifies", "amplify at the outflow wall" (A.19, amplifies what?). Line 669, "it
multiplies the Fourier mode" with $\boldsymbol{\theta}$ and $\mathrm{i}$ undefined (A.23). Line
682, "which is not expected to act ... whose activity is not counted" (A.25, passive for a
decision). Line 939, "and not a proof" (A.31). Line 1178, $\kappa_f$ and $(\nabla\alpha)_f$ used
before \cref{eq:face-force} (A.38). Line 1282, "BDF2" before its definition at line 1345 (A.44).
Line 1367, $\dt^n$ and $\dt^{n-1}$ undefined (A.49). Line 1370, passive "is computed ... is
solved" for an addition of this work (A.50).
Rules and corrections: as in round 1.

1.30. **Lines 1940-1942 and 208-209 (two forms of the main statement).** Introduction: "a
quadratic level-set function can replace the signed distance". Conclusions: "such a function
replaces the signed distance".
Rule: the main idea is one statement, and one object keeps one wording.
Correction: "can replace" in the conclusions (Cut 5 contains it).

1.31. **Lines 1953-1954.** "and in a deformation flow it raises the error at the end of the
reversal, where the adapted mesh is also slower than the uniform mesh."
Rules: vague referent ("where" can mean "at the end of the reversal"), a cost claim in the
conclusions without a table in the paper.
Correction: Cut 5 drops the clause on the speed. If it stays: "In the deformation flow, coarsening
raises the error at the end of the reversal, and the adapted mesh is slower than the uniform mesh
\citep{slamr_tr}."

---

## Part B: technical report `slAmrTechnicalReport.tex`

2.1. **Lines 283-285.** The subsection "The oscillating droplet" opens with a paragraph on the
stationary droplet: "The stationary droplet has its curvature error at the tolerance of the
foot-point search ($10^{-8}$, against $10^{-11}$ on the static sphere)".
Rules: one thing at a time (a paragraph in the wrong subsection), literal correctness (the same
evaluation gives $10^{-11}$ statically, so that "at the tolerance" is not shown, see item 1.2),
a claim marked \Meas{} that no measurement supports.
Correction: move the paragraph to a new subsection "The stationary droplet" and write: "\Meas{}
The curvature error of the stationary droplet is $10^{-8}$ and does not decrease with the
resolution, against $10^{-11}$ on the static sphere with the same evaluation. \Hyp{} The
difference comes from the tolerance of the foot-point iteration in the solver. A run with a
tighter tolerance decides it."

2.2. **Line 338 and line 66.** "(tree \path{leia-amr-qv}, solver logs); the uniform rows of the
pre-print's table come from ..." and "of the leia repository; runs: FE host tree".
Rule: no semicolons joining clauses.
Correction: "... where the uniform runs of \path{qvDeformation} also ran (tree
\path{leia-amr-qv}, solver logs). The uniform rows of the table in the pre-print come from the
Lichtenberg runs of the same study." Line 66: "Code: branch \path{feature/slls-amr} of the leia
repository. Runs: ...".

2.3. **Lines 117-120.** "Decisions for the supervisor: (a) whether ... \cref{sec:next}; (b) the
release tag and the archive with a DOI; (c) whether ..."
Rules: label-and-colon opener, semicolons in list items.
Correction: "The supervisor decides three points. (a) Does version 3 go out with the over-damped
oscillating droplet stated as a limitation, or after the discriminating run of \cref{sec:next}?
(b) Which release tag and which archive with a DOI does it get? (c) Does the blastAMR change go
to the fork on GitHub? It is now a patch file in the leia repository."

2.4. **Lines 339-342 (and summary item 8, lines 112-114).** "\Meas{} ... although it holds fewer
cells, because every step adapts the mesh, redistributes the cells and rebuilds the stencils,
and at $N_f \le 128$ these steps cost more than the saved cells."
Rule: a claim marked MEASURED without a measurement (the wall clock is measured, the cause is
not). Bound every claim.
Correction: "\Meas{} The adapted mesh is slower than the uniform mesh of its finest cells,
although it holds fewer cells (\cref{tab:cost}). \Hyp{} Every step adapts the mesh, redistributes
the cells and rebuilds the stencils, and at $N_f \le 128$ these steps cost more than the saved
cells. A profile of one adapted step decides it."

2.5. **Lines 401-402.** "differs between jobs of the size by up to a factor of $18$".
Rule: literal correctness (a word is missing).
Correction: "differs between jobs of the same size by up to a factor of $18$".

2.6. **Lines 399-401.** "so that it does not explain the slow adapted runs on Lichtenberg of
2026-12-13, as we first assumed and then retracted."
Rule: literal correctness ("as we first assumed" attaches to "does not explain", the opposite of
the meaning).
Correction: "We first assumed that this change caused the slow adapted runs on Lichtenberg of
2026-12-13, and we retracted this assumption, because the change acts only in the first steps
after the initial adaptation."

2.7. **Lines 91-92, 208, 226.** "The per-face evaluation keeps the static ellipsoid below
$3\times10^{-8}$, but it diverged in all three coupled droplets", "The per-face delivery
diverged in all three droplets."
Rules: literal correctness (the error is below $3\times10^{-8}$, not the ellipsoid, and the
coupled runs diverge, not the evaluation).
Correction: "The per-face evaluation keeps the curvature error of the static ellipsoid below
$3\times10^{-8}$, but the coupled runs with it diverged for all three droplets." Line 208: "The
runs with the per-face delivery diverged for all three droplets."

2.8. **Lines 107-108, 277-278, 290 (negative parallelisms).** "scored the cell field and not the
face field of the force", "$E_R$ therefore measures its own interpolation and not the shape of the
droplet", "The damping is in the solution and not in the measure."
Rule: no negative parallelisms.
Correction: "scored the cell field, whereas the force uses the face field." "$E_R$ therefore
measures the error of its own linear interpolation, which is larger than the shape error of the
droplet." "The solution itself is damped. The peaks of the kinetic energy of the disturbance
fall ..."

2.9. **Lines 316-317 and 428-429.** "decides whether the inflow sets the floor of the curvature
error", "The floor of the translating curvature error".
Rule: literal correctness. The error grows with the resolution (line 312: "grows from
$1.0\times10^{-3}$ to $1.4\times10^{-3}$"), so that it has no floor.
Correction: "decides whether the inflow causes the growth of the curvature error with the
resolution" and "The growth of the curvature error of the translating droplet".

2.10. **Lines 233-241.** "D2 compares ... the value at $t = 0$ is the exactness of the fit, about
$10^{-7}$, so that the ratio says nothing ... By D4, neither delivery passes".
Rules: every symbol defined before use (the report never states D1 and D4), no colloquial
wording ("says nothing"), precise names (a value is an error, not an "exactness").
Correction: state D1 to D4 in one sentence each at line 182. "With the quadratic level-set
function, the error at $t = 0$ is about $10^{-7}$, so that the ratio does not measure the
transport, and we compared the absolute errors at $T$."

2.11. **"FE host" undefined** (lines 66, 159, 322, 337, 347, 390, 393, 396, 430; the appendix,
line 611, writes "FE is the FE host").
Rules: acronyms are spelled out at first use, a definition is not circular.
Correction at line 66: "runs: the FE host (a node with two AMD EPYC 9655 processors, tree
\path{leia-amr-qv}) and the Lichtenberg clone \path{leia-kappa}". Line 611: "FE is this node, L
is Lichtenberg."

2.12. **Lines 383-384 and 398.** "The first decision runs were stopped after four minutes and
moved aside." "failed at the launch and were moved aside."
Rules: active voice with the agent for decisions, no idioms ("moved aside"), the reason at the
place of the choice.
Correction: "We stopped the first decision runs after four minutes, because their curvature
metric scored the cell field, and we renamed their directories." Line 398: "failed at the
launch, and we renamed their directories."

2.13. **Lines 406-413 and 415-417.** "\paragraph{Earlier studies used by the tables}
\path{exactShearWallN256} (shear rung $N = 256$), ..." and "\paragraph{Records} \path{STATUS.md}
section 11.49, ...".
Rule: sentences, not fragments (both paragraphs have no verb).
Correction: "The tables use six earlier studies. \path{exactShearWallN256} gives the shear rung
$N = 256$, ..." and "The records of this campaign are \path{STATUS.md} section 11.49, ...".

2.14. **Lines 422-434 (open questions).** "\Hyp{} Over-damping of the oscillating droplet: the
signed distance with the per-cell curvature ..., separates ...", "\Hyp{} The face-to-face
variation ...: record the variation ...".
Rule: label-and-colon openers in list items.
Correction, item 1: "\Hyp{} A run with the signed distance and the per-cell curvature at the foot
point at $N_f = 80$ separates the level-set function from the curvature delivery as the cause of
the over-damping (\cref{sec:oscillating})." Write the other five items in the same form: the
run, then what it decides.

2.15. **Lines 298-306.** "\Hyp{} Two causes are possible. The per-cell curvature ... A weaker force
alone would lengthen the period, but the period is shorter, so that ... Or the quadratic level-set
function ... acts as a dissipative force."
Rules: one thing at a time, a sentence that starts with "Or" three sentences after its
alternative.
Correction: "\Hyp{} Two causes are possible. (i) The per-cell curvature changes the curvature
along a non-spherical interface and with it the force of the second mode. A weaker force alone
would lengthen the period, but the period is shorter, so that this cause alone does not explain
the result. (ii) The quadratic level-set function loses the property that its fit is exact, and
the error of the fit acts as a dissipative force."

2.16. **Line 144 (Table 1 of the report).** "departure point & velocity gradient of the fit &
Gauss gradient in the droplets".
Rules: one name per object ("the fit" is the fit of $\ls$, the velocity gradient is the
least-squares gradient of eq. (11) of the pre-print), a term of the code without a definition
("Gauss gradient").
Correction: "least-squares velocity gradient over the face neighbors & Gauss gradient (face
values interpolated linearly) in the droplets".

2.17. **Line 210.** "its parasitic velocity was seven times larger."
Rule: one name per object ("parasitic currents").
Correction: "and its parasitic currents were seven times larger."

2.18. **Lines 175-176.** "The adapted droplets of version 3 reproduce the uniform mesh within
$0.1\,\%$ with $n_g = 5$, so that the value holds for the configuration of version 3".
Rule: bound every claim (the runs show that $n_g = 5$ is sufficient, not that the value is
needed).
Correction: "..., so that $n_g = 5$ is sufficient for the configuration of version 3 at
$N_f \in (60, 80)$."

2.19. **Lines 99, 289, 293 and the appendix (lines 440-470).** "the viscous rate of Lamb",
"Lamb's"; the closed form of the volume fraction without a citation of \citet{detrixhe2016}.
Rule: every statement on another work carries a citation. The report has no bibliography.
Correction: add a short bibliography (Lamb 1932, Detrixhe and Aslam 2016, blastAMR, the
pre-print) and cite it in these places.

2.20. **Line 100.** "This is the main defect of version 3."
Rule: vague "This".
Correction: "The over-damping is the main defect of version 3."

2.21. **Lines 203-204.** "For the signed distance, whose force interpolates the corrected cell
field, it follows from the mean and the standard deviation of that interpolate."
Rules: vague "it", "interpolate" as a noun (round 1 A.34).
Correction: "For the signed distance, whose force interpolates the corrected cell field linearly
to the faces, the norm follows from the mean and the standard deviation of these face values."

2.22. **Lines 448-466 (appendix) against the tables.** $\ell_1, \dots, \ell_4$ are vertex values,
and $\lambda_{\mathcal{T}}$ is the fraction of a tetrahedron, whereas the droplet tables of the
same report use $\lambda$ for the damping rate and the pre-print uses $\ell$ for the mesh level.
Rule: one symbol, one meaning.
Correction: vertex values $\varphi_1, \dots, \varphi_4$ (as the source comment of the pre-print
already writes), fraction $\beta_{\mathcal{T}}$.

2.23. **Line 304.** "The run with the signed distance and the per-cell curvature at the foot
point separates the two: if its damping is close to ..."
Rule: colon that joins two clauses.
Correction: "... separates the two causes. If its damping is close to ..., the level-set
function is the cause. If it is close to $27\,\si{s^{-1}}$, the curvature delivery is the cause."

---

## Part C: five cuts to 24 pages

Method: the five cuts below were applied to a copy of the 12:58 state in the scratchpad and
compiled with `latexmk -pdf`. The result has **24 pages**, no undefined reference, and a full last
page, so that there is no margin: any later addition of a line can bring back page 25. The cuts
remove no result. Where a number leaves the text, the table or the technical report keeps it.
Measured side effects: shortening the caption of Table 1 and the per-face paragraph of Section
6.2 did not change the page count, because the floats of Sections 5 and 9 absorb the space. Cuts
before Section 9 therefore save little.

Files: `ms_snap2.tex` (the reviewed state), `ms_cuts_24pages.tex` and `ms_cuts_24pages.pdf` (all
five cuts), `apply_cuts.py` (the script), in
`/tmp/claude-1000/-home-tmaric-OpenFOAM-repos-leia/bb3a0cb2-4cae-4006-b642-24db2cd18512/scratchpad/`.
`diff ms_snap2.tex ms_cuts_24pages.tex` shows every change.

C.1. **Front matter. Lines 113-134 (abstract) and 240-243 (scope).**
(a) Replace the abstract text with (225 words; it also fixes items 1.2 and 1.23):

> The level-set method describes the interface of a two-phase flow as the zero level set of a
> function $\ls$. We propose a semi-Lagrangian transport of $\ls$ for the unstructured finite
> volume method that evaluates, at the departure point of each cell center, a quadratic polynomial
> fitted by weighted least squares to the $26$ point neighbors of the cell. On cubic cells, the fit
> is one fixed matrix. The polynomial reproduces a quadratic $\ls$, and its derivatives at the foot
> point on the interface give the curvature, so that a quadratic level-set function replaces the
> signed distance and we solve no reinitialization equation. At the domain boundary, we transport
> the values of $\ls$ on the boundary faces, edges and corners as additional unknowns. On adapted
> meshes, every cell that the surface-tension force reads stays in a band of the finest cells. The
> translation through an outflow boundary is exact to the precision of the written fields, and the
> shape error in a shear flow through the boundary converges with second order. Coupled with the
> two-phase Navier--Stokes equations in \OF{}, the adapted mesh reproduces the errors of the uniform
> mesh of its finest cells within $0.1\,\%$, and the curvature error of a stationary droplet is
> below $10^{-7}$. The curvature error of a translating droplet does not converge on the tested
> meshes, and an oscillating droplet is damped several times more strongly than the theory
> predicts. The implementation is available at \url{https://github.com/leia-openfoam/leia}.

(b) In lines 240-243, delete "Every verification case uses one configuration of the method, with a
quadratic level-set function, and only the problem data change between the cases. The coupled
verification covers a stationary, an oscillating and a translating droplet." The opening of
Section 9 and Table 2 state both.

C.2. **Opening of Section 9 and Section 9.1. Lines 1393-1409, 1457-1461, 1479-1500.**
(a) Replace lines 1393-1409 with (also fixes item 1.8 and removes the second "FE"/machine list):

> Each part of the method is verified against an exact solution, from the simplest test to the
> most complex, on meshes of cubes with $N$ cells per unit length, $h = 1/N$. Every test uses the
> configuration of \cref{tab:method}, with a quadratic level-set function and without
> reinitialization, slope limiter or clipping, and only the problem data change between the tests.
> A comparison arm names the settings of \cref{tab:method} that it changes.
> \Cref{sec:amr-translation,sec:amr-deformation,sec:droplets} repeat tests on adapted meshes with
> $N_f$ of the finest cells per unit length, or per edge of the domain of the droplets, and compare
> them with the exact solution and with the uniform mesh of the finest cells. All runs use \OF{}
> v2606. The technical report \citep{slamr_tr} names the machine of every run and gives the
> comparison runs, the controls and the provenance of every table.

(b) Lines 1460-1461: delete "The level-set function is not a signed distance, so that the
deviation of $\|\gradls\|$ from one is not an error." No table reports $\|\gradls\|$.
(c) Delete Table 3 (lines 1485-1500, the float `tab:translation-exact`) and replace lines
1479-1481, from "The error $\Epsi$ over all cells" to "(\cref{tab:translation-exact}).", with:

> At $T$, the errors $\Epsi^{L_1}$ and $\Epsi^{L_2}$ over all cells and over the wall cells are
> below $10^{-9}$ for both $N$, which is the precision of the $12$ significant digits of the written
> fields, and they are equal on one and on four processes in every printed digit.

The table stays in `data/tables/translation_exact.tex`. Add it to the technical report with
`\input{\tables/translation_exact.tex}`.

C.3. **Sections 9.3 to 9.6. Lines 1612-1627, 1679-1681, 1723-1729, 1731-1753 with 1777-1782,
1764-1773.**
(a) Replace lines 1612-1627 with (fixes item 1.21):

> In the shear flow, the shape error converges with second order at $T/2$
> (\cref{tab:kinematic-ladders}). At $T$, the observed orders exceed two, because the reversal
> cancels most of the error of $T/2$. With the zero-gradient value of $\ls$ read as a datum where
> the flow enters, the shape error grows with the resolution. With the kept values of
> \cref{sec:walls}, the shape error is within $0.2\,\%$ of the error with the exact values for
> $N \ge 64$, and it is $2.4$ times that error at $N = 32$, where the sphere starts $3.2$ cells
> from the inflow boundary \citep{slamr_tr}.
>
> In the deformation flow, the observed order of the shape error reaches $1.9$ at $T/2$ and $1.7$
> at $T$ on the finest meshes, and the volume error converges with first order. The wall treatment
> gives the errors of the unit-cube fit with the standard boundary data in every printed digit,
> because the velocity vanishes on the walls. The flow stretches the sphere into a sheet that these
> meshes resolve only partly at $T/2$. The error at $T$ of a reversed flow contains only the part
> of the error that the reversal does not cancel, and we therefore report both instants.

(b) Lines 1679-1681: delete "For a general interface, $\ls$ is not quadratic in the stencil, and
the error of the fit sets the accuracy of the curvature, which the droplets of
\cref{sec:droplets} test." Section 9.7 opens with the droplets and their purpose.
(c) Replace lines 1723-1729 with (fixes item 1.22):

> Coarsening does not change the shape error at $T/2$ and at $T$ in any printed digit
> (\cref{tab:amr-translation}), and the volume error stays below $10^{-8}$, with $8$ to $28\,\%$ of
> the cells of the uniform mesh. The merge and the transfer are therefore exact for a quadratic
> $\ls$ in this flow, and the remaining shape error is the error of the departure point in a
> velocity that depends on time. This test has no uniform run.

(d) Merge Tables 7 and 8 into one float. Delete the float of Table 7 (lines 1731-1753), put its
tabular block (lines 1741-1752) after `\small` of Table 8, followed by `\par\smallskip`, and
replace the caption of Table 8 (lines 1777-1780) with:

> \caption{Adapted meshes with two levels, $\Co = 0.3$, 16 processes, $N_f$ finest cells per unit
> length, and the mean number of cells relative to the uniform mesh of the finest cells. Top:
> oscillating translation of the quadratic sphere, shape error at $T/2$ and $T$ and volume error
> at $T$, with and without coarsening. Bottom: deformation flow, shape error at $T/2$ and $T$ and
> its ratio to the uniform mesh.}
> \label{tab:amr-translation}

Keep `\label{tab:amr-deformation}` as well. Both references then print the same table number.
(e) Replace lines 1764-1773 with (fixes item 1.20; item 1.1 fixes lines 1758-1760):

> Without coarsening, the adapted mesh gives the shape error of the uniform mesh at $T$ within
> $0.1\,\%$ (\cref{tab:amr-deformation}). With coarsening, the error at $T$ grows by up to
> $11\,\%$. We attribute this increase to the coarser approximation of $\ls$ in the coarse cells
> outside the band, which the strain brings back to the interface \citep{slamr_tr}. We have no
> coarsening rule that keeps the fine-scale information of $\ls$ under strain. In this kinematic
> flow, the adapted mesh is also slower than the uniform mesh \citep{slamr_tr}.

C.4. **Section 9.7, droplets. Lines 1823-1872 and 1880-1882.**
(a) Replace lines 1823-1872 (the measures and the two paragraphs) with the text below. It fixes
items 1.2, 1.3, 1.4, 1.6, 1.12, 1.17, 1.18, 1.19 ($\omega_2$, mode $2$) and round 1 A.64 (the
measures become a numbered equation).

> The exact solution is a sphere at rest with the pressure jump $2\sigma/R$ for the stationary
> droplet and a sphere that moves with the stream velocity $\v_\infty$ for the translating droplet.
> We measure the shape and the velocity with
> \begin{equation}
>   E_R := \Bigl(\frac{1}{|Z|}\sum_{\x\in Z}\frac{(\|\x - \x_0\| - R)^2}{R^2}\Bigr)^{1/2},
>   \qquad
>   \|\v\|_{L_2} := \Bigl(\frac{\sum_{c\in C}|\Cell{c}|\,\|\v_c - \v_\infty\|^2}
>                               {\sum_{c\in C}|\Cell{c}|}\Bigr)^{1/2},
>   \label{eq:ER}
> \end{equation}
> where $Z$ holds the zero crossings of $\ls$, found by linear interpolation between the centers of
> neighboring cells, $\x_0$ is the exact center, and $\v_\infty = \mathbf{0}$ for the other two
> droplets. The pressure-jump error is $E_{\Delta p} := |\Delta p - 2\sigma/R|/(2\sigma/R)$, with
> the mean pressure over the cells with $\alpha_c > 0.99$ minus the mean over the cells with
> $\alpha_c < 0.01$ as $\Delta p$, and $\Ekappa$ is the $L_2$ norm of \cref{eq:Epsi} of the face
> curvature of the force. For the oscillating droplet, we report the period $T_2$ from the zero
> crossings of the deformation against the period $T_L = 2\pi/\omega_2$ of the mode $2$ of
> \citet{lamb1932}, $\omega_2^2 = 24\sigma/((3\rho^- + 2\rho^+)R^3)$, and the damping rate
> $\lambda$ of the amplitude. These two values follow from the whole run, all others from its end.
>
> \paragraph{Curvature and level-set function}
> The comparison arm is a signed distance with the parallel-surface correction of
> \cref{eq:parallel-inverse}, which assumes parallel level sets that a velocity that varies along
> the interface does not keep. At $N_f = 80$, the quadratic level-set function with the curvature
> at the foot point lowers the curvature error of the stationary droplet by four orders of
> magnitude and its parasitic currents by two orders of magnitude, and the curvature error of the
> translating droplet by a factor of nine, all on the face curvature of the force. The coupled runs
> with the evaluation at the foot point of each face center diverge for all three droplets
> \citep{slamr_tr}.
>
> \paragraph{Convergence and the adapted mesh}
> The stationary droplet stays at rest (\cref{tab:droplets}). Its curvature error is below
> $10^{-7}$, its volume error and its parasitic currents are below $10^{-8}$, its pressure-jump
> error is below $10^{-4}$, and none of them decreases with the resolution. $E_R$ converges with
> second order, but it is the error of the linear interpolation of the zero crossings of a
> quadratic level-set function, of the order of $h^2/(8R^2)$, which $E_R$ has already at $t = 0$.
> The oscillating droplet is damped more strongly than the viscous theory predicts, and its period
> and its volume error do not converge. On the finest mesh, its damping rate is four times the rate
> $5\nu^-/R^2$, $\nu^- := \mu^-/\rho^-$, of \citet{lamb1932}, whereas the signed distance gave a
> rate close to it \citep{slamr_tr}. We have not separated the level-set function from the
> curvature as the cause. The translating droplet keeps $E_R$ close to the bias of the measure, but
> its volume error stops decreasing on the finest mesh, and its curvature error grows slightly with
> the resolution, so that the pre-registered order of at least $1.5$ is not reached. On all three
> droplets, the adapted mesh reproduces the errors of the uniform mesh of its finest cells within
> $0.1\,\%$, and load balancing changes them by less than $10^{-6}$ \citep{slamr_tr}. The
> translating droplet needs up to $88\,\%$ of the cells, because its band reaches the inflow wall
> and the wall zone then refines all walls.

(b) Caption of Table 9, lines 1880-1882: replace "The adapted runs ran on the FE host, the
uniform runs on Lichtenberg. No ratio and no order are given for a value below $10^{-7}$." with
"No ratio and no order for a value below $10^{-7}$." (fixes item 1.15).

C.5. **Conclusions. Lines 1937-1961 and 1963-1971.**
(a) Replace the first two paragraphs (lines 1937-1961) with (fixes items 1.2, 1.30, 1.31):

> A single compact quadratic polynomial per cell, fitted by weighted least squares to the point
> neighbors of the cell, transports the level-set function and provides its gradient and Hessian.
> On cubic cells, the fit is one fixed matrix. Because the fit reproduces a quadratic level-set
> function, such a function can replace the signed distance, and the curvature of the fit at the
> foot point is exact for it. Boundary values on the faces, edges and corners of the domain,
> transported as additional unknowns, make the translation through an outflow boundary exact up to
> the precision of the written fields and the error of a rotation along the walls second order in
> the time step.
>
> On adapted meshes, the band of the finest cells holds every cell that the surface-tension force
> reads, and away from the walls the fit at a change of the cell size and the transfer to new cells
> reproduce a quadratic level-set function. Coupled with the two-phase Navier--Stokes equations, the
> droplets on adapted meshes reproduce the errors of the uniform mesh of the finest cells within
> $0.1\,\%$, and the curvature error of a stationary droplet stays below $10^{-7}$. However, the
> oscillating droplet is damped several times more strongly than the theory predicts, the curvature
> error of the translating droplet grows slightly with the resolution, and coarsening raises the
> error at the end of a reversed deformation flow.

(b) Replace the bounds paragraph (lines 1963-1971) with:

> These results hold within the following bounds. The guard of the band is a measured value without
> a derivation. The unit-cube operator and the wall treatment require cubic cells, and where the flow
> enters without a prescribed value of $\ls$, the interface must start several cells away from that
> boundary. In a wall cell, the transfer and the curvature use the least-squares fit, which is not
> exact for a quadratic function. The stability statements are numerical evaluations for sampled
> Courant numbers and flow directions, and the droplets run below the evaluated Courant numbers. The
> deformation flow is not in the asymptotic range on the tested meshes.

(The dropped sentence on the reversed flow is in Section 9.3. "Every case uses one configuration
of the method" is a property of the verification, not a bound. The opening of Section 9 and
Table 2 state it.)

Net effect, measured on the scratch build of the 12:58 state: 26 pages before, 24 pages after
all five cuts. The corrections of Part A that add text (item 1.13, the Gauss gradient, about two
lines in Section 4, and item 1.26, one line in Section 8) fall before the floats of Section 9 and
were not tested. Rebuild after every change and check that the last page stays at 24.
