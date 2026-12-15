# Style review, version 3, round 3: pre-print and technical report

Rules: `tomislav-paper-writing` (SKILL.md, references/corrections-log.md, references/notation.md).
Documents:

- `ms.tex` = `docs/sl-amr/sl-amr-article/ms.tex` (24 pages, the limit is 25)
- `TR` = `docs/sl-amr/sl-amr-technical-report/slAmrTechnicalReport.tex`

Scope of the count: prose, captions, table cells, list items, the title block. LaTeX comments
and TikZ code are not counted. Generated table bodies (`data/tables/*.tex`) are counted as table
cells. I did not open earlier reviews. I did not edit a file.

## 1. Counts

| category | ms.tex | TR |
|---|---:|---:|
| semicolon that joins clauses | 0 | 0 |
| negative parallelism (not X but Y, X and not Y, X, not Y) | 3 | 0 |
| dash used as punctuation | 0 | 0 |
| colon that joins two clauses or stages a reveal | 3 | 0 |
| label-and-colon opener | 5 | 3 |
| vague "this / it / both" without a clear noun | 8 | 5 |
| sentence without a verb | 10 (1 prose, 9 caption) | 4 (3 list items, 1 caption) |
| symbol for two quantities, or used before its definition | 16 (12 double use, 4 before definition) | 3 (1 double use, 2 before definition) |
| British spelling | 0 | 0 |
| number written as `1e-12` | 0 | 0 |
| "next / later version" instead of "future work" | 0 | 0 |
| "spurious currents" | 0 | 0 |
| other: comma splice (two sentences joined by a comma) | 1 | 1 |

Notes on the count:

- Every semicolon in both files is TikZ code. Every `--` in prose is an en dash in a name
  (Navier--Stokes, Runge--Kutta). Every `---` is an empty table cell.
- `\SI{9.982e-4}{Pa\,s}` and `\SI{1.8207e-5}{Pa\,s}` (ms.tex 1763-1764) use e-notation in the
  source, but siunitx prints $9.982\times10^{-4}$. The PDF is correct, so the count is 0.
- The TR names "version 2" and "version 3" as configurations of past runs (lines 63, 101, 118,
  131, 135, 140, 185-186, 197, 346, 383, 627). None of them announces future work, so the count
  is 0. The pre-print has no "version" in its prose.
- Caption titles without a verb ("One transport step.", "Curvature at the cell center and at the
  interface.") follow the caption pattern of the skill (what is shown, then the parameters after
  a colon). I did not count them. I counted the sentences AFTER the title that have no verb.
- The `\paragraph{...}` run-in headings and the TR marks `\Meas{}`, `\Der{}`, `\Hyp{}` have no
  colon. I did not count them as label-and-colon openers.
- Colons that introduce a list are allowed and not counted (ms.tex 206, 391, 895, 913, 998,
  1680, 1762; TR 78, 128, 617).
- "Therefore" occurs 13 times in the ms.tex prose and 3 times in the TR. The skill says: "do not
  let 'therefore' take their place". No single "therefore" is wrong, but check the density
  in Sections 5 to 7 when you revise.

## 2. Findings, most important first

1. **ms.tex, 1825-1826.** "...the wall zone then refines all walls.` `\citep{slamr_tr}." The
   PDF prints a sentence that is only a citation. Rule: sentence without a verb, literal
   correctness. Correction: "...because its band reaches the inflow wall and the wall zone then
   refines all walls \citep{slamr_tr}." (delete line 1826; this saves one line).

2. **ms.tex, 676-677.** "the mid-range of the stencil values plus or minus ten times their
   range, We expect that the cap does not act for smooth fields". A comma joins two sentences,
   and the second starts with a capital letter. Rule: comma splice, literal correctness.
   Correction: "...plus or minus ten times their range. We expect that the cap does not act for
   smooth fields, and we did not count its activity."

3. **ms.tex, 1118 and 1130 against 1069.** Figure 6 labels the foot point
   "$\x_\Interface\colon\ \kappa_{\Interface,c}$", and the caption says "the fit evaluated there
   gives the curvature $\kappa_{\Interface,c}$ of the interface". Eq. (parallel-inverse)
   defines $\kappa_{\Interface,c}$ as the parallel-surface correction, which is the comparison
   arm and a different quantity. Rule: one symbol for one quantity. Correction: in the figure
   and the caption, write $\kappa_c(\dvec_\Interface)$, the symbol that the text uses at 1050
   and 1057: "...and the fit evaluated there gives the curvature $\kappa_c(\dvec_\Interface)$
   of the interface." Keep $\kappa_{\Interface,c}$ only for eq. (parallel-inverse).

4. **ms.tex, 1173-1174 and 1181.** "The face force $\sigma\kappa_f\,(\nabla\alpha)_f\cdot\Sf$ of
   \cref{sec:coupling}" and "The face curvature $\kappa_f$ interpolates...". Section 7 uses
   $\kappa_f$ and $(\nabla\alpha)_f$ before Section 8 defines them in eq. (face-force).
   Section 6.2 describes the face curvature but gives it no symbol. Rule: symbol used before its
   definition. Correction: name the symbol where the face curvature is introduced, ms.tex 1056:
   "The surface-tension force needs the curvature $\kappa_f$ at the faces." At 1173: "The face
   force of \cref{eq:face-force}, with the face-normal gradient $(\nabla\alpha)_f$ of the
   volume fraction, is not zero on a face whose two cells have different volume fractions."

5. **ms.tex, 232.** "for Courant numbers below one in the analysis and $\Co \le 0.3$ in all
   runs". The introduction uses $\Co$. Section 3 defines it at line 423. Rule: symbol used
   before its definition. Correction: "for Courant numbers $\Co := \|\v\|\dt/h$ below one in
   the analysis and $\Co \le 0.3$ in all runs, where $h$ is the cell size and $\dt$ the time
   step," or write "Courant numbers of at most $0.3$" without the symbol.

6. **ms.tex, 226.** "lowers the curvature error at $N_f = 80$, against a signed distance...".
   The introduction uses $N_f$. Section 9 defines it at line 1395. Rule: symbol used before its
   definition. Correction: "...lowers the curvature error on the adapted mesh with $80$ of the
   finest cells per edge of the domain, against a signed distance..."

7. **ms.tex, 1051-1052.** "In a wall cell, the curvature uses the least-squares fit of
   \cref{eq:lsq} and not the interpolant of \cref{sec:walls}, and it is not exact there."
   Negative parallelism ("X and not Y"). "It" can be the curvature or the fit. Rules: negative
   parallelism, vague "it". Correction: "In a wall cell, the curvature uses the least-squares
   fit of \cref{eq:lsq}, which is not exact for a quadratic $\ls$ in this cell."

8. **ms.tex, 1359-1363.** "...and in every further outer iteration it starts again from $\ls^n$
   with the velocity reconstructed from the current fluxes." The grammatical subject is "the
   departure point", but the departure point does not start from $\ls^n$. The sentence has
   about 65 words. Rules: vague "it", one claim per sentence. Correction: "Third, in the first
   outer iteration, the departure point uses the cell velocity of \cref{eq:lsgrad},
   extrapolated to $\tnn$ from the two previous time levels, $\v^{n+1,*} = \dots$. In every
   further outer iteration, the level-set step starts again from $\ls^n$ with the velocity
   reconstructed from the current fluxes."

9. **ms.tex, 1362.** "$\v^{n+1,*} = \v^n + (\dt^n/\dt^{n-1})(\v^n - \v^{n-1})$". Line 423
   defines one $\dt := \tnn - \tn$. The symbols $\dt^n$ and $\dt^{n-1}$ have no definition.
   Rule: symbol used before its definition. Correction: add "with $\dt^n := \tnn - \tn$", or
   write $\v^{n+1,*} = 2\v^n - \v^{n-1}$, because the droplets use a fixed time step (1376).

10. **ms.tex, 1349.** "so that a uniform curvature produces a pressure jump and no velocity".
    Rule: negative parallelism ("X and no Y"). Correction: "so that, for a uniform curvature,
    the pressure gradient balances the surface-tension force on every face and the velocity
    stays zero".

11. **ms.tex, 1500-1501.** "so that the test confirms the wall treatment on three meshes and
    measures no spatial order." Rule: negative parallelism. Correction: "The test therefore
    confirms the wall treatment on three meshes. The spatial order of the transport follows
    from the shear flow of \cref{sec:shear}."

12. **ms.tex, 1292.** "The wall zone of \cref{sec:band} keeps both effects away from the band
    while it is away from the walls." "Both effects" and "it" have no clear noun. Rules: vague
    "both", vague "it", precise names. Correction: "The wall zone of \cref{sec:band} keeps the
    inexact transfer and the reset boundary values out of the band, as long as the band does
    not reach a wall."

13. **ms.tex, 1189.** "Two further counts add to it." "It" has no noun. Rule: vague "it".
    Correction: "Two further counts of layers add to these four layers."

14. **ms.tex, 421-422.** "so that the update is exact up to the error of $\xd$, and a numerical
    evaluation of its symbol finds no amplified Fourier mode". The nearest noun of "its" is
    $\xd$. Rule: vague "it". Correction: "...and a numerical evaluation of the symbol of the
    update finds no amplified Fourier mode..."

15. **ms.tex, 938-939.** "also with the kept values of a boundary without data, which grow by a
    factor of $1.15$ to $1.29$ per step only at $\Co = 1$". "Which" can refer to the kept values
    or to the boundary. The kept values do not grow, the modes grow. Rule: vague referent,
    literal correctness. Correction: "...also with the kept values of a boundary without data.
    With kept values, the modes grow by a factor of $1.15$ to $1.29$ per step, but only at
    $\Co = 1$ in a wall-normal direction."

16. **ms.tex, 1062.** "and the curvature of a quadric varies along it". "It" can be the quadric
    or its zero set. Rule: vague "it". Correction: "...and the curvature of the zero set of a
    quadric varies along this zero set".

17. **ms.tex, 148-150.** "An error of the curvature is therefore an error of a force, and it
    drives the so-called parasitic currents". "It" can be the curvature error or the force
    error. Rule: vague "it". Correction: "...an error of a force, and this force error drives
    the so-called parasitic currents".

18. **ms.tex, 430.** "and the extrapolation to a departure point outside of these data
    amplifies." The verb has no object. Rule: precise names ("that ensures what?").
    Correction: "...and the extrapolation to a departure point outside of these data amplifies
    the error of $\ls$ in every step."

19. **ms.tex, 1818-1819 and 1916.** "We have not separated the level-set function from the
    curvature as the cause." The cause in the TR is "the curvature delivery" (TR 442), not the
    curvature. Rule: precise names, one object one name. Correction: "We have not separated
    the level-set function from the curvature delivery as the cause." Same change at 1916.

20. **ms.tex, 616-617.** "the six components of the symmetric $\Hfit$: nine in three
    dimensions." Rule: colon that stages a reveal, fragment after the colon. Correction:
    "...and the six components of the symmetric $\Hfit$, nine unknowns in three dimensions."

21. **ms.tex, 618-619.** "the cells that share at least a point with $\Cell{c}$: $26$ cells in
    the interior of a mesh of cubes." Rule: colon that stages a reveal. Correction: "...the
    cells that share at least a point with $\Cell{c}$, which are $26$ cells in the interior of a
    mesh of cubes."

22. **ms.tex, 879-880.** "(\cref{fig:wall}b): one, three or seven boundary values for a cell on
    one, two or three walls, each with its own update equation." Rule: colon that stages a
    summary, fragment after the colon. Correction: "(\cref{fig:wall}b). A cell on one, two or
    three walls thus owns one, three or seven boundary values, and each value has its own
    update equation."

23. **ms.tex, 1506 and 1508 (caption of Table 3).** "Top: time-step refinement at $N = 128$, in
    units of $h$." and "Bottom: mesh refinement with the wall treatment, absolute errors
    $h\,\Epsi$." Rules: label-and-colon opener, sentence without a verb. Correction: "The top
    table gives the time-step refinement at $N = 128$, in units of $h$." and "The bottom table
    gives the mesh refinement with the wall treatment, as absolute errors $h\,\Epsi$."

24. **ms.tex, 1718 and 1720 (caption of Table 5).** "Top: oscillating translation of the
    quadratic sphere, shape error ..." and "Bottom: deformation flow, shape error ...". Rules:
    label-and-colon opener, sentence without a verb. Correction: "The top table gives the shape
    error at $T/2$ and $T$ and the volume error at $T$ of the oscillating translation, with and
    without coarsening. The bottom table gives the shape error of the deformation flow at
    $T/2$ and $T$ and its ratio to the uniform mesh."

25. **ms.tex, 1415 (table cell of Table 2).** "$\Co \le 0.3$ (the time-step study varies it),
    droplets: \cref{sec:coupling}". Rule: label-and-colon. Correction: "$\Co \le 0.3$ (the
    time-step study varies it), fixed time step in the droplets (\cref{sec:coupling})".

26. **ms.tex, 574-581 (caption of Figure 2).** "(a) The characteristic (blue curve) from ... to
    the cell center $\xc$: first-order displacement (dashed line) and correction ...", "(b) The
    fit of $\Pc^n$ to the values ...", "(c) The value of $\Pc^n$ (gray level curves) at $\xd$,
    which lies ...". Three panel sentences without a main verb, one with a colon. Rule:
    sentence without a verb (captions are full sentences). Correction: "(a) The characteristic
    (blue curve) runs from the departure point $\xd$ (open circle) to the cell center $\xc$.
    The dashed line is the first-order displacement, and the short arrow is the correction with
    the acceleration $\mathbf{a}_c$, which uses ... (b) $\Pc^n$ is fitted to the values
    $\ls_k^n$ at the centers $\x_k$ ... (c) $\Pc^n$ (gray level curves) is evaluated at $\xd$,
    which lies ..."

27. **ms.tex, 866-868 (caption of Figure 3).** "(b) Cell values (black dots), boundary values
    $\ls_b$ at the wall faces (squares) and on the boundary edge (diamond), and the nodes of the
    interpolant $I_c$ of the wall cell (dashed frame)." Rule: sentence without a verb.
    Correction: "(b) The interpolant $I_c$ of the wall cell has its nodes (dashed frame) at the
    cell values (black dots), at the boundary values $\ls_b$ of the wall faces (squares) and at
    the boundary edge (diamond)."

28. **ms.tex, 1830-1835 (caption of Table 6).** The first sentence has two colons ("...of
    \cref{tab:method}: the errors ... (in parentheses): $R = \SI{1}{mm}$ ..."), and the last
    sentence "No ratio and no order for a value below $10^{-7}$." has no verb. Rules: sentence
    without a verb, caption pattern (one colon before the parameters). Correction: "Droplets
    with the configuration of \cref{tab:method}, the errors on the adapted mesh with the
    observed order (least-squares slope over the three meshes), and the ratio adapted / uniform
    with the mean number of cells of the adapted mesh relative to the uniform mesh (in
    parentheses): $R = \SI{1}{mm}$ in a cube of $\SI{6}{mm}$, ... The table gives no ratio and
    no order for a value below $10^{-7}$." The TR caption at line 265 has the same last
    sentence, also without a verb.

29. **ms.tex, 1153-1160 against 884-894; 1170 against 1010.** $\ell$ is the refinement level
    (Section 7) and the Lagrange basis $\ell_{-1/2}, \ell_0, \ell_1$, $\ell^{(a)}_i$ (Section 5).
    $l$ is the layer index of the band (1170-1185) and the superscript of the linear fit
    $\ls^l_c$ (1010). Rule: one symbol for one quantity. Correction: write the Lagrange basis as
    $\mathcal{L}_i$ and the linear fit as $\ls^{\mathrm{lin}}_c$, keep $\ell$ for the level and
    $l$ for the layer.

30. **ms.tex, 596 against 1453.** $\mathcal{O}$ is the big-O symbol ($\mathcal{O}(\dt^3)$, 596,
    1484, 1689) and the observed order ($\mathcal{O} := \ln(E_1/E_2)/\ln(h_1/h_2)$, 1453, and
    every table header). Rule: one symbol for one quantity. Correction: keep $\mathcal{O}(\cdot)$
    for the big-O and name the observed order $q$ in the definition and the table headers, or
    use the group's column form $\mathcal{O}(\Eg)$ so that the argument shows which error.

31. **ms.tex, 348 against 411; 348 against 1424 and 1231.** $P$ is the total pressure (348) and
    $P_c$, $P_q$ the polynomial (411, 1241). $p$ is the modified pressure (348), the norm
    exponent $p \in \{1,2\}$ (1424) and the parent index of $\bar\ls_p$, $\x_p$, $\dvec_p$,
    $\mathbf{M}_p$ (1227-1239). Rule: one symbol for one quantity. Correction: polynomial
    $\mathcal{P}_c$; write the norms as $L_1$ and $L_2$ without a generic exponent, or use
    $s \in \{1,2\}$ only if $s(t)$ (1571) is renamed; parent index $\x_{\mathrm{par}}$,
    $\bar\ls_{\mathrm{par}}$.

32. **ms.tex, 343 and 347 against 418 and 721.** $\g$ is the gravitational acceleration and
    $\gfit = \mathbf{g}_c$ the gradient of the fit, with the component $g_w$. Rule: one symbol
    for one quantity, "similar names, different things". Correction: rename the fit gradient,
    for example $\boldsymbol{\beta}_c$ with the component $\beta_w$, or state at eq. (poly)
    that $\gfit$ is not the gravity $\g$ of eq. (momentum).

33. **ms.tex, 1440 against 1345.** $F_\Interface$ is the set of the faces across which $\alpha$
    changes, and $F_{\Sigma,f}$ is the surface-tension face flux of eq. (face-force). $F_f$ is
    also the volumetric flux and $F_c$ the faces of a cell. Rule: one symbol for one quantity.
    Correction: write the face sets as $\mathcal{F}_c$ and $\mathcal{F}_\Interface$.

34. **ms.tex, smaller double uses (one item).** $H$ is the Heaviside function (367) and the
    Hessian $\Hfit$, $H_{ww}$ (418, 721). $\delta_\Interface$ is the Dirac distribution (351) and
    $\boldsymbol{\delta}_j$ the child offset (1237). $b$ is the monomial vector $\mathbf{b}$
    (632), the plane offset $b_c$ (1010) and the subscript of the boundary values $\ls_b$, $\x_b$
    (877). $L$ is the finest level (1156) and the norm $L_p$ (1424). Rule: one symbol for one
    quantity. Correction: $\chi = \mathbb{1}_{\{\ls < 0\}}$ instead of $H(-\ls)$;
    $\boldsymbol{\eta}_j$ for the child offset; $m_{0,c}$ for the plane offset; $\ell_{\max}$
    for the finest level.

35. **TR, 449-452 (list items of Section 8).** "The adapted deformation flow at $N_f = 256$ on
    the FE host (48 processes, about two hours).", "The curvature and the transfer in wall cells
    with the tensor interpolant instead of the least-squares fit, which is not exact there.",
    "A shape measure that interpolates the zero crossing with the fit". Rule: sentence without
    a verb (also in list items). Correction: "A run of the adapted deformation flow at
    $N_f = 256$ on the FE host (48 processes, about two hours) completes the ladder.", "The
    curvature and the transfer in wall cells use the tensor interpolant, which is exact for a
    quadratic $\ls$ there.", "A shape measure interpolates the zero crossing with the fit and
    removes the bias of \cref{sec:shape-measure}."

36. **TR, 96-98 (summary item 2).** "...its parasitic currents by two, and the curvature error of
    the translating droplet by a factor of nine at $N_f = 80$, both measured on the face
    curvature that the force uses." The list has three quantities, and "both" covers two. "By
    two" has no unit. Rules: vague "both", precise names. Correction: "...its parasitic
    currents by two orders of magnitude, and the curvature error of the translating droplet by
    a factor of nine at $N_f = 80$. Both curvature errors are measured on the face curvature
    that the force uses."

37. **TR, 245, 300 and 358-359.** "A run that records the face-to-face variation of $\kappa_f$
    in the droplets decides it.", "A run with a tighter tolerance decides it.", "A profile of
    one adapted step decides it." "It" has no noun each time. Rule: vague "it". Correction:
    "...decides whether this variation causes the divergence.", "...decides whether the
    tolerance of the foot-point iteration causes the difference.", "...decides whether these
    steps cause the extra cost."

38. **TR, 290-291.** "$E_R$ therefore measures the error of its own linear interpolation".
    "Its own" refers to $E_R$, but the interpolation is that of the zero crossings. Rule: vague
    referent. Correction: "$E_R$ therefore measures the error of the linear interpolation of
    the zero crossings, which is larger than the shape error of the droplet."

39. **TR, 66-68 and 419.** The title block has "Code: branch ..." and "Runs: the FE host, ...".
    Line 419 has "(uniform droplets at $N = 60$: $16569$\,s for the stationary and $912$\,s for
    the oscillating droplet, ...)". Rule: label-and-colon opener. Correction: "The code is on
    branch \path{feature/slls-amr} of the leia repository. The runs used the FE host, a node
    with two AMD EPYC 9655 processors (...), and the Lichtenberg cluster (...)." and "(the
    uniform droplets at $N = 60$ took $16569$\,s for the stationary droplet and $912$\,s for the
    oscillating droplet, which have the same mesh and the same number of steps)".

40. **TR, 79-80; 107; 467.** Three smaller points. (a) "The summary comes first, the details
    follow." is a comma splice. Correction: "The summary comes first, and the details follow."
    (b) Summary item 5 uses "the pre-registered read-out D3" (107) before Section 3 defines D1
    to D4 (192-196). Correction: "the pre-registered read-out D3 (\cref{sec:curvature-decision})
    fails ...". The TR also uses $N_f$, $E_R$, $\Co$, $\mathcal{W}$, $T_2$, $T_L$ and $\lambda$
    without a definition. Correction: one sentence after line 80, "The symbols are those of the
    pre-print." (c) The vertex values $\varphi_1, \dots, \varphi_4$ (467) and the level-set
    function $\phi$ are the same letter. Correction: $s_1, \dots, s_4$ or $\ls_1, \dots, \ls_4$
    with the text "the values of $\ls^l_c$ at the four vertices".

## 3. Didactic order of the pre-print

The skill asks for four steps (what we have, what does not work, how we solved it, what else is
needed with a summary table), one question per section, and one complication at a time. The
pre-print follows this order in Section 3 and in the walls section. The individual sections
open with their context. The two places where the story is hardest to follow are these.

**Place 1: the method overview (Section 3, ms.tex 402-449) does not carry the main idea of the
introduction.** The introduction (150-157) names four difficulties: $\ls$ is not kept a signed
distance, reinitialization, wide stencils at boundaries, and the change of the cell size. It
then states the main idea in one emphasized sentence (201-203): the quadratic that transports
$\ls$ also differentiates it, so that a quadratic level-set function can replace the signed
distance. Section 3 does not follow this thread.

- "What we have" (406-425) already contains the new parts: the unit-cube fit, the exactness
  and the numerical stability evaluation. The reader cannot see which part is the existing
  semi-Lagrangian method and which part is new.
- "What does not work" (427-430) names only the wall cell. The two other failures of the paper
  are not named on their terms. The first is the curvature at the cell center of a
  non-signed-distance $\ls$, which has a first-order error (1039-1043). The second is the fit
  and the transfer at a change of the cell size (Section 7).
- The main idea (the curvature at the foot point of a quadratic $\ls$) and the whole of the
  adaptive mesh refinement are in "What else is needed" (439-449), as additions. The title
  and contributions (iii) and (iv) make them central.
- The paper has no summary table "part, default, this work". Table 2 (1400-1421) lists only
  the settings of this work. TR Table 1 has the comparison (version 3 against version 2) but
  the pre-print does not.

Proposal at the same length: "What we have" = the semi-Lagrangian update with the default data
of a level-set code (signed distance, reinitialization, curvature at the cell center with the
parallel-surface correction, standard boundary data, uniform mesh). "What does not work" =
three failures, each on a term, in the order of Sections 5 to 7: (a) the rank-deficient fit of
a wall cell (eq. wall-dependence), (b) the cell-center curvature of a level-set function that
is not a signed distance, (c) the stencil with two cell sizes, the cells without a value, and
the first-order curvature from ghost values. "How we solve it" = one remedy for each, in the
same order. Convert Table 2 into three columns (part, default, this work). This adds a column
and no rows, so the page count stays at 24.

**Place 2: the band of the finest cells (Section 7.1, ms.tex 1166-1220).** This section derives
the band width $n_b$, which carries contribution (iii). Several things make it hard to follow.

- The derivation reads quantities that the paper defines only in Section 8: the face force
  $\sigma\kappa_f(\nabla\alpha)_f\cdot\Sf$ and $\kappa_f$ (finding 4).
- One paragraph mixes four kinds of argument. The layers $l \le 3$ are derived from the
  stencils, in items (a) to (d). One further layer has a one-sentence reason that is difficult
  to parse ("so that a volume fraction that also cuts the corner cells, whose point neighbor is
  in the seed, is covered"). The guard $n_g$ has a recursive definition ("keeps the cells that
  the cells of the outermost layer read"), and its value of 5 comes from a measurement with an
  earlier configuration (1206-1211). The travel $n_t$ follows from the time-step count.
- The layer count, which is topological, changes without warning into a distance test ("the
  test uses the distance of the near side of the cell", 1203). The paper does not say which
  distance.
- The wall zone follows in the same subsection as a fifth complication.
- Section 7.1 has no schematic, although the skill asks for "a schematic on a small patch of
  cells, one panel per step" for an algorithm on mesh data.

Proposal: give $\kappa_f$ its symbol in Section 6.2 (finding 4). Split 7.1 into a derived part
($3 + 1 + n_t$, with the reason for the extra layer written as the stencil of $\alpha_c$ in a
corner cell) and a measured part ($n_g$). Add one sentence that defines the distance of the near
side. If the page limit allows, add one figure panel with the layers $l = 0$ to $3$, the extra
layer, the guard and the travel on a 2D slice. Without that space, a numbered list of the four
counts with one reason each does the same job in the same lines.

A third place is less severe. Section 6.2 (1031-1078) gives the new foot-point curvature first
and the default (a signed distance with the parallel-surface correction at the cell center)
last, as the comparison arm. In the teaching order the default comes first, then its failure
for a level-set function that is not a signed distance, then the foot point. The text
already contains every sentence that this order needs, so a reorder costs no lines.
