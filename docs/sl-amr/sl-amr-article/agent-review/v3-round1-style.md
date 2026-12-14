# Pre-print v3, round 1: style review and length cuts

Source: `ms.tex` (2100 lines, state of 2026-12-15 00:24) and `_build/ms.pdf` (25 pages, built
from the same state). Rules: `tomislav-paper-writing/SKILL.md`, `references/corrections-log.md`,
`references/notation.md`. Text inside `\TBD{...}` is not reviewed. LaTeX comments are ignored.

Counts before the edit (prose, captions, tables, list items, comments excluded):

- Semicolons joining clauses: 0. (The only semicolons are in TikZ code.)
- Em or en dashes as punctuation: 0. (`Navier--Stokes` and `Runge--Kutta` are correct. The
  `---` and `--` in table cells mark empty cells, see A.62.)
- British spelling: 0 in prose. (`centre` occurs only in comments, `capitalise` is a package option.)
- Numbers as `1e-12` in prose: 0.
- Marketing adjectives (novel, powerful, seamless, robust): 0.
- "next version", "later version", "this version": 0.

So the main defects are colons that join two clauses or stage a reveal, a few negative
parallelisms, vague referents, symbols used for two quantities, two acronyms used before their
definition, file names in the prose, and several statements that contradict each other.

---

## Task A: style violations

Format of each item: line, quoted text, rule, corrected text.

### Abstract and introduction

1. **Lines 113-134 (abstract).** The abstract has 320 words.
   Rule: abstract ~150-220 words (SKILL, Structure).
   Correction: see B.1 (a 230-word version).

2. **Line 120.** "so that a quadratic level-set function can replace the signed distance, and no
   reinitialization is solved."
   Rule: active "we" for decisions.
   Correction: "so that a quadratic level-set function can replace the signed distance, and we
   solve no reinitialization equation."

3. **Line 151.** "The level-set method represents the interface $\Interface(t)$ ..."
   Rule: literal correctness, exact verb. The abstract (line 113) says "describes". One verb for one
   statement.
   Correction: "The level-set method describes the interface $\Interface(t)$ ..."

4. **Lines 157-159.** "The transport does not keep $\ls$ a signed distance. A
   \emph{reinitialization} that restores it adds ..."
   Rule: precise referent ("it" can be $\ls$ or the signed distance).
   Correction: "A \emph{reinitialization} that restores the signed distance adds ..."

5. **Lines 168-169.** "Alternatively, the transport equation itself is modified."
   Rule: literature with the authors as grammatical subject, no impersonal passive.
   Correction: "Other authors modify the transport equation itself."

6. **Line 186.** "... as the source of the spurious velocities of a static drop."
   Rule: one name per object. Line 155 introduces "spurious currents", and the paper says
   "droplet" everywhere else.
   Correction: "... as the source of the spurious currents of a static droplet."

7. **Line 191.** "In \OF{}, hexahedral cells are refined into eight children ..."
   Rule: software with citation and exact version at first use. The first use in the body is here,
   the citation `openfoam_v2606` comes only at line 242.
   Correction: "In \OF{} (version v2606 \citep{weller1998,openfoam_v2606}), hexahedral cells are
   refined into eight children ..." and drop the version and the citation at lines 241-242.

8. **Lines 199-201.** "... and a cell at the domain boundary has neighbors on one side only,
   although these cells transport an interface that touches a wall, as at a contact line."
   Rule: literal correctness (singular "a cell", plural "these cells"), and "although" gives no
   contrast.
   Correction: "... and a cell at the domain boundary has neighbors on one side only. These
   boundary cells must also transport an interface that touches a wall, as at a contact line."

9. **Lines 207-210.** "Our answer to both questions is one statement: \emph{the compact quadratic
   polynomial that transports $\ls$ also differentiates it, so that ..., which requires that every
   cell, ..., and, on an adapted mesh, that every cell ...}"
   Rules: colon that stages a reveal. The main idea is ONE emphasized statement that the reader
   can check. Here, the emphasis carries the idea and both requirements (three lines of italics).
   Correction: "We answer both questions with one statement. \emph{The compact quadratic
   polynomial that transports $\ls$ also differentiates it, so that a quadratic level-set function
   can replace the signed distance.} The statement holds if every cell, the cells at the domain
   boundary included, has data on both sides of its departure point, and if, on an adapted mesh,
   every cell whose polynomial enters the curvature has the finest cell size in its stencil. Our
   contributions follow from this statement."

10. **Line 220.** "(iii) A wall treatment gives these cells the missing data: the values of $\ls$
    on the boundary faces, ... are transported as unknowns, ..."
    Rule: colon that joins two clauses (no semicolon substitute).
    Correction: "(iii) A wall treatment gives these cells the missing data. The values of $\ls$ on
    the boundary faces, edges and corners are transported as unknowns, and a wall cell
    interpolates ..."

11. **Line 225.** "... is exact up to the precision of the output, ..."
    Rule: one name per object. The abstract (line 126) and the conclusions (line 2050) say "the
    precision of the written fields".
    Correction: "... is exact up to the precision of the written fields, ..."

12. **Lines 235-236, 679-680, 1620, 2072.** "for Courant numbers ... of at most $0.3$ in all runs"
    (line 236), "All runs in this work use $\Co \le 0.5$" (line 680), "$\Co \le 0.3$" (Table 2),
    "all runs use Courant numbers of at most one half" (line 2072).
    Rule: literal correctness. The statements contradict each other. The rotation time-step series
    at $N = 128$, $\dt = 2\pi/1600$, has $\Co = 0.707 \cdot 2\pi/1600 \cdot 128 \approx 0.36$,
    so "at most 0.3 in all runs" is false.
    Correction: one bound in all four places, e.g., "of at most $0.5$ in all runs" (line 236), and
    Table 2 "time step: $\Co \le 0.3$, rotation: $\Co \le 0.36$, droplets: \cref{sec:coupling}".

### Mathematical model and overview

13. **Lines 323-324 (caption of Figure 1).** "... are not equidistant: $\ls$ is not required to be
    a signed distance."
    Rule: colon that stages a reveal.
    Correction: "... are not equidistant, because $\ls$ is not required to be a signed distance."

14. **Line 363.** "$\kappa$ is twice the local mean curvature of $\Interface(t)$, positive for a
    droplet: $\kappa = 2/R$ for a sphere ..."
    Rule: colon that joins two clauses (minor).
    Correction: "..., positive for a droplet, e.g., $\kappa = 2/R$ for a sphere ..."

15. **Lines 386-388.** "We do not discretize the divergence in \cref{eq:normalcurvature}:
    \cref{sec:curvature} evaluates it in closed form ..."
    Rule: colon that joins two clauses.
    Correction: "\Cref{sec:curvature} evaluates the divergence in \cref{eq:normalcurvature} in
    closed form for the quadratic polynomial of each cell, without a discrete divergence operator."

16. **Lines 392-394.** "Only the zero level set of $\ls$ enters the model: $\chi$, $\nSigma$ and
    $\kappa$ do not change if $\ls$ is multiplied by a smooth positive function."
    Rule: colon that joins two clauses.
    Correction: "Only the zero level set of $\ls$ enters the model, because $\chi$, $\nSigma$ and
    $\kappa$ do not change if $\ls$ is multiplied by a smooth positive function."

17. **Lines 420-421.** "The semi-Lagrangian update ... approximates $\xd$, and the value of $\ls^n$
    at $\xd$ by a quadratic polynomial $\Pc^n$,"
    Rule: literal correctness (the sentence reads as "approximates $\xd$ by a polynomial").
    Correction: "The semi-Lagrangian update ... approximates the departure point $\xd$, and it
    approximates the value of $\ls^n$ at $\xd$ by a quadratic polynomial $\Pc^n$,"

18. **Lines 417, 435, 440, 447, 725 (\paragraph headings).** "What we have", "What does not
    work", "How we solve it", "What else is needed", and again "What does not work" in Section 5.
    Rule: label paragraph openers. The four step names of the didactics rule are the plan of the
    explanation, not headings for the reader. (Optional. Run-in headings are not label-and-colon
    openers in the strict sense.)
    Correction: content headings, e.g., "The semi-Lagrangian update", "Cells at the domain
    boundary", "Boundary values as unknowns", "Volume fraction, curvature and adapted meshes", and
    in Section 5 "The fit of a wall cell".

19. **Line 438.** "... and the extrapolation to a departure point outside of these data
    amplifies." Also line 945 "the least-squares fit of the wall cell amplifies" and line 946
    "amplify at the outflow wall".
    Rule: precise names ("amplifies what?").
    Correction: "... amplifies the error" (line 438), "the least-squares fit of the wall cell has a
    growth factor above one" (line 945), "but have a growth factor above one at the outflow wall"
    (line 946).

### Transport and walls

20. **Lines 617-618.** "... is exact for a linear velocity in every cell, also at a wall, which the
    Gauss gradient of the reconstructed velocity is not."
    Rules: a term of the code without a definition ("Gauss gradient" is the OpenFOAM name), and a
    negative ending.
    Correction: "... is exact for a linear velocity in every cell, also at a wall. The Gauss
    gradient, $|\Cell{c}|^{-1}\sum_{f\in F_c}\Sf\otimes\v_f$ with linearly interpolated face values
    $\v_f$, is exact for a linear velocity only in the interior of the mesh."

21. **Lines 654-655.** "We compute the unit-cube operator $\mathbf{A}$ once: the fit of a cell is
    one product ..."
    Rule: colon that joins two clauses.
    Correction: "We compute the unit-cube operator $\mathbf{A}$ once, so that the fit of a cell is
    one product of a fixed matrix with $26$ differences, ..."

22. **Lines 659-661.** "... and the minimizer is unique: $\Pc^n = \ls^n$ in every cell ..."
    Rule: colon that joins two clauses.
    Correction: "A quadratic polynomial $\ls^n$ makes every term of \cref{eq:lsq} zero. Because the
    minimizer is unique, $\Pc^n = \ls^n$ in every cell with a complete stencil, ..."

23. **Lines 670-671.** "... it multiplies the Fourier mode
    $\exp(\mathrm{i}\,\boldsymbol{\theta}\cdot\boldsymbol{\xi})$ by ..."
    Rule: every symbol is defined at first use. $\boldsymbol{\theta}$ and $\mathrm{i}$ are not
    defined, and "it" refers to "the update" two clauses back.
    Correction: "..., the update multiplies the Fourier mode
    $\exp(\mathrm{i}\,\boldsymbol{\theta}\cdot\boldsymbol{\xi})$, with the imaginary unit
    $\mathrm{i}$ and the wave-number vector $\boldsymbol{\theta}\in[-\pi,\pi]^3$, by ..."

24. **Line 679.** "We evaluated \cref{eq:symbol} numerically, ... and $0.95$, which is not a proof
    of stability."
    Rule: vague referent ("which" refers to the whole clause).
    Correction: "... and $0.95$. This numerical evaluation does not prove stability."

25. **Lines 682-683.** "... a wide safety cap, ..., which is not expected to act for smooth fields
    and whose activity is not counted in this work."
    Rule: active "we" for decisions and analysis.
    Correction: "... a wide safety cap, .... We expect that the cap does not act for smooth fields,
    and we did not count its activity in this work."

26. **Lines 721-723.** "\Cref{sec:transport} closed with a condition: every boundary cell needs
    data on both sides of its departure point. The fit of a cell at a wall violates it, ..."
    Rules: colon that stages a reveal, present tense for the method, vague "it".
    Correction: "\Cref{sec:properties} ends with the condition that every boundary cell needs data
    on both sides of its departure point. The fit of a cell at a wall violates this condition, and
    this section replaces the fit there." (B.5 shortens this further.)

27. **Lines 734-736.** "The data determine only the sum $g_w + \tfrac{h}{2}H_{ww}$: the problem
    \labelcref{eq:lsq} is rank-deficient, ..."
    Rule: colon that joins two clauses.
    Correction: "Because the data determine only the sum $g_w + \tfrac{h}{2}H_{ww}$, the problem
    \labelcref{eq:lsq} is rank-deficient, and the fit falls back to a linear one."

28. **Lines 737-740.** "(the \emph{standard boundary data}): a prescribed value on the faces
    through which the flow enters, ..., or, if the test prescribes none, the zero-gradient value on
    every boundary face, ..."
    Rule: precise names. The definition does not say what the outflow faces carry. Line 1714 then
    uses "wall cells whose outflow faces are dropped", which the text never defines.
    Correction: "... the fit takes this datum from the boundary condition, the so-called
    \emph{standard boundary data}. These are the prescribed value on the faces through which the
    flow enters and no datum on the faces through which it leaves, as in the rotation test of
    \cref{sec:verification}, or the zero-gradient value on every boundary face if the test
    prescribes no value, as in the deformation flow."

29. **Lines 924-925.** "... and its departure point must not pass the wall node: the
    implementation is limited to a wall-normal Courant number of $\tfrac12$ at an inflow wall."
    Rules: colon that joins two clauses, passive for a decision.
    Correction: "... and its departure point must not pass the wall node. We therefore limit the
    wall-normal Courant number at an inflow wall to $\tfrac12$."

30. **Lines 936, 1380, 1714, 1812, 1852 (configuration file names in the prose).**
    "(configuration \url{shearKeptInflow3D.yaml})", "\url{amrTranslatingGuard5N104.yaml}",
    "\url{quadSphereRotationWallSource3D.yaml}", "\url{paperShear3D.yaml}",
    "\url{paperCurvatureSphere3D.yaml}".
    Rules: do not mix theory with details of use (file names belong to the reproduction section).
    A file name is code and takes `\texttt{}`, not `\url{}`.
    Correction: remove the five parentheses. Add one sentence to the data availability statement:
    "The configuration files of the comparison runs quoted in the text are in
    \texttt{config/slAmr/} of the repository and are named in the comment of each table source."
    (Saves about 2.5 lines, counted in B.)

31. **Lines 944-945.** "As in \cref{sec:properties}, the evaluation is numerical, for finite
    domains and finitely many directions and Courant numbers, and not a proof."
    Rule: negative appendage ("X, and not Y").
    Correction: "As in \cref{sec:properties}, the evaluation is numerical, for finite domains and
    finitely many directions and Courant numbers, and it does not prove stability."

32. **Line 948.** "At the very small Courant number of a time step limited by the capillary
    constraint, ..."
    Rule: no intensifiers, give the number.
    Correction: "At the Courant number $\Co = 0.0164$ of a time step that the capillary constraint
    limits, ..."

### Volume fraction and curvature

33. **Lines 1204-1205.** "The value $\kappa_c := \kappa_c(\mathbf{0})$ is the curvature of the
    level set of $\Pc$ through $\xc$, not of the interface (\cref{fig:curvature})."
    Rule: negative parallelism ("X, not Y").
    Correction: "The value $\kappa_c := \kappa_c(\mathbf{0})$ is the curvature of the level set of
    $\Pc$ through $\xc$, which differs from the interface unless $\ls_c = 0$
    (\cref{fig:curvature})."

34. **Lines 1218-1220.** "The face curvature is therefore the interpolate of a cell field, which the
    pressure equation sees only through its variation from cell to cell."
    Rules: literal correctness ("interpolate" as a noun, "sees" for an equation), precise names.
    Correction: "The face curvature is therefore the linear interpolation of a cell field." The
    second clause has no measurement behind it. Delete it, or state the discrete term that it
    means. (B.9 replaces the whole paragraph.)

35. **Lines 1293-1294.** "The relations above are classical differential geometry. This work
    evaluates them with $\gfit$ and $\Hfit$ of the fit that transports $\ls$, and no finite-volume
    operator differentiates it."
    Rules: aphorism-like closing paragraph, vague "it" ($\ls$ or the fit). The statement repeats
    line 387 and the main idea.
    Correction: delete the paragraph (B.11).

### Dynamic adaptive mesh refinement

36. **Lines 1308-1311.** "This section answers the question that the adapted mesh raises for the
    method of ...: which cells must be at the finest level, and what happens to ..."
    Rule: colon that stages the question (minor).
    Correction: see B.12, which replaces the paragraph.

37. **Lines 1330-1332.** "We run Scotch with one thread, because with several threads it returns a
    different partition in every call, and a partition that depends on the run makes two runs
    differ."
    Rule: no aphorism or tautology ("a partition that depends on the run makes two runs differ").
    Correction: "We run Scotch with one thread, because with several threads it returns a different
    partition in every call, and two runs with the same input then give different results."

38. **Lines 1341, 1350 (symbol before its definition).** "The face force
    $\sigma\kappa_f\,(\nabla\alpha)_f\cdot\Sf$ of \cref{sec:coupling}", "The face curvature
    $\kappa_f$ ..."
    Rule: symbols are defined at first use. $\kappa_f$ and $(\nabla\alpha)_f$ are defined only at
    \cref{eq:face-force}, line 1512. ($\kappa_f$ also appears in \cref{eq:Epsi}.)
    Correction: define them here: "The face force $\sigma\kappa_f\,(\nabla\alpha)_f\cdot\Sf$, with
    the face curvature $\kappa_f$ and the face-normal gradient $(\nabla\alpha)_f\cdot\Sf$ of the
    volume fraction (\cref{eq:face-force}), is not zero ..."

39. **Lines 1358-1359 against lines 1374-1375 (contradiction).** "The stencils fix $g = 1$." and
    "The guard is the one count that the stencils do not fix: the transport carries ..."
    Rules: literal correctness, and a colon that joins two clauses.
    Correction: "The stencils require $g \ge 1$." (line 1359), and at line 1374: "All runs use the
    guard $g = 5$, one value for every case. The stencils do not fix this value, because the
    transport carries a disturbance from the edge of the band inward, and a cell that is refined
    during the run receives the value that the transfer below gives it." (B.15 shortens it.)

40. **Lines 1389-1390.** "The zone costs nothing while the band is away from all walls, and it
    refines the whole zone as soon as the band reaches one wall."
    Rule: literal correctness ("costs nothing" is colloquial, "it" refers to the zone that refines
    itself).
    Correction: "The zone adds no cells while the band is away from all walls. When the band reaches
    one wall, the whole zone is refined."

41. **Line 1410.** "A stencil position of the own lattice of $\Cell{c}$ ..."
    Rule: literal correctness.
    Correction: "A position of the lattice of $\Cell{c}$ ..."

42. **Lines 1419-1420.** "If $\ls$ is a quadratic polynomial, every datum of the fit is exact: the
    mean of a quadratic over the children is given by ..."
    Rule: colon that joins two clauses.
    Correction: "If $\ls$ is a quadratic polynomial, every datum of the fit is exact, because
    \cref{eq:restricted-row} gives the mean of a quadratic over the children and the polynomial of
    the coarse cell is the quadratic itself."

43. **Lines 1425-1427.** "This is why the band of \cref{sec:band} keeps the level edges outside of
    the cells whose fit enters the curvature, and the accuracy of the fit at the edge is not relied
    on for the force."
    Rules: vague "This", passive for a decision.
    Correction: "For this reason, the band of \cref{sec:band} keeps the level edges outside of the
    cells whose fit enters the curvature, and the force does not depend on the accuracy of the fit
    at the edge."

44. **Line 1447.** "... the levels of the velocity that the BDF2 scheme needs, ..."
    Rule: acronyms spelled out at first use. BDF2 is spelled out only at line 1507.
    Correction: "... the old time levels of the velocity that the second-order backward
    differentiation formula (BDF2) of \cref{sec:coupling} needs, ..." and use "BDF2" alone at line
    1507.

45. **Lines 1455-1456.** "The pressure is mapped by the mesh with first order, ..."
    Rule: active voice, name the agent.
    Correction: "blastAMR maps the pressure with first order, ..."

46. **Lines 1457-1459.** "... so that the volume fraction and the density are $0$ or $1$ and a
    phase value in those cells, and their mapping is exact."
    Rule: literal correctness (the clause does not parse).
    Correction: "The band keeps every cell that changes its level outside of the layers that the
    interface reads. In those cells, the volume fraction is $0$ or $1$ and the density is the
    density of one phase, so that their mapping is exact."

### Coupling

47. **Line 1505.** "... the pressure-velocity coupling of the PIMPLE algorithm of \OF{}, ..."
    Rule: acronyms spelled out at first use.
    Correction: "... the PIMPLE algorithm of \OF{}, a combination of the pressure-implicit
    with splitting of operators (PISO) and the semi-implicit method for pressure-linked equations
    (SIMPLE), which combines outer iterations ..."

48. **Lines 1526-1531.** "Third, the velocity of the departure point: in the first outer
    iteration, the transport uses ..."
    Rule: label-and-colon opener inside the paragraph.
    Correction: "Third, in the first outer iteration, the departure point uses the cell velocity
    $\v_c$ reconstructed from the face fluxes ..."

49. **Line 1530.** "$\v^{n+1,*} = \v^n + (\dt^n/\dt^{n-1})(\v^n - \v^{n-1})$"
    Rule: every symbol defined at first use. $\dt^n$ and $\dt^{n-1}$ are not defined (line 433
    defines $\dt$ without a time index).
    Correction: add "where $\dt^n := \tnn - \tn$ and $\dt^{n-1} := \tn - t^{n-1}$."

50. **Lines 1533-1535.** "... the face density is computed from the new interface, and an auxiliary
    equation for the density, ..., is solved with the same mass flux, ..."
    Rule: active "we" for what this work adds (this part is an addition, not a procedure of the
    code).
    Correction: "... we compute the face density from the new interface and solve an auxiliary
    equation for the density, $\partial_t\rho + \nabla\cdot(\rho_f\,\v_f) = 0$, with the same mass
    flux, ..."

### Verification

51. **Lines 1653-1654, Table 3 (line 1685), Table 7 (line 1898).** "... and we report no maximum
    norm." Table 3 has a column $E_{\phi}^{\max}(C)$ and Table 7 a column $e_{\ls}^{\max}$.
    Rules: literal correctness (the text contradicts the tables), no maximum norm (author's rule),
    every symbol defined ($e_{\ls}^{\max}$ is not defined). The "so that" also ties the maximum
    norm to the signed distance, which is a different reason.
    Correction: remove the two columns in the table generator. Text: "The level-set function is not
    a signed distance, so that the deviation of $\|\gradls\|$ from one is not an error. We report
    no maximum norm."

52. **Lines 1660-1662.** "This test isolates the exactness of the transport step with the wall
    treatment: for a constant velocity the departure point is exact, ..."
    Rule: colon that joins two clauses.
    Correction: "This test isolates the exactness of the transport step with the wall treatment,
    because for a constant velocity the departure point is exact, and the fit and the wall
    interpolant reproduce a quadratic $\ls$ (\cref{sec:properties,sec:walls})."

53. **Lines 1678-1680 (caption of Table 3).** "errors of $\ls$ ... over all cells $C$ and over the
    wall cells $\mathcal{W}$ at $T = 1.6$"
    Rule: literal correctness. The table has no column for $\mathcal{W}$.
    Correction: add the columns $E_{\ls}^{L_1}(\mathcal{W})$ and $E_{\ls}^{L_2}(\mathcal{W})$ to the
    table, or drop "and over the wall cells $\mathcal{W}$" (see also B.18, which removes the table).

54. **Lines 1703-1706.** "... so that only the truncation error of the departure point remains,
    $\mathcal{O}(\dt^3)$ per step: we expect an error $\Epsi$ of second order in $\dt$, ..."
    Rule: colon that joins two clauses.
    Correction: "... so that only the truncation error of the departure point remains, which is
    $\mathcal{O}(\dt^3)$ per step. We therefore expect an error $\Epsi$ of second order in $\dt$,
    in the interface cells and in the wall cells."

55. **Lines 1712-1715.** "..., and the wall cells carry the largest error: by the log of the run
    (configuration ...), $32{,}256$ of the $33{,}280$ wall cells whose outflow faces are dropped
    fall back to a linear fit (\cref{sec:walls})."
    Rules: colon that joins two clauses, undefined term ("outflow faces are dropped", see A.28),
    file name in prose (A.30), numbers in a paragraph.
    Correction: "..., and the wall cells carry the largest error. In this run, $97\,\%$ of the wall
    cells have no datum on their outflow faces, and their fit falls back to a linear one
    (\cref{sec:walls})."

56. **Lines 1717-1719.** "... this is the departure-point error of the top table, which depends on
    $\dt$ only: the test confirms the wall treatment on three meshes and gives no order in $h$."
    Rules: colon that joins two clauses, vague "this".
    Correction: "Because the fit is exact for this $\ls$, the error of the joint refinement is the
    departure-point error of the top table, which depends on $\dt$ only. The test therefore confirms
    the wall treatment on three meshes and gives no order in $h$."

57. **Line 1787.** "The exact solution of these tests is known at every time, not only at $T$,
    where it is the initial $\ls$."
    Rule: negative parallelism ("not only").
    Correction: "The exact solution of these tests is known at every time $t \in [0, T]$, and at
    $T$ it equals the initial $\ls$."

58. **Lines 1805-1813.** "... with observed orders of $2.3$, $2.1$ and $2.0$ ... orders of $2.7$ to
    $2.8$ ... $48$ times ... orders of $2.9$ to $3.2$ ... $2.8\times10^{-2}$ ... $2.1\times10^{-1}$
    ..." and line 1807 "At $T$, the observed orders of $2.7$ to $2.8$ exceed the second order: the
    reversal cancels ..."
    Rules: numbers belong in tables, at most one or two numbers per paragraph (corrections log,
    2026-11-23). Colon that joins two clauses.
    Correction: see B.19. The orders are in \cref{tab:kinematic-ladders}. "At $T$, the observed
    orders exceed two, because the reversal cancels most of the error of $T/2$."

59. **Line 1813.** "... and with the kept values of \cref{sec:walls} it equals the error with the
    exact values for $N \ge 64$."
    Rule: precise referent ("it" is the shape error, three clauses back).
    Correction: "... and with the kept values of \cref{sec:walls}, the shape error equals the error
    with the exact values for $N \ge 64$."

60. **Lines 1823-1826 (caption of Table 5).** "The rung $N = 256$ of the shear flow is a run with
    the class of the wall treatment that applies to prescribed inflow values only: on
    $N \in (32, 64, 128)$ the two classes give equal errors ..."
    Rules: a term of the code ("class"), colon that joins two clauses.
    Correction: "At $N = 256$, the shear flow uses the implementation of the wall treatment for
    prescribed inflow values only. On $N \in (32, 64, 128)$, both implementations give equal errors
    in every printed and stored digit."

61. **Lines 1834-1835.** "This test isolates the evaluation of \cref{sec:geometry}: $\ls$ is exact
    and is not advected."
    Rule: colon that joins two clauses.
    Correction: "This test isolates the evaluation of \cref{sec:geometry}, because $\ls$ is set
    exactly and is not advected."

62. **Lines 1950-1953 (Table 8).** The ratio column shows `$nan$` in three rows, and the empty cell
    is `--` here and `---` in Tables 3 and 4.
    Rule: tables must be correct and consistent (not a prose rule, but a reader sees it).
    Correction: in the generator, write `---` for a missing reference value and for its ratio.
    The uniform run at $N_f = 256$ has no value at $T/2$, so the three ratios at $T/2$ are `---`.

63. **Lines 1894-1910 (Table 7) against lines 1868-1881 and the caption.** The table has rows
    "unit-cube fit" and "wall treatment", one-level rows, and columns "quadratic $\ls$" and "signed
    distance". The text and the caption describe only the quadratic sphere with two levels, with
    and without coarsening.
    Rule: literal correctness (the caption states what is shown).
    Correction: regenerate the table with the v3 generator so that it holds the rows that the
    caption names, or extend the caption and the text to the arms in the table. (B.22 counts the
    saving of the first option.)

64. **Lines 1980-1995 (droplet error measures).** $E_R$, $\|\v\|_{L_2}$, $E_{\Delta p}$, $T_2$ and
    $\lambda$ are defined in running text.
    Rule: every error measure is a numbered equation before the results (SKILL, Verification).
    Correction: one `align` with two lines, $E_R$ and $\|\v\|_{L_2}$ in the first,
    $E_{\Delta p}$ and $\omega^2$ in the second, each with a label. (This costs about two lines.
    B.20 saves them elsewhere in the same subsection.)

65. **Lines 1998-1999.** "The two-phase solver of our earlier work transported a signed distance
    ..."
    Rule: every claim on earlier work carries a citation.
    Correction: "The two-phase solver of the first version of this method \citep{...} transported
    a signed distance ..." with a citation of the earlier pre-print or of the repository tag
    `sl-amr-preprint-v1`. (Do not write "version of this manuscript", see the rule of 2026-11-30.)

66. **Lines 2001-2002.** "\Cref{tab:droplet-decision} compares it at $N_f = 80$ with ..."
    Rule: precise referent.
    Correction: "\Cref{tab:droplet-decision} compares the parallel-surface correction at $N_f = 80$
    with ..."

### Conclusions and back matter

67. **Lines 2050-2052.** "..., which makes such a function an alternative to the signed distance:
    for a sphere and an ellipsoid, its curvature is recovered ..."
    Rule: colon that stages a reveal.
    Correction: "..., and such a function is therefore an alternative to the signed distance. For a
    sphere and an ellipsoid, its curvature has a relative error below $10^{-7}$ on every tested
    mesh, whereas the curvature of the signed distance converges with second order."
    Note: the comment block at line 1577 gives "1e-11" as the source of the static curvature, and
    the static table is empty. The conclusions must quote the table value.

68. **Lines 2066-2068 (contradiction).** "... and the wall treatment requires prescribed values of
    the level-set function where the flow enters the domain: in the shear flow we prescribe the
    exact values, ..."
    Rules: colon that joins two clauses. Literal correctness: Section 5 (lines 927-937), Section
    9.3 (line 1813) and the translating droplet (lines 1973-1974) use kept values without a
    prescribed value, and the kept values give the error of the exact values for $N \ge 64$.
    Correction: "The unit-cube operator and the wall treatment require cubic cells. Where the flow
    enters without a prescribed value of the level-set function, the wall treatment keeps the
    boundary values, and the interface must start several cells away from that boundary."

69. **Lines 2068-2072.** "The quadratic level-set function is not uniformly more accurate than the
    signed distance: it gives the smaller shape error in the shear flow and the larger one in the
    deformation flow, ..."
    Rules: colon that joins two clauses. Bound every claim with its evidence: the verification
    section does not show a signed-distance arm for the shear and the deformation flow (only the
    old Table 7 has one, for the translation).
    Correction: "The quadratic level-set function is not uniformly more accurate than the signed
    distance. It gives the smaller shape error in the shear flow and the larger one in the
    deformation flow (\cref{tab:kinematic-ladders}), ..." and make sure that the regenerated table
    contains the signed-distance arm. If it does not, delete the sentence.

70. **Line 2072 (contradiction).** "..., the droplet runs use the per-cell fit without the data of
    the level edge, ..."
    Rule: literal correctness. Table 2, which holds for "every test of this section", says "own
    matrix at a level edge, \cref{eq:restricted-row}".
    Correction: state one configuration in both places. If the droplets use a different fit, add a
    row to Table 2 ("droplets: per-cell fit without the restricted data") and keep the sentence.

71. **Line 2072.** "..., because the coarse cells outside the band carry a coarser approximation of
    the level-set function that the strain brings to the interface."
    Rule: bound every claim. The mechanism is not measured in the paper.
    Correction: "..., and we attribute the increase to the coarser approximation of the level-set
    function in the coarse cells outside the band, which the strain brings to the interface."

72. **Lines 2046-2072 (numbers in the conclusions).** The conclusions quote $10^{-7}$, $0.1\,\%$,
    $23$ to $41\,\%$, $6\times10^{-6}$, $1.77$, $2.6\times10^{-4}$, $0.0164$ and "one half".
    Rule: conclusions carry no new numbers beyond the key ones. $6\times10^{-6}$ (load balancing) is
    in no table and in no sentence of the results.
    Correction: keep $0.1\,\%$, $23$ to $41\,\%$ and $1.77$, drop the others (B.23 gives the text).

73. **Lines 2084-2089 (data availability).** The statement names the repository without a tag or
    a commit and without an archive with a DOI.
    Rule: data availability with code archive (DOI) and repository with tag or commit.
    Correction: "... in a publicly available git repository \citep{leia_repo} (tag
    \texttt{sl-amr-preprint-v3}) ..." and, at submission, a TUdatalib archive with its DOI.

### Notation

74. **Symbols used for two or more quantities** (notation rule: do not reuse a symbol).
    - $\ell$: the Lagrange basis $\ell_{-1/2}, \ell_0, \ell_1$ (line 891), the vertex values
      $\ell_1, \dots, \ell_4$ of a tetrahedron (line 1028 and Figure 4), the mesh level $\ell$ (line
      1321), and the length $\ell = \SI{0.01}{m}$ (line 1542). Correction: vertex values
      $\varphi_1, \dots, \varphi_4$ (the source comment at line 1000 already uses them), Lagrange
      basis $\beta_i$, keep $\ell$ for the level, and write the time step as
      $\dt = c_t\,(h/h_{\mathrm{ref}})^{3/2}$ with $h_{\mathrm{ref}} = \SI{0.01}{m}$.
    - $c$: the cell index and the coefficient $c = \SI{0.010861}{s}$ (line 1542). Correction:
      $c_t$ as above.
    - $t$: the time and the travel $t := \lceil k\,\Co_{\max}\rceil$ (line 1360). Correction: travel
      $n_t$.
    - $g$: the guard $g$ (line 1357), the gravity $\g$, the fit gradient $\gfit$ and its wall-normal
      component $g_w$. Correction: guard $n_g$, so that \cref{eq:band} reads
      $n_b = 3 + 1 + n_g + n_t$.
    - $k$: the stencil index $k$, the number of steps between two mesh updates $k$ (line 1328) and
      the principal curvatures $k_i$ (line 1226). Correction: $n_k$ for the update interval.
    - $T$: the end time and the tetrahedron $T$ with $\lambda_T$, $|T|$ (lines 1025-1048).
      Correction: $\mathcal{T}$ for the tetrahedron.
    - $\lambda$: the fraction $\lambda_T$ of a tetrahedron and the damping rate $\lambda$ (line
      1993). Correction: damping rate $\zeta$.
    - $\omega$: the angular velocity $\boldsymbol{\omega}$ (line 1701) and the Lamb frequency
      $\omega$ (line 1993). Correction: $\omega_2$ for the frequency of the mode $n = 2$.
    - $P$: the total pressure $P$ (line 355) and the polynomial $\Pc$, $P_q$. Minor. The total
      pressure is used once and can be written in words.

75. **Hyphenation of a compound modifier (11 places).** "surface tension force" (lines 123, 154,
    184, 227, 402, 406, 1215, 1314, 1340, 1510, 2057).
    Rule: hyphenate compound modifiers. The corrections log uses "the surface-tension force".
    Correction: "surface-tension force" everywhere. Keep "surface tension coefficient" as in the
    notation file, or hyphenate it too, but use one form.

---

## Task B: cuts of about two pages

Basis of the estimate: a page of body text in `_build/ms.pdf` has 44 to 47 lines, and one source
line of prose is close to one PDF line (about 95 characters). Two pages are about 92 lines. A
caption line in `\footnotesize` is about 1.2 source lines. The list below gives about 90 lines
without B.22, and about 95 with it. Every cut keeps the results and the definitions that later
sections use.

1. **Lines 113-134, abstract (320 words). Saving about 6 lines.** Replacement (232 words):

   > The level-set method describes the interface of a two-phase flow as the zero level set of a
   > function $\ls$. The transport distorts the gradient of $\ls$, and a reinitialization that
   > restores a signed distance adds a differential equation with its own parameters. We propose a
   > semi-Lagrangian transport for the unstructured finite volume method that evaluates, at the
   > departure point of each cell center, a quadratic polynomial fitted by weighted least squares
   > to the $26$ point neighbors of the cell. On cubic cells, the fit is one fixed matrix. The same
   > polynomial provides the curvature, so that a quadratic level-set function can replace the
   > signed distance, and we solve no reinitialization equation. At the domain boundary, we
   > transport the values of $\ls$ on the boundary faces, edges and corners as additional unknowns.
   > On adapted meshes, the band of the finest cells follows from the stencils of the
   > surface-tension force, and the fit at a change of the cell size and the transfer to new cells
   > are exact for a quadratic $\ls$. The translation of a quadratic $\ls$ through an outflow
   > boundary is exact to the precision of the written fields, and the shape error in a shear flow
   > through the boundary converges with second order. In a deformation flow, coarsening increases
   > the error at the end of the reversed flow by up to a factor of $1.77$. Coupled with the
   > two-phase Navier--Stokes equations in \OF{}, a stationary and an oscillating droplet on
   > adapted meshes reproduce the errors of the uniform mesh within $0.1\,\%$ with $23$ to
   > $41\,\%$ of its cells. The implementation is available at
   > \url{https://github.com/leia-openfoam/leia}.

2. **Lines 211-233, contributions (i) to (vi). Saving about 4 lines.** Merge (i) with (iv) and (ii)
   with (iii). Item (i) and item (iv) both state the exactness and the absence of a
   reinitialization, which the main statement and the abstract also state. Replacement:

   > \item[(i)] On a mesh of cubes, the least-squares fit is one fixed $9\times 26$ matrix for all
   >   interior cells, the \emph{unit-cube operator}. The fit reproduces a quadratic $\ls$, so that
   >   the translation of a quadratic level-set function is exact up to the precision of the written
   >   fields, and the gradient and the Hessian of the fit provide the curvature.
   > \item[(ii)] A numerical evaluation of the Fourier symbol of the update finds no amplified mode
   >   in the interior of a lattice of cubes for Courant numbers below one. It locates the growth in
   >   the boundary cells whose departure point lies outside of their data. A wall treatment gives
   >   these cells the missing data. The values of $\ls$ on the boundary faces, edges and corners
   >   are transported as unknowns, and a wall cell interpolates between them and the cell values
   >   with a tensor-product quadratic polynomial.
   > \item[(iii)] (old item (v), unchanged)
   > \item[(iv)] (old item (vi), unchanged)

3. **Lines 238-241, scope paragraph. Saving about 3.5 lines.** Delete "Every verification case
   uses one configuration of the method, with a quadratic level-set function, and only the
   problem data change between the cases. The coupled verification covers a stationary, an
   oscillating and a translating droplet." The first sentence is repeated at lines 1589-1592, the
   second in item (vi) and in Section 9.5.

4. **Lines 404-408, end of Section 2. Saving about 3.5 lines.** Replace "We verify these three
   quantities in this work. We solve \cref{eq:continuity,eq:momentum} with the unstructured finite
   volume method in \OF{}, with the surface tension force and the pressure gradient discretized at
   the cell faces by the same face-normal gradient, i.e., in a balanced-force way
   \citep{francois2006,popinet2009} (\cref{sec:coupling})." with "\Cref{sec:coupling} couples them
   with the flow solver." Lines 1511-1517 state the balanced-force discretization with the same
   citation, and line 186 cites it in the introduction.

5. **Lines 721-723, opening of Section 5. Saving about 2 lines.** Lines 685-688 state the condition
   three lines before. Replacement: "This section replaces the fit of a cell at a wall, which
   violates the condition of \cref{sec:properties}."

6. **Lines 263-326, Figure 1 and its caption. Saving about 2.5 lines.** The caption repeats lines
   328-332 and 390-392. Replacement caption: "Two-phase flow domain $\Omega$: the phase
   $\Omega^-(t)$ (gray) with $\chi=1$ and $\ls<0$, the phase $\Omega^+(t)$ with $\chi=0$ and
   $\ls>0$, and the interface $\Interface(t)$ (solid line) with the normal $\nSigma$. The level
   sets $\ls=\text{const.}\neq 0$ (dashed lines) are not equidistant, because $\ls$ is not required
   to be a signed distance." In addition, set `scale=0.62` in line 265 (the sketch is 4.7 cm high
   now, about 4.0 cm after the change).

7. **Lines 931-937, kept inflow values in Section 5. Saving about 3.5 lines.** The result is a
   verification result, and line 1813 states it again. Replace "In the shear flow of
   \cref{sec:shear} with a zero-gradient condition ... Kept values therefore need an interface that
   starts several cells away from an inflow boundary without data." with "\Cref{sec:shear} shows
   that kept values need an interface that starts several cells away from such a boundary." In
   line 1813, add the number that moves: "..., and $2.3$ times that error at $N = 32$, where the
   sphere starts $3.2$ cells from the inflow boundary."

8. **Lines 954-963, caption of Table 1. Saving about 2 lines.** The Courant numbers are in the
   column heads, and the row labels say which faces carry data. Replacement: "Matrix symbol of one
   step at a uniform velocity with exact inflow data, between two walls (wall), four walls (edge)
   and six walls (corner): exactness for a quadratic $\ls$ and the largest growth factor minus one
   over eight flow directions and $12$ Fourier modes per periodic direction (edge and corner
   without $\Co = 0.3$). A negative entry means that every mode decays. In the first three rows,
   the cells of the second layer also read the wall-face values, which the implementation does not
   do. With the tensor interpolant, a cell whose departure point lies outside the domain receives
   the boundary datum."

9. **Lines 1215-1223, face curvature. Saving about 2 lines.** Replacement (also fixes A.34): "The
   surface-tension force needs the curvature at the faces. Every cell with a face across which the
   volume fraction changes evaluates $\kappa_c(\dvec_\Interface)$ at the foot point of its center,
   and a face interpolates linearly between its two cells. A cell in which the Newton iteration
   does not converge keeps $\kappa_c$. The alternative evaluates the fits of the two cells of a
   face at the foot point of the face center. The face values of one cell then differ by the
   variation of the curvature of its fit along its zero set."

10. **Lines 870-879, caption of Figure 3. Saving about 1.5 lines.** Replacement: "The wall
    treatment on a two-dimensional slice at a corner of the domain (walls hatched). (a) The data of
    the fit of a wall cell (gray dots, shaded) lie at two wall-normal positions $d_w$, and the
    departure point $\xd$ (open circle) lies outside of them. (b) Cell values (black dots), boundary
    values $\ls_b$ on the wall faces (squares) and on the boundary edge (diamond), and the nodes of
    the interpolant $I_c$ (dashed frame). (c) For a velocity $\v$ out of the left wall, the
    departure points $\xd$ and $\x_{d,b}$ lie inside the nodes of $I_c$. A face value on the
    bottom wall with its departure point outside the domain takes the boundary data (dashed
    arrow)."

11. **Lines 1284-1289 and 1293-1294, Figure 5 caption and the closing paragraph of Section 6.
    Saving about 3.5 lines.** The caption repeats lines 1204-1209. Replacement caption: "Curvature
    at the cell center and at the interface. The level set $\Pc = \ls_c$ through $\xc$ (dashed) has
    the curvature $\kappa_c$. The foot point $\x_\Interface$ (blue) on the zero set of $\Pc$
    (solid), at the signed offset $d_c$ from $\xc$ against $\gfit$, gives $\kappa_{\Interface,c}$."
    Delete lines 1293-1294 (A.35).

12. **Lines 1306-1316, opening of Section 7. Saving about 5 lines.** The paragraph repeats the
    overview (lines 451-455) and the main statement. Replacement: "Dynamic adaptive mesh refinement
    keeps the finest cells only near the interface. This section answers which cells must be at the
    finest level, and what happens to the fit and to $\ls$ where the cell size changes. The
    interface and every cell whose value of $\ls$ enters the curvature stay in a uniform region of
    the finest cells (\cref{sec:band}), and every operation across a change of the cell size is
    exact for a quadratic $\ls$ (\cref{sec:edge-fit,sec:transfer})."

13. **Lines 1319-1321, first sentence of "The mesh". Saving about 1.5 lines.** The introduction
    (lines 191-194) introduces blastAMR and blastFoam with their citations. Replacement: "We use
    blastAMR \citep{blastamr}."

14. **Lines 1329-1332, Scotch. Saving about 1 line.** Replacement: "... by more than $20\,\%$, with
    the graph partitioner Scotch \citep{pellegrini1996} on one thread, which gives the same
    partition in every run."

15. **Lines 1373-1381, the guard. Saving about 2 lines.** Replacement (also fixes A.39): "Every run
    updates the mesh in every step, $n_k = 1$, at $\Co_{\max} \le 0.3$, so that $n_t = 1$. All runs
    use $n_g = 5$, one value for every case, although the stencils require only $n_g \ge 1$,
    because the transport carries a disturbance from the edge of the band inward. With $n_g = 3$,
    the shape error of a droplet translating on an adapted mesh with $N_f = 104$ was $1.61$ times
    the error of the uniform mesh, and with $n_g = 5$ it was $1.004$ times, measured with an earlier
    configuration of the fit. We have no derivation of this value, and \cref{eq:band} gives
    $n_b = 10$ layers."

16. **Lines 1389-1390, wall zone. Saving about 1 line.** Replacement: "The zone adds cells only when
    the band reaches a wall, and then it is refined as a whole."

17. **Lines 1465-1468, initial adaptation. Saving about 1.5 lines.** Replacement: "Each mesh update
    advances the time index of \OF{}, and the solver resets the index afterwards, so that the BDF2
    scheme takes its first-order start-up step."

18. **Lines 1671-1694, Table 3. Saving about 9 lines.** The table has four rows, of which the
    second and the fourth repeat the first and the third digit for digit, and a maximum-norm
    column (A.51). Delete the table float. The sentence at lines 1671-1673 carries the result:
    "The error $\Epsi^{L_2}$ over all cells is below $10^{-9}$ for $N \in (32, 64)$, at the
    precision of the $12$ significant digits of the written fields, and it is equal on one and on
    four processes in every printed digit." If the wall-cell error is wanted (caption, A.53), add
    "and over the wall cells" with its value. Fallback if the table must stay: two rows (one per
    $N$, the column "processes" as "$1$ and $4$"), no maximum column, saving about 3 lines.

19. **Lines 1805-1813, shear-flow paragraph. Saving about 2 lines.** Replacement (also fixes A.58,
    A.59): "In the shear flow, the shape error converges with second order at $T/2$
    (\cref{tab:kinematic-ladders}). At $T$, the observed orders exceed two, because the reversal
    cancels most of the error of $T/2$. The value of $\ls$ where the flow enters matters. With the
    zero-gradient value read as a datum in place of \cref{eq:exact-characteristics}, the shape error
    increased seven times from $N = 64$ to $N = 128$. With the kept values of \cref{sec:walls}, the
    shape error equals the error with the exact values for $N \ge 64$, and it is $2.3$ times that
    error at $N = 32$, where the sphere starts $3.2$ cells from the inflow boundary."

20. **Lines 1961-1995, droplet setup and measures. Saving about 2 lines** (which pays for the
    numbered measures of A.64). Delete "For the stationary droplet, the exact solution is a sphere
    at rest with the pressure jump $2\sigma/R$, and for the translating droplet a sphere that moves
    with the stream." (the definitions of $E_R$ and $E_{\Delta p}$ state the references), and
    "which here measures the oscillation itself" (line 1994). Merge "Both runs end at
    $t = \SI{0.025}{s}$." into the previous sentence.

21. **Lines 2005-2041, Tables 9 and 10. Saving about 4.5 lines.** Put the body of
    `droplet_decision` as the first block of the float `tab:droplets` (`\par\smallskip` as between
    the other blocks), with one caption: "Droplets on adapted meshes, two levels, 16 processes,
    $R = \SI{1}{mm}$ in a cube of $\SI{6}{mm}$. Top: at $N_f = 80$, the signed distance with the
    parallel-surface correction against the quadratic level-set function with the curvature at the
    foot point, per cell and per face, where $E_\kappa(T)/E_\kappa(0)$ is the growth of the
    curvature error of the translating droplet. Below: the configuration of \cref{tab:method}, the
    errors on the adapted mesh with the observed order (least-squares slope over three meshes), and
    the ratio adapted / uniform with the relative number of cells (in parentheses)." Keep both
    labels on the one float.

22. **Lines 1894-1910, Table 7 (conditional). Saving about 5 lines.** The body has ten rows and
    ten columns from an earlier generator (A.63). The caption names two meshes with and without
    coarsening, i.e., four rows and the columns $\Eg(T/2)$, $\Eg(T)$, $\Ev(T)$ and cells. A
    regenerated table of that size is about five lines shorter.

23. **Lines 2046-2072, conclusions. Saving about 12 lines.** The first paragraph repeats the
    abstract, and the third paragraph is one block of 17 PDF lines. Replacement of lines 2046-2072
    (lines 2074-2077, future work, stay):

    > A single compact quadratic polynomial per cell, fitted by weighted least squares to the point
    > neighbors of the cell, transports the level-set function along the characteristics and
    > provides its gradient and Hessian. On cubic cells, the fit is one fixed matrix, and a
    > numerical evaluation of its symbol finds no amplified mode in the interior for Courant
    > numbers below one. Because the fit reproduces a quadratic level-set function, such a function
    > can replace the signed distance. Its translation is exact up to the precision of the written
    > fields, and its curvature for a sphere and an ellipsoid has a relative error below $10^{-7}$
    > on every tested mesh. Boundary values on the faces, edges and corners of the domain,
    > transported as additional unknowns, give the cells at the domain boundary data on both sides
    > of their departure points. With them, the translation through an outflow boundary stays
    > exact, and the error of a rotation along the walls is of second order in the time step.
    >
    > On adapted meshes, the band of the finest cells holds every cell that the surface-tension
    > force reads and the cells that their fits read, so that the polynomials that enter the
    > curvature are those of the uniform mesh. The fit at a change of the cell size and the
    > transfer to new cells reproduce a quadratic level-set function. Coupled with the two-phase
    > Navier--Stokes equations, the stationary and the oscillating droplet on adapted meshes
    > reproduce the errors of the uniform mesh of the finest cells within $0.1\,\%$ with $23$ to
    > $41\,\%$ of its cells, also with load balancing.
    >
    > These results hold within the following bounds. The unit-cube operator and the wall
    > treatment require cubic cells. Where the flow enters without a prescribed value of the
    > level-set function, the interface must start several cells away from that boundary. The
    > quadratic level-set function is not uniformly more accurate than the signed distance, and in
    > the deformation flow neither function reaches second-order convergence on the tested meshes.
    > In this flow, coarsening increases the error at the end of the reversed flow by up to a
    > factor of $1.77$, whereas the adapted mesh without coarsening equals the uniform mesh. We
    > measured the guard of the band and have no derivation of it. The stability statements are
    > numerical evaluations for sampled Courant numbers and flow directions, and at the Courant
    > number of the capillary time-step limit, the wall analysis leaves a small growth per step.

    The text drops the per-cell fit of the droplets (resolve A.70 first, then add it back if it
    holds) and the inflow droplet (future work names it).

24. **Lines 1588-1603, opening of Section 9. Saving about 5 lines.** Lines 1589-1595 repeat the
    scope paragraph and the caption of Table 2, and lines 1598-1601 name scripts, which belong to
    the data availability statement (it already says that the configuration files and the scripts
    are in the repository). Replacement: "Each part of the method is verified against an exact
    solution, from the simplest test to the most complex, on meshes of cubes with the edge length
    $h = 1/N$. Every test uses the configuration of \cref{tab:method}, with a quadratic level-set
    function and without reinitialization, slope limiter or clipping, and only the problem data
    change between the tests. A comparison arm changes one named setting of \cref{tab:method}.
    \Cref{sec:amr-translation,sec:amr-deformation,sec:droplets} repeat tests on adapted meshes with
    the finest cell size $h = 1/N_f$ and compare them with the exact solution and with the uniform
    mesh of the finest cells. The runs were performed with \OF{} v2606 in an Apptainer container on
    a node with two AMD EPYC 9655 processors." Add to the data availability statement: "The script
    \texttt{workflow/scripts/make\_sl\_amr\_v3\_configs.py} writes the configuration files of all
    tests from one definition of the method, each with the expected outcome before the run, and
    \texttt{make\_sl\_amr\_v3\_tables.py} generates all tables."

25. **A.30, file names in the prose. Saving about 2.5 lines** (the five parentheses).

Sum: B.1 6, B.2 4, B.3 3.5, B.4 3.5, B.5 2, B.6 2.5, B.7 3.5, B.8 2, B.9 2, B.10 1.5, B.11 3.5,
B.12 5, B.13 1.5, B.14 1, B.15 2, B.16 1, B.17 1.5, B.18 9, B.19 2, B.20 2 (spent on A.64), B.21
4.5, B.23 12, B.24 5, B.25 2.5 = about 85 lines without B.20 and B.22, about 90 lines with B.22.
Float placement adds to it: B.18 and B.21 remove two floats, so LaTeX has fewer `[tb]` gaps to
fill on the pages with tables (pages 18 to 22). Together with the 1.5 pages of the six empty
tables, the result is about 24.5 pages. Rebuild and check the page count after the cuts, because
the float placement can move a page break by several lines.

Not proposed: cutting Figures 2 to 5, Algorithms 1 and 2, Table 2 (tab:method) or the rotation
blocks of Table 4. Each carries a definition or a result that the later text uses.
