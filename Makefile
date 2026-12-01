# =============================================================================
# leia -- one-command reproduction of all results, figures and documents.
#
# Prerequisite (once per shell): source OpenFOAM and have the Python deps
# (snakemake, foamlib, vtk, numpy, matplotlib) + pdflatex on PATH:
#     source $HOME/OpenFOAM/OpenFOAM-v2606/etc/bashrc && . ./etc/leia-env.sh
#
# Targets:
#     make build      compile the leia library + solvers (Allwmake)
#     make studies    run the convergence studies (snakemake); each study's results
#                     agglomerate into ITS theme's docs/<theme>/<slug>-article/data/
#     make docs       (re)build the reveal decks + compile the articles from that data
#     make all        build + studies + docs
#     make clean      remove the (regenerable) built decks + article PDFs
#
# One data source per theme -- docs/<theme>/<slug>-article/data/{figures,tables} --
# feeds BOTH the standalone reveal deck and the Elsevier article, so slides and
# paper always reflect the newest results and each is independently shareable.
# =============================================================================
SHELL   := /bin/bash
PROFILE ?= profiles/local
# `--resources tasks=N` is a LOCAL cap on concurrent MPI ranks -- it stops a
# laptop oversubscribing its cores. On SLURM the scheduler already does that,
# and the cap would instead serialise the solves (an np=8 study would run one
# case at a time). Lift it for the cluster profiles (profiles/slurm and
# profiles/slurm-fat, the same executor with fat serial rules, 2026-10-25).
ifneq (,$(filter profiles/slurm profiles/slurm-fat,$(PROFILE)))
TASKS   ?= 10000
else
TASKS   ?= 12
endif

# Cluster sync (see CLUSTER.md). CLUSTER is an ssh alias; REMOTE_DIR is the leia
# checkout on the cluster's PARALLEL file system (/work/scratch, where sims run).
# Raw output (studies/, runs/) is git-ignored and travels by rsync; docs/**/data
# travels by git.
CLUSTER    ?= lichtenberg
REMOTE_DIR ?= /work/scratch/tm83tomy/leia
REMOTE     ?= $(CLUSTER):$(REMOTE_DIR)
SNAKE    = PATH=$$HOME/.local/bin:$$PATH snakemake --workflow-profile $(PROFILE) \
             --nolock --keep-going --resources tasks=$(TASKS) --rerun-triggers mtime
# Before every launch: refuse to re-run a FINISHED case (a result the solve rule would
# delete). `--rerun-triggers mtime` reads file times, and a touch sweep over the scratch
# filesystem once made 6 of 42 finished cases due again (STATUS.md section 9). Override,
# after preserving the study directory: LEIA_ALLOW_RERUN=1 make studies-one STUDY=...
GUARD    = PATH=$$HOME/.local/bin:$$PATH python3 workflow/scripts/guard_finished_cases.py

# Publication studies (override on the command line, e.g. make studies SL_STUDIES="uncachedConv2Dvortex").
SL_STUDIES ?= uncachedConv2Dvortex uncachedConv3Dshear uncachedConv3Ddeformation \
              uncachedConv3DshearPoly uncachedConv3DdeformationPoly
# LINEAR semi-Lagrangian method line (linearTaylor reconstruction): an
# INDEPENDENT method with its own studies, docs theme and paper
# (docs/linear-semi-lagrangian-level-set/).
SL_LINEAR_STUDIES ?= linearConv2Dvortex linearConv3Dshear linearConv3Ddeformation \
                     linearConv3DshearPoly linearConv3DdeformationPoly
# Two-phase (Navier-Stokes) studies: stationary-droplet parasitic currents, the
# standalone mean-curvature accuracy study (no flow solve), and the field-montage
# visualisation job (velocity-glyph-over-alpha + curvature across resolution).
DROPLET_STUDIES ?= stationaryDroplet2D curvatureDroplet2D dropletFields2D
VE_STUDIES ?= bulkVortex steadyVortex2D staticExtension
# Geometrically-redistanced level set (leiaLevelSetFoam with a redistancer; leiaRedistancedLevelSetFoam until 2026-09-30): static
# circle convergence + trigger ablation + advection studies (2D + 3D).
BENCH_STUDIES ?= benchVortexEulerT2 benchVortexEulerT8 benchVortexSLT2 benchVortexSLT8 benchVortexVET2 benchVortexVET8 \
                 benchVortexSLimproved benchVortexSLimprovedPerturbed benchVortexSLflux benchVortexGRLfrozen
GRL_STUDIES ?= redistanceStatic2D redistanceCircle2D vortexTriggerGRL vortexBoundsGRL bulkVortexGRL 3DshearGRL 3DdeformationGRL
# DAVOF (dual area/volume-of-fluid) static gates: config/davof/*.yaml -> studies/davof/
# (docs/davof/README.md). Sub-folder names: the loops build config/$$cfg.yaml.
DAVOF_STUDIES ?= davof/sphereNormal3D davof/ellipsoidNormal3D
# SDPLS source line: the 2D reversed-vortex arm matrix (noSource/R/beta x both
# admissible linearizations), the beta-target sweep that separates a residual
# from a wrong target, and the 3D shear/deformation companions.
SDPLS_STUDIES ?= sdplsStability benchVortexEulerT2 benchVortexEulerT8 \
                 sdplsBetaSweep sdplsConv2Dvortex sdplsOrderAblation \
                 sdplsConv3Dshear sdplsConv3Ddeformation \
                 sdplsConvMoll2Dvortex sdplsConvMoll3Dshear \
                 sdplsConvMoll3Ddeformation \
                 sdplsBand2Dvortex sdplsBand3Dshear sdplsBand3Ddeformation \
                 sdplsTemporal2Dvortex sdplsNormal2Dvortex
# EVERY study whose psi transport is an FV div(phi,psi) -- i.e. solver is
# leiaLevelSetTwoPhaseFoam, or leiaLevelSetFoam (leiaRedistancedLevelSetFoam until 2026-09-30)
# without ADVECTION=semiLagrangian. These share ONE discretization
# (div(phi,psi) Gauss linearUpwind grad(psi), grad(psi) cellLimited leastSquares 1,
# nDefCorr >= 3) and must be re-run together whenever it changes, or the
# comparison tables mix discretizations -- exactly the 2D/3D SDPLS confound.
# The semi-Lagrangian studies have no div(phi,psi) term and are unaffected.
EULER_STUDIES ?= $(SDPLS_STUDIES) \
                 benchVortexGRLfrozen benchVortexVET2 benchVortexVET8 \
                 bulkVortex bulkVortexHighRes bulkVortexGRL \
                 steadyVortex2D steadyVortex2DHighRes shearVortex \
                 phaseIndicatorConvergence \
                 vortexTriggerGRL vortexBoundsGRL \
                 vortexThresholdGRL vortexUnclippedGRL vortexSDPLSGRL \
                 3DshearGRL 3DdeformationGRL

ART_SL := docs/semi-lagrangian-level-set/sl-level-set-article
ART_SLAMR := docs/sl-amr/sl-amr-article
ART_LSL := docs/linear-semi-lagrangian-level-set/lsl-level-set-article
ART_GRL := docs/geometrically-redistanced-levelset/grl-level-set-article
ART_GCLS := docs/gradient-controlled-level-set/gcls-level-set-article
ANA_AMP := docs/analysis-amplification-sl

.PHONY: all build studies studies-sl studies-sl-linear studies-droplet studies-ve studies-grl studies-davof davof-proposal davof-preprint studies-sdpls studies-euler studies-one studies-one-file gate print-sdpls-studies print-euler-studies check-discretization docs decks articles article-sl article-lsl article-sdpls article-grl article-gcls comparison sl-quadratic sl-linear curvature curvature-mode-gate pressure-workflow pressure-compatibility-gate pressure-nonorthogonal-sweep pressure-operator-pair-gate pressure-rauf-gate pressure-tolerance-gate pressure-solver-gate clean help pull-runs pull-study scheme-stencils-figure
.DEFAULT_GOAL := help

help:
	@echo "leia reproduction (source OpenFOAM first):"
	@echo "  make build     - compile the leia library + solvers"
	@echo "  make studies   - run the convergence studies -> docs/<theme>/.../data"
	@echo "  make docs      - build the reveal decks + compile the articles from data"
	@echo "  make comparison- run the 6 benchVortex studies + build the comparison deck + paper"
	@echo "                   (= snakemake -s workflow/Snakefile.comparison --workflow-profile profiles/local)"
	@echo "  make sl-quadratic - QUADRATIC SL method line end-to-end: studies + figures + deck + paper"
	@echo "                   (= snakemake -s workflow/Snakefile.sl-quadratic --workflow-profile profiles/local)"
	@echo "  make sl-linear - LINEAR SL method line end-to-end: studies + figures + deck + paper"
	@echo "                   (= snakemake -s workflow/Snakefile.sl-linear --workflow-profile profiles/local)"
	@echo "  make curvature - curvature-only convergence study (static circle, no flow) -> table + figure"
	@echo "                   (= snakemake -s workflow/Snakefile.curvature --workflow-profile profiles/local)"
	@echo "  make curvature-mode-gate - perturbed-circle m=2,3,4 transfer gate on uniform/perturbed N=32,64,128 meshes"
	@echo "  make pressure-workflow - Snakemake DAG: nonorthogonal + compatibility + operator + rAUf + pressure algebra"
	@echo "  make pressure-compatibility-gate - alias for the corresponding pressure Snakemake rule"
	@echo "  make pressure-nonorthogonal-sweep - alias for the corresponding pressure Snakemake rule"
	@echo "  make pressure-operator-pair-gate - alias for the corrected/uncorrected pressure Snakemake rule"
	@echo "  make pressure-rauf-gate - alias for the paired pressure-operator/constant-rAUf Snakemake rule"
	@echo "  make pressure-tolerance-gate - alias for the pressure-algebra Snakemake rule"
	@echo "  make pressure-solver-gate - alias for the GAMG/PCG pressure Snakemake rule"
	@echo "  make studies-davof - DAVOF static gates (config/davof/*.yaml -> studies/davof/, docs/davof data)"
	@echo "  make davof-proposal DEST=<dir> - copy the DAVOF proposal table + PLIC figures into the proposal (figures/davof)"
	@echo "  make studies-sdpls - SDPLS source line (2D arm matrix + 3D shear/deformation)"
	@echo "  make studies-euler - EVERY FV div(phi,psi) study; re-run together when the"
	@echo "                   discretization changes.  PROFILE=profiles/slurm on Lichtenberg."
	@echo "  make check-discretization - assert all FV studies ran ONE discretization"
	@echo "  make all       - build + studies + docs"
	@echo "  make clean     - remove regenerable built decks + article PDFs"

build:
	./Allwmake

studies-sl:
	@for cfg in $(SL_STUDIES); do echo ">>> $$cfg"; $(GUARD) config/$$cfg.yaml --profile $(PROFILE) && $(SNAKE) --configfile config/$$cfg.yaml; done
studies-sl-linear:
	@for cfg in $(SL_LINEAR_STUDIES); do echo ">>> $$cfg"; $(GUARD) config/$$cfg.yaml --profile $(PROFILE) && $(SNAKE) --configfile config/$$cfg.yaml; done
studies-droplet:
	@for cfg in $(DROPLET_STUDIES); do echo ">>> $$cfg"; $(GUARD) config/$$cfg.yaml --profile $(PROFILE) && $(SNAKE) --configfile config/$$cfg.yaml; done
studies-ve:
	@for cfg in $(VE_STUDIES); do echo ">>> $$cfg"; $(GUARD) config/$$cfg.yaml --profile $(PROFILE) && $(SNAKE) --configfile config/$$cfg.yaml; done
studies-grl:
	@for cfg in $(GRL_STUDIES); do echo ">>> $$cfg"; $(GUARD) config/$$cfg.yaml --profile $(PROFILE) && $(SNAKE) --configfile config/$$cfg.yaml; done
studies-davof:
	@for cfg in $(DAVOF_STUDIES); do echo ">>> $$cfg"; $(GUARD) config/$$cfg.yaml --profile $(PROFILE) && $(SNAKE) --configfile config/$$cfg.yaml; done
# SDPLS source line: the 2D reversed-vortex arm matrix (both linearizations x
# {noSource,R,beta}) plus the 3D shear/deformation companions.
# Enumerate a study group (scripts and humans: `make -s print-euler-studies`).
# Gate: every FV div(phi,psi) case ran ONE discretization. This is the check
# that would have caught the 2D-vs-3D confound. Exits non-zero on a mismatch.
check-discretization:
	@python3 workflow/scripts/check_discretization.py $(STUDY)

print-sdpls-studies:
	@echo $(SDPLS_STUDIES)
print-euler-studies:
	@echo $(EULER_STUDIES)

# Run ONE study by name: make studies-one STUDY=sdplsConv3Dshear
studies-one:
	@test -n "$(STUDY)" || { echo "usage: make studies-one STUDY=<name>"; exit 1; }
	$(GUARD) config/$(STUDY).yaml --profile $(PROFILE)
	$(SNAKE) --configfile config/$(STUDY).yaml

# Run ONE study from a config FILE (a rendered method-gate arm): the guard, then snakemake.
# SNAKE_EXTRA passes extra snakemake options (the gate's smoke run stops at aggregate).
studies-one-file:
	@test -n "$(CFG)" || { echo "usage: make studies-one-file CFG=<path to a study config>"; exit 1; }
	$(GUARD) $(CFG) --profile $(PROFILE)
	$(SNAKE) --configfile $(CFG) $(SNAKE_EXTRA)

# METHOD GATES (CLAUDE.md "Method gates"): one 2D and one 3D study for every level-set method.
#   make gate GATE=methodGate2D CANDIDATES=baseline+HL1z PROFILE=profiles/slurm
#   make gate GATE=methodGate2D SMOKE=1 CANDIDATES=baseline PROFILE=profiles/local
#   make gate GATE=methodGate2D SET="line=semiLagrangian,VELOCITY_EXTENSION=haloLimited"
# PRESERVE=1 renames the existing studies of the named candidates with a dated suffix
# first; DRYRUN=1 prints the jobs. The outer workflow runs its rules locally; the arms
# submit to SLURM through the profile. On Lichtenberg run it inside run-studies.sbatch:
#   sbatch -J leia-gate2D --export=ALL,TARGET=gate,GATE=methodGate2D,CANDIDATES=baseline run-studies.sbatch
GATE_CORES ?= $(if $(filter profiles/slurm,$(PROFILE)),16,1)
# The interpreter of snakemake itself (its shebang): it has yaml and numpy on every host; the
# first python3 on PATH does not on Lichtenberg (miniconda).
GATE_PY ?= $(or $(shell sed -n '1s/^\#!//p' $$(PATH=$$HOME/.local/bin:$$PATH command -v snakemake) 2>/dev/null),python3)
gate:
	@test -n "$(GATE)" || { echo "usage: make gate GATE=methodGate2D|methodGate3D CANDIDATES=<a+b> [SET=...] [SMOKE=1] [PRESERVE=1] [DRYRUN=1] PROFILE=..."; exit 1; }
	@$(if $(PRESERVE),$(GATE_PY) workflow/scripts/render_gate_configs.py --gate config/gates/$(GATE).yaml --candidates "$(CANDIDATES)" --set "$(SET)" $(if $(SMOKE),--smoke,) --preserve,true)
	@if [ -z "$(SMOKE)" ] && [ -z "$(DRYRUN)" ] && ls studies/$(GATE)Smoke_summary/*/summary.csv >/dev/null 2>&1; then \
	  for d in studies/$(GATE)Smoke_*; do case $$d in *Smoke_summary) ;; *) rm -rf $$d;; esac; done; \
	  echo "[gate] removed the case directories of the finished smoke of $(GATE) (its summary stays)"; fi
	PATH=$$HOME/.local/bin:$$PATH snakemake -s workflow/Snakefile.gate --cores $(GATE_CORES) --nolock --keep-going \
	  --config gate=$(GATE) candidates="$(CANDIDATES)" set="$(SET)" smoke=$(SMOKE) profile=$(PROFILE) $(if $(DRYRUN),-n,)

studies-sdpls:
	@for cfg in $(SDPLS_STUDIES); do echo ">>> $$cfg"; $(GUARD) config/$$cfg.yaml --profile $(PROFILE) && $(SNAKE) --configfile config/$$cfg.yaml; done
# EVERY study whose psi transport is a finite-volume div(phi,psi). These share
# one discretization (linearUpwind grad(psi), cell-limited grad(psi), nDefCorr
# >= 3), so they must be re-run TOGETHER whenever it changes -- otherwise rows
# from different discretizations end up in the same comparison table, which is
# exactly how the 2D/3D SDPLS confound happened. The 82 semi-Lagrangian studies
# have no div(phi,psi) term and are unaffected.
studies-euler:
	@for cfg in $(EULER_STUDIES); do echo ">>> $$cfg"; $(GUARD) config/$$cfg.yaml --profile $(PROFILE) && $(SNAKE) --configfile config/$$cfg.yaml; done
studies: studies-sl studies-sl-linear studies-droplet studies-ve studies-grl

decks:
	bash docs/build-decks.sh

article-sl:
	@command -v latexmk >/dev/null && (cd $(ART_SL) && latexmk -pdf -interaction=nonstopmode -halt-on-error *.tex) \
	  || echo "[skip] latexmk not found; install a LaTeX toolchain to build the article PDF"
# The pre-print on the semi-Lagrangian level set with a quadratic fit on cubic meshes
# (docs/sl-amr). Its tables come from workflow/scripts/make_sl_amr_tables.py
# (studies/slAmr -> $(ART_SLAMR)/data/tables); arxiv-sl-amr builds and test-compiles the
# arXiv package in $(ART_SLAMR)/_build.
.PHONY: article-sl-amr arxiv-sl-amr
article-sl-amr:
	@command -v latexmk >/dev/null && (cd $(ART_SLAMR) && latexmk -pdf -interaction=nonstopmode -halt-on-error ms.tex) \
	  || echo "[skip] latexmk not found; install a LaTeX toolchain to build the article PDF"
arxiv-sl-amr:
	bash $(ART_SLAMR)/make_arxiv_package.sh
article-sdpls:
	cd docs/sdpls-level-set/sdpls-article && latexmk -pdf sdplsLevelSet.tex

# One-command method comparison: runs the six benchVortex studies, harvests the
# figures + decision table, rebuilds the comparison deck AND compiles the paper.
# (Convenience alias for the documented snakemake entry point.)
comparison:
	PATH=$$HOME/.local/bin:$$PATH snakemake -s workflow/Snakefile.comparison \
	  --workflow-profile $(PROFILE) --nolock --keep-going --resources tasks=$(TASKS)

# One-command METHOD LINES: each runs its studies, harvests all figures/tables,
# dual-copies into article + presentation data/, rebuilds deck + paper.
sl-quadratic:
	PATH=$$HOME/.local/bin:$$PATH snakemake -s workflow/Snakefile.sl-quadratic \
	  --workflow-profile $(PROFILE) --nolock --keep-going --resources tasks=$(TASKS)
sl-linear:
	PATH=$$HOME/.local/bin:$$PATH snakemake -s workflow/Snakefile.sl-linear \
	  --workflow-profile $(PROFILE) --nolock --keep-going --resources tasks=$(TASKS)

# One-command CURVATURE convergence study (static circle, no flow): runs
# config/curvatureDroplet2D.yaml across N=32..512 and harvests the model-comparison
# table + log-log figure. See workflow/Snakefile.curvature. The study is a few seconds
# per resolution, so it is recomputed from scratch every time (removes the gitignored
# studies/curvatureDroplet2D) -- guaranteeing the result always reflects the current
# `make build` binary, without any dependence on stale snakemake mtimes.
curvature:
	rm -rf studies/curvatureDroplet2D
	PATH=$$HOME/.local/bin:$$PATH snakemake -s workflow/Snakefile.curvature \
	  --workflow-profile $(PROFILE) --nolock --keep-going --forceall --resources tasks=$(TASKS)

curvature-mode-gate:
	python3 workflow/scripts/run_curvature_mode_transfer_gate.py --fresh

pressure-workflow:
	PATH=$$HOME/.local/bin:$$PATH snakemake -s workflow/Snakefile.pressure-compatibility \
	  --workflow-profile $(PROFILE) --nolock --resources tasks=$(TASKS)

pressure-compatibility-gate:
	PATH=$$HOME/.local/bin:$$PATH snakemake -s workflow/Snakefile.pressure-compatibility pressure_compatibility_gate \
	  --workflow-profile $(PROFILE) --nolock --resources tasks=$(TASKS)

pressure-nonorthogonal-sweep:
	PATH=$$HOME/.local/bin:$$PATH snakemake -s workflow/Snakefile.pressure-compatibility nonorthogonal_sweep \
	  --workflow-profile $(PROFILE) --nolock --resources tasks=$(TASKS)

pressure-operator-pair-gate:
	PATH=$$HOME/.local/bin:$$PATH snakemake -s workflow/Snakefile.pressure-compatibility pressure_operator_pair_gate \
	  --workflow-profile $(PROFILE) --nolock --resources tasks=$(TASKS)

pressure-rauf-gate:
	PATH=$$HOME/.local/bin:$$PATH snakemake -s workflow/Snakefile.pressure-compatibility pressure_rauf_gate \
	  --workflow-profile $(PROFILE) --nolock --resources tasks=$(TASKS)

pressure-tolerance-gate:
	PATH=$$HOME/.local/bin:$$PATH snakemake -s workflow/Snakefile.pressure-compatibility pressure_tolerance_gate \
	  --workflow-profile $(PROFILE) --nolock --resources tasks=$(TASKS)

pressure-solver-gate:
	PATH=$$HOME/.local/bin:$$PATH snakemake -s workflow/Snakefile.pressure-compatibility pressure_solver_gate \
	  --workflow-profile $(PROFILE) --nolock --resources tasks=$(TASKS)

article-lsl:
	@command -v latexmk >/dev/null && (cd $(ART_LSL) && latexmk -pdf -interaction=nonstopmode -halt-on-error *.tex) \
	  || echo "[skip] latexmk not found; install a LaTeX toolchain to build the article PDF"

article-grl:
	@command -v latexmk >/dev/null && (cd $(ART_GRL) && latexmk -pdf -interaction=nonstopmode -halt-on-error *.tex) \
	  || echo "[skip] latexmk not found; install a LaTeX toolchain to build the article PDF"
# Gradient-controlled level set (docs/gradient-controlled-level-set/): the pre-print of the
# halo-limited extension and the gradient-control sources.
article-gcls:
	@command -v latexmk >/dev/null && (cd $(ART_GCLS) && latexmk -pdf -interaction=nonstopmode -halt-on-error gclsLevelSet.tex) \
	  || echo "[skip] latexmk not found; install a LaTeX toolchain to build the article PDF"
# The Fourier amplification symbol of the SL quadratic fit
# (docs/analysis-amplification-sl/): a derivation report, not a theme article, so it is
# named ms.tex and lives directly under docs/. Its numbers come from
# workflow/scripts/sl_amplification_symbol.py and sympy/boundary_lambda.py -- no case,
# no mesh, no solver.
article-amplification:
	@command -v latexmk >/dev/null && (cd $(ANA_AMP) && latexmk -pdf -interaction=nonstopmode -halt-on-error ms.tex) \
	  || echo "[skip] latexmk not found; install a LaTeX toolchain to build the article PDF"

articles: article-sl article-lsl article-grl article-gcls article-amplification

# The data stencils of the scheme names (OWN-NEIGHBOUR/SPACE+TRANSITION), drawn with TikZ.
# The source is docs/analysis-amplification-sl/figures/scheme_stencils.tex. The built PDF
# and PNG are versioned. The build folder is git-ignored.
SCHEME_FIG_DESTS = docs/semi-lagrangian-level-set/sl-level-set-article/data/figures $(ANA_AMP)/data/figures
scheme-stencils-figure: ## build the figure of the data stencils of the named schemes
	@mkdir -p $(ANA_AMP)/figures/build
	@cd $(ANA_AMP)/figures && pdflatex -interaction=nonstopmode -halt-on-error -output-directory=build scheme_stencils.tex >/dev/null \
	  && pdftocairo -png -r 200 -singlefile build/scheme_stencils.pdf build/scheme_stencils
	@for d in $(SCHEME_FIG_DESTS); do mkdir -p $$d && cp $(ANA_AMP)/figures/build/scheme_stencils.pdf $(ANA_AMP)/figures/build/scheme_stencils.png $$d/ \
	  && echo "[ok] $$d/scheme_stencils.pdf and .png" || exit 1; done

# Read a reviewed PDF back. Annotate $(ANA_AMP)/ms.pdf in any viewer that SAVES into the
# file (Edge, Firefox, Acrobat, Okular), save it next to the source as ms_reviewed.pdf, and
# run this: every comment comes back with the passage it sits on and the section it is in.
amp-reproduce: ## regenerate every number of the amplification report (sympy/numpy only, no solver)
	python3 workflow/scripts/sl_amplification_symbol.py validate-1d
	python3 workflow/scripts/sl_amplification_symbol.py sweep
	@for f in boundary_lambda boundary_bracketing boundary_options hexagonal_lattice \
	          perturbed_stencil corner_face_data degree_on_irregular_stencil \
	          multipoint_unknowns multipoint_hexagon; do \
	    echo "==== $$f"; python3 $(ANA_AMP)/sympy/$$f.py || exit 1; done
	rm -f $(ANA_AMP)/data/tables/multipoint_perturbed.csv
	python3 $(ANA_AMP)/sympy/multipoint_perturbed.py --dim 2 \
	    --csv $(ANA_AMP)/data/tables/multipoint_perturbed.csv
	python3 $(ANA_AMP)/sympy/scheme_matrix.py --smoke
	python3 $(ANA_AMP)/sympy/scheme_matrix_three_levels.py --gates --verdict
	@echo "the scheme matrix on every mesh runs on Lichtenberg: $(ANA_AMP)/sympy/scheme_matrix.sbatch"

amp-open: article-amplification ## open the amplification review copy (never overwrites it)
	@if [ -f $(ANA_AMP)/ms_reviewed.pdf ]; then \
	    n=$$(python3 workflow/scripts/read_pdf_comments.py $(ANA_AMP)/ms_reviewed.pdf --count 2>/dev/null || echo 0); \
	    echo "opening the EXISTING review copy ($$n comment(s) in it)"; \
	    echo "to start a clean round instead:  make amp-refresh"; \
	 else \
	    cp $(ANA_AMP)/ms.pdf $(ANA_AMP)/ms_reviewed.pdf; \
	    echo "created a fresh review copy"; \
	 fi
	@echo "annotate and SAVE (not 'print to PDF'):  $(ANA_AMP)/ms_reviewed.pdf"
	@echo "then run:  make review-amplification"
	@if command -v explorer.exe >/dev/null 2>&1; then \
	    explorer.exe "$$(wslpath -w $(ANA_AMP)/ms_reviewed.pdf)" 2>/dev/null || true; \
	 elif command -v xdg-open >/dev/null 2>&1; then xdg-open "$(ANA_AMP)/ms_reviewed.pdf" >/dev/null 2>&1 & \
	 else echo "open it by hand"; fi

amp-refresh: article-amplification ## start a new review round from the current build
	@n=$$(python3 workflow/scripts/read_pdf_comments.py $(ANA_AMP)/ms_reviewed.pdf --count 2>/dev/null || echo 0); \
	 cur=$$(sha256sum $(ANA_AMP)/ms_reviewed.pdf 2>/dev/null | cut -d' ' -f1); \
	 arch=$$(cat $(ANA_AMP)/review-log.md.stamp 2>/dev/null | tr -d '\n'); \
	 if [ "$$n" != "0" ] && [ "$$cur" != "$$arch" ]; then \
	    echo "REFUSED: $(ANA_AMP)/ms_reviewed.pdf holds $$n comment(s) that are NOT archived."; \
	    echo "Run 'make review-amplification' first; it appends them to"; \
	    echo "$(ANA_AMP)/review-log.md. Then this will proceed."; \
	    exit 1; \
	 fi; \
	 if [ "$$n" != "0" ]; then echo "$$n comment(s) already archived; replacing the copy"; fi; \
	 cp $(ANA_AMP)/ms.pdf $(ANA_AMP)/ms_reviewed.pdf; \
	 echo "fresh review copy: $(ANA_AMP)/ms_reviewed.pdf"

review-amplification: ## read the comments out of ms_reviewed.pdf AND archive them
	@python3 workflow/scripts/read_pdf_comments.py $(ANA_AMP)/ms_reviewed.pdf \
	    --append-log $(ANA_AMP)/review-log.md

report-gcls: ## technical report on the gradient-control campaign (docs/gradient-controlled-level-set/gcls-technical-report)
	cd docs/gradient-controlled-level-set/gcls-technical-report && latexmk -pdf -interaction=nonstopmode gclsTechnicalReport.tex

report-sl-amr: ## technical report of 2026-12-01: deformation flow, walls, dynamic mesh (docs/sl-amr/sl-amr-technical-report)
	cd docs/sl-amr/sl-amr-technical-report && latexmk -pdf -interaction=nonstopmode slAmrTechnicalReport.tex

kb: ## knowledge base site: docs/knowledge-base -> build/kb/quartz/public (Quartz v5, Node >= 22; see .quartz/build.sh)
	bash docs/knowledge-base/.quartz/build.sh

kb-serve: ## build the knowledge base and serve it on http://localhost:8080
	bash docs/knowledge-base/.quartz/build.sh --serve

kb-graph: ## check the vault and regenerate graph3d/graph.json; prints the local preview command
	python3 docs/knowledge-base/.quartz/check_kb.py docs/knowledge-base
	python3 docs/knowledge-base/.quartz/build_graph.py docs/knowledge-base
	@echo "python3 -m http.server -d docs/knowledge-base 8000   # then open http://localhost:8000/graph3d/graph.htm?local=1"


docs: decks articles

all: build studies docs

clean:
	find docs -path '*-presentation/*.html' ! -name '*.template.html' -delete
	rm -f docs/*/*-article/*.pdf docs/*/*-article/*.aux docs/*/*-article/*.log \
	      docs/*/*-article/*.bbl docs/*/*-article/*.blg docs/*/*-article/*.out
	rm -f docs/analysis-amplification-sl/*.pdf docs/analysis-amplification-sl/*.aux \
	      docs/analysis-amplification-sl/*.log docs/analysis-amplification-sl/*.out \
	      docs/analysis-amplification-sl/*.fdb_latexmk docs/analysis-amplification-sl/*.fls

# --- cluster sync (git-ignored raw output only; see CLUSTER.md) --------------
# Pull ALL study output from the cluster to inspect/visualise locally.
pull-runs:
	rsync -avz --progress $(REMOTE)/studies/ studies/
# Pull ONE study: make pull-study STUDY=bulkVortexSL
pull-study:
	@test -n "$(STUDY)" || { echo "usage: make pull-study STUDY=<name>"; exit 1; }
	rsync -avz --progress $(REMOTE)/studies/$(STUDY)/ studies/$(STUDY)/

# Copy the DAVOF proposal inputs (the compact order table and the PLIC surface
# figures of the davof theme) into the proposal's figures/davof directory:
#   make davof-proposal DEST=/mnt/c/Users/<you>/Documents/research/projects/2026-DFG-AVOF/figures/davof
# (DEST defaults to $LEIA_DAVOF_PROPOSAL_DIR).
DEST ?= $(LEIA_DAVOF_PROPOSAL_DIR)
davof-proposal:
	@test -n "$(DEST)" || { echo "usage: make davof-proposal DEST=<proposal>/figures/davof"; exit 1; }
	PATH=$$HOME/.local/bin:$$PATH python3 workflow/scripts/export_davof_proposal.py --dest "$(DEST)"

# Copy the tables and figures of the TwoPhaseFlow advection studies
# (make_davof_advection_table.py; config/davof/*Translation3D_*.yaml) flat into the
# DAVOF preprint folder, which \input{}s and \includegraphics{}es them by name:
#   make davof-preprint
DAVOF_PREPRINT_DIR ?= docs/davof/davof-article
davof-preprint:
	@n=0; for f in docs/davof/davof-article/data/tables/davof_advection_*.tex \
	               docs/davof/davof-article/data/figures/davof_advection_*.png; do \
	    [ -f "$$f" ] || continue; cp -p "$$f" "$(DAVOF_PREPRINT_DIR)/"; n=$$((n+1)); \
	    echo "[preprint] $$(basename $$f) -> $(DAVOF_PREPRINT_DIR)/"; done; \
	  [ $$n -gt 0 ] || { echo "[preprint] nothing found; run the davof advection studies first" >&2; exit 1; }
