# The deformation flow on an adapted mesh at N_f = 256 (qvAmrDeformationB64)

Investigation of 2026-12-15. Status: COMPLETE (both runs COMPLETED 18:46 and 19:15 CET; no job of this investigation is running). Sections 1 and 2 are the log of the work in time order; sections 6 to 8 are the result and the assessment.

## 1. Steps

1. Read the method definition (`workflow/scripts/make_sl_amr_v3_configs.py`, commit 932c9a10)
   and the configs `qvAmrDeformationB64`, `qvAmrDeformationNoCoarseningB64`. The two configs
   differ only in `AMR_UNREFINE` (true, false).
2. Cluster clone `/work/scratch/tm83tomy/leia-kappa`: fast-forward from 495bb737 to bdc4413c
   (`origin/feature/slls-amr`). The source of leia did not change in that range (only
   `etc/blastAMR/0001-...patch` was added), so the leia binaries of build job 58639042 stay valid.
3. Cause of the failed blastAMR build (job 58639101), MEASURED 2026-12-15:
   - The module names `gcc/11.5.0-z7mc openmpi/4.1.8-6xzv` are no longer in the default module
     tree. Lichtenberg changed the default tree from `/shared/spmodules_2026_01` to
     `/shared/spmodules_2026_02` (now `gcc/11.5.0-balh`, `openmpi/4.1.8-yhcm`). `module load`
     fails, `module purge` leaves no module, and the build uses `/usr/bin/mpicc` (broken: PMIx
     symbol error) and finds no `mpi.h`. `src/cpuLoad` includes `mpi.h`, so the build stops there.
   - The shared build (`$HOME/amrbuild.sbatch`, job 57088078, 2026-11-23) loaded the same two
     modules when they still existed, and it set `FOAM_USER_LIBBIN`/`FOAM_USER_APPBIN` AFTER
     `etc/bashrc`.
   - The failed script set only `WM_PROJECT_USER_DIR=$PWD` on the command line of `Allwmake`.
     `etc/bashrc` had already set `FOAM_USER_LIBBIN` to the account default, so the two
     libraries that compiled before the failure (`libamrLagrangian.so`, `libamrLoadPolicies.so`,
     2026-12-15 00:31) went to `$HOME/OpenFOAM/tm83tomy-v2606/platforms/linux64GccDPInt32Opt/lib`,
     the account default. leia runs do not see them (`etc/leia-env.sh` removes the account
     default from `LD_LIBRARY_PATH`). They are stray files; I did not delete them.
   - The same module failure is in EVERY job that loads these modules since the tree change:
     `run-studies.sbatch`, `build-kappa.sbatch` (job 58639042) and the `env_preamble` of
     `profiles/slurm`. Those jobs run with no module loaded. MPI still works, because
     OpenFOAM's `libPstream.so` (sys-openmpi) has an RPATH to the old OpenMPI
     (`/shared/spapps_2026_01/gcc-11.5.0/openmpi-4.1.8-mbels...`), and srun starts the ranks.
4. Fixed build: `$HOME/OpenFOAM/blastAMR-v2606-fix/build-fix.sbatch` (my script). It does
   `module use /shared/spmodules_2026_01/linux-rhel9-x86_64/Core`, loads the same two modules as
   the shared build (verified on the login node: `mpicc` and `mpi.h` from
   `spapps_2026_01/.../openmpi-4.1.8-mbels...`, the same OpenMPI as the RPATH of `libPstream`),
   sets `FOAM_USER_LIBBIN`/`APPBIN` after `etc/bashrc`, removes the stale objects of job 58639101
   in this tree only, and runs `Allwmake`. Job 58666732 (recorded in `.my_jobs`).
   RESULT (MEASURED): `Allwmake rc=0`, seven libraries and two binaries in
   `blastAMR-v2606-fix/platforms/linux64GccDPInt32Opt/{lib,bin}`, 2026-12-15 15:41-15:42;
   `platforms/.foamVersion` = v2606; `libamrCPULoad.so` resolves `libmpi.so.40` to the
   OpenMPI of `libPstream`. The source line `if (currentTimeIndex_ == time().timeIndex())` is
   line 187 of `adaptiveFvMesh.C`. The machine code of `adaptiveFvMesh::firstUpdate()` differs
   from the shared build in exactly the branch: `jge` (shared, 9c4f667) against `je` (fix).
5. Drivers (sbatch from the clone root, job name `leia-qv256`, `LEIA_BLASTAMR_DIR=$HOME/OpenFOAM/blastAMR-v2606-fix`):
   58666833 `slAmr/qvAmrDeformationB64`, 58666834 `slAmr/qvAmrDeformationNoCoarseningB64`
   (`--dependency=after:58666833+1`). Both ids are in `.my_jobs`.
   Child jobs (from the drivers' `.err`, in `.my_jobs`): B64 pre-processing 58666856, solve
   58666887 (48 ranks, node mpse0028); no-coarsening pre-processing 58666878, solve 58666951.
6. First steps, B64 (MEASURED 15:51): the initial adaptation changes the mesh three times before
   step 1 (553 729, 1 111 706, 1 104 594 cells); after that the mesh changes at most once per
   time step (140 changes in 145 steps). Wall clock: 8 s at step 1, 35 s at step 20, 308 s at
   step 145, that is 1.5 to 5 s per step (rising while the time step grows to the CFL limit).
   No-coarsening arm: 69 steps in 247 s. This is NOT the 130-180 s per step of the coupled AMR
   runs of 2026-12-13: the kinematic adapted solver runs at a normal speed on Lichtenberg with
   the fixed blastAMR. The solver logs show only PMIx `psec munge` component warnings (the
   module environment is missing, item 3); they are not errors.
7. The slow coupled runs of 2026-12-13 (MEASURED from their logs in this clone,
   `studies/slAmr/curvTranslating{LongInlet3D,ControlN136}`): these runs did NOT use AMR. Their
   `dynamicMeshDict` is `DYNAMIC_MESH = staticMesh`, and the logs have zero `Mesh changed` lines.
   They used `slReconstruction uncachedQuadraticWeightedLeastSquares` and the
   `cellCentreInverse` curvature, 96 ranks. LongInlet N = 80 (512 000 cells): 11 626 s wall for
   200 steps (58 s per step on average, 130 s per step late in the run), CPU/wall 0.85.
   For comparison, the uniform droplets of today on Lichtenberg (`qvDropTransUniN80`, 16 ranks,
   `cubicLatticeWallTensorKeptInflow`) completed 2835 steps in 2039 s (0.72 s per step).
   So the slowness is not a property of Lichtenberg and not a property of blastAMR. It goes
   with the configuration of those runs (see the assessment, H4).
8. The coarsening arm became slow (MEASURED 16:00, solver log, CPU/wall per step from the
   `ExecutionTime` lines): 1.6 to 1.8 s per step up to step 128, then 3.4 to 7.3 s (steps 133
   to 160), then 8 to 17 s (steps 161 to 205). The work per step did not change: the cell
   count stays at 1.10e6 to 1.12e6, the refinement and coarsening counts per step stay at 100
   to 300 cells, the number of cells with a per-cell fit stays at 47 200 to 47 600, and the line
   pattern of a slow step (200) equals that of a fast step (100). CPU time equals wall time
   (rank 0). Memory: MaxRSS 675 MB per rank of 3.9 GB. The control arm on another node ran at
   1.1 to 1.5 s per step at the same time, with more cells (1.3e6 to 1.7e6).
   Both jobs share 384-core nodes (8 NUMA domains of 48 cores, CPULoad about 270) with other
   jobs; Slurm gave the coarsening arm CPUs in four NUMA domains (mpse0028, CPU_IDs 236-364),
   the control arm CPUs in six (mpse0187). The launcher uses `--cpu-bind=none`.
   Action: I cancelled my solve job 58666887 at step 219 (the rule: more than about 10 s per
   step). I keep the control arm running.
   The driver 58666833 did not react to the cancelled child within 5 min; I cancelled it by id
   (its only children were 58666856, finished, and 58666887). The stopped study is preserved as
   `studies/slAmr/qvAmrDeformationB64_STOPPED_slowSteps_2026-12-15` (solver log of 219 steps).
   Load balancing does not explain the change: the mesh was redistributed every 11 to 18 steps
   (steps 47, 60, 72, ..., 129, 142, ..., 207) before and after the change, and the cell
   imbalance before redistribution stayed between 2 and 21 % in both periods. The control arm
   redistributes every 15 to 50 steps.
9. Discriminating rerun: identical driver resubmitted, job 58667833 (same config, same
   binaries, same launcher), from scratch. PREDICTION written before its first step: if the
   slowness comes from the node (shared NUMA domains, memory bandwidth of other jobs), the rerun
   on another node passes step 133 at 1.5 to 2 s per step; if it comes from the state of the
   coarsening run, the rerun slows down again near step 133 (t = 0.050).
   RESULT of the rerun (job 58667833, solve 58667875 on mpse0008, CPUs in 7 NUMA domains,
   node 375 of 384 CPUs allocated), MEASURED: the run was deterministic (cell counts equal to
   the first run at steps 20, 40, 60, 80), but it slowed down EARLIER: 0.9 to 2 s per step up
   to step 25, 4 to 8 s at steps 30 to 70, 9 to 12 s at steps 75 to 85. Same state, different
   speed history: the cause is outside the solver state.
10. Placement probe (MEASURED 16:50, `srun --jobid=<own job> --overlap -n1` with a script that
    reads `/proc/<pid>/status` and `/proc/<pid>/stat` of the 48 solver ranks):
    - coarsening rerun (mpse0008): every rank may use all 48 CPUs of the job (cgroup correct),
      but the 48 ranks ran on only 44 distinct CPUs. CPU 66 carried FOUR ranks (CPU shares over
      5 s: 28, 19, 28, 38 %), CPU 67 two (104, 55 %). The other ranks spin at 100 to 105 %
      in MPI waits. One rank at 19 % sets the pace of all 48: about 4 to 5 times slower.
    - control (mpse0187): 46 distinct CPUs, CPU 376 with three ranks (shares 41 to 90 %),
      one more pair; the control slowed less (1.1 s per step at step 140, 2.4 s at step 876).
    - Mechanism: `srun --cpu-bind=none` (profiles/slurm) leaves the placement to the Linux
      scheduler. In a cpuset of 48 CPUs spread over 4 to 7 NUMA domains of a full shared node,
      the scheduler stacks busy-polling ranks on one CPU and does not move them apart. This is
      the same class as the FE host defect of 2026-12 (memory: rank binding across two NUMA
      nodes, 20 times slower).
    Action: I cancelled 58667875 and its driver 58667833 at step 99 (study preserved as
    `qvAmrDeformationB64_STOPPED_stackedRanks_2026-12-15`). I created an UNTRACKED profile
    `profiles/slurm-bind/config.yaml` in the clone: a copy of `profiles/slurm` with ONE change,
    `--cpu-bind=verbose,cores` in place of `--cpu-bind=none`. Rank placement does not change the
    numerics (same decomposition, `loadPolicy cellCount`), so the result stays comparable; the
    cell counts per step are the check. New driver 58668636
    (`PROFILE=profiles/slurm-bind`, `TASKS=10000` because the Makefile lifts the task cap only
    for the names slurm and slurm-fat).
11. Bound run, coarsening arm (driver 58668636, pre-processing 58668654, solve 58668692 on
    mpse0042), MEASURED 17:10: `srun` prints one `cpu-bind=MASK` line per rank (48 lines); the
    probe finds 48 ranks on 48 distinct CPUs, each rank allowed exactly one CPU, every rank at
    109 to 111 % CPU. Step time 1.0 to 1.1 s per step (spikes 1.6 s) from step 20 to step 200,
    against 8 to 17 s per step without binding. Cell counts at steps 20, 40, 60, 80, 99 equal
    those of the two unbound runs exactly. The mechanism of item 10 is confirmed: the slowness
    is the rank placement of `--cpu-bind=none`, not blastAMR and not the coarsening.
12. The control arm without binding had slowed to 12.5 s per step (steps 876 to 923,
    2.5e6 cells). I cancelled its solve 58666951 and driver 58666834 at step 925 (preserved as
    `qvAmrDeformationNoCoarseningB64_STOPPED_stackedRanks_2026-12-15`) and resubmitted it with
    `profiles/slurm-bind`: driver 58668905 (pre-processing 58668945, solve 58669053).

## 2. The slowness on Lichtenberg (part of the question)

- MEASURED (items 8 to 11): with `srun --cpu-bind=none` (the launcher of `profiles/slurm`), the
  Linux scheduler stacked up to four of the 48 solver ranks on one CPU of the job's cpuset on
  the shared 384-core nodes. The rank with the smallest CPU share sets the pace of all ranks;
  the others spin in MPI waits at 100 % CPU, so `ExecutionTime` equals `ClockTime` and the log
  looks like a computation, not like a wait. The adapted run went from 1.7 s to 8-17 s per step
  without any change of the work. With `--cpu-bind=cores` the same run took 1.0-1.1 s per
  step, with the same cell counts in every compared step.
- MEASURED: the slow coupled runs of 2026-12-13 (`curvTranslating*`) ran on a STATIC mesh.
  "The AMR runs are slow" is therefore not the right description of that record.
- HYPOTHESIS H4: the 130-180 s per step of those runs (96 ranks, `--cpu-bind=none`, CPUs
  scattered over the shared nodes) has the same cause. Deciding experiment: run
  `curvTranslatingLongInlet3D` N = 80 (or any of the five) for 50 steps twice, with
  `profiles/slurm` and with `profiles/slurm-bind`, and run the probe script
  (`.b64probe.sh` in the clone, through `srun --jobid=<id> --overlap -n1 ... < /dev/null`) in
  both. A pass is about 1 s per step with binding and stacked ranks without it.
- Consequence (DERIVED): every Lichtenberg study of `profiles/slurm` is exposed to this, also
  the static-mesh ones; their speed depends on how full the node is. Results are not affected
  (placement does not change the arithmetic), only the wall clock. The wall-clock numbers of
  Lichtenberg runs are not comparable between runs unless the ranks were bound.
- Note on the 2026-08-15 history in `profiles/slurm`: `--cpu-bind=none` was added because the
  inner step then had a ONE-CPU mask. MEASURED today: the inner step of the solve has the full
  48-CPU mask, and `--cpu-bind=cores` places one rank per CPU (48 `cpu-bind=MASK` lines in the
  solver log). The fix of 2026-08-15 is no longer needed in this form; changing
  `profiles/slurm` is a decision for the supervisor (it changes every study's launcher).

## 3. Partial result at T/2 (MEASURED 2026-12-15 about 19:40, runs still going)

Shape error E_GEOM_ALPHA_REL and volume error E_VOL_ALPHA_REL at the report time nearest
t = 1.5 (`leiaSemiLagrangeLevelSetFoam.csv`):

| mesh | t | shape | ratio to uniform | volume | ratio |
|---|---|---|---|---|---|
| uniform N = 256 (qvDeformationN256) | 1.49431 | 9.351e-2 | 1 | 1.916e-2 | 1 |
| adapted, coarsening (qvAmrDeformationB64) | 1.49892 | 9.985e-2 | 1.068 | 2.107e-2 | 1.099 |
| adapted, no coarsening (qvAmrDeformationNoCoarseningB64) | 1.49431 | 9.445e-2 | 1.010 | 1.973e-2 | 1.030 |

Time-step law (MEASURED from the logs): the no-coarsening arm has the time steps of the uniform
mesh exactly (step 2051 at t = 1.51225 in both); the coarsening arm differs by 3 steps at
t = 1.5 (2048) and by 3 steps at t = 2.75. The comparison is matched on the time step. The
report time of the coarsening arm is 0.0046 later; this is a small difference near the
instant of maximum stretching, where the shape error changes slowly.

## 4. Rank binding and placement on Lichtenberg (coordinator's request, MEASURED 19:50)

Node hardware (`lscpu`, `numactl -H` inside my jobs on mpse0226 and mpse0042): AMD EPYC 9965,
2 sockets of 192 cores, 1 thread per core, 8 NUMA nodes of 48 cores (node k = CPUs 48k to
48k+47), about 193 GB per NUMA node. Shared nodes: other users' jobs fill the other cores.

| run | launcher | node | NUMA nodes of the job's CPUs | ranks on distinct CPUs | stacked ranks | s per step |
|---|---|---|---|---|---|---|
| B64 first run 58666887 | `--cpu-bind=none` | mpse0028 | 4 (nodes 4-7, both sockets) | not probed | not probed | 1.7, then 8-17 from step 133 |
| B64 rerun 58667875 | `--cpu-bind=none` | mpse0008 | 7 | 44 of 48 | CPU 66: 4 ranks (19-38 % each); CPU 67: 2 ranks | 1-2, then 9-12 from step 75 |
| control 58666951 | `--cpu-bind=none` | mpse0187 | 6 | 46 of 48 | CPU 376: 3 ranks (41-90 %) and one pair | 1.1, then 12.5 at step 900 |
| B64 bound 58668692 | `--cpu-bind=verbose,cores` | mpse0042 | 7 (nodes 0,1,2,4,5,6,7, both sockets) | 48 of 48, one CPU per rank | none, every rank 106-110 % | 1.0-1.1 (steps 20-200), 2-3 later with more cells |
| control bound 58669053 | `--cpu-bind=verbose,cores` | mpse0226 | 4 (nodes 2,3,6,7, both sockets) | 48 of 48 | none, every rank 107-110 % | 1.9 average to step 817, 3.3 later with more cells |

Findings:
- MEASURED: without binding, two to four ranks share one core, as on the FE host. The pace of
  the job is the pace of the rank with the smallest CPU share.
- MEASURED: with one rank bound per core, the job runs at normal speed although its cores are
  in four to seven NUMA nodes on both sockets. On Lichtenberg the span over NUMA nodes alone
  does not make the run slow; the stacked ranks do. (The FE observation of pauses of about 90 s
  inside one pressure solve was not reproduced or tested here; the Lichtenberg kinematic runs
  have no pressure solve.)
- `srun --cpu-bind=verbose` prints one `cpu-bind=MASK - <node>, task <i> ... mask ... set` line per
  rank at the top of the solver log; the bound runs carry 48 such lines.

## 5. Result of the coarsening arm at T (MEASURED 2026-12-15, solver 58668692, COMPLETED)

qvAmrDeformationB64: 4063 steps (uniform: 4069), End reached, 4056 mesh changes in 4063 steps,
no step with more than one change. Wall clock 8291 s on 48 ranks (bound). Mean cells 1.862e6
(0.111 of 256^3), minimum 1.097e6, maximum 3.264e6.
Shape error at T: 3.0043e-2 against 1.7503e-2 uniform: ratio 1.716. Volume error at T:
7.075e-3 against 9.638e-3 (ratio 0.734; both signed values negative, -1.00e-4 and -1.36e-4).
The coarsening arm writes one more report row at t = 2.99995 (a final step of 5.2e-5): shape
3.0030e-2 there, so the short last step changes the shape error by 0.04 %.

## 6. The measured table (MEASURED)

Shape error E_GEOM_ALPHA_REL at T/2 (report time nearest t = 1.5) and at T = 3. N_f = 64 and
128 from `docs/sl-amr/sl-amr-article/data/tables/amr_deformation.csv` (adapted rows: FE host;
uniform rows: Lichtenberg); N_f = 256 from the Lichtenberg runs of this investigation (clone
`leia-kappa` at bdc4413c, leia binaries of build 58639042, blastAMR `blastAMR-v2606-fix`
= 9c4f667 + e0c8e00 for the adapted runs; the uniform run qvDeformationN256 ran on 96 ranks
without the blastAMR library in its solve path). Cells: mean of the `Mesh changed: N cells`
lines of the time steps, relative to N_f^3.

| mesh | N_f | shape T/2 | ratio | shape T | ratio | volume T | cells | wall clock (s), ranks |
|---|---|---|---|---|---|---|---|---|
| uniform | 64 | 1.3217 | 1 | 0.15318 | 1 | | 1 | 115 (Lichtenberg) |
| coarsening | 64 | 1.3115 | 0.992 | 0.15537 | 1.014 | | 0.85 | 563 (FE, 16) |
| no coarsening | 64 | 1.3149 | 0.995 | 0.15332 | 1.001 | | 0.87 | 311 (FE, 16) |
| uniform | 128 | 0.35237 | 1 | 0.058126 | 1 | | 1 | 1961 (Lichtenberg) |
| coarsening | 128 | 0.36458 | 1.035 | 0.064771 | 1.114 | | 0.37 | 4608 (FE, 16) |
| no coarsening | 128 | 0.35555 | 1.009 | 0.058146 | 1.0003 | | 0.44 | 3489 (FE, 16) |
| uniform | 256 | 0.093511 | 1 | 0.017503 | 1 | 9.638e-3 | 1 (16.8e6) | 5312 (96, not bound) |
| coarsening | 256 | 0.099849 | 1.068 | 0.030043 | **1.716** | 7.075e-3 | 0.111 (1.86e6; 1.10e6 to 3.26e6) | 8291 (48, bound) |
| no coarsening | 256 | 0.094450 | 1.010 | 0.017504 | **1.0001** | 9.624e-3 | 0.170 (2.86e6; 1.11e6 to 4.21e6) | 8746 (48, bound) |

Observed orders of the shape error (DERIVED from the table, rungs 64-128 and 128-256):

| mesh | order T/2 | order T |
|---|---|---|
| uniform | 1.91, 1.91 | 1.40, 1.73 |
| coarsening | 1.85, 1.87 | 1.26, **1.11** |
| no coarsening | 1.89, 1.91 | 1.40, 1.73 |

Absolute excess of the coarsening arm at T (coarsening minus uniform): 2.19e-3 (64),
6.64e-3 (128), 1.25e-2 (256). The uniform error at T is 12 %, 16 % and 19 % of its error at T/2
(the reversed flow cancels most of the forward error at T).

Volume error at T/2: uniform 1.916e-2, coarsening 2.107e-2 (1.099), no coarsening 1.973e-2
(1.030). At T all three runs lose volume: E_VOL_ALPHA_SIGNED = -1.000e-4 (coarsening),
-1.360e-4 (no coarsening), -1.362e-4 (uniform). The smaller volume error of the coarsening arm
at T is a different balance of signed errors, not a better transport.

Run checks (MEASURED): both adapted runs reached `End` (classifier COMPLETED). The mesh changed
at most once per time step in every step of both runs (coarsening: 4056 changes in 4063
steps; no coarsening: 2130 changes in 4069 steps); the initial adaptation changes the mesh
three times before step 1. The no-coarsening arm has the time steps of the uniform mesh exactly
(4069 steps); the coarsening arm has 4063 (3 steps fewer at t = 1.5 and at t = 2.75, and a final
step of 5.2e-5 that changes the shape error by 0.04 %).

Cost (MEASURED, with the caveat of section 2): coarsening 8291 s x 48 = 3.98e5 core-seconds,
no coarsening 8746 s x 48 = 4.20e5, uniform 5312 s x 96 = 5.10e5 (uniform not bound; its wall
clock can contain rank stacking). The adapted runs hold 11 % and 17 % of the cells and cost 78 %
and 82 % of the core-seconds of the uniform mesh: per cell and step, the adapted solver is
about 7 and 5 times more expensive (adaptation, redistribution and the rebuild of the
semi-Lagrangian objects in every step).

## 7. Assessment

1. MEASURED: the pre-registered prediction of `qvAmrDeformationB64` ("shape error at T within
   1.3 times the uniform mesh at every rung") FAILS at N_f = 256: 1.716. The prediction of the
   control `qvAmrDeformationNoCoarseningB64` ("within 1 % of the uniform mesh") PASSES: 1.0001
   at T (1.010 at T/2).
2. MEASURED: the coarsening excess at T grows with the resolution: 1.014, 1.114, 1.716. The
   ABSOLUTE excess also grows: 2.2e-3, 6.6e-3, 1.25e-2. The adapted error at T converges at
   order 1.11 on the last rung against 1.73 on the uniform mesh. In the tested range the
   coarsening adds an error that does not converge, so the excess is not a constant factor
   and will grow further at N_f = 512.
3. MEASURED: the configuration changes of version 3 (adaptation in every step, the wall zone,
   the wall treatment of the fit) did not remove the excess at N_f = 256: 1.716 now, 1.77 with
   the earlier configuration. DERIVED: the adaptation interval and the walls are not the cause.
4. MEASURED: without coarsening the adapted mesh equals the uniform mesh to 1e-4 at T (and to
   1 % at T/2, where the 1 % is cancelled again by the reversal). DERIVED: refinement, the
   level edges of the fit, the transfer to new children, the load balancing and blastAMR's
   topology changes are not the cause. The cause is in what happens to psi in cells that
   become coarse.
5. DERIVED (mechanism, reading of 2 to 4): at T/2 the coarsening arm is only 6.8 % worse, and
   its T/2 error converges at order 1.87, close to the uniform 1.91. At T the excess is 72 %.
   The reversed flow cancels the forward error of a reversible transport (uniform: the T error
   is 19 % of the T/2 error). The coarsening arm loses information in the cells that the
   interface leaves; the reversed flow brings the interface back through these cells, and that
   loss is not reversible. The ratio at T therefore measures the irreversible part, and it is
   large because the reversible part is small. This agrees with the diagnostics of the
   technical report: 87 % of the excess disappeared (N_f = 128) when the coarse cells received
   the exact psi, and false zero crossings in coarse cells carried 29 % of it at N_f = 256.
6. HYPOTHESIS H1 (restriction at the coarsening event): the merge of eight children into a
   parent (the value of the parent, `slMeshTransfer quadraticFit`, "merged cells corrected")
   loses the sub-cell information of psi. Under strain psi, which is never reinitialised, has
   a large Hessian near the stretched interface, so the restriction error is large there.
   HYPOTHESIS H2 (transport on the coarse level): after coarsening, psi in the coarse cells is
   transported by the semi-Lagrangian scheme with the local Courant number of the coarse cells,
   0.3/4 = 0.075 (the time step is set by the finest cells). The semi-Lagrangian error per
   step does not fall with the time step, so the coarse cells collect about 4 times more
   interpolation errors per distance than the finest cells; near the level edges the fit uses
   ghost and restricted data. The cells that the interface visits and leaves are exactly the
   cells whose psi the reversal brings back. H2 also explains why the excess grows with N: the
   number of steps grows with N, and the cells between the forward and the backward path of the
   interface stay coarse for about half of the run.
   The two hypotheses are not exclusive.

## 8. Open questions and deciding experiments

| question | status | deciding experiment |
|---|---|---|
| H1 against H2 | HYPOTHESIS | At N_f = 128 (cheap), three arms of the coarsening run: (a) as now; (b) exact psi given to a parent only at the instant of its coarsening (removes the restriction error, keeps the coarse transport); (c) exact psi in every coarse cell in every step (the earlier oracle, 87 %). H1 predicts (b) close to (c); H2 predicts (b) close to (a). |
| H2 by the time step | HYPOTHESIS | Coarsening arm and uniform at N_f = 128 with CFL 0.3 and 0.15 (a diagnostic, not a method change). H2 predicts that the absolute excess about doubles at CFL 0.15; H1 predicts that it does not change (the number of coarsening events per cell does not depend on the time step). |
| Does the excess keep its growth at N_f = 512? | DERIVED from item 2 (order 1.11 against 1.73) | Not needed to decide the mechanism; run only after H1/H2 is decided. |
| Where is the excess on the surface at T? | open | Compare the zero level set at T of the coarsening arm (kept: `processor*/psiZeroLevelSet-00004067.vtk`) and of the no-coarsening arm with the exact sphere, per direction; H1 and H2 both predict the excess in the regions that the interface sweeps twice, a uniform spread would contradict both. |
| H4: the 130-180 s per step of the coupled runs of 2026-12-13 | HYPOTHESIS (same mechanism as section 2) | 50 steps of `curvTranslatingLongInlet3D` N = 80 with `profiles/slurm` and with `profiles/slurm-bind`, with the placement probe. |
| Change `profiles/slurm` to `--cpu-bind=cores`? | decision for the supervisor | The bound runs of this investigation are the measurement (1.0 s against 8-17 s per step, same cell counts). Gate: a static-mesh study bit-identical with and without binding. |

## 9. Housekeeping (state at the end)

- No job of this investigation runs. All ids are in `/work/scratch/tm83tomy/leia-kappa/.my_jobs`:
  build 58666732; drivers 58666833 (cancelled), 58666834 (cancelled), 58667833 (cancelled),
  58668636 (completed), 58668905 (completed); children 58666856, 58666887 (cancelled),
  58666878, 58666951 (cancelled), 58667850, 58667875 (cancelled), 58668654, 58668692,
  58668945, 58669053.
- Results: `studies/slAmr/qvAmrDeformationB64` and `qvAmrDeformationNoCoarseningB64` (complete,
  with `*_errors.csv` and `*_database.csv`). Stopped runs, kept for the speed record only:
  `qvAmrDeformationB64_STOPPED_slowSteps_2026-12-15`,
  `qvAmrDeformationB64_STOPPED_stackedRanks_2026-12-15`,
  `qvAmrDeformationNoCoarseningB64_STOPPED_stackedRanks_2026-12-15` (same configuration; their
  cell counts equal the completed runs where compared; not used in any number above).
- Files I created on Lichtenberg (untracked, nothing committed): `profiles/slurm-bind/config.yaml`
  and `.b64probe.sh` in the clone; `build-fix.sbatch`, `build2.log`, `build2.58666732.out` and
  `platforms/` in `$HOME/OpenFOAM/blastAMR-v2606-fix`. The shared build
  `$HOME/OpenFOAM/blastAMR-v2606` was not touched.
- Left as found, for the supervisor: the stray `libamrLagrangian.so` and `libamrLoadPolicies.so`
  (2026-12-15 00:31, failed job 58639101) in the account default
  `$HOME/OpenFOAM/tm83tomy-v2606/platforms/linux64GccDPInt32Opt/lib`; and the module names
  `gcc/11.5.0-z7mc openmpi/4.1.8-6xzv` in `run-studies.sbatch`, `build-kappa.sbatch` and the
  `env_preamble` of `profiles/slurm`, which fail since the module tree change (jobs run with no
  module; MPI works through the RPATH of `libPstream`). A rebuild of leia or blastAMR from these
  scripts needs `module use /shared/spmodules_2026_01/linux-rhel9-x86_64/Core` first.
- Side observation, not a confound: the solver log of all three N = 256 runs prints
  `boundary faces as data: include`, while METHOD_SL sets `SL_STENCIL_BOUNDARY_FACES inflowOnly`.
  It is the same in the uniform and both adapted runs; check whether the token reaches the
  kept-inflow class or whether the print shows the base-class value.
