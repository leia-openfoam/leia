# Code items of the pre-print revision: raw results and run scripts

Record: `STATUS.md` section 11.50 (2026-12-30). Configs: `config/slAmr/gate196*.yaml`,
`acc196*.yaml`, `avg196Trans.yaml`, written by `workflow/scripts/make_item196_configs.py`.

- `data/result_gates.txt`: the three identity gates (first build) and the repeat of the
  dynamic-mesh gate after the second build.
- `data/result_gates_final_binaries.txt`: the three identity gates on the final binaries.
- `data/result_acc.txt`: item 1, the time-step study of the oscillating rotation. One line per
  run: study, class, state of the log, the row of `psiError.csv`, the wall Courant number.
- `data/result_unit.txt`: item 2, `leiaTestMeshTransfer -averages`, four transfers, two fields,
  serial and 4 ranks, on the final binaries.
- `data/result_avg.txt`: item 2, the translating droplet with `quadraticFit` and
  `quadraticFitAverageRows`, last rows per column.
- `data/result_rf.txt`: item 1, the turning frame `rfWall` with the new class against the
  stored run.
- `data/linear_growth_adjoint_transpose.txt`: point 4, the output of `linear_growth.py`.
- `scripts/`: the scripts that ran on the FE host, in the order build11, chain11 (run11),
  unit2 to unit4, build11b, chain11c (unit5), chain11d. They read the root of the trees and
  the directory of apptainer from `LEIA_FE_ROOT` and `LEIA_FE_APPTAINER_BIN`.
- `cmp_csv.py`, `last_row_diff.py`: the comparisons of the metric files.
