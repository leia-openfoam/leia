# ringLinearSameSide: key-off check and static check (roundS)

Branch davof-iso-locate, code commit 658a1224. Jobs: build 57810806, key-off 57810832, static 57810833 (node mpsd0001).
md5 (first 8 characters): libleiaDavof.so 405c9bae, davofTestCorrector 286f5648 (davofAdvectorFoam ff0180aa).

## Key-off check (S3_N64_co0.5, G3, 8 ranks, ringLinearSameSide not set)

Run: roundS/PS0_S3_N64_G3 (setup from kgrad/S3_N64_co0.5/G3, profiling on, as roundE/re.sbatch). Reference roundE/S3_N64_co0.5/G3_r1.
E_shape new 0.001184578014634597, reference 0.001184578014634597, all digits identical: yes. E_mass 7.279590819031512e-11 in both.

## Static check (N64, ringLinear, -passes 20, -kernelWidth 1.0 -gradAlpha -explicitCentroids; with = plus -sameSide)

L1, Linf: |n - n_e|. Without: roundE/static/log.E_<K>_k10gx. With: roundS/static/log.S_<K>_k10gxs.

| state | cells | pass | L1 without | L1 with | Linf without | Linf with | SAMESIDE cells | share |
|---|---|---|---|---|---|---|---|---|
| 1000 | 1760 | 1 | 1.3927e-03 | 1.3927e-03 | 4.2018e-03 | 4.2018e-03 | 0 | 0.0000 |
| 1000 | 1760 | 20 | 1.0050e-03 | 1.0050e-03 | 3.2081e-03 | 3.2081e-03 | 0 | 0.0000 |
| 2101 | 2082 | 1 | 1.2145e-02 | 1.2145e-02 | 1.9861e-01 | 1.9861e-01 | 0 | 0.0000 |
| 2101 | 2082 | 20 | 1.1732e-02 | 1.1732e-02 | 1.9880e-01 | 1.9880e-01 | 0 | 0.0000 |
| 2006 | 4016 | 1 | 1.0591e-01 | 1.0060e-01 | 1.9989e+00 | 1.9993e+00 | 1164 | 0.2898 |
| 2006 | 4016 | 20 | 8.9745e-02 | 8.9700e-02 | 1.9991e+00 | 1.9972e+00 | 1201 | 0.2991 |
