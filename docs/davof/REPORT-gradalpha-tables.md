# REPORT: ringLinearGradAlpha, PG0 and PG1 tables

Code commit b945cf55 (branch davof-iso-locate), head f9d8b66b before.

## Binaries (md5, first 8)

- libleiaDavof.so: 0bc15af9
- davofTestCorrector: fb522ee6

## Jobs

- build (sk_build.sbatch): 57805376
- PG0: 57805756 (kgrad/PG0_S3_N32_K10, kgrad/pg0_job.sbatch)
- PG1: 57805615 (sheared/sg_static.sh; logs kgrad/static/log.G_<K>_k10 and log.G_<K>_k10g)

## PG0, key off

Case K10 of S3_N32_co0.5 run serial (nProcs 1, as the original), no processor
directories. alpha.water of the time directories 0, 0.7500000002, 1.5000000005,
2.25000000072, 3.00000000096: identical (cmp) to the original. The "davof:" log
lines are identical to the original.

## PG1, static normals on exact alpha, ringLinear, kernelWidth 1.0, N64

L1 and Linf are L1dn and Linfdn of |n - n_e| as printed by davofTestCorrector.
"key" = -gradAlpha. Cells = interface cells.

| state | s | cells | L1 off p1 | Linf off p1 | L1 off p20 | Linf off p20 | L1 key p1 | Linf key p1 | L1 key p20 | Linf key p20 | grad cells p1 | grad cells p20 | share p1 | share p20 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1000 | 0 | 1760 | 1.2504e-03 | 4.4443e-03 | 8.7985e-04 | 2.8889e-03 | 1.2504e-03 | 4.4443e-03 | 8.7985e-04 | 2.8889e-03 | 0 | 0 | 0 | 0 |
| 2101 | 1/pi | 2082 | 1.2421e-02 | 2.0231e-01 | 1.2181e-02 | 2.0870e-01 | 1.2421e-02 | 2.0231e-01 | 1.2181e-02 | 2.0870e-01 | 0 | 0 | 0 | 0 |
| 2006 | 3/pi | 4016 | 1.0992e-01 | 1.9912e+00 | 9.0531e-02 | 1.9995e+00 | 1.0633e-01 | 1.9898e+00 | 8.6355e-02 | 1.9979e+00 | 24 | 24 | 24/4016 = 0.0060 | 24/4016 = 0.0060 |
