# ringLinear: the ring's centroids from the explicit planes instead of a first CCS positioning (pre-registration)

Written 2026-12-01 after round T (REPORT-protocol-timing-tables.md, e7ae6773) and before any run with the key.

## Cost today (round T, N 64, three interleaved repeats, medians, 8 ranks)

ExecutionTime G3/PLIC: 0.60 (shear3D), 0.67 (shear3D T = 1), 0.69 (deformation3D), 0.53 and 0.57 (perturbed),
0.80 (polyhedral), 0.58 (shear2D N 128). Profiled reconstruction davof/plicRDF: 0.38, 0.41, 0.45, 0.39, 0.39,
0.57, 0.41. The rest of isoAdvection::advect (the flux) is the same in both rows (7 s of 39 s on shear3D,
22 s of 75 s on the polyhedral mesh) and is not DAVOF's to save. Repeats of the same run differ by 1 to 38 %
on the shared nodes; ratios of medians and of minima agree within 0.03.

Per reconstruction the davof scheme cuts every interface cell about seven times: one cut by the explicit
plane (the plane along m_k/|m_k| at the closed-form position p_k, made for the diagnostics
planeVolDefect/planeAreaDefect), about three cuts of the CCS positioning along the ring-sum normal (stage 1
of ringLinear, made only to obtain the plane centroids x_j of the ring for the fit), and about three cuts of
the CCS positioning along the fitted normal (the plane of the reconstruction).

## Method change (key ringLinearExplicitCentroids, default false, bit-identical when false)

Stage 1 is not computed. The fit takes x_j from the cut that is made anyway: the centroid of the polygon the
explicit plane {x : (x - x_c).n_c = p_c}, n_c = m_c/|m_c|, cuts from the cell j. A ring cell is a member of
the fit when its explicit plane cuts it (it holds |m_j| > 0 and the cut is not empty or full); x_k of the cell
itself is that centroid when its explicit plane cuts it, otherwise the cell centre. Everything else is
unchanged: m_j, the weights, the kernel, the gradient of alpha where the ring holds no resolved interface, and
the plane of the reconstruction, which is positioned by CCS from alpha_k along the fitted normal as before
(the explicit plane is never the plane of the reconstruction; it only supplies the points at which the ring's
m_j are attached).

Rationale: the explicit plane's volume and area defects are round-off for a plane and O(h^2) on a curved
interface, so its centroid differs from the positioned plane's by O(h^2) in the cells that carry the fit's
weight. Expected saving: three of seven cuts per interface cell and the ring-sum exchange.

Row G3x = G3 + ringLinearExplicitCentroids true.

## Predictions

PE0  Key off: G3 on S3_N64_co0.5 reproduced bit for bit (E_shape to all digits).
PE1  Static, exact alpha, N 64, kernel 1.0, first evaluation: L1 |n - n_e| changes by less than 10 % at
     s = 1/pi and s = 3/pi; on the sphere it lies between 1.0 and 2.5 times the value with positioned
     centroids (1.25e-3) and stays below one fifth of plicRDF's (1.23e-2).
PE2  Transport, seven cases: E_shape of G3x within 2 % of G3; planes at the end within 5 %; mass error and
     bounds in the same decade.
PE3  Cost (three interleaved repeats PLIC, G3, G3x): profiled reconstruction of G3x at most 0.70 of G3's
     on the hexahedral and perturbed meshes and at most 0.80 on the polyhedral mesh; median ExecutionTime
     G3x/PLIC at most 0.55 on shear3D (hexahedral and perturbed) and at most 0.75 on the polyhedral mesh.
Falsifier: E_shape of G3x more than 5 % above G3 in any case (the explicit centroids are then not accurate
enough to carry the fit), or the reconstruction above 0.85 of G3's (the saving is not where the cut count
says).

## Limitations

N 64 only, Co 0.5. The members of the fit change in cells whose explicit plane does not cut them (wisps,
cells with m_k = 0); the effect is measured only through the case results.
