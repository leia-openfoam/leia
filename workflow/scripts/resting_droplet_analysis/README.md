# Offline analysis of the resting droplet (STATUS 11.49 item 116)

The scripts read reconstructed ascii fields of a uniform hexahedral mesh with N = 80. Set `RD` to this directory; `chain*.py` run the text of `cells.py`, `recon.py`, `leak.py` and `split.py` first.

- `cells.py`, `recon.py`, `leak.py`, `split.py`: cell coordinates, velocity from the fluxes, interpolation, replica of the curvature.
- `chain.py CASE G`: void for its part (A), because the field `Uext` on disk is the plain cell velocity. Its spherical harmonics are used by the others.
- `chain2.py CASE RECORD_DIR G`: the change of the level set in one step against the recorded update velocity.
- `chain4.py CASE RECORD_DIR...`: the sign of the update velocity against the face flux for each wavelength, step by step.
- `chain5.py CASE RECORD_CASE:G...`: the share of the power for each wavelength.

`CASE` is `statGrowFields` (reference level set), `RECORD_DIR` comes from `workflow/scripts/record_update_steps.sbatch`.
