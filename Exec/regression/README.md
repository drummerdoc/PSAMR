# Regression cycle (Mac, llvm)

The bitwise gate used for every source change on the `high-order` branch since November 2026. It builds the four Mac binaries, runs 22 short cases and compares every plotfile byte for byte against a reference set.

| File | What it does |
|---|---|
| `cycle.sh tag [base]` | Builds the 1-D (serial), tube (serial), XC2D (MPI) and ADV2D (serial) binaries with `COMP=llvm`, runs `run_refs.sh tag`, then `check.sh tag base` (default base `ref`), and prints the difference level of the two IMEX runs. |
| `run_refs.sh [tag]` | Runs the set into `$PSAMR_REG/tag`: B5 at eight settings, the 21-case battery fingerprint (`characterize.py record aud_tag`), the blowdown tube at four settings (300 steps), XC2D on four ranks at four settings (two levels, 40 steps), the fine-box advection at three. `EXTRA="..."` adds inputs to every run. About 25 minutes. |
| `check.sh tag [base]` | Compares every `Cell_D_*` file of `tag` with `base` and the battery fingerprint `aud_tag` with `aud_base`. Pass: `BITWISE: every plotfile ... identical` and `21 identical, 0 changed`. |
| `pfdiff.py a b` | Largest difference relative to range, per variable and level, between two 2-D plotfiles. |

The reference plotfiles (about 124 MB) are not tracked. They live in `$PSAMR_REG`, default `~/src/PSAMR-trial/regression`. The battery fingerprints are written to `Exec/CO2_RiemannSuite/characterization/aud_<tag>.json` (untracked).

Current reference set `ref`: `high-order` at the `ps_pr_closure` default 1 (`c3234c93`, 18 December 2026); every plotfile byte-identical to the dial-1 runs, battery fingerprint 21 identical. The previous set (30 November, `c930b922` with the hygiene defaults) is kept as `ref_pre_prc`.

Known: the two IMEX runs (`tb_imex`, `xc_imex`) can move at their Newton tolerance between builds (recorded up to 4.4e-11 of range); `check.sh` reports them as DIFF and `cycle.sh` prints their level.

To re-record after a decided change: `run_refs.sh ref_new`, check the differences are the predicted ones, then rename the old set (`ref` to `ref_pre_<item>`) and the new one to `ref`, and update this paragraph.
