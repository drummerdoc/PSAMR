# The 3-D jet demo at high order

FUTURE_WORK §2 and §0 item 11, taken up 27 November 2026 (Marc's word, after the hygiene pass). The predictions of §3 are written before any run. Ground rules 3, 7, 13 and 15 bind: solution quality, not survival; the second-order run first as the control; every claim against a measurement.

## 1. What exists

The deck `Exec/CO2_PipeBreak/inputs.satjet_demo3_3d`: the pipe-break reservoir and a circular jet of radius 0.05 m on the axis (y, z) = (0.5, 0.5) of a 2 x 1 x 1 m domain, base grid 128 x 64 x 64 (524 288 cells, the 2-D bench's count), three levels to 512 x 256 x 256 at the finest, the x-lo reservoir inlet with its soft lip and the choked-inlet cap, NSCBC outflow on the five other faces, mode 6 relaxation, the flash off (saturated reservoir), the Newtonian shear-layer viscosity, and an inlet fluctuation field (`prob.jet_noise_*`, a seeded lattice hash) for the demo's realism. Nothing in the wave-propagation interior, the fluctuation deposits, the in-cell term of the order-4 path or the NSCBC faces is dimension-specific (z-faces compiled and dispatched; `CFInterp` sweeps z, y, x), but no 3-D two-phase run has ever been made, so the 3-D flux path is unaudited. A 3-D CUDA build existed on peart in October (`PSAMR3d.gnu.MPI.CUDA.PS.PR.ex`, gamma-law era); the Mac build is new.

The instrument: `Exec/CO2_PipeBreak/pf3d.py`, a dimension-generic level-0 reader with the mirror asymmetry across the y and z mid-planes (the odd slots sign-flipped), the difference of two plotfiles and the jet-axis profile.

## 2. The runs

All on the base grid at level 0 (`amr.max_level = 0`), the inlet noise off (`prob.jet_noise_amp = 0`, `prob.jet_noise_tamp = 0`) so the mirror symmetry is a gate, `PSAMR.ps_validate = 1`, `PSAMR.ps_diag_mass = 1`, to `stop_time = 2.5e-3` s or 300 steps, whichever first; plotfiles every 50 steps.

- **J0, the control**: the deck's own second-order scheme (`ps_wp_order = 2`, Godunov), Mac, 4 ranks.
- **J1, the order-4 configuration**: `do_mol=1 rk_order=3 ps_wp_order=4` (the conditional defaults then give the stage projection with Strang and the two-stage sub-step; `cf_interp` is idle at one level), Mac, 4 ranks.
- **J2, the device**: J0 and J1 on peart (DIM=3, CUDA), against the Mac runs. A caveat on every device timing: peart is shared (another user's desktop session was active during these runs, 27 Nov), so each timing is read with the load average and the GPU's other processes at the time, and a timing taken under a competing GPU process is marked as such and not used for a ratio.
- **J3, the demo**: after J0 to J2 hold, J1's configuration with `amr.max_level = 1` and the noise on, on the device, plotfiles every 10 steps: the deliverable, with its cost per step and the J0-form run beside it.

## 3. Predictions and falsifiers

1. **Completion.** J0 and J1 run to the end with finite fields and no abort. Falsifier: an abort or a non-finite state in either.
2. **The validator.** Zero violations in J0 and in J1 at every diagnostic point (`[PS-VALIDATE]`). Falsifier: any count above zero (the 2-D demo at order 4 had none).
3. **Mirror symmetry.** Across both the y and the z mid-plane, J1 symmetric to round-off: the worst asymmetry below $10^{-10}$ of each field's range at every plotfile; J0 symmetric to at most $10^{-3}$ of range (the 2-D second-order demo broke its mirror by a thousand pascals where the order-4 run held round-off). Falsifier: J1 above $10^{-10}$, or J0 above $10^{-2}$. The two mid-planes agree with each other (the jet is round): the y and z asymmetries of J1 within a factor of ten of each other.
4. **Folds.** J1's vacuum folds, if any, in the first 20 steps only (the start-up of the rarefaction head, as on the AMR tube), none after step 30; mass repairs zero. Falsifier: folds after step 30 or any mass repair.
5. **Cost.** J1's time per step between 1.2 and 1.6 times J0's on the Mac (2-D measured 1.14 to 1.37; the third face direction and the in-cell term add). Falsifier: above 2.
6. **The jet.** At the final time J1's jet head (the last axis cell with $\alpha_1$ above 0.01) within 2 cells of J0's; J1's axis pressure profile with the steeper gradients (the Mach disk or the first compression narrower by cells, as in 2-D). Falsifier: the heads apart by more than 4 cells.
7. **The device.** J2 against the Mac at the 2-D pipe-break's level: below $10^{-2}$ of range in every field, the differences confined to the orifice region (within 10 cells of the inlet on the axis) at 200 steps, both orders; J1's device run symmetric to round-off like the Mac's. Falsifier: a global difference, or above $10^{-2}$, or a device asymmetry above $10^{-10}$ (that would be the device's own, since the Mac's is round-off).
8. **The demo.** J3 completes at two levels with the validator at zero and the fine level following the jet; cost per step recorded; no prediction on its picture.

## 4. Order and proof

J0, J1 on the Mac; the predictions 1 to 6 read; J2 when peart has the 3-D build; J3 last. Every number into §5 as it comes; a refuted prediction stays on the record as such.

## 5. Results (27 November 2026; Mac `llvm`, 4 ranks, the 3-D build new; commit 97d9a2b1's plan, no code change)

J0 (second order) ran 286 steps and J1 (the order-4 configuration) 290 steps to 2.5 ms on the 128 x 64 x 64 base, the inlet noise off, the validator and the mass diagnostics on; `scratchpad imex/jet3d/{j0,j1}`. Against the predictions of §3:

1. **Completion.** Both to the end, finite, no abort: **held**. The 3-D flux path, the three face directions, the in-cell term and the five NSCBC faces ran for the first time on two phases.
2. **The validator.** J1: zero at every point after the resync (B, C, D) in all 290 steps; J0: the trace-reachability check flags 8 to 16 cells after the resync in 26 to 36 of 286 steps. Before the resync (H, A, A2) both orders flag the mixture-energy identity in a few dozen cells (J0 up to 3.3e-7 relative in 16 cells, J1 1.0e-8 in 8, against the 1e-10 tolerance): the hydro's deposit leaves UE1 + UE2 and UEDEN apart by that much and the resync repairs it, as designed. **Held after the resync for order 4; refuted as written at the pre-resync points for both orders, and after the resync for the control.**
3. **Mirror symmetry.** J1 symmetric across both mid-planes to 4.3e-12 of range at the final time (8.6e-13 at step 50), J0 to 1.3e-10 (1.5e-12 at step 50); the y and z asymmetries equal to two digits in every case: **held**, and the control better than predicted (the 2-D control's thousand pascals came with its three levels, not with the scheme alone).
4. **Folds.** J1: no vanish fold, no vacuum fold, no mass repair in 290 steps. J0: vanish folds from step 159 to the end (127 steps, 64 cells at step 285), no vacuum fold, no mass repair: **held** for order 4.
5. **Cost.** Timed cleanly (100 steps, no validator, no diagnostics): J0 0.355 s per step, J1 1.147, a ratio of 3.2: **refuted** (the prediction said 1.2 to 1.6, the falsifier 2). Where it goes: the face solves (`wp_face_riemann`) are 23 to 54 s per rank in J1 against 12 to 18 in J0, the jet's ranks paying most, and the other ranks wait for them at the boundary exchange (36 s of J1's 115 on average, 1.7 to 48 by rank); the device, one rank and no waiting, gives 3.2 as well (item 7), so the ratio is the hydro's own, not the imbalance's. The 2-D figures of 14 to 37 % were read on runs where the hygiene passes were most of the cost; with those gone (the hygiene pass) the hydro's own ratio shows, and three face directions times three stages against one Godunov sweep is where it comes from. 
6. **The jet.** The heads 2 cells apart at the final time (J0 at cell 22, 0.35 m; J1 at cell 20, 0.32 m): **held** at the edge of the prediction. J1's axis pressure falls to 0.68 MPa against J0's 1.05 and its steepest axial gradient is 1.8 times J0's: the sharper expansion, as in 2-D. The two solutions differ by 0.23 to 0.29 of range in density, pressure and volume fraction at 2.5 ms: the jet is six cells in radius on this base grid and the two schemes resolve it differently, which is what the two-level demo is for.
7. **The device.** J0 on the device (3167 s with the validator and the diagnostics on, host sweeps that pull the state off the device six times a step; the clean timing is below) against the Mac's J0 at the final time: $1.3\times10^{-10}$ of range at the worst slot, $2.6\times10^{-11}$ in density, $7.7\times10^{-13}$ at step 50, no cell above $10^{-6}$ of range; its mirror asymmetry $1.3\times10^{-10}$ like the Mac's; the validator's pattern the Mac's (the trace-reachability flags in 8 to 16 cells after the resync). **Held**, and far below the $10^{-2}$ the 2-D pipe-break register item allowed: this deck runs with the flash off (`ps_flash_tau = 0`). (Corrected 28 November: so does the 2-D bench deck; the flash is not what separates them. What does is resolution, the 2-D bench resolving the orifice shear layer at 3.9 mm cells where this base grid's 15.6 mm cells do not; the bisection in `docs/PLAN_hygiene.md` §6 reads it.) J1 on the device against the Mac's J1: $6.0\times10^{-12}$ of range at the worst slot at the final time ($1.8\times10^{-12}$ in density, $8.6\times10^{-13}$ at step 50), mirror-symmetric to $4.1\times10^{-12}$ like the Mac's run, the validator zero after the resync in every step and $1.0\times10^{-8}$ before it as on the Mac, no fold: **held**, at round-off. Clean timings (100 steps, no diagnostics, no other GPU compute process on the machine at 16:16, 17:12 or 00:16 and the load average 0.3 to 1.2): J0 23.5 s, J1 74.8 s, a ratio of 3.2 on one rank; the stage fills (`StateDataPhysBCFunct`, the NSCBC ghosts inverting the EOS) are a quarter of both at 6.1 and 18.3 s, the hydro driver 14.2 against 51.2.
8. **The demo.** The order-4 configuration at two levels with the inlet noise on, on the device: 294 coarse steps (441 with the fine level's) to 2.5 ms in 376 s, 1.28 s per coarse step, the fine level growing from one grid of 16 384 cells at the start to 262 144 cells (6.3 % of the domain) following the jet; the jet head at cell 20 of the base grid (0.320 m), the axis pressure between 0.57 and 4.04 MPa; plotfiles every 10 steps in `peart:~/tmp/jet3d/j3_*` (three of them on the Mac). The validated companion (100 coarse steps, the validator and the diagnostics on): zero violations after the resync at every point, the mixture-energy identity at $4.9\times10^-9$ in 48 cells before it, no fold, no mass repair: **held**.

**State.** The 3-D flux path is audited on two phases: both orders complete, the order-4 configuration is mirror-symmetric to round-off on both mid-planes, clean on the validator after the resync, fold-free, and reproduced on the device to $6\times10^{-12}$; the two-level demo runs on the device at 1.3 s per coarse step. Two readings corrected on the record: the order-4 step costs 3.2 times the second-order step in 3-D (the 2-D figures were diluted by the hygiene passes), and the 2-D pipe-break's device difference (the register item of the hygiene record) is not the flash's, both decks having it off; the two decks differ in whether the orifice shear layer is resolved, and `docs/PLAN_hygiene.md` §6 bisects it. Decisions: none; the demo's picture is Marc's to read.

## 6. J4: the long production configuration at order 4 (planned 28 November 2026, Marc's word)

The longest run under `peart:/media/datastore/marcusd/CO2_PipeBreak` is `demo3_3d_L4_rerun` (14 to 15 October 2026, the CAMR-era binary of `16ead75`): the pipe-break jet on a 4 x 1 x 1 m domain, base 256 x 64 x 64, three levels, from 0 to 55 ms, 7 097 level-0 steps in 18.9 h on the device (9.6 s per step), mode-2 relaxation, `ps_mu = 0.2`, the transverse term on, the inlet noise on, the NSCBC form of that date (sigma 0), plotfiles every 10 steps and checkpoints every 50, 1.1 TB. Its order-4 counterpart, `demo3_3d_L4_o4`: the current deck (`inputs.satjet_demo3_3d` at the tip, with its NSCBC rate form and backflow bound) with the old run's geometry and physics overrides (the 4 m domain and its grid, `ps_mu = 0.2`, `ps_relax_mode = 2`, 55 ms, the arena size) and the order-4 configuration (`do_mol=1 rk_order=3 ps_wp_order=4 cf_interp=quartic_limited`, the conditional defaults then the stage projection with Strang); the transverse term dropped, since the order-4 path has none and refuses the key. The binary is the tip's 3-D CUDA build (97d9a2b1, the hygiene defaults in). It starts when the device is free of the §6 bisection runs and occupies it for the duration.

Predictions: (1) completion to 55 ms with no abort; (2) cost per level-0 step 3 times the order-2 figure of the current code, which is not measured on this deck: against the old run's 9.6 s the prediction is 25 to 40 s per step, 50 to 80 hours in all. Falsifier: above 60 s per step or an abort. (3) The fine levels follow the jet as in the old run, within a factor of two in cell count at matched times. What it buys is Marc's to read from the two runs' pictures; the fair control is the same deck at order 2 with the current code, which is a separate run of about 20 hours and is proposed, not launched.

**J4, first reading (30 November 2026).** Prediction (1) **refuted**: the run blew up at step 483 (3.95 ms), between the plotfiles of steps 480 and 490. At 480 every level is healthy (density 20 to 161 kg/m3, pressure 0.37 to 4.3 MPa, speeds below 400 m/s, $\alpha_1$ below 0.051); at 490 the two fine levels hold densities to $3.8\times10^4$, pressures at the EOS ceiling of $1.56\times10^{15}$ Pa, speeds to $7\times10^6$ m/s, temperatures to 5000 K and $\alpha_1$ at 0 and 1, the worst cells off the axis near $x = 0.49$ m, $y = 0.41$, $z = 0.62$ (a radius of 0.14 m from the axis, the jet's edge). From step 484 the time step is $4.8\times10^{-12}$ s and stays there: with the validator off and the floating-point trap off nothing aborted, and the run went on for 10 000 steps at 12 s each, writing 620 GB, advancing 50 ns. Until 483 the rate was 7.6 to 12 s per step, inside the prediction. The two-level 2 m demo (J3) ran to 2.5 ms without this; the production configuration adds the third level, the 4 m domain, the mode-2 relaxation, the viscosity 0.2 and the inlet noise. Localisation: a restart from the checkpoint of step 450 with the validator on and a plotfile every step, to the first violated cell and the operator that made it. A practical guard for any long device run, where the validator's host sweeps are too dear: an abort when the time step falls by more than a factor of a hundred in one step, a test number, not a solver threshold; proposed, Marc's.

**J4b, the bisection (planned 30 November 2026).** The device's plotfiles scanned level by level (`peart:~/tmp/l4scan.py`): the vapour energy stays on its branch through step 320 (its minimum 40 to 114 kJ/kg, no cell below the branch), while the trace liquid's energy drifts from the first steps, its minimum on the finest level from $-78$ kJ/kg at step 0 to $-105$ at 100, $-164$ at 150, $-219$ at 200, $-335$ at 250 and $-403$ at 320, and its maximum from $-78$ to $+14$, both far off the liquid branch, the worst cell on the jet axis at $x \approx 0.14$ m; level 1 follows at half the rate and level 0 at a fifth; by step 480, the last sound plotfile, the finest level's liquid energies span $-475$ to $+297$ kJ/kg while its vapour's minimum is still 40, and at 490 everything is garbage. A secular drift of a trace phase's energy on the fine levels, the pattern of follow-up 24, with the energy co-move on. Against every run that held (J1, J3 at mode 6; the October run at order 2 with mode 2) this run combines the order-4 path with the mode-2 relaxation on three levels. Two runs of 500 steps on the device, the deck otherwise J4's: (a) order 4 with the relaxation at its default mode 6; (b) order 2 with mode 2 on the current code (the control J4 lacked). Predictions: if the mode-2 operator under the order-4 stages is the cause, (a) keeps the liquid's energy on its branch (its minimum above $-220$ kJ/kg) through 500 steps and (b) does too; if the third level is the cause, both drift as J4 did; if the order-4 path alone, (a) drifts and (b) holds. Falsifier of the first reading: (a) drifting below $-250$ by step 300.

**J4b, run (a) read (30 November, 15:25).** The order-4 run with mode 6 drifted exactly as J4 did: the finest level's minimum liquid energy $-111$ kJ/kg at step 100, $-235$ at 200, $-395$ at 300, $-462$ at 450 (J4 with mode 2: $-110$, $-219$, $-351$, $-426$), the maximum $+75$ at 450 ($+139$), the vapour sound throughout, the run past J4's blow-up step with its time step intact at 500 ($6.4\times10^{-6}$ s) and 7.7 s per level-0 step. The falsifier of the first reading fired: the relaxation operator is not the cause, and run (b) decides between the third level and the order-4 path. By its own condition the order-4 production run of §7 does not start.

**Correction (30 November, 16:00): the drift was a red herring.** The October run's own plotfiles, scanned the same way, carry trace-liquid energies from $-1900$ to $+19\,000$ kJ/kg at every time from step 480 to 7097, and it ran to 55 ms: a trace phase below the condensation threshold is host-slaved, its energy slot is carried and never queried, and its value means nothing until a promotion asks for it (MODEL §4). Split by regime, the Independent liquid ($\alpha_1 > 0.02$) stays on its branch in every run, October's ($-129$ to $-87$ kJ/kg) and ours ($-178$ to $-22$ at step 480), and the current runs' trace ranges are narrower than October's. What I read as a secular degradation is the design. The vapour, the host phase, is sound in every valid cell to the last plotfile before the blow-up. The blow-up is therefore a one-step event between steps 482 and 483, and the one piece of evidence on its mechanism is the Mac restart from the step-450 checkpoint, which aborts at once in `ctoprim` on a vapour ghost with no root ($\rho = 15.08$, $e = -99$ kJ/kg) that the device's run went through: either the coarse-fine fill makes that ghost and the device does not abort on it, or the restart's fill differs from the running one. Three Mac restarts read it: order 4 with the conservative fill, order 2, order 4 with the quartic fill. J4b's run (b) still decides whether mode 2 is needed for the blow-up (run (a), order 4 with mode 6, passed step 483 with its step intact).

**Found (30 November, 16:10): the device never aborts.** `amrex::Abort` in device code is compiled to nothing under `NDEBUG` (`AMReX.H`: `AMREX_IF_ON_DEVICE((amrex::ignore_unused(msg);))`), and every production device build carries `-DNDEBUG`. So the EOS's no-root abort (`hem::ps_eos_noroot`, which calls `amrex::Abort()` on the device) and every other `Abort` inside a kernel are no-ops there: a (rho, e) with no root on its branch, which stops the host at once with its message, is run through on the device with whatever the query leaves behind. Ground rule 17, failures abort, holds on the host only. This is how the device run went from step 450, where the Mac restart stops in `ctoprim`, to the blow-up at 483; the October run, on the same device, may well have run through such states for 55 ms. The remedy is a device-side failure channel (FUTURE_WORK §0 item 13): a per-launch error flag in device memory that the kernels set and the host reads after every sweep and stage, aborting with the count and the first cell, so a failure in a kernel is loud on the device as it is on the host; until it exists, every device result is read with this caveat.

## 7. J5: the production comparison on mode 6 at both orders (planned 30 November 2026, Marc's word)

J4 paired the order-4 path with the mode-2 relaxation to match the October run; that pairing had been tested once, on B5, and the run drifted (J4b reads which of its two novelties did it). The comparison is rebuilt on the production operator: `demo3_3d_L4_m6_o2` and `demo3_3d_L4_m6_o4`, the current deck (mode 6 by default) with the October run's geometry and physics otherwise (the 4 m domain and grid, `ps_mu = 0.2`, 55 ms, the arena size; the transverse term off under order 4, and off at order 2 too so that the two differ by the order alone), plotfiles every 10 steps and checkpoints every 50, on the device, the order-2 run first. Each run is watched from outside: a poll of the log every ten minutes that kills the run when its time step falls below $10^{-9}$ s and notes it, the scheduled guard's job (FUTURE_WORK §0 item 12) until the guard exists. The order-4 run starts only if J4b's order-4 mode-6 run kept the liquid's energy on its branch through its 500 steps.

Predictions: (1) the order-2 run completes to 55 ms at 7 to 12 s per level-0 step on the current code (the October run's 9.6), with the liquid's energy on its branch throughout; (2) the order-4 run completes to 55 ms at 3 times that rate, 50 to 80 hours, with no drift (the minimum liquid energy on the finest level above $-220$ kJ/kg at every plotfile); (3) at matched times the order-4 jet is the sharper (its axis pressure gradients steeper, its shear layer thinner by cells), its head within a few base cells of the order-2 run's; what it buys beyond that is Marc's to read from the pictures. Falsifiers: an abort or a watchdog kill in either, a drift in the order-4 run, or the order-4 rate above 60 s per step.

**J4b, run (b) and the seed located (30 November, 16:50).** Run (b), order 2 with mode 2 on the current code, ran its 500 steps past J4's blow-up step with its time step intact (2.1 s per level-0 step), its trace-liquid slot ranging from $-1992$ to $+6911$ kJ/kg on the finest level as the October run's did, its vapour sound. So each novelty alone survives and only the pairing of the order-4 path with mode 2 blows up. The seed, from the Mac: a restart from the step-450 checkpoint under order 4 with mode 2 stops in `ctoprim` during coarse step 451 (level-2 substep 1804), the no-root abort now naming its cell (the host-only instrument `hem::hem_diag`): $(116, 118, 159)$ on level 2, $x = 0.455$ m, 13 cm off the axis, the jet's edge, where the run blew up 32 steps later; the order-2 restart from the same checkpoint makes no such state in five steps. The cell tracer (`ps_trace_cell`, follow-up 24's instrument) on that cell gives the sequence:

1. At the entry of substep 1802 the cell is two-phase with $\alpha_1 = 0.27$, $m_1 = 9.0$ kg/m³, so a "liquid" at $\rho_1 = 33$ kg/m³ with $e_1 = -382$ kJ/kg: a trace that grew to Independent by volume fraction and mass alone, carrying the host-slaved slot's meaningless energy and a density no liquid has. The floor pass (B) raises $e_1$ to $-93$ kJ/kg, the dome's lever-rule energy at that density and the floor temperature: the floor acts on a phase that is Independent by $(\alpha, m)$ and unreachable on its branch, the fourth door of follow-up 23.
2. The three order-4 stages of 1802 each remove 70 to 211 % of the phase's mass as a rate times the stage's step ($d m_1 = -6.3, -5.6, -5.8$ on $m_1 = 9.0, 2.7, 6.0$); the stage combination keeps $m_1$ positive ($3.1$ at the end) with $e_1 \approx -103$ kJ/kg and $\rho_1 = 12.6$.
3. After the step the floor raises $e_1$ to $+92.5$ kJ/kg (at $\rho_1 = 12.6$ the floor's auto surface is the vapour side of the dome), and the mode-2 relaxation (C) then exchanges energy between the phases on that basis: $e_1$ to $+560$ kJ/kg, $e_2$ from $157$ to $113$ kJ/kg.
4. In substep 1803's first stage the hydro removes 395 % of $m_1$ ($d m_1 = -12.3$ on $3.1$) and 26 % of $m_2$: $m_1 = -9.2$. The vanish fold sets phase 1 to nothing and gives phase 2 the mixture's mass ($15.08$ kg/m³) and the mixture's energy, which the stage left at $-96$ kJ/kg for a vapour: the no-root vapour host. On the host `ctoprim` stops there; on the device it ran on.

Two defects, both design items for Marc: (a) the order-4 phase-mass flux is not positivity-preserving at a depleting minority phase (a stage rate several times the cell's content, where the second-order upwind fluctuation cannot remove more than a cell holds at CFL below one); (b) the floor and the mode-2 thermal relaxation act on a liquid slot that is Independent by $(\alpha, m)$ but has no state on its branch, so the energy they write is on no surface. Mode 6 refuses such a cell at its band gate, which is why run (a) survived; the order-2 flux keeps $m_1$ positive, which is why run (b) did. Neither pairing is fixed by the other's presence, and the October run's survival on mode 2 rests on the order-2 flux alone. The §7 comparison on mode 6 at both orders is the right one to run, with (a) on the watch list for the order-4 run (its watchdog stands).

**J5, both orders read (4 December 2026).** The order-2 run (`demo3_3d_L4_m6_o2`) completed to 55 ms (level-0 step 7143) with no drift and no watchdog kill, $7.74\times10^{10}$ cell-updates summed over the three levels' subcycled sweeps: prediction (1) holds. The order-4 run (`demo3_3d_L4_m6_o4`, device, 1 rank, checkpointed as `gpu_full`) ran past J4's step 483 and past J4b's seed cell's failure with its mass-positivity limiter on (follow-up 27, `ps_wp_mass_pos=1`) and mode 6, but blew up later: by step 1450 ($t \approx 10$ ms) a level-0 plotfile diff against step 1400 (clean) shows dozens of cells corrupted in a contiguous patch near the jet orifice ($i \approx 19$–$28$, $j \approx 32$–$39$, $k \approx 19$–$27$ of the $256^3$-scale level-0 grid, $x \approx 0.3$–$0.44$ m): several snap to full phase purity ($\alpha_1$ exactly 0 or 1), every cell that lands on $\alpha_1 = 1$ (fully liquid) sits at exactly 216.592 K, CO$_2$'s triple-point temperature (`ps_temp_floor`), and the complementary cells read 2800 to 5000 K and up to $6.5\times10^7$ Pa against a physical 280 K, $2\times10^6$ Pa. By step 1800 the time step has collapsed to $1.6\times10^{-220}$ s (the run logged on, unguarded, exactly as J4 did; prediction (2) refuted, and the watchdog's 10-minute poll is what eventually caught it). A host restart from the pre-corruption checkpoint (`chk_gpufull01400`, 32 Mac ranks, cell-traced at `ps_trace_cell`) reproduced none of it through step 1451: a different domain decomposition diverges the trajectory before the event, so a host restart cannot be used to bisect this one.

A device restart of the production binary itself — the same CUDA build, the same single rank, the same decomposition, restarted from the same `chk_gpufull01400` — also reproduced none of it: clean through step 1460 at 5-step plotfile cadence (every field in the corrupted patch's level-2 footprint stayed in its physical range), and a second such restart ran clean all the way to step 2000, dt a healthy $7.5\times10^{-6}$ s throughout, at the exact step (1800) where the original run's own continuation had already collapsed to $1.6\times10^{-220}$ s. Identical binary, identical checkpoint state, identical rank count and box decomposition, opposite outcomes: the only thing that can differ between two such device runs is kernel-level floating-point order. `PSAMR.ps_det_reflux=1` (the fix for FUTURE_WORK §0 item 4's reflux-atomics spread) is the default and was active in both restarts, so this is a different, so far unidentified, source of device nondeterminism, not item 4's. The jet-orifice blow-up is therefore not a fixed function of the checkpoint state and the code — it is a chaotic trigger: round-off-level noise alone decides, near this phase-vanishing event in the resolved shear layer, whether the run survives or collapses. This is a different defect from J4b's (a)/(b): those were deterministic, found and reproduced on the host every time from the step-450 checkpoint; this one a faithful restart from the pre-event checkpoint could not reproduce even once in 1460 attempted steps. Open: the mechanism by which the order-4 reconstruction paired with the mass-positivity limiter narrows the stability margin near a vanishing phase in a sheared region to below round-off; FUTURE_WORK §0 item 15.

**J5 order 4, the chaotic reading withdrawn (7 December 2026).** The two device restarts above did not run the original's scheme. The original was launched with ten settings on its command line (`ps_wp_order=4`, `rk_order=3`, `ps_wp_mass_pos=1`, `ps_x3f_order=2`, `ps_rk_project=1`, `ps_strang=1`, `do_mol=1`, `cf_interp=quartic_limited`, `ps_mu=0.2`, `geometry.prob_hi = 4.0 1.0 1.0`); the restarts added only `amr.n_cell` and `stop_time`, so they ran the inputs file's order-2 defaults from the order-4 checkpoint. They are byte-identical to each other on all three levels at steps 1420, 1440 and 1460. A restart with the original's settings (`demo3_3d_L4_m6_o4_gpu_faith`, same binary, one rank) repeats the original's time steps to every printed digit from step 1401 to 1429, including a fall by a factor of 7 at step 1425, the event's first step; the level-0 diff from step 1420 to 1430 puts the damage at $i = 21$–$26$, $j = 33$–$37$, $k = 21$–$25$, inside the patch above, with the same signature. The blow-up is deterministic and reproducible from a checkpoint; there is no evidence of device nondeterminism. The host restart above probably lacked the settings too and is not evidence either way. The folder `demo3_3d_L4_m6_o4_poslim_test` the original restarted from no longer exists, and the original's launch line was not saved; the faithful settings were read from its `job_info`. Next, planned in `docs/PLAN_high_order.tex` follow-up 31: a device restart from `chk_faith01420` with a plotfile every step, then a one-rank host restart from the same checkpoint. FUTURE_WORK §0 item 15.

**J5 order 4, the device refusal located (7 December 2026).** C1 (device, a plotfile every step) puts the first hot cells in step 1424 under level-0 cells $i = 22$–$24$, $j = 33$–$36$, $k = 22$–$24$; C2 (Mac host, 16 ranks, from `chk_c101422`) passes steps 1424 and 1425 clean. C3, a device replay from `chk_c101422` under the device failure channel (FUTURE_WORK §0 item 13), repeats the original's time steps and stops in step 1424, level-2 substep 5694, after hydro stage 1: ctoprim refused the valid level-2 cell $(96,140,94)$ (under $(24,35,23)$), vapour branch, $\rho_2 = 42.81$ kg/m³, $e_2 = -128\,733$ J/kg, below the branch's coldest reachable state; 25 refusals in all, the rest from the face solves reading the same cell. The cell's low-$i$ neighbour is a coarse-fine ghost filled from level 1. The reaction's five checks in that substep passed, so the bad state was written without an aborting query on it. Next (D1, `docs/PLAN_high_order.tex` follow-up 31): the cell tracer on the device, and a traced replay.

**J5 order 4, the operator located (8 December 2026).** D1 to D3 (`docs/PLAN_high_order.tex` follow-up 31): the event cell's mixture energy is broken in hydro stage 1 of level-2 substep 5693 (112 957 to $-3.4\times10^{13}$ J/kg); the reaction only spreads it and the floor cuts $e_2$ to the refused $-128\,733$ J/kg. The one input that differs from the host is a round-off liquid mass, $8.7\times10^{-20}$ against exactly 0, in the low-$i$ coarse-fine ghost, which carries a liquid energy of $-413$ J/m³ on both (to five digits). Planted in a host replay, it reproduces the device's failure (the stage-1 mixture energy to five digits). D4 named the term: the order-4 reconstruction pairs the neighbours' liquid density (226 kg/m³ at the ghost's edge) with the ghost's own liquid energy ($-3.7\times10^{21}$ J/kg), and the edge test admits it because it is finite. D5, the edge test (`PSAMR.ps_wp_edge_domain=1`, Marc's choice): the device replay passes the event and runs to step 1450 with no refusal (8 Dec); the reference set is bitwise at both dial values. The residue also occurs on the host (audit, `docs/AUDIT_fu31.md`); the ghost remedy and the dial's default are Marc's. FUTURE_WORK §0 item 15.

## 8. J5: the order-2 against order-4 comparison (planned 14 December 2026, Marc's word)

**What there is.** Order 2: `demo3_3d_L4_m6_o2` on peart, complete to 55 ms (level-0 step 7143), a plotfile every 10 steps (716 of them, 7.7 µs per step on average, so a plotfile every 77 µs). Order 4, in three pieces of code:

| Steps | Where | Code | Plotfiles |
|---|---|---|---|
| 0 to 1400 | `demo3_3d_L4_m6_o4_gpu_full` (if its plotfiles are still there) | the original, before follow-up 31's edge check (`ps_wp_edge_domain`, default 1 since then) and follow-up 33's dials | every 10 steps |
| 1422 to 2000 | `demo3_3d_L4_m6_o4_g33l`, `plt_on*` | `c50c9e02`, dials on on the command line | every 100 steps |
| 2000 to 55 ms | `demo3_3d_L4_m6_o4_g33r`, `plt_r*` (running) | the same binary and settings | every 500 steps |

Before step 1425 the original run is clean (the event at 1425 came from a round-off ghost, follow-up 31), so its plotfiles stand as order-4 results; the change of code at 1422 is recorded beside every pair it touches.

**Pairing.** Each order-4 plotfile is paired with the order-2 plotfile nearest in time, at most 39 µs away, and the gap is printed with the pair. Nothing is interpolated. The jet head moves at most a few hundred m/s, so 39 µs is at most about 1 cm, under one base cell (1.56 cm): small against the tolerance of prediction (3) below.

**What is measured, per pair.** All from the finest level covering the place measured (level 2, cells of 3.9 mm; the jet radius 0.05 m is 13 such cells), read only where needed (the probe lines and the boxes they cross), not the whole level:

1. *Head position*: the largest $x$ on the axis ($y = z = 0.5$) at which the axial velocity exceeds 5 % of its maximum along the axis.
2. *Axis pressure gradient*: the largest $|\partial P/\partial x|$ along the axis.
3. *Shear-layer thickness*: at $x = 0.25$, $0.5$ and $1.0$ m (each station used only once the head has passed it), the radial distance between 90 % and 10 % of the centreline axial velocity on the $y$ line through the axis, in level-2 cells; the same on the $z$ line as a check of symmetry.
4. *Liquid state*: the minimum and maximum liquid energy $e_1$ over the cells where the liquid is Independent ($\alpha_1 > 0.02$) on the finest level; trace cells are left out, their energy slot being carried and never read (section 6, the correction of 30 November).
5. *Inventory*: the liquid mass $\int \alpha_1 \rho_1 \, dV$ over the domain.
6. *Cost*: the wall time per level-0 step and the cell-updates summed over the levels, from the run logs.

**The measures' own floor.** At steps 1500 to 2000 the order-4 run exists twice, dials on (`plt_on`) and dials off (`plt_off`), the same scheme up to round-off amplified by the flow (their time steps differ by 4 % at step 1500). Measures 1 to 5 on that pair give the noise floor: a difference between the orders counts only where it is larger than the on/off difference at the same step. The script is checked first on an order-2 plotfile against itself (every difference 0).

**Predictions.** (Prediction (2) of section 7, a complete order-4 run in 50 to 80 hours, already failed as first launched; the restart is the second attempt.)

- (a) The order-4 restart reaches 55 ms with no device failure and no time-step collapse, its liquid energy on its branch: measure 4 for the Independent liquid above $-220$ kJ/kg at every order-4 plotfile, as for order 2.
- (b) Head: the two orders' heads within 3 base cells (4.7 cm) of each other at every pair (section 7's "a few base cells").
- (c) Sharpness: at every station and time where both shear layers are resolved (thicker than 2 level-2 cells in both runs), the order-4 shear layer is thinner, and the order-4 axis pressure gradient is the larger, each by more than the on/off floor.
- (d) Inventory: the two liquid masses within 10 % at every pair; a bigger difference is a finding to read, not a failure.
- (e) Cost: order 4 at most 60 s per level-0 step on the device (section 7's falsifier), and between 2 and 4 times order 2's time per step from the same logs.

**Falsifiers.** (a) a device failure, a collapse, or an Independent liquid below $-220$ kJ/kg; (b) heads more than 3 base cells apart at any pair; (c) the order-4 layer thicker, or its gradient smaller, beyond the floor at most stations and times (one or two exceptions near the head, where the layer is still forming, are noted and not counted); (e) order 4 above 60 s per step. What the sharper jet buys beyond these is Marc's to read from the pictures.

**How.** A new script, `Exec/CO2_PipeBreak/j5_compare.py`, built on `pf3d.py`'s reader with level and region selection added. It runs on peart, where the plotfiles are, and takes a list of order-4 plotfiles, finds each one's order-2 partner by time, and prints one line per pair: the times and gap, measures 1 to 5 for each order, and the on/off floor where one exists. First on the plotfiles already on disk (steps up to 2000, about 13.7 ms), then again as the restart writes. GPU implications: none; it is post-processing on plotfiles. Disk: the order-2 plotfiles stay until the pairs are chosen; then all but the paired ones and every 100th can go (about 300 GB).

**The script's self-check (14 December 2026, Mac).** `j5_compare.py pairs` with the Mac's own order-4 plotfiles (`~/src/PSAMR-trial/fu33/long`, steps 1440 to 1500, dials on) given as both orders: every pair at gap 0, every difference 0, and about 0.6 s per pair. One reading before any comparison: the coldest Independent liquid is $-227$ kJ/kg at step 1440 and $-236$ at 1500, in a cell with $\alpha_1 = 0.022$ to $0.023$ (just above the Independent threshold) and $\rho_1 = 1240$ to $1260$ kg/m³, a dense liquid. So prediction (a)'s bar of $-220$ kJ/kg, set in section 7 from J4's drift and not from the liquid branch, already fails on clean order-4 plotfiles. The bar is left as written; the first peart pass prints the order-2 run's own minimum at the same times, and Marc decides whether (a) is read against that instead. A shear-layer side reads `nan` where the velocity on that side does not fall below 10 % of the line's maximum inside the domain, or never reaches 90 % of it; the mean is over the sides that read.

**First pass, read (14 December 2026; peart, `j5_pairs_1500_2000.txt`).** Six pairs, order-4 steps 1500 to 2000 (13.7 ms), gaps 1 to 29 µs, the dials-off run as floor.

- (b) head: **refuted.** The order-4 head trails by 8 base cells at step 1500, growing to 17 (0.27 m) by 2000; floor 0 to 1 cell. The order-4 axis velocity peaks higher (365 to 410 m/s against about 350).
- (c) sharpness: **half refuted.** The steepest axis pressure gradient is 2.2 to 3.1 times the order-2 one (floor under 5 %), but it sits at $x = 0.137$ m against $0.150$: the near-orifice shock structure differs, not only its sharpness. The shear layer at $x = 0.25$ m, both on level 2, is *thicker* at order 4 at every time, by 1.1 to 1.3 cells (floor 0); at 0.5 m thicker by 0.1 to 3.1; at 1.0 m the two runs refine it differently (order 4 on level 1), so that station does not compare. A reading, not shown: the deck's viscosity (`ps_mu = 0.2`) sets the layer, so a higher order cannot thin it, and this half of (c) was ill-posed.
- (d) inventory: **holds**, 0.4 to 1.0 % apart (above the floor of 0.02 to 0.2 %).
- (e) cost: **holds**, 14.8 s per level-0 step at order 4 against 4.50 at order 2: 3.3 times.
- (a) the liquid: the order-2 run's coldest Independent liquid stays near $-157$ kJ/kg at $\rho_1 \approx 1055$ kg/m³; the order-4 run's is $-236$ to $-262$ at $1260$ to $1310$, and at step 1900 (dials on) and 1700, 1900, 2000 (dials off) a "liquid" at $\rho_1 = 450$ to $520$ kg/m³, near CO$_2$'s critical density, with $e_1 = -350$ to $-381$ kJ/kg, in cells with $\alpha_1$ just over 0.02. The order-2 run makes none. Whether these are reachable states is for an equation-of-state check.

**The two runs do not differ by the order alone** (their plotfiles' `job_info`). The order-2 run was built from `97d9a2b1` (27 November), the order-4 one from `c50c9e02` (11 December), with every fix of follow-ups 26 to 33 between them (the ghost fold, the corridor post-check, the resync trip, the edge check, the two dials). Settings that differ besides the order's own (`ps_wp_order`, `rk_order`, `ps_x3f_order`, `do_mol`, `cf_interp`, `ps_wp_mass_pos`): `ps_strang` 0 against 1 and `ps_rk_project` 0 against 1, which change how the relaxation and phase change couple to the flow. The viscosity and the geometry are the same. So none of (b), (c), (d) or the liquid finding can yet be put on the order: section 7's "differ by the order alone" was intended and not achieved.

**Next (planned, not run): order 2 on the same code and settings.** The order-2 deck from step 0 with the order-4 run's binary (`c50c9e02`, from `demo3_3d_L4_m6_o4_g33`), `ps_strang=1`, `ps_rk_project=1` and both dials at their defaults, the order's own settings at order 2's values, a plotfile every 10 steps, to 13.7 ms (about 1800 steps, about 2.5 hours on one GPU at order 2's 4.5 s per step) and then on to 55 ms if Marc wants. Predictions, each deciding where a difference comes from: if the head lag is the order's, the new order-2 head stays within 3 base cells of the old order-2 head and the order-4 lag remains; if it comes from the splitting, the projection or the code, the new order-2 head moves to within 3 cells of the order-4 head. The same for the near-critical liquid: present in the new order-2 run means not the order's. GPU implications: the order-4 restart holds the GPU; the run waits for it or uses a second device.

**Earlier pass, read (14 December 2026; peart, `j5_pairs_0950_1400.txt`).** Ten pairs from the original order-4 run (`gpu_full`, steps 950 to 1400, 6.9 to 9.8 ms; older code, no floor), gaps 0.6 to 34 µs. The same picture, earlier: the order-4 head trails by 4 to 11 base cells, growing with time and joining the 8 to 17 of the first pass; the axis gradient 1.7 to 3.2 times steeper, again at $x = 0.133$ to $0.141$ m against $0.148$ to $0.152$; the shear layer at 0.25 m equal or thicker by up to 1 cell; inventory within 0.5 %. The liquid finding is stronger here: at every one of the ten plotfiles the coldest Independent "liquid" has $\alpha_1 = 0.09$ to $0.38$ and $\rho_1 = 29$ to $47$ kg/m³ (a vapour's density) with $e_1 = -320$ to $-487$ kJ/kg, and the hottest reaches $+86$ to $+203$ kJ/kg; the order-2 run's Independent liquid stays within $-155$ to $-30$ kJ/kg at $\rho_1 \ge 1024$. That is J4b's seed state (section 6: a liquid at $\rho_1 = 33$, $\alpha_1 = 0.27$, $e_1 = -382$) present throughout the order-4 run, not only at its failure; the later code (`c50c9e02`, first pass) shrinks it to near-critical densities at some plotfiles without removing it. The confound of the first pass applies here too (the splitting and the stage projection differ), so the planned order-2 run on the order-4 settings also decides whether this state is the order's.

**The order-2 rerun on the order-4 run's code and settings, read (15 December 2026; peart, `demo3_3d_L4_m6_o2_same`, `j5_same_vs_old.txt`, `j5_o4_vs_same.txt`).** Run from step 0 to 14 ms (step 1784) with the order-4 run's binary (`c50c9e02`), `ps_strang=1`, `ps_rk_project=1` and the stall dial at 1e-6, the order's own settings at order 2's values; no failure, no abort. It died once silently mid-step at step 1768 (with the order-4 restart, at different times, no message; most likely the terminal sessions they were launched from) and was restarted from its step-1500 checkpoint; both runs are now launched detached on peart.

- Against the old order-2 run (`97d9a2b1`, splitting and projection off), at nine times from 1.7 to 12.6 ms with gaps under 6 µs: the heads at the same cell every time (0 base cells), the axis gradients within 5 % and at the same place, the shear layers within 0.1 cell at every station, the inventories within $3.5\times10^{-4}$, the coldest Independent liquid within 1.3 kJ/kg at the same density ($\rho_1 \approx 930$ to $1065$ kg/m³). The code of follow-ups 26 to 33, the splitting and the stage projection together move the order-2 jet by nothing these measures see.
- Order 4 against the new order-2 run: every difference of the first two passes again, to the digit in most places: the head trails by 4 to 11 base cells (950 to 1400) and 8 to 17 (1500 to 2000), the gradient 1.7 to 3.2 times steeper at $x \approx 0.14$ against $0.15$, the shear layer at 0.25 m thicker by 0 to 1.3 cells, the inventory within 1.1 %; the new order-2 run makes no vapour-density or near-critical "liquid".

So both falsifiers of the plan above fire on the side of the order: the head lag, the moved near-orifice shock and the vapour-density liquid belong to the order-4 path, not to the splitting, the projection or the code between the two builds. "The order-4 path" here is the six settings that come with it (`ps_wp_order=4`, `rk_order=3`, `ps_x3f_order=2`, `do_mol=1`, `cf_interp=quartic_limited`, `ps_wp_mass_pos=1`); these runs do not say which of them does it. Which jet is closer to the converged one is not shown by either: that needs a finer grid. No code change.

**The order-4 run to 55 ms, read (16 December 2026; peart, `demo3_3d_L4_m6_o4_g33r/j5_pairs_g33r.txt`).** The restart (`c50c9e02`, from `g33l/chk_on02000`, relaunched once after a silent stop at 15.5 ms) reached 55 ms at step 8393 (order 2: 7143), with no fail, abort or NaN line in either log, and no time-step collapse: the step stays between 5.8 and 7 µs (median 6.5 µs) apart from the final step clipped to 55 ms. 20.4 s per level-0 step, sharing the GPU with section 9's queue most of the time. Thirteen pairs against the old order-2 run, every 500 order-4 steps, gaps under 40 µs (no floor at these times):

- Head: the lag keeps growing after section 8's 17 cells: 21 base cells at 16.9 ms, 32 at 26.6, 42 (0.66 m) at 33.0. The order-2 head reaches the end of the domain (3.99 m) by 36.2 ms; order 4's by 45.9 ms (between 42.6 and 45.9), after which the measure reads 0 and says nothing. Order 4 takes about 7 to 10 ms longer to cross 4 m.
- Axis gradient: 1.9 to 3.4 times order 2's at every pair, at $x = 0.133$ to $0.145$ m against $0.152$ (at 55 ms the order-4 maximum moves to 0.33 m); order 2's stays at 1.6 to 1.8e8 Pa/m throughout.
- Inventory: order 4 holds 1.2 to 1.7 % less while both heads are in the domain; after the order-2 head leaves, order 2's mass grows at about half the inflow rate, order 4's keeps growing at about the inflow rate to the end (4.80 kg against 4.08 at 55 ms, +18 %). Whether order 4 lets mass out of the far boundary later, or less, is not measured here.
- (a): no device failure, no collapse: **holds**. The $-220$ kJ/kg bar **fails at every plotfile**, as the self-check foresaw: the coldest Independent liquid is $-223$ to $-239$ kJ/kg at $
ho_1 = 1230$ to $1266$ kg/m³ (mixture temperatures 294 to 407 K, pressures 3.1 to 4.8 MPa), and at 4 of 13 plotfiles (23.4, 33.0, 42.6, 45.9 ms) a near-critical "liquid" at $
ho_1 = 431$ to $479$ kg/m³ with $e_1 = -362$ to $-381$ kJ/kg. Order 2's stays at $-151$ to $-157$ kJ/kg, $
ho_1 \approx 1045$ kg/m³, 243 to 254 K, about 2 MPa, at every plotfile. The near-critical cells are the mass limiter's (section 9, R5); the dense hot liquid is present with or without the limiter (R5).
- (e): **holds** (20.4 s per step against the 60 s limit).

No code change. GPU implications: none.

## 9. J5: which of the order-4 settings moves the jet (planned 15 December 2026, Marc's word)

Section 8 put the head lag, the moved near-orifice shock and the vapour-density liquid on the order-4 path: six settings switched together. How they hang together, from `docs/RUNNING.md` and the code: `ps_wp_order=4` needs `do_mol=1` (it aborts otherwise); `rk_order=3` needs `do_mol=1`; `ps_wp_mass_pos` acts only under `ps_wp_order=4`; `ps_x3f_order` (the relaxation sub-step: 1 backward Euler, 2 two-stage SDIRK) and `cf_interp` stand alone. The deck's CFL (0.3) is within the bound of every combination.

**Runs.** Five runs from step 0 to 10.5 ms (order 2's step 1320, where order 4 trails by 8 base cells), on peart with the order-4 run's binary (`c50c9e02`), every other setting as in the order-2 rerun of section 8 (`demo3_3d_L4_m6_o2_same`, called *base* below), a plotfile every 20 steps (at most 80 µs between a pair, about one base cell of head travel), a checkpoint every 250, launched detached, one after another in a single queue beside the running order-4 restart. Four switch one setting of the order-4 path on in base; the fifth switches one off in the order-4 path:

| Run | Change | Alone on the GPU |
|---|---|---|
| R1 | base + `cf_interp=quartic_limited` | about 1.7 h |
| R2 | base + `ps_x3f_order=2` | about 1.7 h |
| R3 | base + `do_mol=1` (Heun, `rk_order=2`) | about 2 to 3 h |
| R4 | base + `do_mol=1 rk_order=3` | about 2.5 to 4 h |
| R5 | the order-4 path with `ps_wp_mass_pos=0` | about 6.5 h |

Beside the order-4 restart each takes up to twice as long: the queue is about a day. Disk: about 70 plotfiles of 0.5 GB per order-2 run and 80 for R5, about 180 GB in all, removed once read.

**Measures.** `j5_compare.py pairs` of each run against base at every 200th step (and R5 against the order-4 plotfiles at the same times where they exist), the floor being section 8's: base against the old order-2 run moved the head by 0 cells and the gradient by under 5 %.

**Predictions.** (1) R1 to R4: each head within 3 base cells of base's at every pair, the axis gradient within 20 % of base's, no vapour-density or near-critical liquid (no Independent liquid below 900 kg/m³): none of the four settings alone moves the order-2 jet. The reading if this holds: the lag and the shock are the order-4 reconstruction's (`ps_wp_order=4`), the only setting not switched alone, since it cannot run without `do_mol=1`. (2) R5: the head and gradient within 3 cells and 20 % of the order-4 run's (the limiter acts on a few trace cells, not the jet), but the vapour-density liquid changes: either it goes (the limiter makes it) or it stays and the run fails as J4 did (the reconstruction makes it and the limiter was holding it). Falsifiers: (1) any of R1 to R4 moving the head by more than 3 cells toward order 4's, or making liquid below 900 kg/m³, names that setting as a cause; (2) R5's head more than 3 cells from order 4's names the limiter as part of the lag.

GPU implications: none for the code; the runs share the one GPU with the order-4 restart (memory 24 GB each of 98).

**Results (16 December 2026; queue 15 Dec 09:14 to 16 Dec 07:24 on peart, binary `c50c9e02`, beside the order-4 restart for all but the last hours).** All five runs reached 10.5 ms with exit 0 and no failed cells (R5 included: no J4-like blow-up). Pairs against base at every 200th step, 1.7 to 10.5 ms (later in time, R4 and R5 take fewer or more steps than base, so the nearest base plotfile is up to 40 µs away, about half a base cell of head travel):

| Run | Head − base (base cells) | Axis gradient / base | Coldest Independent liquid ρ1 (kg/m³) | Cost (s per level-0 step, GPU shared) |
|---|---|---|---|---|
| base | – | – | 927 to 1052 | – |
| R1 `cf_interp` | 0 at all 7 | 0.97 to 1.02, same x | 927 to 1051 | 6.1 |
| R2 `ps_x3f_order=2` | 0 at all 7 | 0.94 to 1.01, same x | 927 to 1053 | 5.9 |
| R3 `do_mol=1`, RK2 | 0 at all 7 | 0.90 to 1.03, same x | 923 to 1062 | 9.0 |
| R4 `do_mol=1`, RK3 | 0, then −1 from 3.3 ms, −2 at 10.5 ms | 1.11 to 1.27 (1.20 to 1.27 from 3.3 ms), same x | 925 to 1161 | 15.8 |
| R5 order 4, `ps_wp_mass_pos=0` | 0, −2, −1, 0 to 5.9 ms; −5, −5 at 7.2, 8.5 ms; −10, −9 at 9.8, 10.5 ms | 1.6 to 3.5 | 457 to 1319 | 20.5 |

Mass in the domain within 2.4e-3 of base for R1 to R4 and 2e-2 for R5, most of it the time gap between paired plotfiles; shear-layer widths within 0.2 cell for R1 to R3, within 1 to 4 cells either way for R4. R5 against the original order-4 run (`gpu_full`, 950 to 1400 steps, 6.9 to 9.8 ms): head −3 to +1 base cells; the axis gradient maximum lies between 3.2e8 and 6.3e8 Pa/m in both runs but the pairwise ratio swings 0.56 to 1.51; and the vapour-density liquid is gone: order 4 carries Independent liquid at ρ1 29 to 47 kg/m³ at every one of those ten plotfiles, R5 at none of them (its coldest liquid there is 457 to 1312 kg/m³, near-critical at two of them).

**Read.**
- Prediction (1) holds for R1, R2 and R3: the coarse-fine interpolation, the two-stage relaxation and method-of-lines stepping with RK2 each leave the order-2 jet where it was (head 0 cells, gradient within 10 %, no liquid below 900 kg/m³).
- For R4 it holds on the head (1 to 2 cells behind, within 3) and on the liquid, and fails narrowly on the gradient: 1.20 to 1.27 times base's from 3.3 ms on, at the same place, against the 20 % limit. RK3 alone gives a small part of the order-4 change, in the same direction (head behind, gradient steeper), about a tenth of it on the head and a fifth on the gradient.
- Prediction (2) holds on the head (within 3 cells of order 4's at all ten pairs) and on the liquid change, in its first branch: with the limiter off the vapour-density liquid goes and the run does not fail. The limiter `ps_wp_mass_pos` makes the vapour-density liquid; it does not hold off a failure. The gradient part (within 20 % of order 4's) fails pairwise, but the two runs share the same range and the same place, so the reading is a noisy maximum, not a different jet.
- So: the head lag and the moved shock are the order-4 reconstruction's (with RK3 adding a small part in the same direction); the vapour-density liquid is the mass limiter's. Which jet is nearer convergence is still not shown.
- New, not yet looked at: without the limiter, R5's coldest Independent liquid sits at 1230 to 1320 kg/m³ in cells whose mixture temperature is 290 to 427 K and pressure 3 to 5 MPa, and at two plotfiles near-critical density (457 and 514 kg/m³) as in the order-4 run's later times. Base never has it. Cost: RK3 is 1.8 times RK2 on the same reconstruction (three stages against two, and a smaller step), and R5 is 3.4 times R1, matching section 8's 3.3.

GPU implications: none; no code change.

## 10. J5: the "hot dense liquid" of order 4, surveyed (16 December 2026, Marc's word)

Sections 8 and 9 called the coldest Independent liquid of the order-4 runs a "dense hot liquid" (ρ1 1230 to 1320 kg/m³, $e_1 \approx -230$ kJ/kg, mixture temperature 290 to 430 K, 3 to 5 MPa). Read-only survey of the plotfiles; no runs. Two new scripts:
- `Exec/CO2_PipeBreak/liq_dump.py`: every Independent-liquid cell ($\alpha_1 > 0.02$, uncovered, every level) with its phase densities and energies.
- `Exec/CO2_PipeBreak/liq_xmass.py`: all liquid mass ($\sum \alpha_1\rho_1\,dV$) in bins of $x$, split by $\alpha_1$.

Each phase is then inverted on its own branch with the solver's PR equation of state (`Exec/EOS_Surrogate/pr_eval re 1|2`). Nine plotfiles are surveyed: base, R1, R3, R4, R5 at 10.5 ms; the original order-4 run at 9.8 ms; order 4 and order 2 at 23.4 and 36.2 ms. One reference point: PR's saturated liquid at the triple point is 1230 kg/m³ at $e = -225$ kJ/kg.

**What the cells are.**
- **Cold, not hot.** On its own branch the liquid in these cells is at 233 to 245 K. The 290 to 430 K is the mixture temperature, which at $\alpha_1 \approx 0.02$ is the vapour's: the vapour has been heated by a shock above the 280 K of the reservoir and the ambient.
- **Reachable states.** Every liquid cell has a root on its branch, and its pressure equals the mixture pressure (2.9 MPa median).
  - Saturated liquid at 240 K is 1124 kg/m³, so these cells are slightly compressed liquid.
  - At most 9 cells per plotfile are below the triple point.
  - The exception is the original run (older code), which also has 1209 cells with no liquid root. These are section 8's vapour-density "liquid": the mass limiter's product, which the later code removes (section 9, R5).
- **Few and in one place.** There are 195 to 263 cells with ρ1 > 1100 kg/m³ in R5 and in every order-4 plotfile, and 35 in R4. Base, R1, R3 and order 2 at 36 ms have none.
  - All of them are at $x = 0.36$ to $0.54$ m and $r < 0.08$ m (the jet radius is 0.05 m), with $\alpha_1 = 0.021$ to $0.032$: traces just over the Independent threshold.
  - Order 2's liquid is nowhere colder than 255 K (1st percentile). The order-4 path's liquid matches order 2's up to $x = 0.36$ m and then cools to 233 to 245 K in this one region.

**Where order 4's liquid goes.**
- **The liquid core ends at 0.45 m.**
  - Order 2 keeps cells with $\alpha_1 > 0.02$ along the whole jet: 0.27 kg in them at 10.5 ms, about half of it beyond 0.54 m.
  - In R5 and in order 4 at 10.5, 23.4 and 36.2 ms the $\alpha_1 > 0.02$ cells stop at $x \approx 0.45$ m (0.12 kg in them).
  - R4 sits between: 0.23 kg, thinning beyond 0.8 m.
  - So the order-4 path has half as many Independent-liquid cells (83 000 against 200 000), and the cold dense cells are the last ones before the core ends.
- **No liquid is lost.**
  - The liquid mass in the domain agrees within 0.5 % at 10.5 ms (base 0.900 kg, R5 0.895) and 1.5 % at 36 ms (3.15 against 3.11).
  - Beyond 0.45 m the order-4 path carries the same liquid at $\alpha_1$ between $10^{-6}$ and 0.02: spread thinner, not evaporated.
  - At 36 ms order 4 holds more of it at 1.5 to 2 m and less at 3 to 4 m, the head lag again.

**Read.**
- The "hot dense liquid" is cold trace liquid, near its triple point, inside shock-heated vapour, at the downstream end of the order-4 liquid core. It is a reachable state of the model, not a broken one.
- The $-220$ kJ/kg bar of section 8 (a) fails on it because order 4's liquid cools nearer the triple point than order 2's ever does.
- It is not the mass limiter's: R5 has it.
- It comes with the order-4 reconstruction, which shortens the dense liquid core and spreads its liquid thinner. RK3 gives a small part of it (R4).
- **Not shown:**
  - why that liquid cools 10 to 20 K below order 2's coldest;
  - what the vapour does where the core ends (a shock at 0.4 m on the axis is suggested by the pressure, 2.9 MPa against 2.0 ambient, but not measured);
  - which spreading is nearer the converged answer.
- **Wording corrected.** Section 8's "the dense hot liquid is present with or without the limiter" and section 9's "dense liquid at 290 to 427 K" should read: cold (233 to 245 K) dense trace liquid in vapour at 290 to 427 K.

No code change. GPU implications: none.

## 11. J5: inflow, heat and the trace liquid's energy (16 December 2026, Marc's word)

Asked: is the order-4 jet correct? Sections 8 to 10 showed that it differs from order 2. They did not show which jet is right. This is a read-only survey of the existing plotfiles; no runs. Four new scripts, in `Exec/CO2_PipeBreak/`:
- `plane_flux.py`: mass flow through planes $x$ = const;
- `energy_survey.py`: domain mass, energy and gas above 285 K, by $x$;
- `hot_gas.py`: what that gas is, per level;
- `phase_energy.py`: each phase's mass and internal energy by $x$, plus a mass-weighted sample of the liquid wherever $\alpha_1 > 10^{-6}$, inverted on its branch with `pr_eval`.

**A correction first.** The "inventory" of `j5_compare.py` (sections 8 and 9) is the liquid mass, $\sum \alpha_1\rho_1\,dV$, not the total mass: 86 kg/s of liquid inflow times 10.5 ms is its 0.90 kg.

**Inflow: the same.** At all 13 paired times from 16.9 to 55 ms, both orders pass the same mass through the inlet plane:

| | Through the jet | Liquid | Total |
|---|---|---|---|
| Order 4 | 318.9 kg/s | 85.96 kg/s | 364.1 kg/s |
| Order 2 | 319.3 kg/s | 86.13 kg/s | 363.7 kg/s |

The same holds at 10.5 ms for base and R1 to R5, within 0.3 %. The flow through planes at 0.02, 0.05, 0.1 and 0.2 m agrees within 1 to 2 %. The head lag does not start at the inlet.

**Heat: order 4 makes hot gas.**
- At 55 ms the order-4 domain holds 61 kg of gas above 285 K (1.39 m³, 35 % of the domain, 64 % of it between 2 and 3 m). Order 2 holds 0.17 kg.
- That gas is jet fluid (liquid traces up to $\alpha_1 = 0.013$). It sits at ambient pressure (1.92 to 2.01 MPa), moves slowly (median 43 m/s) and lies mostly on level 0, at 285 to 295 K.
- The gas beyond 1.5 m is at 263 to 280 K in order 2 and 279 to 295 K in order 4. Nothing entering the domain is above 280 K, and expansion to 20 bar should cool the jet fluid, as order 2's does.
- The hot volume grows with time: 0.09 m³ in R5 at 10.5 ms, 0.71 at 36 ms, 1.39 at 55 ms.
- The order-4 domain holds 4.8 kg less mass at 55 ms (176.1 against 180.9 kg), as hotter gas at the same pressure is less dense.

**Where the heat comes from: the trace liquid's energy.** Each phase's internal energy, summed over the domain, by $x$:

| | Order 2, 55 ms | Order 4, 55 ms | Base, 10.5 ms | R4 | R5 |
|---|---|---|---|---|---|
| Liquid mass (kg) | 4.08 | 4.80 | 0.90 | 0.90 | 0.90 |
| Liquid mean $e_1$ (kJ/kg) | −141 | −341 | −133 | −178 | −281 |
| Liquid $e_1$ beyond 0.5 m | −135 to −143 | −345 to −352 | −136 to −143 | −185 to −207 | −319 to −321 |
| Vapour mean $e_2$ (kJ/kg) | 112.3 | 116.3 | 113.3 | 113.4 | 113.8 |
| Vapour $e_2$, 2 to 3 m | 112.3 | 118.7 | | | |

Up to 0.25 m the two orders agree ($e_1 \approx -100$ kJ/kg). From 0.25 to 0.5 m, where section 10's liquid core ends, the order-4 liquid energy falls, and the vapour energy rises downstream of that.

**What that liquid is.** The liquid is sampled by mass wherever $\alpha_1 > 10^{-6}$ (0.4 to 0.9 million cells) and inverted on the liquid branch. Recall that PR liquid at the triple point is $-225$ kJ/kg.

| Share of liquid mass | Order 2, 55 ms | Order 4, 55 ms | Base, 10.5 ms | R4 | R5 |
|---|---|---|---|---|---|
| at $\alpha_1 < 0.02$ | 94 % | 98 % | 70 % | 74 % | 87 % |
| below $-225$ kJ/kg | 0 % | 97 % | 0 % | 25 % | 76 % |
| below the triple point (rooted) | 0 % | 16 % | 0 % | 28 % | 66 % |
| **with no liquid root at all** | **0 %** | **81 %** | **0 %** | **0.4 %** | **13 %** |
| Mass-weighted $T_1$ of rooted trace liquid | 264 K | 57 K | 261 K | 223 K | 134 K |

The order-4 liquid with no root has $\rho_1 \approx 760$ kg/m³ at $e_1 \approx -350$ kJ/kg and $\alpha_1 \approx 0.004$, spread over 0.9 to 3.6 m. In every run the liquid with $\alpha_1 > 0.02$ is valid (255 to 275 K).

**Read.**
- **The order-4 jet is not correct.**
  - The liquid it carries below $\alpha_1 = 0.02$, which is almost all of its liquid downstream of 0.5 m, holds energies no liquid state of the model can have: 81 % of the liquid mass at 55 ms has no liquid root.
  - The vapour around it is correspondingly hotter, by 4 to 6 kJ/kg (7 to 15 K), and fills the downstream domain.
  - Between the phases energy is shifted, not lost: the liquid is down about 1 MJ against order 2, the vapour up about 0.7 MJ on less mass.
  - Order 2 makes none of this.
- **This is a defect, not a question of resolution.** The phase-energy split of trace liquid goes wrong on the order-4 path. The mass limiter is not the cause: R5 has it, with 13 % of the liquid rootless by 10.5 ms. Method-of-lines stepping with RK3 on the order-2 reconstruction already has part of it: R4 has 28 % of the liquid below the triple point.
- **The same class as follow-up 24.** That was a trace phase energy corrupted while the phase masses were right, there by the coarse-fine reflux.
- **Effect on the head lag not shown.** Whether the hot downstream gas (lower density, higher sound speed, less mass) causes the head lag, or only goes with it, is not shown.
- **Sections 8 to 10 read differently now.** The cold dense liquid of section 10 is the visible tip ($\alpha_1$ just over 0.02) of a corruption that is mostly below the Independent threshold, where `j5_compare` does not look.
- **Not located.** Which operator on the order-4 path lowers the trace liquid's energy (reconstruction, stage update, relaxation or reflux at fine-coarse faces) is not located.

No code change. GPU implications: none for this read. Every order-4 result on the jet (J4, J5) carries this defect until it is fixed.

## 12. J5: locating the operator that corrupts the trace liquid's energy (planned 16 December 2026, Marc's word)

Section 11 left one thing open: which operator on the order-4 path lowers the energy of the liquid below $\alpha_1 = 0.02$ and hands it to the vapour. This section is the plan to find it. It changes no code by itself; the instruments it proposes are named below and are Marc's to approve. The checks in 12.2 were made on the Mac while planning, with the binaries already in the tree, and are recorded so that the plan starts from them.

### 12.1 What the code says about a trace liquid's energy (read 16 December, tip `ae7425d1`)

- **What "trace" is.** A phase with $\alpha$ between `alpha_vanish` ($10^{-8}$) and `alpha_cond` (0.02) is in the Corridor regime (`PS_presence.H:97`). The relaxation and the stage projection share one gate (`PS_relax.H:112`, `ps_presence_relax_gate`): it admits a cell only if both phases are Independent, or one is in the upper half of the corridor ($\alpha \ge 0.01$). Below $\alpha_1 = 0.01$ nothing relaxes the liquid: no pressure work, no heat exchange. The floor skips it (`PS_floors.H:304`). The corridor projection resets its volume fraction only and leaves both phase energies (`PS_corridor.H:7` to `20`).
- **So a trace liquid's $e_1$ is whatever the transport made it, with nothing to pull it back.** An Independent liquid with the same transport error is pulled toward the vapour's temperature by the thermal leg within about `ps_theta_tau` (1 ms on this deck). This is why every run's liquid above 0.02 is valid and the damage shows only below. The plan does not assume the generator is specific to traces; it may act everywhere and only persist in traces.
- **How $e_1$ is formed.** $e_1 = \mathrm{UE1}/m_1 - \tfrac12|u|^2$, with $u$ the mixture velocity from the conserved momentum (`PS_state.H`, `PS_relax.H:179`). `UE1` is a non-conserved slot: its face flux is zero and it is advanced by a per-cell deposit (`PS_umeth.cpp:1843` to `1959`).
- **Who can write `UE1`, `m_1` or the momentum in a trace cell.**
  1. The hydro deposit of each stage: the face fluctuations $A^\pm$ of the HLLC solve (`PS_hllc.H:242`, `ps_star_state`), at order 2 the limited wave correction (Pass 2, from `PS_umeth.cpp:1565`), at order 4 the in-cell term (`PS_umeth.cpp:1898` to `1913`).
  2. At order 4 with `ps_wp_mass_pos=1`, the positivity limiter's scaling (`PS_umeth.cpp:1390` to `1441`).
  3. The viscous flux, which enters the momentum and `UEDEN` only (`PS_umeth.cpp:1831` to `1838`).
  4. The phase-energy resync (`PS_floors.H:120`, called once per reaction at `PSAMR_advance.cpp:706`, after a regrid at `PSAMR.cpp:1049` and after the average-down at `PSAMR.cpp:1542`): the defect $d = \mathrm{UEDEN} - (\mathrm{UE1}+\mathrm{UE2})$ is given to the phases by mass fraction (`PS_floors.H:190`).
  5. The Runge-Kutta stage combination (`PSAMR_advance.cpp:969` to `971`, linear) and the post-stage operators (`PSAMR_advance.cpp:912`: the vanish fold, and under `ps_rk_project=1` the mass resync and the projection, which the gate keeps off the cells below 0.01).
  6. The coarse-fine path: the stage ghost fill (`PSAMR.cpp:2124`, `rk_fill`, AMReX `fillRK` at line 2143 under three stages; FillPatch under Heun), the regrid interpolation, the average-down, the reflux with its energy co-move (`PSAMR.cpp:1249`). Each slot is interpolated on its own.
- **Which of these can move energy from the liquid to the vapour at fixed total.** The mixture total `UEDEN` is conserved and the phase masses are right (section 11), so the liquid can only lose what the vapour gains. Three channels do that:
  - **(X1) the exchange term $\Sigma$ of the phase-energy equations**: inside the HLLC star states at every face (both orders), and at order 4 also in the in-cell term, `sig1 = -u_bar (Y2b d(alpha1 P) - Y1b d(alpha2 P))` at `PS_umeth.cpp:1909`, with the cell's mean velocity and mean mass fractions against the differences of its two reconstructed edges;
  - **(X2) the resync**, when something has made $d \ne 0$: it splits $d$ by mass, so both phases get the same change per kilogram; it separates the phases only when the true owner of $d$ was one phase (the limiter's case, below);
  - **(X3) the relaxation and the projection**, for $\alpha_1 \ge 0.01$ only.
  Everything else (transport, interpolation, the kinetic-energy bookkeeping) changes $e_1$ without a matching opposite change in $e_2$.
- **The size of what is being looked for.** The liquid is 2.8 % of the mass at 55 ms (4.8 of 176 kg). A fall of 200 kJ/kg in the liquid is 5.6 kJ/kg of mixture, which is the measured rise of the vapour (4 to 6 kJ/kg). So an error of about 5 % of the jet's kinetic energy per unit mass ($\tfrac12 u^2 = 80$ kJ/kg at 400 m/s), put on the wrong phase, is enough. The defect does not need a large error; it needs a small error in the split that the liquid cannot dilute.
- **Section 6 read again.** J4b (30 November) saw the same drift in the first 300 steps (the finest level's trace-liquid minimum from $-78$ to $-403$ kJ/kg, the worst cell on the axis at $x \approx 0.14$ m) and withdrew it as "the design" because the slot is not queried. Section 11 shows that it matters all the same: the vapour is the remainder. The early onset and the place (the axis, 0.14 m) are evidence for this section.

### 12.2 Checks made while planning (Mac, llvm, 16 December; nothing committed)

All runs and readers are under `/private/tmp/claude-501/s/261054679990/scratchpad/s12/` (a scratch area: copy what is to be kept). Binaries: `Exec/CO2_RiemannSuite/PSAMR1d.llvm.TPROF.PS.PR.ex` and `Exec/CO2_ADV2D/PSAMR2d.llvm.TPROF.PS.PR.ex` (both built 14 December 08:59), `Exec/CO2_PipeBreak/PSAMR2d.llvm.MPI.PS.PR.ex` (11 December 09:00, before `ps_wp_pos_cont` and `ps_rk_project_stall` existed). Five settings throughout, named as in section 9: *base* (deck default, order 2, single step), *R3* (`do_mol=1`), *R4* (`do_mol=1 rk_order=3`), *R5* (`do_mol=1 rk_order=3 ps_wp_order=4`, limiter off), *o4* (R5 with `ps_wp_mass_pos=1`); on the 1-D and advection decks also *o1* (`ps_wp_order=1` under RK3). The liquid is inverted on its branch with `pr_eval re 1`.

| Check | What it is | Result |
|---|---|---|
| P1 | 1-D, vapour with a uniform liquid trace ($\alpha_1 = 4\times10^{-3}$, 256 cells, 1 ms): a shock tube 4 to 1 MPa; two streams colliding at $\pm250$ m/s; a double rarefaction at $\pm150$ m/s | No rootless or sub-triple liquid in any setting. The five settings agree on the liquid's mean $e_1$ within 0.5 kJ/kg (shock tube), 1.3 (rarefaction) and 2.5 (collision). |
| P2 | 1-D analogue of the jet: saturated two-phase at 280 K ($\alpha_1 = 0.05$) against vapour at 2 MPa with a $10^{-6}$ trace, 512 cells, 2 ms | Clean in all five; mean $e_1$ within 0.4 kJ/kg; the liquid front ($\alpha_1$ from 0.03 to $10^{-6}$ in two cells) carries no outlier. |
| P3 | `CO2_ADV2D`, uniform pressure and velocity (100, 100 m/s), no relaxation, a spotty liquid trace ($\alpha_1 = 0.004 + 0.006 \sin\sin$, cut at $10^{-6}$, largest 0.01), one period, $64^2$ | With a uniform $e_1$: exact in every setting, also with a fixed refined box in the middle (coarse-fine fill, reflux, average-down all preserve a uniform $e_1$ in a uniform flow). With $e_1$ varying over the spots ($-182$ to $-127$ kJ/kg): the mass-weighted mean is kept to 0.1 kJ/kg in every setting, but the range is not: o1 $-153$ to $-149$; R3 $-184$; R4 $-207$; base $-243$; R5 and o4 $-298$ (single level), $-324$ (refined box, `cf_interp=cons`), $-350$ with a maximum of $-87$ (refined box, `quartic_limited`). Mass below $-225$ kJ/kg: 0.7 % base, 0.2 % order 4. |
| P4 | P3's uniform-$e_1$ field with a pressure pulse (Gaussian, +50 %), advection speed 141 m/s, 10 ms, with and without the relaxation | Mean $e_1$ kept within 0.2 kJ/kg (1.6 with the relaxation and its small mass transfer). Range: base $\pm1$, R5 $-6$/$+4$ kJ/kg. |
| P5 | P4 at two advection speeds, 0 and 424 m/s (300, 300), 5 ms: the same physics in two frames | At rest every setting keeps $e_1$ within 2 kJ/kg. At 424 m/s: o1 exact; R3 $\pm1$; R4 $-4$/$+3$; base $-9$/$+13$; R5 $-24$/$+16$ kJ/kg. **The spread of the trace's $e_1$ grows with the speed of the frame on every path above first order, most at order 4.** The mean is still kept. |
| P6 | The jet in 2-D (`inputs.satjet_demo3`, `ps_mu=0.2`, 4 m x 1 m, base 256 x 64, three levels: J5's cell sizes), no inlet noise | base to 10.5 ms: liquid mean $e_1$ $-133.9$ kJ/kg (the 3-D base: $-133$), 0 % below $-225$, tails from $-579$ to $-9$ in a negligible mass. R3 to 9.0 ms and R4 to 7.5 ms: the same as base at the same times ($-128.2$ against $-128.2$ at 7.5 ms): **R4's part does not show in 2-D by 7.5 ms.** R5 and o4 reached only 3 ms in the ten minutes allowed (0.1 % below $-225$): the 2-D order-4 answer is not known. |

What these say:
- The simplest forms are ruled out on the Mac: a trace crossing a shock or a rarefaction in 1-D, a liquid front in 1-D, a uniform trace energy crossing a refined box in a uniform flow.
- Two weaknesses are measured, neither yet shown to be the defect: (a) transport above first order does not keep the ratio $E_1/m_1$ inside its neighbours' range where $m_1$ varies by orders of magnitude (P3); (b) the split of the kinetic-energy work between the phases depends on the frame (P5). Both are largest at order 4 and present in R4. Both conserve the liquid's mean energy in these periodic tests, where the jet does not. In the jet the liquid's distribution is tied to the flow's structure (the liquid core ends where the pressure rises, section 10), so an error that averages to zero over a periodic box need not average to zero there. That step is a hypothesis, and E2 tests it.
- The ranking of the settings in P3 and P5 does not match the jet's: base is worse than R4 in both, and base is clean in the jet. Either the jet's defect is something else, or base's tails stay negligible in mass (P6 says they do: $-579$ kJ/kg cells at 0 % of the mass). This is the main thing the plan is unsure of.

### 12.3 The candidates, ranked

Ranked by what 12.1 and 12.2 support. "Fits" means the candidate is present where the isolation runs of section 9 show the defect (R5 strongly, R4 partly) and absent where they do not (base, R1, R2, R3).

**C1. The exchange term of the in-cell part at order 4, on a trace whose mass varies across the cell.**
- Where: `PS_umeth.cpp:1898` to `1913`; the deposit sums it at lines 1915 to 1955. The edge values come from the component-wise WENO5-Z reconstruction of $(\alpha_1, \rho_1, \rho_2, e_1, e_2, u)$ (`PS_recon.H:190` `prim_from_cons`, `PS_recon.H:217` `cons_from_prim`, `PS_recon.H:398` `cell_edges`; Pass 0 at `PS_umeth.cpp:1057`).
- Why it could: for a trace, `sig1` is close to $\bar u\,\bar Y_1\,\Delta P$: it is the term that takes from the liquid's total energy the work that changes the liquid's kinetic energy. It uses the cell's mean $\bar u$ and $\bar Y_1$, while the liquid's mass and energy fluxes use the edge values. Where $m_1$ differs between a cell's two edges by a large factor (the edge of a liquid patch) and the pressure also changes across the cell, the work taken and the kinetic energy actually changed do not match, and the mismatch per kilogram of liquid is of order $u\,\Delta u$: tens of kJ/kg per crossing at 400 m/s. It is proportional to the frame speed (P5's signature) and has a fixed sign where the liquid's gradient and the pressure gradient keep the same relation, as at the end of the liquid core.
- R3, R4, R5: fits R5 (the term exists only at order 4). It cannot be R4's part, which has no in-cell term: R4 needs C2 or C4.
- Against: P1 and P2 show no order-4 excess in 1-D; they had no trace gradient across a pressure gradient at speed.

**C2. The higher-order face states do not keep the liquid's specific energy bounded (no maximum principle on $E_1/m_1$), under both the order-4 reconstruction and the method-of-lines form of the order-2 correction.**
- Where: order 4, the edges of the primitive set reconstructed one component at a time and multiplied back ($E_1 = \alpha_1\rho_1(e_1 + \tfrac12 u^2)$ at the edge; `PS_recon.H:217`). Order 2, the correction: one limiter per whole wave, measured in a norm the mixture dominates (`PS_umeth.cpp:1617` onward), so a trace's jump inside a smooth mixture wave is not limited; under `rk_order=3` the correction loses its Lax-Wendroff factor $(1 - |s|\,dt/dx)$ and is larger (`PS_umeth.cpp:1614` to `1616`, `wp_mol_form`). The code's own comment at line 1623 names the risk: per-component factors "drift the phase-energy split".
- Why it could: a cell that a stage nearly empties of liquid keeps $e_1 - (e_{face} - e_1)\,\mathrm{out}/(m_1 - \mathrm{out})$: the difference between the face's and the cell's specific energy, kinetic part included, is multiplied by the emptying ratio. The RK3 path also keeps its stage states as the stage made them (`rk_repair_ghosts` puts the interior back, `PSAMR.cpp:2186` to `2197`), where Heun's second stage is built on a state passed through `clean_state` (`PSAMR_advance.cpp:1001`, `PSAMR.cpp:1920` to `1931`).
- R3, R4, R5: fits the order (R3 clean, R4 part, R5 more) and P3 measures it directly (R3 2, R4 25, order 4 116 to 168 kJ/kg below the initial range). It does not fit base, which P3 puts above R4.
- Against: in P3 it conserves the liquid's mean. To be the defect it needs C1's kind of structure, or a second operator that treats the two tails differently (a fold, a fallback, or the limiter acting on one side only). No such operator has been found by reading; E2 and E4 look for it.

**C3. The coarse-fine path under three stages: the stage ghost fill and what follows it.**
- Where: `PSAMR.cpp:2124` to `2197` (`rk_fill`, `fillRK`, `rk_repair_ghosts`), the interpolators `Utils/CFInterp.cpp:27` (`quartic_limited`, one factor per component) and AMReX's `cell_cons_interp`; the reflux co-move `PSAMR.cpp:1249`; `PS_umeth.cpp:1976` to `1982` ("the first-order UE1/UE2 phase-split coarse-fine fix-up is not done").
- Why it could: this is follow-up 24's class. `UE1`, $m_1$ and the momentum are interpolated each on its own, so a fine ghost cell's $e_1 = E_1/m_1 - \tfrac12|u|^2$ is not the coarse cell's wherever $m_1$ or the velocity has a gradient; under three stages this fill is made three times a step from the coarse level's stage data, and order 4 reads three ghost layers of it against one or two at order 2. Section 11 found the hot gas "mostly on level 0", downstream, where the liquid has left the refined region.
- R3, R4, R5: fits R3 to R4 (Heun uses FillPatch, RK3 uses `fillRK`, and that is the one structural change between them besides the stage count and C2's factor). R1 (`quartic_limited` on base) clean says the interpolator alone is not it.
- Against: P3 with a refined box kept a uniform $e_1$ exactly and the mean of a varying one; that test had no shear across the box edge. Interpolating in a shear makes $e_1$ larger, not smaller (the chord of $u^2$ lies above the curve), which is the wrong sign for the liquid.

**C4. The Runge-Kutta stage loop itself on traces: three stages without the state hygiene Heun gets, and the post-stage fold.**
- Where: `PSAMR_advance.cpp:912` to `931` (post-stage), `948` to `984` (the loop).
- Why it could: a stage state with a liquid mass that has gone negative or nearly zero is combined as it is ($\tfrac34 U^n + \tfrac14(\ldots)$), and its energy slot with it; the next stage's face solve clamps the mass to zero or above but reads the slot.
- R3, R4, R5: fits R4. Not separable from C2 by the existing runs. `ps_wp_order=1` under RK3 separates them (E3).

**C5. The positivity limiter.**
- Where: `PS_umeth.cpp:1390` to `1441`. It scales the liquid's mass flux, energy fluctuations and stored energy fluxes by the donor's $\theta$, but not the pressure, $\alpha$ and velocity entries that `sig1` is built from (line 1440), and not the mixture slots; the resync then spreads the mixture's defect by mass (channel X2, a true liquid-to-vapour exchange).
- R3, R4, R5: not needed (R5 has the defect with it off). Whether it adds to it is not known: section 11's 81 % (55 ms, limiter on) and 13 % (R5, 10.5 ms) are at different times. E0 compares at one time. In every planning check where both ran, R5 and o4 agreed to the printed digits: the limiter did not fire there.

**C6. The relaxation, the stage projection and the Strang split on cells between 0.01 and 0.02.**
- Where: `PS_relax.H:112` (the band), `PS_relax.H:1003` (projection), `PSAMR_advance.cpp:794` (the pre-hydro half step), `912` to `931`.
- R3, R4, R5: R2 (`ps_x3f_order=2`) clean; section 8 showed order 2 unchanged by `ps_strang=1` (the projection acts only under `rk_order=3`, so that run did not test it). They do not act below 0.01, where almost all the corrupted mass is ($\alpha_1 \approx 0.004$). Ranked low; E3 has one run for it.

**C7. The viscous term with the resync, and the kinetic-energy bookkeeping.**
- Where: `PS_umeth.cpp:519` to `600` and `1831` to `1838`; `PS_floors.H:190`.
- The viscous work enters `UEDEN` and the momentum; the phases receive it by mass at the next resync, which is consistent for a one-velocity model. Under RK3 the resync is not made between stages; all three operations are linear, so this should not matter. Same in base. Ranked last; `ps_mu=0` in E3 closes it.

### 12.4 The experiments, cheapest first

Metrics, the same in every experiment unless said otherwise, from a plotfile:
- **M1**: the share of the liquid mass with no root on the liquid branch, and the share below the triple point (`phase_energy.py` and `pr_eval re 1`; in 2-D the scratch reader `pe2d.py`, to be moved beside `phase_energy.py` if E1 holds);
- **M2**: the mass-weighted mean $e_1$ of the liquid below $\alpha_1 = 0.02$, and its lowest and highest value;
- **M3**: the mean $e_2$ of the vapour (the other side of the exchange);
- **M4**: the counters on the `[PS-GUARD]` line that exist already: `wp_pos_cells`, `wp_pos_faces`, `recon_fallback`, `recon_edge_dom`, `reflux_emove`, `reflux_emove_max`, and on the `[PS-FOLD]` line the fold counts and masses.
There is no counter today that says which operator changed a trace's energy; E4 builds that one.

**E0. Read what is already on disk (peart and Mac; no runs; an hour).**
- (a) `phase_energy.py` on the original order-4 run's plotfile at 9.8 or 10.5 ms, beside R5's and R4's at 10.5 ms, if the plotfiles are still there. Question: does the limiter add to the defect at equal time?
- (b) (The early plotfiles are gone: R1 to R5 keep only their last plotfile and checkpoint since 16 December, and J4b's runs were removed in the 15 December cleanup. So (b) needs a short rerun first: R5 from step 0 to about 1 ms with a plotfile every 10 steps, under an hour on peart.) On those plotfiles: the first time and place where a trace cell's $e_1$ is below $-225$ kJ/kg, with its level, its distance in cells from the nearest coarse-fine edge, its radius from the axis, its $\alpha_1$ and the local $\partial P/\partial x$. A new read-only script beside `liq_dump.py`.
- Predictions. (a) The order-4 run at 10.5 ms is within a factor of two of R5's 13 % rootless (the limiter is not the main generator). (b) Under C1 or C2 the first bad cells are in the interior of the finest level, on the axis or in the shear layer, where $\alpha_1$ falls through 0.02 and the pressure changes (J4b's worst cell: the axis at 0.14 m). Under C3 they lie within four cells of a coarse-fine edge, or on level 0 or 1 just outside the refined region.
- Falsifiers. (a) More than three times R5's share at equal time puts C5 beside the first-ranked candidate, and E3 gets a limiter run. (b) More than 80 % of the first hundred bad cells within four cells of a coarse-fine edge refutes C1 and C2 as the origin and moves C3 to the top; fewer than 20 % refutes C3.

**E1. The jet in 2-D on the Mac to 10.5 ms (four runs, about 30 to 45 minutes each at order 4, minutes at order 2).**
- P6's deck and overrides (`amr.n_cell="256 64" geometry.prob_hi="4.0 1.0" PSAMR.ps_mu=0.2`), with a current llvm build, checkpoints every 250 steps, plotfiles every 1.5 ms: base and R3 (done in P6, to be repeated on the current build), R4, R5.
- Prediction: R5 shows M1 above 3 % rootless or M2 below $-200$ kJ/kg by 10.5 ms (the 3-D R5: 13 % and $-281$); R4 does not (P6: nothing by 7.5 ms).
- Falsifier: R5 below 1 % rootless and M2 within 20 kJ/kg of base at 10.5 ms. Then the planar jet without inlet noise does not carry the defect, and the next cheapest carrier is tried once: the same four runs with the inlet noise keys of the 3-D deck (`prob.jet_noise_*`; whether the 2-D inlet applies them is to be checked in `Exec/CO2_PipeBreak/prob.H` first). If that fails too, E3 is done in 3-D on the Mac at two levels to 3 ms (J4b saw the drift by step 100) rather than in 2-D.
- If it holds, every later experiment is a 2-D Mac run of under an hour.

**E2. The frame test, made sharp (Mac, `CO2_ADV2D` and its 1-D mode `prob.oned=1`; seconds per run).** This tests C1 and C2 directly and tells them apart.
- (a) P5 again with the advection speed at 0, 141, 283, 424 m/s, in 1-D (`prob.oned=1`) and 2-D, base, R3, R4, R5, o1. Metric: the spread of $e_1$ (highest minus lowest) at 5 ms, and the mean.
- (b) A standing structure instead of a periodic one: the `CO2_RiemannSuite` deck with a steady shock held in the grid (left and right states from the jump conditions across a vapour shock at the jet's Mach number, both in motion so that the shock stands; the trace on the upstream side switched between $10^{-6}$ and $4\times10^{-3}$ by a contact that is carried through the shock). Metric: $e_1$ of the liquid after it has crossed, against the 1-D exact value (unchanged apart from the small pressure work), per setting. If the deck cannot hold a second contact from `prob.*` keys alone, this needs a small addition to that deck's `prob.H`, which is a code change and Marc's.
- Predictions. (a) The spread grows in proportion to the speed for R5 and stays zero for o1; in 1-D as in 2-D. Under C1 the growth is tied to the in-cell term, so R5's spread exceeds R4's at every speed (P5: 40 against 7 kJ/kg at 424 m/s). (b) Under C1 the liquid that crosses the standing shock with a mass gradient arrives with $e_1$ lower by more than 20 kJ/kg at order 4 and by less than 5 at order 2; with a uniform trace (P1) there is no difference.
- Falsifiers. (a) A spread that does not grow with speed in 1-D refutes the frame reading of P5 and leaves it a 2-D transport effect (C2 only). (b) Order 4 within 5 kJ/kg of order 2 for the liquid patch crossing the standing shock refutes C1 as the jet's generator.

**E3. Bisection with dials that exist, on the cheapest deck that carries the defect (E1's 2-D jet; each run under an hour on the Mac).** One change per run against R5 (and, where marked, against R4), read at 10.5 ms with M1 to M4.

| Run | Change | What it separates | Prediction if C1 or C2 is the generator |
|---|---|---|---|
| a | `amr.max_level=0` (and once at `max_level=1`) | interior operator against the coarse-fine path (C3) | defect stays, of the same size per kilogram of liquid |
| b | R4 with `ps_wp_order=1` | the stage loop (C4) against the order-2 correction (C2) in R4 | defect gone (P3, P5: first-order faces are exact) |
| c | R4 with `rk_stages=4` | AMReX `fillRK` against PSAMR's own dense-output fill (`PSAMR.cpp:2152` to `2179`) | unchanged |
| d | R5 with `ps_wp_recon=ppm` | the WENO weights against the in-cell term and the component-wise edges | unchanged within a factor of two |
| e | R5 with `ps_rk_project=0 ps_strang=0` | C6 | unchanged |
| f | R5 with `ps_mu=0` | C7 (the jet's shear layer changes, so read M2 against a base run at `ps_mu=0`) | unchanged |
| g | R5 with `cf_interp=cons`, and with `ps_bl_reflux_e=0` | the interpolator and the co-move inside C3 | unchanged |
| h | R5 with `ps_wp_contact_taper=1` | whether damping the high-order increment at $\alpha$ jumps removes it (a hint toward a remedy, not a location) | reduced |

- Falsifiers: run a with the defect gone on a single level refutes C1, C2 and C4 as sufficient and puts the search inside C3 (then runs c and g decide which part). Run b with the defect still present at first-order faces under RK3 refutes C2 for R4 and names the stage loop or the fill. Any of e, f changing M1 by more than a factor of three names that operator as a participant.
- Not predicted: whether run a's single-level jet, four times coarser at the liquid, still forms the trace population; if it has under a tenth of R5's trace mass, `max_level=1` is the reading.

**E4. The ledger: which operator changed the trace liquid's internal energy (a new instrument, default off; then one 2-D run and one short 3-D run).**
- If E3 leaves more than one candidate, or to confirm the one it names. A dial `PSAMR.ps_trace_ledger` (0): at 1, each level sums over its cells, in four classes of $\alpha_1$ (below $10^{-4}$; to 0.01; to 0.02; above), the change of the liquid's internal energy $m_1 e_1\,dV$ made by each operator, and prints one line per level per step.
  - For the hydro, from the stage rate that the stage loop already holds (`rkk[s]`, `PSAMR_advance.cpp:965`), with no change inside the kernels: $\dot{(m_1 e_1)} = \dot E_1 - \tfrac12|u|^2\,\dot m_1 - m_1\,(u\cdot\dot p - |u|^2\dot\rho)/\rho$, the formula the cell tracer's `rate_trace` already uses for one cell. Summed over a level this is the hydro's net source of liquid internal energy; transport inside the level cancels.
  - Split of the hydro's part into face fluctuations, in-cell flux difference, in-cell `sig1` and the limiter's change: three more components written by Pass 3 (`PS_umeth.cpp:1843`) into a scratch array when the dial is on.
  - For every other operator (resync, folds, floor, relaxation, projection, reflux with co-move, average-down, regrid pass): the sum before and after, around the call.
  - The reference: the physical source $-\alpha_1 P\,\nabla\!\cdot u$ summed the same way, which is small (about 3 kJ/kg per e-fold of expansion for a liquid).
- Prediction: on R5, one line of the ledger carries more than 80 % of the fall of the trace liquid's energy between two plotfiles, and under C1 it is the `sig1` component in the classes below 0.01; on base the same line is under a tenth of it. The ledger's total over a step matches the change read from the plotfiles within 5 % (the instrument's own check).
- Falsifier: no line above 50 %, or the total off by more than 20 %: then the loss is in an operator the ledger does not bracket (the fill and regrid interpolation enter only through the next sum), and the cell tracer takes over.
- Then, on the named operator only: the cell tracer (`PSAMR.ps_trace_cell`, `ps_trace_level`, `ps_trace_line_dir`; section 6) on a cell picked from E0(b), with the stage dump (`PSAMR.ps_stage_dump`, host builds) for the three stages of the steps in which that cell's $e_1$ falls. This is the J4b method: one cell, every operator, to the line of code.

**E5. A remedy behind a dial, default off, then the proof.** Not planned here beyond its shape, since it depends on what E2 to E4 name. Under C1: the in-cell exchange term built from the same edge values the fluxes use, so that the work taken matches the kinetic energy changed. Under C2: a bound on the edges' specific energy by the neighbours' range, or the trace's energy carried at the donor's specific value. Under C3: the ghost fill's phase energies rebuilt from interpolated specific energies. Whichever it is, the Mac proof is: P3 and P5 exact or within first order's range; E1's 2-D jet at 0 % rootless; the order-4 battery and the two-phase decks bitwise with the dial off, and their convergence orders kept with it on.

### 12.5 The confirmation on the 3-D jet (peart, one GPU)

Two runs to 10.5 ms from step 0, on the deck and overrides of section 9, same binary for both, plotfiles every 20 steps, launched detached:
- **R5 again with the ledger on** (about 7 h alone): the ledger names the same operator as on the Mac, with more than 80 % of the fall of the liquid's energy on its line. This run can stop at 3 ms (about 2 h) if the line is already clear: J4b saw the drift by step 100.
- **R5 with the remedy dial on** (about 7 h): M1 at 10.5 ms 0 % rootless and under 1 % sub-triple (base: 0 and 0; R5: 13 and 66); M2 beyond 0.5 m within 20 kJ/kg of base ($-136$ to $-143$; R5: $-319$ to $-321$); M3 within 0.2 kJ/kg of base (113.3; R5: 113.8); liquid mass within 1 %. Falsifier: any of these missed.
- Read at the same time, not predicted: the head position and the axis gradient against base (section 9's measures). If the head lag goes with the defect, section 8's comparison changes; if it stays, the lag is the reconstruction's own.
- If both hold: R4 with the remedy (about 4 h) to close its 28 %, then the full order-4 path with the limiter on to 10.5 ms, and only then the 55 ms run (about 2 days).

### 12.6 GPU implications

- E0 to E3: none; no code change. E1 to E3 are Mac host runs; the 3-D isolation runs on the device are not repeated.
- The ledger (E4): sums over cells, to be written with `amrex::ReduceOps` (sum) so that it runs on the device; one reduction per operator bracket per level per step when the dial is on, none when it is off. The split of the hydro's part needs a three-component scratch array in Pass 3, allocated from the async arena only when the dial is on (memory: three doubles per cell of the box being advanced, negligible beside the edge stores). The printed sums will not agree bitwise between the Mac and the device or between rank counts (the order of a sum); they are read to three digits. The class test on $\alpha_1$ is a branch in the reduction's lambda, no host data.
- The cell tracer runs on the device (follow-up 31, D1) at the cost of a stream synchronisation per label, for one cell. The stage-rate trace and the stage dump are host builds only: E4's last step is a Mac run, or the 3-D deck on the Mac from a checkpoint for a few steps (the device and the host agree to round-off with the fu33 dials on, section 7).
- The device still runs through a state with no root unless the failure channel records it (FUTURE_WORK section 0, item 13): a trace liquid with no root is not queried and so is not recorded. The ledger does not change that; M1 from plotfiles stays the measure on the device.
- A remedy (E5) inside Pass 3 or the reconstruction is kernel code: it gets its own device line (build, the two-level demo, bitwise with the dial off) before 12.5.

### 12.7 What this plan is unsure of

- Whether the jet's defect is C1 or C2 at all. P3 and P5 are real and largest at order 4, but they conserve the liquid's mean and they rank base above R4, which the jet does not. E0(b) and E3 run a are there to decide between the interior and the coarse-fine path before more is built on either.
- Whether 2-D carries the defect (E1). R4's part did not appear in 2-D by 7.5 ms; R5's is unknown past 3 ms.
- Why the liquid's energy falls rather than scatters. J4b saw both tails grow (minimum $-462$, maximum $+75$ kJ/kg at step 450) with the mean moving down. The sign is argued in C1 from the structure of the jet, not measured.
- The Mac binaries used in 12.2 predate the fu33 defaults (2-D jet binary) or sit within minutes of them (1-D and advection binaries); R5 and o4 agreed to the printed digits everywhere, so the limiter's form did not enter, but E1 repeats P6 on a current build.
- Line numbers are those of the tip `ae7425d1` and move with any edit.

**E0, read (16 December 2026; peart).**
- (a) **The limiter, at equal time.** The original order-4 run (code `319c29fa`, limiter on, 9.8 ms) against R5 (`c50c9e02`, limiter off, 10.5 ms), with `phase_energy.py` and `pr_eval`:

  | | Original order 4 (limiter on) | R5 (limiter off) |
  |---|---|---|
  | Mean liquid $e_1$ | $-272$ kJ/kg | $-281$ kJ/kg |
  | Liquid mass below $-225$ kJ/kg | 72.5 % | 75.6 % |
  | Below the triple point | 76 % | 66 % |
  | No liquid root | 0.7 % | 13 % |

  The energy defect is the same. The limiter keeps the trace liquid denser (mass-weighted 1273 against 1132 kg/m³), which is why fewer of its cells have no root. Prediction (a) holds: the limiter is not the generator, and section 11's 81 % rootless at 55 ms is the defect's growth over time, not the limiter's.
- (b) **Where the bad cells are born.** R5 and R4 were rerun from step 0 to 2 ms (`demo3_3d_L4_m6_e0b`, a plotfile every 10 steps, both on the GPU together, 33 minutes). A new script, `Exec/CO2_PipeBreak/bad_trace.py`, lists cells with $\alpha_1 > 10^{-6}$ and $e_1$ below a bar, by level, with their distance in cells to a coarse-fine edge on either side.
  - **R5 (order-4 path).**
    - First $e_1 < -160$ kJ/kg at 1.24 ms; first $< -225$ at 1.57 ms; 32 cells below $-225$ by 2 ms, 358 below $-160$.
    - All on level 2. At every plotfile **none of them lies within 4 cells of a coarse-fine edge**: every one is 8 or more cells from any edge, on both sides.
    - They sit at $x = 0.09$ to $0.14$ m and $r = 0.09$ to $0.15$ m, off the axis at the outer edge of the expanding jet (nominal radius 0.05 m), in a strong expansion ($\partial P/\partial x = -4\times10^6$ to $-2.6\times10^7$ Pa/m).
    - **By liquid fraction, the bad mass sits just below $\alpha_1 = 0.01$.** At 2 ms, 62 % of it is at $\alpha_1 = 0.0095$ to $0.01$. In that band 7 % of all liquid mass is bad; from 0.011 to 0.02 it is 0.04 %; above 0.02, none. $\alpha_1 = 0.01 = \tfrac12\,\alpha_\text{cond}$ is the relaxation gate's band edge (`ps_presence_relax_gate`, `PS_relax.H:122`): below it a liquid is never relaxed toward the vapour's temperature, so nothing repairs its energy there.
  - **R4.**
    - First $e_1 < -160$ at 0.83 ms; first $< -225$ at 1.08 ms.
    - Its bad cells are a different population: all at $\alpha_1 < 10^{-3}$ (most $10^{-6}$ to $10^{-4}$), $3\times10^{-6}$ kg in all at 2 ms against R5's $2\times10^{-4}$, at $x = 0.03$ to $0.1$ m.
    - Their share within 4 cells of a coarse-fine edge swings from 0 to 95 % between plotfiles, so neither falsifier applies.
    - Section 9's R4 at 10.5 ms (25 % of liquid mass below $-225$) has grown from something other than these specks, or from them later; 2 ms does not show which.
- **Read.**
  - For the order-4 path, prediction (b)'s C1/C2 branch holds: the first bad cells are in the interior of the finest level, where the pressure falls steeply.
  - The coarse-fine path (C3) is refuted as the origin by its own falsifier (0 % within 4 cells, under the 20 % bar).
  - Not on the axis as J4b's worst cell was, but at $r \approx 0.1$ m.
  - **New lead.** The bad liquid collects just under the relaxation gate's edge. That fits a generator acting on all trace liquid in the expansion, repaired by relaxation at $\alpha_1 \ge 0.01$ and left alone just below it. The gate stores the error; it does not make it.
- **A cheap test of that reading, with an existing dial (not yet run).** R5 to 2 ms with `PSAMR.ps_alpha_cond=1e-2`, which moves the gate's edge to 0.005. It also moves the Independent threshold from 0.02 to 0.01 (the corridor below it, the floors, `j5_compare`'s liquid), so the test reads only the position of the bad mass, not the jet.
  - Prediction: the bad mass moves to just below 0.005, and the cells between 0.005 and 0.01 are repaired.
  - Falsifier: the bad mass stays at 0.0095 to 0.01, which would make that band special for another reason (a reconstruction or projection threshold).
  - About 35 minutes on peart.

GPU implications: none (post-processing; the reruns used the existing device binary).

**The gate test, read (16 December 2026; peart, `demo3_3d_L4_m6_e0b/R5g`, 2 ms in 22 minutes).** R5 from step 0 with `PSAMR.ps_alpha_cond=1e-2`, which puts the relaxation gate's band edge at 0.005. Read with a new script, `Exec/CO2_PipeBreak/alpha_hist.py`: liquid mass by $\alpha_1$ band, and the share of it with $e_1 < -160$ kJ/kg. At 2 ms:

| $\alpha_1$ band | R5, gate at 0.01: share bad | R5g, gate at 0.005: share bad |
|---|---|---|
| $10^{-3}$ to 0.0045 | 0.07 % | 3.1 % |
| **0.0045 to 0.005** | 0.06 % | **20.4 %** |
| 0.005 to 0.0055 | 0.06 % | 7.4 % |
| 0.0055 to 0.009 | 0.39 % | 1.9 % |
| 0.009 to 0.0095 | 1.0 % | 0.6 % |
| **0.0095 to 0.01** | **7.0 %** | 0.6 % |
| 0.01 to 0.02 | 0.26 % at most | 0.45 % at most |
| above 0.02 | 0 | 0 |
| All bad mass | $1.95\times10^{-4}$ kg | $7.3\times10^{-4}$ kg |

**Read.**
- **The prediction holds.** The bad mass moves with the gate, to just below its new edge, and the band just below the old edge is repaired (7.0 % down to 0.6 %). The gate does not make the error; it marks where the error is left alone. The first cells are again interior to level 2 (0 % within 4 cells of a coarse-fine edge) at $r \approx 0.1$ m.
- **New, not predicted.** With the thresholds lowered there is 3.7 times as much bad mass, and the first cell below $-160$ kJ/kg comes slightly earlier (1.15 against 1.24 ms). This dial also moves the Independent threshold from 0.02 to 0.01. Two readings, not decided:
  - The generator acts more strongly on liquid that is now classed Independent between 0.01 and 0.02, or on liquid at the regime edge.
  - More of the trace liquid in the expansion sits in the unrelaxed range for longer.
  Either way the generator is not cured by relaxing more of the liquid.
- **Where this leaves the search.**
  - The order-4 path makes the error in the interior of the finest level, in the strong expansion at the jet's outer edge, on trace liquid.
  - Relaxation repairs it wherever it acts.
  - The remaining candidates are the in-cell exchange term (C1) and the unbounded phase energy at the faces (C2), together with the RK3 stage loop (C4), which the existing runs cannot separate from C2. Plan E2 (the frame and standing-shock tests) and E3 (the bisection) separate them.

GPU implications: none (existing device binary; post-processing).

**E2, read (16 December 2026; Mac, serial llvm, `CO2_ADV2D` binary of 14 December, which `make` finds current).**
- (a) **The frame sweep.**
  - Set-up: P5's field (a liquid trace at $\alpha_1 = 0.004 \pm 0.006$, cut at $10^{-6}$, uniform $T_1 = 250$ K; vapour at 280 K; 2 MPa with a +50 % Gaussian pulse; periodic, $64^2$; no relaxation; CFL 0.3), carried at 0, 141, 283 and 424 m/s for 5 ms, in two forms: "1-D" (`prob.oned=1`, liquid striped in $x$, carried along $x$) and 2-D (liquid in spots, carried along the diagonal). **Correction, found while tracing:** `prob.oned` removes the $y$-variation of the liquid only. The pressure pulse is radial whatever `oned` is set to (`Exec/CO2_ADV2D/prob.H:77`). So the "1-D" runs are striped liquid in a 2-D acoustic field: the rows start 33 % apart in pressure and drift apart in $\alpha_1$ and $e_1$. Neither form is one-dimensional.
  - Settings: o1 (`ps_wp_order=1`, RK3), R3, R4, base and R5, as in section 9.
  - Measure: the spread (highest minus lowest) of the trace's $e_1$ at 5 ms, in kJ/kg. The scripts are kept as `imex_scratch_backup/e2a_run.sh` and `e2a_rd.py`.

  | Setting | Striped ("1-D") at 0 / 141 / 283 / 424 m/s | Spotted (2-D) at 0 / 141 / 283 / 424 m/s |
  |---|---|---|
  | o1 (first order, RK3) | 1.1 / 0.5 / 0.3 / 0.9 | 1.1 / 0.5 / 0.3 / 0.4 |
  | R3 (order 2, MOL, RK2) | 2.1 / 2.8 / 2.5 / 1.6 | 2.2 / 1.7 / 1.4 / 1.1 |
  | R4 (order 2, MOL, RK3) | 3.4 / 7.3 / 8.3 / 10.4 | 3.2 / 5.0 / 7.2 / 7.1 |
  | base (order 2, single step) | 2.6 / 6.6 / 10.9 / 13.3 | 2.5 / 3.1 / 5.5 / 21.2 |
  | R5 (order 4, RK3) | 2.3 / 9.1 / 31.6 / **99.1** | 2.2 / 4.0 / 27.4 / 54.9 |

  The mass-weighted mean is kept in every run, to 0.2 kJ/kg or better. R5's lowest value at 424 m/s in the striped form is $-229$ kJ/kg, below the triple-point liquid, from a uniform start of $-162$.
- **Predictions.**
  - Holds: the spread grows with the speed for R5 (faster than in proportion: 9, 32, 99) and stays near zero for o1, in 1-D as in 2-D.
  - The falsifier is not tested. No run here was one-dimensional (see the correction above), so a purely 2-D transport effect is not excluded. Planning check P1 had found true 1-D Riemann cases with the 1-D binary clean in every setting.
  - Holds only at 283 and 424 m/s: "R5's spread exceeds R4's at every speed". At 0 and at 141 m/s in 2-D, R4's is the larger.
- **The time stepping and the faces, separated** (prediction stated before running: if RK3 causes it, order 4 with RK2 has a spread near R3's, 3 kJ/kg or less). In the striped form at 424 m/s:

  | Faces | RK2 | RK3 |
  |---|---|---|
  | Order 2 | 1.6 (R3) | 10.4 (R4) |
  | Order 4 | 42.9 | 99.1 (R5) |

  - **The prediction is refuted.** Both causes act and they compound: the order-4 faces raise the spread 27 times under RK2, and RK3 raises it 6 times on order-2 faces and 2.3 times on order-4 faces.
  - The relaxation sub-step's order does nothing here: R5 with `ps_x3f_order=1` gives 99.1, but the relaxation is off in this deck.
  - `ps_wp_order=3` does not exist (abort), so there is no rung between.
- **Read, corrected the same day (found while starting the trace).** The spread above is a minimum and a maximum over every cell with $\alpha_1 > 10^{-6}$. Every extreme sits in cells holding $10^{-6}$ to $10^{-4}$ of liquid by volume, at the cut edges of the stripes and spots. Weighted by mass, nothing moves (scripts `imex_scratch_backup/e2a_rd2.py`, `e2t`):

  | Measure at 5 ms | Every setting, every speed, both forms |
  |---|---|
  | Mass-weighted standard deviation of $e_1$ over $\alpha_1 > 10^{-3}$ | 0.06 to 0.86 kJ/kg (order 4: 0.27 at every speed; base, spotted, 424 m/s: 0.86) |
  | Lowest $e_1$ over $\alpha_1 > 10^{-3}$ | $-170$ kJ/kg (base); order 4 $-164.4$ |
  | Liquid mass more than 10 kJ/kg from the mean | 0.0 % |
  | Liquid mass below $-180$ kJ/kg, order 4 at 424 m/s, at any time | 0.00 % |

  - **What E2(a) measured is a real frame dependence, but of the ultra-trace cells only.** It is made by the order-4 faces and amplified by RK3 (the separation table holds for those cells).
  - **This test bed does not carry the jet's defect.** The jet's bad liquid is mass: 7 % of the liquid at $\alpha_1$ 0.0095 to 0.01 at 2 ms (E0), the bulk of it by 10.5 ms. Here order 4 keeps the liquid above $\alpha_1 = 10^{-3}$ within 2 kJ/kg of its start at every speed.
  - The ranking of the ultra-trace spreads matching the jet's ranking is therefore not evidence about the jet.
  - The tracer is not run on this case: it would trace a different, negligible effect.
  - **What a carrier needs**, from E0: liquid at $\alpha_1 \approx 0.005$ to 0.01 crossing a strong expansion, at the jet's speeds, at the edge of a liquid region. Neither periodic deck has that.
  - The cheapest carrier known is the jet itself: R5 makes bad mass on level 2 from 1.24 ms. The cell tracer works on a level-2 cell (`ps_trace_level`), with the stage rates on host builds only.

- **(b) The standing shock: not run as planned.** `CO2_RiemannSuite`'s problem keys hold a left state, a right state and one trace level (`prob_parm.H:47-63`), not a second contact. The test needs an addition to that deck's `prob.H`, which is a code change and Marc's. Done 16 December, below.

GPU implications: none (host runs, no code change).

#### E2(b), run 16 December (Mac, 1-D llvm)

- **The addition (a4f2e862, approved by Marc).** `prob.band_alpha` with `prob.band_lo` and `prob.band_hi` puts a band of liquid at $\alpha_1$ = `band_alpha` on a vapour side. Both phases keep that side's $T$ and $P$, so the band is a contact in pressure balance. Default 0, and the base deck is bitwise unchanged.
- **Changed from the plan:** not a standing shock. The bad jet cell (below) is in expansion, so the band is crossed by each of the two waves of one Riemann problem:
  - vapour at 280 K, 30 bar on the left and 12 bar on the right, diaphragm at 0.5 m;
  - case X: band at $x$ 0.30 to 0.40 m, crossed by the rarefaction, which takes it from 30 to 18.3 bar;
  - case S: band at 0.60 to 0.70 m, crossed by the shock, from 12 to 18.4 bar;
  - $\alpha_1 = 0.008$ in the band, the jet's band just under the gate; the trace elsewhere is $10^{-6}$;
  - the jet's relaxation and stage settings, $\mu = 0.2$, 1.5 ms;
  - $N$ = 256 for o1, base, R4, R5 and order 4 with the limiter (O4); $N$ = 1024 for o1, base and R5.
- **Prediction (from 12.4):** under C1 the liquid arrives with $e_1$ lower by more than 20 kJ/kg at order 4 and by less than 5 at order 2. Falsifier: order 4 within 5 kJ/kg of order 2 refutes C1 as the jet's generator.
- **Result, as the mass-weighted mean $e_1$ of the band liquid ($\alpha_1 > 10^{-3}$), start to 1.5 ms, in kJ/kg:**

  | Setting | X, $N$=256 | X, $N$=1024 | S, $N$=256 | S, $N$=1024 |
  |---|---|---|---|---|
  | o1 | $-85.02 \to -84.94$ | $\to -85.05$ | $-69.91 \to -69.42$ | $\to -69.47$ |
  | base | $\to -84.96$ | $\to -85.06$ | $\to -68.92$ | $\to -68.90$ |
  | R4 | $\to -84.96$ | | $\to -69.00$ | |
  | R5 | $\to$ **$-86.14$** | $\to$ **$-86.14$** | $\to -69.09$ | $\to -69.09$ |
  | O4 | $\to -86.14$ | | $\to -69.09$ | |

  - In case X the band liquid expands from 823.4 to 799.9 kg/m$^3$ in every setting. Its own pressure work, $\int P\,dv_1$, is about $-0.09$ kJ/kg.
  - Liquid below $e_{1,0} - 20$: 0.0 % everywhere.
- **The falsifier holds: C1 is refuted as the jet's generator in one dimension.** No setting moves the band liquid by 20 kJ/kg, and order 4 is within 1.2 kJ/kg of order 2 in both waves.
- **Found, not predicted: order 4 loses about 1.1 kJ/kg in the smooth expansion, and the loss does not shrink with resolution.**
  - R5 ends at $-86.14$ at both $N$ = 256 and $N$ = 1024. o1 and base converge towards $-85.05$.
  - The loss is the same to 0.003 kJ/kg with `rk_order=2`, `ps_x3f_order=1`, `ps_strang=0`, `ps_rk_project=0` and the limiter on (all checked; the runs differ). It is the same for a band at $\alpha_1 = 10^{-4}$ as at $8\times10^{-3}$.
  - With the band at 0.05, above the gate, relaxation acts and all settings agree within 1.3 kJ/kg.
  - An error that is independent of resolution, of the time stepping and of the liquid fraction is a missing or inconsistent term, not truncation.
- **The 1-D trace** (`ps_trace_cell=90`, band interior, case X, R5, $N$ = 256, `ps_trace_prec=17`).
  - Every operator after the hydro (folds, floors, relaxation, projection) leaves the cell unchanged at every step: the whole loss is in the hydro rates.
  - The E1 rate is the order-4 in-cell term. At step 250 the face fluctuations are 0.5 % of it.
  - **Reading:** the in-cell term (`PS_umeth.cpp`, Pass 3, `incell`) changes $\alpha_1$ by the Kapila part $K\,\Delta u$, the pressure-equilibrium change of the liquid's volume. Its E1 part, $F_1(q_{hi}) - F_1(q_{lo}) + \Sigma_1$, carries no matching work $-P\,K\,\Delta u$; $E_2$ lacks the opposite term.
  - In the 6-equation model that work arrives with pressure relaxation. Below the gate there is none. So the liquid is charged the expansion work of a frozen-$\alpha$ phase (one that expands with the mixture), while its volume follows its own compressibility.
  - **Quantified from the trace** (`kwork.py`): the omitted work, $-\bar P\,(K\Delta u)\,\Delta t/\Delta x$ per stage with the RK3 weights, divided by $m_1$ and summed, is $+1.29$ kJ/kg, almost all in the expansion (steps 200 to 350). The observed deficit is $-1.03$ to $-1.09$ kJ/kg. Same sign, magnitude within 20 %.
  - The reading explains the 1-D facts: no resolution dependence, the same per unit liquid mass at any $\alpha_1$, and only order 4. Orders 1 and 2 give the same liquid volume (the same $\rho_1$) without the loss. How their face solver pairs the volume change with its work is not checked.
  - It is consistent with the jet facts so far: the error appears in strong expansion, is left alone below the gate, and is repaired by relaxation above it (E0, gate test).
  - It does not yet explain the jet's size (40 kJ/kg in 0.16 ms, against 1 kJ/kg here). That is for the jet trace.
- **Not yet shown:** that adding the term removes the loss. That is a solver change and Marc's.

#### The jet trace, 16 December (peart, CPU build)

- **Set-up.**
  - Build: a host build of `high-order` ccabb11c (MPI, gnu, 64 ranks) in a separate worktree on peart (`~/src/PSAMR-trace`).
  - Run: R5's settings exactly, from step 0 to step 150 (1.32 ms), with a plotfile every 10 steps (`demo3_3d_L4_m6_e0b/R5t`).
  - Trace: level-2 cell (27, 106, 104), two cells either side of it along $x$, and the stage rates of the centre cell, at `ps_trace_prec=17`.
  - The cell: R5's first cell below $-160$ kJ/kg, at $x = 0.107$ m, $r = 0.124$ m (new script `cell_hist.py`, which gives one cell's history and finds bad cells).
- **The host run reproduces the device run.** The cell's values at every plotfile from 0.91 to 1.32 ms match R5's to every printed digit. The bad cells at 1.24 and 1.32 ms are the same.
- **What happens to the cell** (`ledger.py`: each change of $e_1$, $\rho_1$ and $\alpha_1$ is charged to the operator whose label follows it; the liquid's own pressure is from `pr_eval re 1`):

  | Level steps (time) | $\alpha_1$ | $\rho_1$ | $e_1$ (kJ/kg) | Liquid's own pressure | Vapour pressure |
  |---|---|---|---|---|---|
  | 404 (0.92 ms) | $5\times10^{-6}$ | 842 | $-89.8$ | 31.9 bar | 21.6 bar |
  | 436 | $3.5\times10^{-4}$ | 864 | $-98.6$ | 13.8 bar | 20.1 bar |
  | 460 (1.04 ms) | $3.6\times10^{-3}$ | 866 | $-101.3$ | 0.4 bar | 18.7 bar |
  | 468 to 600 | up to 0.0099 | 866 to 1088 | $-102$ to $-180$ | negative (at the oracle's floor) | 18.1 to 11.9 bar |

  - **Phase 1, the liquid goes into tension below the gate** (steps 420 to 504). Liquid flows in (mostly across $y$ and $z$, radially outward from the axis). Only the hydro changes the cell ($e_1$ $-9.5$ kJ/kg, $\rho_1$ $+16$). At about 865 kg/m$^3$ that is enough to take the liquid's own pressure from 28 bar to below zero while the vapour stays at 18 to 20 bar.
    - Along $x$ at step 452 the five cells' liquids sit at 35, 13, 4.6, 2.7 and 17.5 bar; the last is above $\alpha_1 = 0.01$ and relaxed.
    - Below the gate nothing brings the phase pressures together, at any order.
    - The omitted Kapila work of E2(b) is $+0.33$ kJ/kg of this phase (`kwork3.py`): it is not what drives the jet.
  - **Phase 2, the stage projection drains the liquid** (steps 505 to 600). Two operators act, in turn:

    | Operator, summed over steps 420 to 599 | $e_1$ (kJ/kg) | $\rho_1$ (kg/m$^3$) | $\alpha_1$ |
    |---|---|---|---|
    | Hydro (stage updates) | $+1799$ | $-6398$ | $+0.069$ |
    | Stage projection onto mechanical equilibrium (`ps_rk_project`, after each stage) | $-1882$ | $+6622$ | $-0.060$ |

    Every other operator (folds, floors, resyncs, relaxation, sources, coarse-fine) leaves the cell unchanged in the whole window.
    - The hydro pushes $\alpha_1$ just above 0.01; the projection, which acts only there, pulls it back and compresses the liquid. That is why $\alpha_1$ sits at 0.0099 (E0).
    - One hit (step 528, stage 1): $\alpha_1$ 0.010023 to 0.009356, $\rho_1$ 962.7 to 1031.3, $e_1$ $-129.6$ to $-149.1$ kJ/kg. The vapour gains the same energy ($e_2$ +4.7 kJ/kg).
    - The end state is in pressure balance at 14.8 bar on both sides. But the energy taken per unit of volume removed is $\Delta e_1/(-\Delta v_1) \approx -2800$ bar. A compression ending at 14.8 bar should add energy to the liquid; this one removes it, as if the liquid's work were done at its own tension pressure.
    - About 20 such hits take the liquid from $-105$ to $-180$ kJ/kg and from 875 to 1088 kg/m$^3$; $T_1$ falls from 269 to 235 K.
- **Reading.**
  - **The generator of the jet's defect is the stage projection's energy exchange on a liquid in tension (candidate C6), not the in-cell term.** It acts only in the order-4 stage loop: SSPRK3 under MOL with `ps_rk_project=1`, the default there.
  - This matches every isolation run: bad where it runs (R4, R5, order 4), clean where it does not (base, single step; R3, RK2).
  - It also matches the gate test: the projection acts at the gate's edge, $0.5\,\alpha_{cond}$, and the bad liquid moved with it.
  - It matches E2(b), where the band never crossed 0.01 and the projection never acted.
  - The tension below the gate is common to all orders. The end-of-step relaxation repairs it; the stage projection makes it worse.
- **Revisions to earlier readings.**
  - E0 and the gate test said "the gate stores the error, it does not make it". The projection at the gate's edge makes it.
  - E2(b) above said the omitted Kapila work is "consistent with the jet facts". In the jet it is under 4 % of the pre-tension fall and about 1 % of the later one. It is a real, separate, small order-4 defect (1.1 kJ/kg in 1-D).
- **Not yet shown:**
  - that switching the projection off removes the jet's defect (R5 with `ps_rk_project=0` to 2 ms on the GPU, about 35 min);
  - which part of the projection's energy update gives the $-2800$ bar.

  Both are next. A change to the projection is a solver change and Marc's.

GPU implications: none so far (a host run of existing code; the CPU and device runs agree at the traced cell).

#### R5 with the stage projection off, 16 December (peart GPU, `demo3_3d_L4_m6_e0b/R5np`)

- **Set-up.** R5 exactly (same binary, `tip.ex` from c50c9e02; same settings), with `PSAMR.ps_rk_project=0` added, to 2 ms, a plotfile every 10 steps.
- **Prediction** (stated before running): little or no liquid below $-160$ kJ/kg by 2 ms, and no pile-up at $\alpha_1 = 0.0099$. **Falsifier:** a quarter or more of R5's bad liquid mass.
  - Correction to the stated baseline: I wrote "about 20 % of R5's liquid". That figure was the gate-test run's band share (R5g). R5's own figures are in the table below.
- **Result at 2 ms:**

  | | R5 | R5, projection off |
  |---|---|---|
  | Liquid below $-160$ kJ/kg | 358 cells, $1.95\times10^{-4}$ kg (7.0 % of the band $\alpha_1$ 0.0095 to 0.01) | 0 at every plotfile to 2 ms |
  | Below $-225$ | 32 cells, $2.3\times10^{-5}$ kg | 0 |
  | Below $-140$ | 1080 cells, $5.2\times10^{-4}$ kg | 0 |
  | Below $-120$ | $1.31\times10^{-2}$ kg | $1.09\times10^{-2}$ kg |
  | Below $-110$ | $5.64\times10^{-2}$ kg | $5.49\times10^{-2}$ kg |
  | Liquid in the band $\alpha_1$ 0.0095 to 0.01 | $1.75\times10^{-3}$ kg | $1.48\times10^{-3}$ kg |
  | Total liquid | 0.1668 kg | 0.1668 kg |
  | Steps to 2 ms, run time | 234, 1968 s | 234, 1038 s |

- **The prediction holds; the falsifier is not met.** With the stage projection off the bad trace liquid is gone, and every bar from $-140$ down is empty.
- What is left is the same in both runs: the mass between $-110$ and $-120$ is within 4 %, and between $-120$ and $-140$ R5 has about 20 % more. Whether that is physical cold liquid or something else has not been checked against order 2.
- So the stage projection onto mechanical equilibrium is the generator of the jet's defect, as the trace said.
- The projection also costs about half of R5's run time on the device here.
- **Not shown:**
  - the order-4 jet without the projection to 10.5 ms, and against order 2 (head position, liquid energies, rootless share);
  - why the projection's energy update removes energy from a liquid in tension;
  - whether the projection is needed for what it was added for (each stage a convex combination of admissible steps, DESIGN H-8).

  Its default (1 under order 4) and any change to it are Marc's.

GPU implications: none (no code change; a dial of existing code, run on the device).

#### The order-4 jet with the stage projection off, to 10.5 ms (17 December; peart GPU, `demo3_3d_L4_m6_j5iso/O4np`)

- **Set-up.** The full order-4 path, as the original order-4 run, with the mass limiter on (`ps_wp_mass_pos=1`) and `PSAMR.ps_rk_project=0`. The binary is `tip.ex` (c50c9e02), to 10.5 ms, with a plotfile every 20 steps. job_info confirms both settings. It is compared against base (`demo3_3d_L4_m6_o2_same`) and R5 (section 9), with the same scripts.
- **Predictions** (stated before running):
  - (a) it reaches 10.5 ms without abort, NaN or collapse;
  - (b) no liquid below $-160$ kJ/kg at any plotfile, and under 1 % of the liquid with no root at 10.5 ms (R5 13 %, base 0 %);
  - (c), weaker: the head within 3 base cells of order 2, and the axis gradient ratio closer to 1 than R5's 1.6 to 3.5.
- **(a) holds.** 1346 steps, exit 0, no failure line. It took 19 663 s, or 14.6 s per level-0 step, against R5's 20.5 s.
- **(b): the liquid is as valid as order 2's. The first half of (b) fails as written, but its bar was wrong.**

  Liquid at 10.5 ms, sampled by mass wherever $\alpha_1 > 10^{-6}$ (`phase_energy.py`, inverted with `pr_eval`):

  | | Base (order 2) | Order 4, projection off | R5 (projection on) |
  |---|---|---|---|
  | Liquid mass | 0.898 kg | 0.892 kg | 0.894 kg |
  | Mean $e_1$ | $-133$ kJ/kg | $-135$ kJ/kg | $-281$ kJ/kg |
  | $e_1$ beyond 0.5 m | $-136$ to $-143$ | $-139$ to $-145$ | $-319$ to $-321$ |
  | Trace liquid ($\alpha_1<0.02$): mass, $e_1$, $T_1$ | 0.625 kg, $-139$, 261 K | 0.662 kg, $-142$, 259 K | 0.775 kg, $-308$, 134 K |
  | No liquid root | 0 % | **0 %** | 13.3 % |
  | Below the triple point | 0 % | 0 % | 66 % |
  | Below $-225$ kJ/kg | 0 % | 0 % | 76 % |
  | Below $-160$ kJ/kg | 1.24 % | 1.65 % | 82 % |
  | Below $-150$ kJ/kg | 13.4 % | 14.0 % | 83 % |
  | Coldest $e_1$ sampled | $-357$ | $-181$ | $-868$ |
  | Vapour mean $e_2$ | 113.3 kJ/kg | 113.3 kJ/kg | 113.8 kJ/kg |

  - Liquid below $-160$ kJ/kg appears from 5.2 ms. It grows to 0.015 kg (26 000 cells, mostly level 2) by 10.5 ms. Below $-225$ it never exceeds 66 cells and $1.5\times10^{-7}$ kg.
  - Order 2 has the same share below $-160$ at 10.5 ms (1.24 % against 1.65 %), and a colder extreme. So that liquid is the jet's own cold liquid, not a second generator.
  - The $-160$ bar was set from R5's first 2 ms, before any liquid had cooled that far, and it is not a defect test after about 5 ms. The 7.6 ms reading I gave Marc on 16 December ("not just stray cells", 66 % near a level edge) is withdrawn in that sense.
  - The prediction that counts, under 1 % rootless, holds: 0 %, the same as order 2.
- **(c) fails: the head lag and the steep gradient stay.**

  | Time (ms) | 1.7 | 3.3 | 4.8 | 6.4 | 7.9 | 9.4 | 10.5 |
  |---|---|---|---|---|---|---|---|
  | Head behind order 2, projection off (base cells) | 0 | 2 | 3 | 4 | 5 | 6 | 6 |
  | Axis gradient ratio to order 2, projection off | 1.6 | 3.5 | 4.1 | 3.0 | 1.9 | 3.1 | 3.0 |
  | R5's head lag (base cells, its own times) | 0 | 2 | 1 | 0 | 5 | 5 to 10 | 9 |
  | R5's axis gradient ratio | 1.6 | 3.5 | 3.3 | 3.2 | 2.1 | 2.9 to 3.5 | 2.4 |

  - For comparison, R4 lags by 1 to 2 cells (ratio 1.1 to 1.3) and R3 by 0 (ratio 1.0).
  - The liquid inventory is within 0.3 to 2 % of order 2's at every pair.
  - The head still lags by 6 cells at 10.5 ms, against R5's 9, and the gradient at $x \approx 0.13$ to 0.14 m stays 3 times order 2's.
  - So the head lag and the steeper expansion near the nozzle are not caused by the energy defect or the hot gas. They belong to the order-4 reconstruction itself (R5 and this run differ from R4 in the reconstruction and from R3 in the stepping as well).
  - Whether order 4 or order 2 is nearer the converged jet there is not shown. Only a resolution study can say that.
- **Read.**
  - With the stage projection off, the order-4 jet's liquid and vapour energies match order 2's at 10.5 ms. No liquid lacks a root, none is below the triple point, and the vapour is no hotter.
  - The defect of section 11 is the stage projection's, over the whole run and not only at the start.
  - The run is 30 % cheaper per step than R5.
  - The order-4 jet still differs from order 2 in head position and near-nozzle gradient. That difference is not a defect shown so far.
- **Not shown:**
  - why the projection's energy update removes energy from a liquid in tension;
  - whether the projection is needed for what it was added for (DESIGN H-8). Every earlier order-4 verification ran with it on (the default under order 4);
  - which of order 4 or order 2 is right about the head and the near-nozzle gradient.

  The projection's default and any change to it are Marc's.

GPU implications: none (no code change; a dial of existing code, run on the device).

#### Why the projection drains a liquid in tension (17 December; off-line replay, Mac)

- **Method.** A new harness, `Exec/CO2_PipeBreak/proj_walk.cpp`, replays the stage projection's Newton walk (`hem::ps_pressure_relax_cell`, `hem_relax_x3.H:83` to 340) on one cell, against the solver's own PR branch inversion, and prints every iterate. It is fed the traced cell's "post resync" states from the jet trace (R5t, L2 (27, 106, 104)).
  - It reproduces the trace's "post projection" state to every printed digit. At step 527, stage 1, that is $\alpha_1$ 0.0093839373, $e_1$ $-147\,119.9$, $e_2$ $87\,132.3$.
  - Over all 72 projection hits of steps 420 to 599 it gives $-1882.5$ kJ/kg, the trace's sum exactly.
- **The walk at step 527, stage 1.** On entry, $\rho_1$ is 957.8 kg/m³ and $e_1$ is $-128.1$ kJ/kg. The liquid is in tension, so its pressure sits at the EOS's positive floor, $P_1 = 1000$ Pa (`hem_pr_state.H:488` to 503). The vapour is at 14.18 bar.

  | Iterate | $\alpha_1$ | $\rho_1$ (kg/m³) | $P_1$ | $T_1$ | $P_I$ charged on the step from it | $e_1$ after (kJ/kg) |
  |---|---|---|---|---|---|---|
  | 0 | 0.010045 | 957.8 | 0.01 bar (floor) | 262 K | 7.1 bar, step capped at $0.3\,\alpha$ | $-127.9$ |
  | 1 | 0.007031 | 1368 | 3354 bar | 340 K | 1684 bar | $-140.2$ |
  | 2 | 0.007735 | 1244 | 1301 bar | 307 K | 658 bar | $-145.6$ |
  | 3 | 0.008523 | 1129 | 431 bar | 279 K | 223 bar | $-147.0$ |
  | 4 to 8 | to 0.009384 | to 1025 | to 14.84 bar | to 256 K | 61, 19, 15 bar | $-147.1$ |

- **The cause.**
  - With $P_1$ at the floor, the liquid's pressure is flat in $\alpha_1$. The finite-difference slope sees only the vapour: $-1.6\times10^6$ Pa where the liquid's own is about $-3\times10^{10}$.
  - So the first Newton step is the full cap, $0.3\,\alpha_1$. It compresses the liquid by 30 %, to 3354 bar and 340 K, and charges it the work at $P_I = (P_1+P_2)/2 = 7$ bar.
  - The walk then expands the liquid back. Each step pays the work at the pressure at its start, 1684, 658, 223 bar, while the pressure falls during the step.
  - The compression came nearly free and the expansion is paid at the top of each step. The liquid ends 19.0 kJ/kg lower and 6 K colder, with its entropy down 73 J/(kg K); the vapour gains the same energy.
  - The update $e_k \mathrel{-}= P_I\,\delta\alpha_k/m_k$ (left end point, explicit) conserves the total, but its split depends on the path. A path that overshoots by a factor of 40 in $\delta\alpha$ and comes back gives a different split.
- **The end state depends on the step cap; the same entry state, replayed:**

  | `step_cap_frac` | Final $\rho_1$ | $\Delta e_1$ | $T_1$ | $P$ |
  |---|---|---|---|---|
  | 0.3 (the code's) | 1025.3 | $-19.04$ kJ/kg | 256.4 K | 14.84 bar |
  | 0.1 | 969.1 | $-1.16$ | 263.7 K | 14.22 bar |
  | 0.03 | 965.5 | $-0.07$ | 264.1 K | 14.18 bar |
  | 0.01 down to 0.0003 | 965.3 | $+0.003$ to $+0.008$ | 264.1 K | 14.18 bar |

  The walk converges, as the cap shrinks, to a 0.8 % compression of the liquid that brings it to the vapour's 14.18 bar and changes $e_1$ by under 10 J/kg.
- **All 72 hits are this.** Every one entered with the liquid at the pressure floor. The sum is $-1882.5$ kJ/kg at cap 0.3 and $+0.8$ kJ/kg at cap 0.001, each hit replayed from its traced entry state. That is not a rerun: the states after a small-cap hit would differ.
- **Read.**
  - The stage projection removes energy from a liquid in tension because the pressure floor hides the liquid's stiffness from the Newton slope. The capped first step then overshoots into extreme compression, and the explicit work quadrature does not undo that overshoot on the way back.
  - The operator as designed, an instantaneous $P_1 = P_2$ with interfacial work at $P_I$, would leave this liquid almost untouched.
  - Two of the code's choices combine to cause it:
    - the floor on $P_1$, made for a mixture rule (`hem_pr_state.H:488` comment);
    - the cap of $0.3\,\alpha$, a fraction of the volume and not of the liquid's density change.
  - The reaction step's relaxation (X3F, mode 6) does not use this walk, which may be why the defect is the stage projection's alone. That is not checked.
- **Not shown:**
  - whether a fix to the walk (any of: a slope that sees through the floor, a cap on the density change, the work at the step's end or mid point) removes the jet's defect in a run;
  - whether the reaction step's relaxation or the mode-0 relaxation elsewhere meets the same walk.

  Any such change is a solver change and Marc's.

GPU implications: none (an off-line replay; no solver change).

#### The fix, `PSAMR.ps_pr_closure=1`, on the jet (17 December; peart, code 80246a42)

- **Set-up.**
  - The fix is the pressure projection as equations (`docs/DESIGN_ps_pr_closure.md`, dc336186). Dial 1 applies it to the stage projection only.
  - Two runs, each R5 exactly plus `PSAMR.ps_pr_closure=1`, from a fresh build of 80246a42 (gnu):
    - **R5tprc:** the traced host run, 64 ranks, to level-0 step 150. It traces cell (27, 106, 104) on level 2 as R5t did.
    - **R5prc:** the GPU run to 2 ms, a plotfile every 10 steps.
  - The first GPU attempt failed at start-up with "out of memory": another job held 73.5 of the device's 98 GB. Its folder is `R5prc_oom`. The run was relaunched once the device was free.
- **Predictions** are those of DESIGN section 8, stated before the runs.
- **2. The jet trace: holds.** Levels 420 to 599, cell offset 0, by `ledger.py`:

  | | R5t (walk) | R5tprc (dial 1) |
  |---|---|---|
  | Projection's summed $\Delta e_1$ | $-1882.5$ kJ/kg (360) | $+0.001$ kJ/kg (360) |
  | Hydro's summed $\Delta e_1$ | $+1798.6$ kJ/kg | $-10.2$ kJ/kg |
  | Projection's summed $\Delta\rho_1$ | $+6622$ kg/m³ | $+1.2$ kg/m³ |
  | Cell at step 592: $\alpha_1$, $\rho_1$, $e_1$ | 0.00996, 1074 kg/m³, $-175.9$ kJ/kg | 0.0148, 898 kg/m³, $-108.5$ kJ/kg |
  | Host run time to step 150 | 1698 s | 1244 s |

  The bar was within 5 kJ/kg of zero. The hydro's large returns (+1799) were its answer to the projection's overshoot; with the overshoot gone they are gone too.
- **3. R5 to 2 ms: holds.** By `bad_trace.py` and `alpha_hist.py`:

  | | R5 | Projection off (R5np) | Dial 1 (R5prc) |
  |---|---|---|---|
  | Liquid below $-160$ kJ/kg | 358 cells, $1.95\times10^{-4}$ kg | 0 at every plotfile | 0 at every plotfile (25) |
  | Below $-225$ | 32 cells | 0 | 0 |
  | Below $-140$ | 1080 cells | 0 | 0 |
  | Below $-120$ at 2 ms | $1.31\times10^{-2}$ kg | $1.093\times10^{-2}$ kg | $1.093\times10^{-2}$ kg |
  | Below $-110$ at 2 ms | $5.64\times10^{-2}$ kg | $5.489\times10^{-2}$ kg | $5.484\times10^{-2}$ kg |
  | Liquid in the band $\alpha_1$ 0.0095 to 0.01 | $1.75\times10^{-3}$ kg | $1.48\times10^{-3}$ kg | $1.45\times10^{-3}$ kg |
  | Total liquid | 0.1668 kg | 0.1668 kg | 0.1668 kg |
  | Steps to 2 ms, device run time | 234, 1968 s | 234, 1038 s | 234, 1056 s |

  With the projection kept on and fixed, the liquid's energies match the projection-off run to 0.1 % in every band.
- **6. Cost: holds.** 1056 s against 1038 s with the projection off and 1968 s today. The fixed projection costs 2 % of the run where the walk cost 47 %.
- **5. Failures: not checked.** The `proj_fail_*` counters print only with `PSAMR.ps_diag_mass=1` on a host build. None of these runs set it.
- **4. and 7.** The run to 10.5 ms (rootless share, head lag) has not been made.
- **Read.** The fix removes the jet's energy defect while keeping the projection. To 2 ms it is indistinguishable from turning the projection off, at the same cost.
- **Not shown:**
  - the failure counters (prediction 5);
  - the run to 10.5 ms against order 2;
  - prediction 1 (dial 0 bitwise on the regression decks and references) on this build: Fable checked five 1-D order-4 decks, not the full cycle;
  - the reaction step's floored-residual refusals;
  - the GERG backend's floor.

  The default of `ps_pr_closure` is Marc's. If it becomes 1, the order-4 references change and must be re-recorded.

#### The fix on the order-4 jet to 10.5 ms (17-18 December; peart GPU, `demo3_3d_L4_m6_j5iso/O4prc`)

- **Set-up.** O4np exactly (full order 4, `ps_wp_mass_pos=1`, 10.5 ms, a plotfile every 20 steps), with the stage projection on (`ps_rk_project=1`) and fixed (`ps_pr_closure=1`). The binary is `prc.ex` (80246a42). Post-processing is O4np's scripts (`bad_trace.py`, `phase_energy.py` with `pr_eval`, `j5_compare.py`).
- **Predictions** (stated before the run):
  1. Under 1 % of the liquid rootless, none below the triple point, mean $e_1$ within 5 kJ/kg of order 2's $-133$. Falsifier: more than 1 % rootless.
  2. Liquid below $-160$ kJ/kg about O4np's share (1.65 % at 10.5 ms; R5 82 %). Falsifier: 5 % or more.
  3. The head lags order 2 by about 6 base cells, as O4np. Falsifier: under 3 or over 9.
  4. Step time within 10 % of O4np's 14.6 s.
- **Result at 10.5 ms:**

  | | Base (order 2) | O4np (projection off) | O4prc (projection fixed) | R5 |
  |---|---|---|---|---|
  | Rootless liquid | 0 % | 0 % | 0 % | 13.3 % |
  | Below the triple point | 0 % | 0 % | 0 % | 66 % |
  | Liquid, mean $e_1$ | 0.898 kg, $-133$ kJ/kg | 0.8949 kg, $-135.33$ | 0.8948 kg, $-135.36$ | $-281$ |
  | Vapour $e_2$ | 113.3 kJ/kg | 113.255 | 113.252 | 113.8 |
  | Below $-160$ kJ/kg | 1.24 % | 0.0148 kg, 1.65 % | 0.0165 kg, 1.84 % | 82 % |
  | Below $-225$ kJ/kg | | 48 cells, $7.1\times10^{-8}$ kg | 39 cells, $2.2\times10^{-8}$ kg | |
  | Head lag behind order 2 | | 6 base cells | 6 base cells | 9 |
  | Axis gradient, order 4 / order 2 | | 3.0 | 2.0 | |
  | Steps, s per level-0 step | | 1346, 14.61 | 1345, 14.50 | 1507, 20.51 |

  The liquid's bands by $\alpha_1$ agree with O4np's to the printed digit (trace liquid 0.662 kg at $-141.7$ kJ/kg in both, bulk 0.230 kg at $-117.3$). The $x$ bins of `phase_energy.py` agree to 0.3 kJ/kg.
- **All four predictions hold.** With the fix, the projection stays on and the order-4 jet's liquid is order 2's, at the cost of the projection-off run.
- The axis gradient (ratio 2.0 against O4np's 3.0, and 2.1 against 3.1 at the previous pair) was not predicted. It is one quantity at two snapshots and has not been looked into.
- **What is left between order 4 and order 2** is the 6-cell head lag and the steeper gradient near the nozzle, which section 12 puts in the reconstruction.
- **Not shown:**
  - the failure counters (`ps_diag_mass=1`, host build);
  - dial 0 bitwise on the full regression cycle;
  - which order is right about the head (no convergence study).

  The default of `ps_pr_closure` is Marc's.

GPU implications: the dial travels in `eos.dials` and runs on the device; R5prc and O4prc are that test. The one 3-D CUDA compile of `PSAMR_advance.cpp` took about an hour in ptxas, at 28 GB of memory, likely because the new kernel is inlined into every caller of `ps_pressure_relax_cell`.

#### The checks before the default (18 December; Mac and peart)

Marc's word on 17 December: "Checks first, then 1".

- **Dial 0 on the full regression cycle (Mac, llvm, tip `1a17ae08`, tag `prc0`): pass.** All 22 runs are byte-identical to the 30 November references, the battery fingerprint reads 21 identical, 0 changed, 0 missing, and the IMEX differences are zero. The 30 November references are therefore still current for this tip at dial 0.
- **Dial 1 on the reference set (tag `prc1`, `EXTRA="PSAMR.ps_pr_closure=1"`, same binary; the battery is not reached by `EXTRA`).** Largest difference against the references, as a fraction of each field's range:

  | Runs | Difference |
  |---|---|
  | `b5_heun`, `b5_o4lie`, `b5_imex`, `tb_bare`, `tb_imex`, `xc_bare` | none (byte-identical; no stage projection) |
  | `b5_o2`, `o2ctl`, `rk4`, `x3fo1` | $1$ to $4\times10^{-8}$ |
  | `b5_m2` | $3.5\times10^{-5}$ |
  | ADV2D (`fb_*`) | about $7\times10^{-14}$ |
  | `xc_o4`, `xc_rk4`, `xc_imex` | $3\times10^{-6}$ to $1.7\times10^{-5}$ |
  | `tb_rk4` | $1.7\times10^{-3}$ |
  | `tb_o4` | $7.0\times10^{-2}$ in $\alpha_2\rho_2$; 1.1 to $2.5\times10^{-2}$ in density, pressure, velocity and the energies |

  The `tb_o4` change sits only in columns 199 to 255 (the vent). There, against order 2 (`tb_bare`, columns 190 and up, L2 over range), the walk and the fix are equally far away: vapour mass $4.71\times10^{-2}$ (walk) and $4.84\times10^{-2}$ (fix), with $2.68\times10^{-2}$ between them. Mean vapour mass over columns 220 to 240: walk 5.8435, fix 5.9913, order 2 5.8420.
- **The failure counters (prediction 5).** On peart, host build, R5 to 2 ms at 56 ranks with `ps_diag_mass=1` (`demo3_3d_L4_m6_e0b/cnt_d1` and `cnt_d0`), `proj_fail` (input, eos, slope, iter) reads 0, 0, 0, 0 at both dials over 234 steps. The tube on the Mac reads the same at both dials. **Prediction 5 holds.**
  - The other counters (`barrier`, `eos_fail`, `entry_subtrip`) are incremented only inside the walk, so their zeros at dial 1 say nothing. At dial 0, `entry_subtrip` reads 0 liquid and 299 756 vapour.
  - The number of projected cells is not printed, so the planned 1-in-$10^4$ fraction cannot be formed; the refusal count is zero anyway.
  - On the host the fix saves only 8 % (2427 s against 2630 s), against 47 % on the GPU.

#### The tube convergence ladder (18 December; peart, 20 MPI ranks per run, gnu, code `80246a42`)

Marc asked for a converged tube result to judge the order-2 and order-4 solutions.

- **Set-up.** The `CO2_TBlowdown` tube (`inputs-x`: 1 m of supercritical CO2 at 100 bar and 320 K, vented at $x=1$), 16 cells across, $N$ = 256, 512, 1024, 2048, 4096 and 8192 along the pipe, to $t = 8.5838\times10^{-4}$ s, `ps_validate=1`. Three schemes at each $N$:
  - order 2 (the deck as it is);
  - order 4 with the walk (`do_mol=1 rk_order=3 ps_wp_order=4 ps_pr_closure=0`);
  - order 4 with the fix (the same with `ps_pr_closure=1`).

  The flow is one-dimensional, so each profile is the mean across the pipe; finer profiles are averaged down to compare. Differences are L1 over the order-4-fix 8192 range, for the whole tube and for the vent region $x > 0.78$. Scripts `tb_ladder.sh` and `tb_conv.py`; output in `/media/datastore/marcusd/CO2_TBlowdown_ladder` (`profiles.npz`, `~/tmp/tb_conv_8192.txt`). All 18 runs ended at the stop time with exit 0. The 8192 rung took 4.4 hours.
- **Predictions** (stated before the runs):
  1. The tube converges: the differences between successive grids shrink, at a rate near 1 in L1. Falsifier: they stop shrinking at the finest grids.
  2. The finest order-2 and order-4 runs agree within their own finest-step differences.
  3. Order 4 has a smaller L1 error than order 2 at 256, at either dial.
  4. The difference between the walk and the fix shrinks with refinement. No prediction of which is closer.
- **Successive differences in the vent region** ($N$ against $2N$, same scheme):

  | | 256 | 512 | 1024 | 2048 | 4096 |
  |---|---|---|---|---|---|
  | Order 2, vapour mass | 1.61e-2 | 1.63e-2 | 1.24e-2 | 9.7e-3 | 2.31e-2 |
  | Order 4 walk, vapour mass | 2.93e-2 | 2.57e-2 | 1.99e-2 | 1.75e-2 | 1.65e-2 |
  | Order 4 fix, vapour mass | 3.08e-2 | 3.10e-2 | 1.95e-2 | 1.69e-2 | 1.82e-2 |
  | Order 2, pressure | 7.6e-3 | 6.8e-3 | 5.3e-3 | 3.6e-3 | 5.5e-3 |
  | Order 4 walk, pressure | 5.9e-3 | 5.4e-3 | 4.0e-3 | 2.6e-3 | 2.8e-3 |
  | Order 4 fix, pressure | 6.2e-3 | 5.4e-3 | 3.6e-3 | 2.9e-3 | 3.0e-3 |
  | Order 2, velocity | 6.8e-3 | 5.4e-3 | 4.8e-3 | 3.0e-3 | 2.8e-3 |
  | Order 4 fix, velocity | 6.1e-3 | 3.5e-3 | 2.6e-3 | 1.7e-3 | 1.5e-3 |

  Over the whole tube the pattern is the same, about four times smaller.
- **The vapour mass near the vent keeps growing with refinement.** Mean $\alpha_2\rho_2$ over $x$ = 0.90 to 0.98: order 2 reads 8.08, 8.15 and 8.44 at 2048, 4096 and 8192; order 4 with the fix 8.21, 8.36 and 8.50. The largest order-2 changes from 4096 to 8192 sit at $x \approx 0.79$, where the pressure differences also peak.
- **Error against the finest runs, vent region.** Pressure against order 2 at 8192: order 2 at 4096 is $5.5\times10^{-3}$; order 4 with the fix at 1024 is $6.0\times10^{-3}$. Against order 4 at 8192, order 4 beats order 2 at every $N$ in density, pressure and velocity, by about 30 % at 256 and a factor of 3 in pressure at 4096. In vapour mass the gain is 10 to 20 %. At 4096 an order-4 run took 1.4 times an order-2 run's time (95 against 68 minutes).
- **The finest runs against each other** (8192, vent region): order 2 against order 4 differ by $4.0\times10^{-3}$ in pressure and $1.35\times10^{-2}$ in vapour mass. The walk against the fix differs by $2.7\times10^{-4}$ in pressure and velocity, $2.7\times10^{-3}$ in density and $1.34\times10^{-2}$ in vapour mass.
- **Verdict on the predictions:**
  1. **Refuted for vapour mass, held for the rest.** Density, pressure and velocity converge slowly (0.6 to 0.8 per doubling), well short of rate 1. Vapour mass does not converge: order 2's last step grows from $9.7\times10^{-3}$ to $2.3\times10^{-2}$, and order 4's stays at about $1.7\times10^{-2}$. Order 2's pressure step grows too.
  2. **Held, narrowly.** The gap between orders is inside order 2's last step ($5.5\times10^{-3}$ pressure, $2.3\times10^{-2}$ vapour) but above order 4's in pressure ($4.0$ against $2.9\times10^{-3}$).
  3. **Held, and at every $N$.** For the mechanical fields, order 4 at 1024 is about as accurate as order 2 at 4096.
  4. **Refuted.** The walk and the fix agree in the mechanical fields to $3\times10^{-4}$ and differ only in how the mass is split between the phases. That split does not shrink with refinement and is the size of each scheme's own unsettled vapour mass, so the tube cannot say which of the two is closer to the answer.
- **New open item.** The amount of vapour formed near the vent depends on the grid down to 8192 cells along the pipe, in every scheme. Why has not been looked into.
- **For the default:** the tube is neutral between the walk and the fix. The jet is not: the fix removes the walk's drain of the trace liquid's energy at the projection-off run's cost. The checks hold. Marc's word on 18 December: record, then set the default to 1.

#### The default set to 1 (18 December)

`PSAMR.ps_pr_closure` defaults to 1 (`hem_eos_api.H`; dial table in `docs/RUNNING.md`). Predictions before the cycle: the 22 runs byte-identical to the dial-1 runs `prc1`, and the battery changed only in rows that run order 4 with the stage projection. **Both hold:** every plotfile is identical to `prc1`, and the battery reads 21 identical, 0 changed (no battery row reaches the stage projection). The references are re-recorded from this cycle; the 30 November set is kept as `ref_pre_prc` (scratchpad and `~/src/PSAMR-trial/imex_scratch_backup/refs_data`). The battery fingerprint `aud_ref` is unchanged.

GPU implications: none new. The kernel is the one R5prc and O4prc ran on the device; only the default value of a host-read dial changes. Any CUDA build of `PSAMR_advance.cpp` keeps its hour in ptxas.

## 13. J5: which order is right about the head, order 2 one level finer (planned 19 December 2026, Marc's word)

After the fix the order-4 jet's liquid is order 2's, but its head still lags order 2's by 6 base cells at 10.5 ms, with its steepest axis gradient at $x \approx 0.137$ m against order 2's $0.150$. Neither has been shown converged. On the tube (section 12) order 2's error shrank by 0.6 to 0.8 per doubling and order 4 was about 3 times more accurate in the mechanical fields, which suggests the lag is order 2's error; the tube is one-dimensional and the jet is not.

- **The run.** Order 2 on the jet deck with the same-code order-2 run's settings (`demo3_3d_L4_m6_o2_same`: `ps_strang=1`, `ps_rk_project=1`, `ps_rk_project_stall=1e-6`, `ps_wp_pos_cont=1`, `ps_mu=0.2`, the order's own settings at the inputs file's order-2 values), with `amr.max_level=3` and the three tags' own `max_level` (`ldtag`, `atag`, `pgtag`) raised from 2 to 3: finest cells 2.0 mm against 3.9. Base grid, tag thresholds and the noise seed unchanged. To 10.5 ms, plotfiles every 100 steps, checkpoints every 250, binary `prc.ex` (`80246a42`, O4prc's). Order 2 here does not reach the stage projection (it runs only on the method-of-lines path), so `ps_pr_closure` does not touch it.
- **Steps.**
  1. *Code control*: `prc.ex` at order 2 on three levels to step 200, compared with `o2_same`'s step-200 plotfile by `j5_compare.py`. Expected identical by every measure; if not, the code between the binaries moves order 2 and the plan stops.
  2. *Sizing*: `o2_same`'s checkpoint at step 1500 restarted with level 3 allowed, for 10 steps: level-3 cells, seconds per step and memory at the time that matters.
  3. *The run*, queued behind Marc's ERF job on the GPU, launched only if step 2 reads at most 40 s per step and 40 GB; otherwise the numbers go to Marc first.
- **Measures** (`j5_compare.py`, each place from the finest level covering it), at matched times for order 2 on three levels, order 2 on four, and O4prc: head position; position of the steepest axis pressure gradient (its size grows with resolution at any shock, so only its place is compared); liquid mass; coldest Independent liquid.
- **Predictions.**
  - (a) Sizing: level 3 holds 5 to 20 M cells at 10.5 ms, at 15 to 40 s per step and at most 30 GB. Falsifier: any outside its range (changes the plan, not the reading).
  - (b) Head: if order 4's head is the more accurate, the four-level order-2 head moves back toward it by 1.5 to 3 base cells at 10.5 ms (the lag from 6 to 3 to 4.5). Falsifiers: it moves less than 1 base cell, the measure's floor (order 2's head settled at this resolution, the lag order 4's own error, the reconstruction next); or it moves forward, away from order 4.
  - (c) Near-orifice shock: the four-level order-2 steepest-gradient position moves from 0.150 m toward 0.137 m by at least a third of the gap. Falsifier: it stays within one level-3 cell of 0.150 m.
- **What it cannot show:** one finer level gives a direction, not convergence. Order 4 on four levels (about 3.3 times the cost, 30 hours or more) is left for later.

GPU implications: no code change; the device runs an existing binary.

### 13.1 Amendment: the head is on the base grid; refine it instead (19 December, Marc's word)

- **Code control: passed.** `prc.ex` at order 2 on three levels to step 200 is byte-identical to `o2_same`'s step 200 on every level, and `j5_compare.py` reads every measure equal at steps 100 and 200.
- **Sizing.** The first attempt asked for a 40 GB arena beside Marc's ERF jobs (73.5 GB held) and stopped at start; the queue script waited for one ERF process, not for free memory. Rerun in 18 GB: at 11.9 ms level 3 holds 2.8 to 3.05 M cells (0.53 % of the domain, a sixth of level 2's region), 17.7 s per step, 13.9 GB used. Prediction (a): **refuted on the cell count** (below the 5 to 20 M range), held on time and memory.
- **The finding that changes the plan.** At every pair from 6.4 to 10.5 ms, in both orders, `j5_compare.py` takes the head from level 0, the 1.56 cm base cells: the finer levels are made only around the orifice, and the head is never refined. The 6-cell lag forms on the base grid, and a fourth level near the orifice cannot move it for want of resolution. The four-level run would test (c) only.
- **The amended run.** Order 2, three levels as before, plus a fourth refinement indicator `vtag`: `x_velocity` above 17.5 m/s (5 % of the peak, the head measure's own threshold) up to level 2. The head goes to 3.9 mm cells, refined 4 times; the orifice keeps its resolution. A sizing with the tag on four levels (11.3 M cells) ran out of memory beside ERF; on three levels it is about 8.6 M cells.
- **Predictions.**
  - (a') The run fits beside ERF: at most 20 GB, 7 to 14 s per step at 10.5 ms. Falsifier: out of memory, or over 14 s.
  - (b) As written: the head moves back toward order 4's by 1.5 to 3 base cells at 10.5 ms. Falsifiers: under 1 base cell, or forward. With the head itself refined, a move under 1 cell now reads as order 2's head settled, and the lag as order 4's own error.
  - (c) Dropped: the orifice is not refined.
  - j5_compare's head is taken from the finest level covering the axis there; the run's head should read from level 2. Falsifier of the test itself: the head still reads from level 0 or 1 (the tag did not reach it).

### 13.2 Result: order 2's head does not move when refined 4 times (19 December; peart GPU, `demo3_3d_L5_o2/VT`)

- **The run.** Order 2, three levels plus `vtag` (section 13.1), from step 0 to 10.5 ms beside Marc's ERF: 1321 steps, exit 0, 8853 s (6.7 s per level-0 step on average), arena 17.4 GB used. At 10.5 ms level 1 holds 1.79 M cells (21 % of the domain) and level 2 5.78 M (8.6 %). Prediction (a'): **held** on memory (under 20 GB) and on the average time (within 7 to 14 s at the end is not separately read).
- **The test counts.** `j5_compare.py` takes the head from level 2 (3.9 mm cells) at every plotfile from 0.9 to 10.5 ms; the three-level run's head reads from level 0 (1.56 cm) from 1.7 ms on.
- **Head, refined against unrefined** (`cmp_VT_vs_o2.txt`, 14 pairs, gaps under 14 µs): the difference stays between $-0.62$ and $+1.38$ base cells at every time, and is $+0.38$ base cells (6 mm) at 10.5 ms. The axis gradient's place is unchanged ($x = 0.148$ to $0.152$ m), its size within 4 %; the liquid mass within $7\times10^{-4}$.
- **Order 4 against the refined order 2 at 10.5 ms** (gap 0): head 1.6016 m against 1.7012 m, a lag of 6.4 base cells, as against the unrefined order 2 (6.0). The other pairs of `cmp_O4prc_vs_VT.txt` have gaps of 0.17 to 0.32 ms (order 2's plotfiles every 100 steps), worth 2 to 4 cells of head travel, and are not read.
- **Prediction (b): refuted.** Order 2's head moves less than one base cell under a 4-fold refinement of the head region, so at this resolution it is settled. The 6-cell lag is order 4's own, made on the base grid where its head sits (O4prc reads its head from level 0 at every pair from 1.6 ms on).
- **What this does not show:** whether order 4's head moves when refined. The resolution near the orifice was not changed, so a shared error there is not excluded. The next test would be order 4 with the same tag.

GPU implications: none; existing binary.

### 13.3 Order 4 with its head refined (planned 19 December, Marc's word)

- **Sizing.** O4prc's checkpoint at step 1250 (9.8 ms) restarted with O4prc's settings plus `vtag` (section 13.1), 10 steps on the free GPU: level 1 1.93 M cells, level 2 6.95 M (10.4 % of the domain), 41.5 s per step including one regrid, 30.3 GB. The full run to 10.5 ms is estimated at 10 to 15 hours. It does not fit beside an ERF job of 73.5 GB.
- **The run.** O4prc exactly plus `vtag`, from step 0 to 10.5 ms, plotfiles every 20 steps (O4prc's cadence, so the pairs are matched in time), checkpoints every 250, binary `prc.ex`.
- **Prediction.** If order 4's head error is made on the base grid, the refined order-4 head moves forward toward order 2's by at least 3 of the 6 base cells at 10.5 ms. Falsifier: it moves less than 1 base cell; then both heads hold under refinement and the lag comes from elsewhere, most likely the orifice region, which neither run refines further.
- **The test counts** only if the run's head reads from level 2.
- **Measures:** `j5_compare.py` against O4prc (the same scheme, head unrefined) and against the head-refined order 2 (`VT`).

GPU implications: none; existing binary.
- **Held (19 December, Marc's word).** The launch at 17:10 stopped at start, out of memory: two ERF jobs of Marc's (started 16:58 and 17:02) held about 82 GB, leaving 14.6 GB against the 32 GB asked. Nothing ran. The script is `~/tmp/o4vt.sh` on peart (backup in `imex_scratch_backup`); it needs about 34 GB free for 10 to 15 hours, and an ERF job of 73.5 GB started beside it would fail.
- **Launched (19 December, 19:57, Marc's word)** on the free GPU; the failed start's folder is kept as `O4VT_oom`.

### 13.4 Result: order 4's head does not move when refined either (20 December; peart GPU, `demo3_3d_L5_o2/O4VT`)

- **The run.** 1344 steps to 10.5 ms, exit 0, no NaN or abort in the log; 19:57 to 04:53, 32 125 s, 23.9 s per step on average (the sizing's 41.5 s was a regrid-heavy sample), arena 32.4 GB.
- **The test counts:** the head reads from level 2 at every one of the 14 paired times.
- **Against O4prc** (same scheme, head unrefined; pairs matched to under 3e-6 s): the refined head is ahead by +0.00 to +1.12 base cells at every time, and by **+0.12 base cells at 10.5 ms** (1.6035 against 1.6016 m). Mass inventory within 3.4e-4. The shear thickness at x = 0.25 m is unchanged (8.4 cells).
- **Against VT** (order 2, head refined; gap 0 at 10.5 ms): heads 1.6035 against 1.7012 m, a lag of **6.25 base cells** (6.4 against the unrefined order 2, section 13.2).
- **Prediction refuted.** The prediction was at least 3 of the 6 cells forward; the falsifier, under 1 cell, holds. Both heads hold under refinement of the head region, so the lag is not made at the head on the base grid. Following the falsifier, it comes from elsewhere. The orifice region is the leading suspect, and neither run refines it further.
- **Pointers to the orifice, already in these files (not yet tested):**
  - The steepest axis pressure gradient sits at x = 0.129–0.145 m in order 4 against 0.148–0.152 m in order 2. That is about one base cell nearer the nozzle, and it is 2–4 times steeper in order 4, with or without head refinement.
  - At 10.5 ms order 4's peak axial velocity is 2.7 % higher (358 against 349 m/s).
- **Correction (20 December).** The first version of this record said the domain holds 0.57 % less mass in order 4 and that order 4 puts less mass through the orifice. Both were wrong. `j5_compare.py`'s inventory is liquid mass (the integral of `alpha1_rho1`). Total mass differs by 0.035 % (178.313 against 178.376 kg). The mass flow at x = 0.001 m is 363–365 kg/s in both orders at five times from 1.7 to 10.5 ms; order 4's inlet momentum flux is about 1 % lower. The difference near the nozzle is in the first shock on the axis: at 10.5 ms on level 2 order 4 has reversed flow behind it (lowest axis velocity −117 m/s at x = 0.150 m) and order 2 does not (lowest +197 m/s). Read by a planning agent and checked independently (`axis_chk.py`, backup in `imex_scratch_backup`).

GPU implications: none; existing binary.

### 13.5 The orifice test, step 1: cross restart (planned 20 December, Marc's word)

The question (from a planning agent's read of the existing plotfiles, section 13.4's correction): which first shock on the axis is right? Order 4 has a sharp shock about one base cell nearer the nozzle, with a reversed-flow bubble behind it (20–55 mm long, under 16 mm in radius) from about 3 ms. Order 2 has a smeared shock and no reversal. The head lag starts at about 4 ms and grows about 1 base cell per ms, which fits the bubble feeding the head about 2 ms later. Three readings: (a) order 2 under-resolves a real disk; (b) the bubble is a grid instability of the less dissipative order-4 path; (c) both are stable states and start-up picks one. Step 1 tests (c) cheaply, at the present resolution.

- **Run X2:** order 2's settings exactly (o2_same's, as in the section 13.1 control), restarted from order 4's checkpoint `chk_O4prc00500` (4.072 ms), to 7.0 ms.
- **Run X4:** O4prc's settings exactly, restarted from order 2's checkpoint `chk_s00500` (4.136 ms), to 7.0 ms.
- Both use binary `prc.ex`, three levels, the deck's tags, and plotfiles every 20 steps. They run one after the other on peart's GPU after a 5-step trial of each; whether one path's checkpoint restarts under the other is not yet known. Estimates: X2 about 0.5 h (arena 12 GB), X4 about 1.5 h (arena 24 GB).
- **Controls:** the donor runs themselves, O4prc and o2_same over the same times, measured the same way.
- **Measure** (`axis_ts.py`), at every plotfile: the lowest axis velocity on level 2 for x = 0.08–0.40 m (cells within 8 mm of the axis), and its place. Also `j5_compare.py`'s steepest axis dP/dx and its position.
- **Prediction:** each run takes on its own scheme's structure within 1 ms. X2's lowest axis velocity stays above 170 m/s in every plotfile after 5.1 ms. X4 shows reversed flow (below 0) in at least one plotfile by 5.2 ms, and in at least as large a share of its plotfiles from 5.2 to 7.0 ms as O4prc shows over the same times. The steepest dP/dx moves to each scheme's own place (order 2 at 0.147–0.152 m, order 4 at 0.127–0.145 m).
- **Falsifier:** either run keeps its donor's structure to 7.0 ms (X2 still reversing, or X4 never reversing). Then two structures are both stable (reading c), start-up history matters, and step 2 (one more level at the orifice) must run from step 0 rather than from a checkpoint.
- **Also, no GPU:** read the order-4 positivity, fallback and projection counters in `run_O4VT.log`.

GPU implications: none; existing binary, no code change.

### 13.6 Result: the bubble and the head lag follow the history, not the scheme (20 December; peart GPU, `demo3_3d_L5_o2/xr`)

- **Runs.** Both 5-step trials passed: each path's checkpoint restarts under the other's settings. X2 (order 2 from order 4's state): 374 steps, 4.07 to 7.0 ms, 24 min, 7.6 GB used. X4 (order 4 from order 2's state): 369 steps, 4.14 to 7.0 ms, 81 min, 13.0 GB used. Both exit 0, no NaN or abort; step sizes equal to the controls' (7.6 to 7.9e-6 s; X4's last 1.6e-6 s is the step cut to reach 7.0 ms).
- **Lowest axis velocity, level 2, x = 0.08–0.40 m** (`axis_ts.py`, every 20 steps):

| Time | O4prc (control) | X2: order 2 from order 4 | o2_same (control) | X4: order 4 from order 2 |
|---|---|---|---|---|
| 4.1–4.2 ms (start) | −190 to −205 | −183 | +177 to +180 | +178 |
| 4.7 ms | −157 | −138 | +194 | +177 |
| 5.2 ms | −123 | −104 | +194 | +191 |
| 5.5 ms | −75 | −46 | +189 | +125 |
| 5.7 ms | −53 | −37 | +185 | +113 |
| 6.0 ms | −41 | −9 | +194 | +149 |
| 6.1 ms | −52 | +19 | +195 | +168 |
| 6.4 ms | −39 | +87 (now at x 0.36) | +191 | +167 |
| 7.0 ms | −83 | +92 (x 0.37) | +190 | +82 (x 0.37) |

  - X2 tracks O4prc's own decay of the bubble within 15–35 m/s until 5.5 ms, then loses the reversal at 6.1 ms while O4prc's bubble holds and deepens again (−83 at 7 ms). After that X2's lowest axis value sits downstream at x = 0.36 m, the remnant moving away.
  - X4 never reverses in 2.9 ms. Its lowest value dips to 113 m/s at 5.7 ms; order 2's stays at 185–197.
- **Shock.** X4's steepest axis dP/dx sits where order 2's does (0.152 m) and is 2.2–2.7 times as steep. X2's is as steep as order 2's own (1.09) by 7 ms. Sharpness belongs to the scheme; place and bubble go with the history.
- **Heads at 7.0 ms** against o2_same, corrected for the 38 µs pair gap (about 0.4 base cells): X4 −0.6 base cells (within the 1.4-cell floor); X2 −3.6; O4prc −3.8. At 5.7 ms X4 is level with order 2 (0.0) and X2 is 2 cells behind. **The head lag goes with the bubble, not with the order.** Order 4 without the bubble keeps order 2's head; order 2 carrying the bubble for 2 ms makes order 4's lag.
- **Prediction refuted.** X2 was not above 170 m/s after 5.1 ms: it kept the reversal for 1.9 ms and is not above 170 by 7 ms. X4 did not reverse by 5.2 ms, nor at all. **The falsifier holds for X4:** order 4 keeps the donor's no-bubble structure to 7.0 ms. For X2 it holds only in part: order 2 erases the bubble, but in about 2 ms, not 1.
- **Reading.** Reading (c), for order 4: it holds both structures, the bubble (O4prc, to 10.5 ms) and none (X4, to 7 ms). Which one it holds is set by its start-up, where the bubble formed between 2.5 and 3.3 ms. Order 2 holds only the no-bubble structure. The 6-cell head lag at 10.5 ms is the bubble's product, not a property of order 4's scheme on the jet as such. Not shown: which structure is physically right; whether X4 would form a bubble later than 7 ms; whether a finer grid at the orifice removes order 4's second structure or order 2's inability to hold it.
- **Consequence for step 2:** as the falsifier says, the orifice refinement must run from step 0, not from a checkpoint. The bubble's formation in order 4's start-up (2.5–3.3 ms, O4prc plotfiles every 20 steps) can be read first without the GPU.
- **The order-4 counters** (positivity, fallback, projection stall) cannot be read from any existing GPU jet log: they print only with `PSAMR.ps_diag_mass=1`, which none of those runs set.

GPU implications: none; existing binary.

### 13.7 The start-up read: how order 4's bubble forms (20 December; existing plotfiles, no GPU)

Read from O4prc and o2_same at matched times (`axis_ts.py`, `axis_prof.py`: level 2, the mean of the 4 cells around the axis, at r = 2.8 mm; `rad_prof.py`: a radial line along +y at one x; backups in `imex_scratch_backup`).

- **Lowest axis velocity, x = 0.08–0.40 m.** The two orders agree within 5 m/s, at the same place, to 2.05 ms. From 2.2 ms order 4's minimum sits at its first shock (x = 0.150–0.158 m), at 46–75 m/s; order 2's sits far downstream (0.37–0.40 m), at 60–97 m/s. Order 4's value then falls steadily: +54 m/s at 2.84 ms, +14 at 2.99, −36 at 3.15, −69 at 3.31, −113 at 3.62, −190 at 4.07. Order 2's lowest value jumps to +185 at 3.50 ms and stays there.
- **Both orders make the same strong normal shock in the start-up.** At 1.57 ms both have a normal shock on the axis at x ≈ 0.135–0.143 m with about 120 m/s behind it (pressure 0.42–0.46 → 2.2–2.4 MPa). Order 4's is a one-cell jump, one cell further upstream; order 2's spans two cells.
- **Then they part.** Between 1.6 and 2.2 ms order 2's shock moves to 0.150 m and spreads over 3–4 level-2 cells. The flow behind it speeds up (161 m/s at 1.90 ms, 225–237 at 2.23 ms, about 200 from 2.8 ms): a converging, weaker shock. Order 4's stays a one-cell jump at 0.146–0.150 m. The flow behind it slows (107–123 m/s at 1.89 ms, 47 at 2.21, 65 at 2.84) until it reverses (−7 and −22 m/s at 3.15 ms).
- **Ahead of the shock order 4 expands further.** Both orders sit on the 216.6 K temperature floor from x ≈ 0.064 m to the shock. Order 4 reaches 0.32–0.38 MPa and 361–365 m/s just ahead of it; order 2 reaches 0.45–0.52 MPa and 348–354 m/s. Order 4 is below the triple-point pressure (0.518 MPa) there, order 2 at about it. Pressure behind the shock is about the same in both (2.8–3.6 MPa).
- **The difference is narrow.** At 2.84 ms, 12 mm behind the shock (x = 0.162 m), the radial line shows order 4's slow core only at r ≈ 3 mm (86 m/s against order 2's 196). At r = 6–14 mm order 4 runs at 185–200 m/s with a wider high-pressure region (3.4–3.6 MPa to r = 14 mm; order 2 falls to 2.8 MPa there). From r = 21 mm out the two agree within 2 % in velocity and pressure. The core is about 6 mm in radius, **1.5 level-2 cells**. The converging flow from the barrel shock (radial velocity −50 to −60 m/s at r = 20–40 mm) is the same in both.
- **Reading.** Both orders start with a Mach-disk-like normal shock. Order 2 then smears it into a converging shock with no disk, while order 4 keeps a sharp disk about 6 mm in radius, whose wake on the axis slows and then reverses. The disk sits on 1–2 cells around the axis in both runs, so **neither run resolves it**. Which outcome is physical cannot be read from these grids. A small Mach disk is plausible for this pressure ratio, as is a grid effect of a feature a cell or two wide on a Cartesian axis. The earlier statement that the bubble "first appears between 2.5 and 3.3 ms" (section 13.4's correction) holds for the reversal; the structures part at about 1.6–2.2 ms.
- **Consequence for step 2.** One more level (1.95 mm) puts only about 3 cells across the disk radius. To decide, the orifice refinement needs two more levels (0.98 mm, about 6 cells) in a narrow box around the axis, roughly x = 0.10–0.25 m and r < 30 mm, from step 0. Not sized.
- **Side notes, not tested:**
  - Order 4's deeper expansion ahead of the shock may come from its sharper capture of the expansion fan, or from the temperature floor acting on a lower-pressure state.
  - The floor sets both runs' pre-shock temperature, so the disk strength depends on how the floor is applied there.

GPU implications: none; analysis only.

### 13.8 Two more levels at the nozzle axis: sizing (20 December, Marc's word "Size it")

- **Grid.** Level 3 (1.95 mm) in a box x = 0–0.26 m, within 85 mm of the axis in y and z. Level 4 (0.98 mm) in a narrow box x = 0.08–0.24 m, within 30 mm of the axis. The other tags stay at level 2. Script `~/tmp/sz4.sh` on peart (backup in `imex_scratch_backup`). The solver subcycles, so the base step is unchanged.
- **Sizing.** Each order restarted from its own step-500 checkpoint (4.1 ms) with its own settings, 10 base steps, on the free GPU, both exit 0.
  - Cells: level 3 2.36 M (12–36 grids), level 4 1.77 M (12 grids). Blocking and buffers make level 4 about three times the box's own volume.
  - Order 2: 20.5 s per base step, 14.0 GB.
  - Order 4: 69.8 s per base step, 24.1 GB.
- **Estimates from step 0.** The two boxes are fixed, so the added cost per step is constant: order 2 about 17 s, order 4 about 57 s. The base cost is taken from O4prc's log (cumulative 4574 s to step 560, 10 001 s to 880, 19 460 s to 1345) and, for order 2, 1/3.4 of it (X2 against X4, section 13.6).

| End time | Order 2 | Order 4 |
|---|---|---|
| 4.5 ms (about 560 steps) | 3.0 h | 10.2 h |
| 7.0 ms (about 880 steps) | 5.0 h | 16.8 h |
| 10.5 ms (about 1345 steps) | 7.9 h | 27 h |

  Memory grows with the jet: order 4 about 24 GB at 4 ms, likely 28–32 GB later. Order 2 (14 GB) fits beside a 73.5 GB ERF job on the GPU; order 4 does not.
- **Proposed run (not launched).** Both orders from step 0 to 4.5 ms, order 2 first, with checkpoints every 250 steps so either can be extended to 7 ms. Plotfiles every 20 steps. Measures: `axis_ts.py` and `axis_prof.py` (level 4 on the axis), `rad_prof.py` behind the shock, and the disk radius in mm.
- **Prediction to fix before the launch.** If the disk is physical, by 3.5–4.5 ms both orders on level 4 show a normal shock on the axis with a slow wake (axis velocity under 120 m/s within 10 mm behind the shock). The disk radius is 4–9 mm in both, and the shock positions agree within 4 mm. Falsifier: order 2's wake stays above 170 m/s while order 4's reversal vanishes or its disk radius falls under 2 level-4 cells; then order 4's bubble is a grid effect. If the orders still disagree on level 4, neither has converged; the next check is a further level or a cheaper axisymmetric run.

GPU implications: none; existing binary.

### 13.9 Result: the slow wake is real in both orders, the reversal is order 4's and shrinks when refined (21 December; peart GPU, `demo3_3d_L5_o2/n45`)

- **Runs.** The 13.8 grid from step 0 to 4.5 ms, launched on Marc's word "Launch both" (script `~/tmp/n45.sh`, backup in `imex_scratch_backup`). Order 2: 555 steps, 3.1 h, 14.8 GB, exit 0. Order 4: 557 steps, 9.9 h, 24.6 GB, exit 0, mass drift zero (`ps_diag_mass=1`). Plotfiles every 20 steps, checkpoints every 250 (`chk_n00500` in both).
- **Measures.** `n45_read.py` (new, on the finest level): on the axis (mean of the 4 cells around it) the shock is the largest pressure rise over 2 cells in x = 0.09–0.23 m; the wake is the axis velocity within 10 mm behind it; the disk radius is the contiguous radius from the axis over which the local pressure rise is at least half the axis one; the slow-core radius is where the velocity 5 mm behind the shock is under 120 m/s. `axis_ts.py` gives the lowest velocity within 8 mm of the axis on level 4 (x = 0.08–0.24 m). Output in `n45/read_o2.txt` and `read_o4.txt`.

| t [ms] | shock x [m] o2 / o4 | wake min [m/s] o2 / o4 | lowest u near axis [m/s] o2 / o4 | disk radius [mm] o2 / o4 | slow core [mm] o2 / o4 |
|---|---|---|---|---|---|
| 1.73 | 0.144 / 0.142 | 120 / 129 | | 15.6 / 17.6 | 0 / 0 |
| 2.05 | 0.150 / 0.146 | 78 / 64 | 76 / 42 | 6.8 / 6.8 | 3.9 / 4.9 |
| 2.53 | 0.148 / 0.145 | 40 / 47 | 20 / 36 | 4.9 / 6.8 | 2.0 / 3.9 |
| 2.99 | 0.148 / 0.146 | 41 / 33 | −3 / −34 | 3.9 / 7.8 | 1.0 / 4.9 |
| 3.29 | 0.148 / 0.145 | 49 / 31 | −3 / −36 | 3.9 / 6.8 | 1.0 / 4.9 |
| 3.61 | 0.150 / 0.145 | 166 / 17 | 80 / −48 | 4.9 / 7.8 | 0 / 4.9 |
| 4.07 | 0.150 / 0.145 | 179 / 14 | 147 / −73 | 3.9 / 7.8 | 0 / 4.9 |
| 4.50 | 0.147 / 0.140 | 154 / 23 | 148 / −65 | 3.9 / 7.8 | 0 / 5.9 |

- **What the finer grid shows.**
  - Both orders form the same normal shock on the axis (x = 0.142–0.150 m, within 3–5 mm of each other) with a slow wake behind it from about 2.0 ms. Order 2 on this grid makes the slow wake too (20–60 m/s, reversing weakly to −3 m/s at 3.0–3.3 ms). On level 2 it never did (about 200 m/s). **The slow wake behind a small disk is a real feature once resolved, not an order-4 artefact.**
  - From 3.4 ms the orders part. Order 2's wake speeds back up to 145–185 m/s and its slow core vanishes. Order 4 keeps a slow wake (14–30 m/s) and a slow core of 5–6 mm, with a reversed region about 20 mm behind the shock reaching −65 to −74 m/s. On level 2 order 4's reversal was −190 m/s at 4.07 ms; at 4x finer it is −73 m/s.
  - Order 4's shock drifts upstream at the end (0.145 to 0.140 m in 4.0–4.5 ms); order 2's moves less (0.150 to 0.147).
- **Against the 13.8 prediction.**
  - The prediction (both orders keep a slow wake under 120 m/s from 3.5 to 4.5 ms, disk 4–9 mm in both, shocks within 4 mm) **fails**: it holds for order 4 only. Order 2's wake is 154–179 m/s; its disk is 3.9–4.9 mm (on the low edge); the shocks are 3–7 mm apart.
  - The falsifier **half fires**. Order 2's wake stays fast, mostly above 170 m/s, but order 4's reversal does not vanish and its slow core stays at 5 level-4 cells. The reversal strength depends on the grid (−190 to −73 m/s between 3.9 and 0.98 mm cells); the slow core does not go away.
- **Reading.** The disk and its slow wake are physical at this resolution in both orders through 3.3 ms. Whether the wake then stays slow (order 4) or recovers (order 2) is **not converged** at 0.98 mm: the two orders disagree on it, and order 4's own reversal changed by a factor of 2.6 between the two grids. The 6-cell head lag at 10.5 ms follows this wake (section 13.6), so the head question is not settled by this run either. Neither order can be called right about the jet head from the runs in hand.
- **Next options (not chosen).** A further level at the axis (0.49 mm; order 4 cost roughly 3x again), or a cheaper axisymmetric (r-z) run of the nozzle region at much finer cells in both orders, which removes the Cartesian-axis question too.

GPU implications: none; existing binary.

### 13.10 One more level at the nozzle axis (level 5, 0.49 mm): sizing (21 December, Marc's word "Size a finer level")

- **Grid.** The 13.8 grid plus level 5 (0.49 mm) in a box x = 0.12–0.20 m, within 15 mm of the axis in y and z. It covers the shock (x = 0.140–0.150 m), the slow core and order 4's reversal (to x ≈ 0.175 m) and the disk (radius up to 8 mm, now about 16 cells). The deck lists `regrid_int` for four levels only, so the run needs `amr.regrid_int="2 2 2 2 2"` as well as five `ref_ratio` and `n_error_buf` values; the first attempt stopped at start-up for lack of it. Script `~/tmp/sz5.sh` on peart (backup in `imex_scratch_backup`).
- **Sizing.** Each order restarted from its own n45 step-500 checkpoint (4.07 ms) with its own settings, 10 base steps, on the free GPU, both exit 0, no NaN, mass drift zero.
  - Level 5: 1.92 M cells in 16 grids (levels 3 and 4 as before).
  - Order 2: 45.0 s per base step (21.0 s without level 5 at the same steps), 16.7 GB.
  - Order 4: 153.5 s per base step (71.3 s without), 26.7 GB.
  - Level 5 takes 32 substeps per base step, so its 1.9 M cells cost more than levels 3 and 4 together: +24 s per step for order 2, +82 s for order 4.
- **Estimates.** The box is fixed, so the added cost per step is constant; the rest is taken from the n45 runs (order 2 11 014 s, order 4 35 692 s to 4.5 ms).

| Run | Order 2 | Order 4 |
|---|---|---|
| step 0 to 4.5 ms (about 556 steps) | 6.8 h | 22.6 h |
| from n45's step-250 checkpoint (about 2.1 ms) to 4.5 ms (about 306 steps) | 3.8 h | 13.1 h |

  Memory is small beside the ERF jobs' 73.5 GB for order 2; order 4 at about 27 GB does not fit beside them. Disk: about 1.2 GB per plotfile, 13 TB free.
- **Choice of start.** A start from step 0 lets level 5 see the disk form (1.6–2.2 ms). A start from the 2.1 ms checkpoint is 12 h cheaper in total and still covers the parting of the orders (from 3.4 ms), but the disk then formed on level 4, and section 13.6 showed that this jet keeps its start-up history. Proposed: from step 0, order 2 first (about 29 h in all). Not launched.
- **Prediction to fix before the launch.** If 0.98 mm is near converged for the wake, each order at 3.5–4.5 ms on level 5 keeps its own level-4 behaviour: the lowest axis velocity within 10 mm behind the shock changes by less than 30 m/s and the slow-core radius by less than 1 mm against its own n45 run (order 2 wake 150–180 m/s, no slow core; order 4 wake 14–30 m/s, core 5–6 mm, reversal −65 to −74 m/s). Falsifier: a change of more than 50 m/s in either order's wake or reversal, or the orders moving toward each other (order 4's wake speeding up or order 2's slowing) — then 0.98 mm is not converged and the direction of change says which order's behaviour survives refinement.

GPU implications: none; existing binary.

### 13.11 Result: order 4 holds its near-axis structure when refined again; order 2 moves toward it (22 December; peart GPU, `demo3_3d_L5_o2/n5`)

- **Runs.** The 13.10 grid (level 5, 0.49 mm, box x = 0.12–0.20 m, within 15 mm of the axis) from step 0 to 4.5 ms, launched on Marc's word "Launch from step 0" (`~/tmp/n5.sh`). Order 2: 556 steps, 6.6 h, 17.0 GB, exit 0. Order 4: 557 steps in three parts, paused twice by Marc to free the GPU (AMReX `dump_and_stop` file, which checkpoints and exits at the next tenth step): steps 0–420 (16.2 h), 420–450 (1.3 h), 450–557 (4.6 h), 27.2 GB, each exit 0, no NaN, mass drift zero (`ps_diag_mass=1`). Restart script `~/tmp/n5r.sh CHK` with the original command-line settings; each restart's first step lands one time step after its checkpoint. The GPU run is not bitwise reproducible anyway, so the restarts add nothing beyond round-off. Measures as in 13.9 (`n45_read.py`, now on level 5, skipping missing values at the box edge; `axis_ts.py`, lowest velocity within 8 mm of the axis on level 5, x = 0.12–0.20 m). Output in `n5/read_o2.txt` and `read_o4.txt`.

Order 4, 0.98 mm (n45) against 0.49 mm (n5):

| t [ms] | shock x [m] | wake min [m/s] | lowest u near axis [m/s] | disk radius [mm] | slow core [mm] |
|---|---|---|---|---|---|
| 2.99 | 0.146 / 0.146 | 33 / 48 | −34 / −26 | 7.8 / 7.3 | 4.9 / 4.9 |
| 3.60 | 0.145 / 0.145 | 17 / 27 | −48 / −31 | 7.8 / 7.3 | 4.9 / 4.9 |
| 3.90 | 0.145 / 0.145 | 29 / 37 | −66 / −44 | 7.8 / 6.8 | 4.9 / 4.9 |
| 4.06 | 0.145 / 0.145 | 14 / 33 | −73 / −67 | 7.8 / 6.8 | 4.9 / 4.4 |
| 4.21 | 0.144 / 0.145 | −18 / 2 | −74 / −66 | 6.8 / 6.3 | 4.9 / 4.4 |
| 4.37 | 0.142 / 0.143 | −17 / 7 | −71 / −41 | 7.8 / 7.3 | 5.9 / 5.4 |
| 4.50 | 0.140 / 0.141 | 23 / 46 | −65 / −60 | 7.8 / 7.3 | 5.9 / 4.9 |

Order 2, 0.98 mm (n45) against 0.49 mm (n5):

| t [ms] | shock x [m] | wake min [m/s] | lowest u near axis [m/s] | disk radius [mm] | slow core [mm] |
|---|---|---|---|---|---|
| 2.99 | 0.148 / 0.148 | 41 / 21 | −3 / 16 | 3.9 / 4.9 | 1.0 / 2.4 |
| 3.60 | 0.150 / 0.149 | 166 / 36 | 80 / 9 | 4.9 / 3.9 | 0 / 2.0 |
| 3.91 | 0.150 / 0.149 | 172 / 59 | 158 / 40 | 3.9 / 3.4 | 0 / 1.0 |
| 4.07 | 0.150 / 0.149 | 179 / 72 | 147 / 54 | 3.9 / 2.9 | 0 / 0.5 |
| 4.23 | 0.149 / 0.149 | 171 / 77 | 152 / 72 | 3.9 / 3.4 | 0 / 0.5 |
| 4.38 | 0.148 / 0.148 | 144 / 11 | 142 / 2 | 3.9 / 2.9 | 0 / 1.0 |
| 4.50 | 0.147 / 0.146 | 154 / 37 | 148 / 34 | 3.9 / 2.9 | 0 / 1.0 |

(The near-axis minimum is over the finest level of each run; on level 4 it covers x = 0.08–0.24 m, on level 5 x = 0.12–0.20 m.)

- **Against the 13.10 prediction.**
  - **Order 4: holds.** From 0.98 to 0.49 mm the shock does not move (under 1 mm), the slow-core radius changes by at most 1 mm, the disk radius by 0.5–1 mm, and the wake minimum and the reversal by 2–22 m/s, all inside the 30 m/s and 1 mm bounds. The reversal stays (−41 to −67 m/s, against −65 to −74).
  - **Order 2: the falsifier fires.** Its wake minimum drops by 100–150 m/s (from 144–179 to 11–77 m/s) and it keeps a slow core of 0.5–2.4 mm where it had none. It moves toward order 4's behaviour; order 4 does not move toward order 2's.
- **What still differs at 0.49 mm.** Order 2 does not reverse (lowest +2 m/s), its slow core is 0.5–2 mm against order 4's 4.4–5.4 mm, its disk is smaller (2.9–3.4 mm against 6.3–7.3 mm, and shrinking with refinement), and its shock sits 3–5 mm downstream of order 4's.
- **Reading.**
  - Order 4's near-axis structure (Mach disk of about 7 mm radius, slow wake, a 5 mm slow core with backflow of about −60 m/s some 20 mm behind the shock) is the same on 0.98 and 0.49 mm cells: **converged to within the measures at 0.98 mm.** On level 2 (3.9 mm) it was overdone (reversal −190 m/s).
  - Order 2 needs 0.49 mm to get the slow wake at all, and at 0.49 mm it is still moving. Its 0.98 mm recovery to 150–180 m/s was a grid effect.
  - So on this question **the evidence favours order 4**: its answer is grid-stable and order 2 is heading toward it. Since the head lag follows this wake (section 13.6), order 4's 6-cell head lag at 10.5 ms is more likely the better answer than order 2's head position. Not proven: order 2 has not converged, its disk is moving the other way (shrinking), and the head itself was not run on these grids.
- **Possible next step (not chosen).** Order 2 alone with one more level at the axis (0.24 mm), to see whether it keeps moving toward order 4 (slow core growing, reversal appearing). Sizing would come first; order 2 is the cheaper order.

GPU implications: none; existing binary.
