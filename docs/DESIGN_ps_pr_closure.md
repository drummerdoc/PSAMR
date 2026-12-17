# Fix design: the stage projection's walk and a liquid in tension

17 December 2026. Branch `high-order`, tip `7257c847`. Off-line work on the Mac only.
Nothing in the repository was edited, committed or pushed. Nothing was run on peart.
Everything named below is under `/private/tmp/claude-501/s/261054679990/scratchpad/fable/`.

## 0. Summary

- **Recommendation.** Stop defining the projection's answer by a walk. Define it by equations in the entry state, and solve those.
  - The equations are the ones the reaction step already uses for its own entry projection (`hem_relax_x3f.H`, the 3-unknown solve): P1 = P2, phase masses fixed, and the interfacial work charged at the mean of the entry interface pressure and the end pressure. This is the Saurel-Petitpas-Berry closure.
  - The solve is one Newton in (alpha_1, T_1, T_2) on the forward EOS (density and temperature in, pressure and energy out; no inversion inside the loop).
  - Two changes to that solve make it work for a floored liquid: (1) the balance P1 = P2 is asked of the pressure before the EOS floor; (2) a floored phase contributes no slope to the work term.
- **Where it lives.** A new kernel `hem::ps_pressure_project_cell` next to the walk in `hem_relax_x3.H`, reached through `hem::ps_pressure_relax_cell` under a new dial `PSAMR.ps_pr_closure`: 0 = today's walk everywhere (the patch's default), 1 = the stage projection only, 2 = every caller. The default is Marc's.
- **Patch.** `/private/tmp/claude-501/s/261054679990/scratchpad/fable/ps_pr_closure.diff` (473 lines, 6 files, +306/-11). `git apply --check` passes on `7257c847`. Not applied.
- **Evidence, off line (the candidate is called PP below).**
  - 72 traced hits: all converge in 4 iterations. Summed liquid energy change +1.1 kJ/kg (today -1882.5; the small-cap reference +0.9). 5.6 microseconds a cell against today's 44.
  - 6732 constructed states: on the 4561 where today's walk never caps a step and never meets the floor, 0 failures. Over all, 27 new failures against today's walk, every one a state where today's own answer has the vapour at 119 to 4741 K.
  - The answer does not depend on the route: caps 0.1, 0.3, 1.0 agree to 1.3e-6 J/kg at worst; a displaced start agrees to 2.2e-5 J/kg at worst. Today's walk: 68 kJ/kg between caps.
- **Evidence, in the solver (a scratch copy of the tree, patched, 1-D host build, llvm).**
  - Dial 0 is bitwise the unpatched build on five order-4 decks and three 0-D self-tests.
  - Dial 1 runs the five decks clean; the projection costs 3.4 to 4.7 times less.
  - On one deck (band at alpha_1 0.05 in the rarefaction) today's walk leaves the band liquid 24 J/kg from the projection-off answer and the new kernel 0.9 J/kg.
- **Not shown.** The jet. No 3-D run, no GPU build, no gnu build. The 1-D decks do not put a liquid in tension across the gate, so they do not reproduce the defect; the replay of the 72 hits is the only evidence on the defect itself.

## 1. Words used

- **Walk**: today's kernel, `hem::ps_pressure_relax_cell`. A Newton on alpha_1 that books the work step by step as it goes.
- **Floor**: the PR EOS returns 1000 Pa for any phase pressure below 1000 Pa (`hem_pr_state.H:488`). **Floored**: a phase whose reported pressure is that 1000 Pa.
- **See-through pressure**: the pressure before the floor is applied (after the spinodal extension). Equal to the reported pressure wherever the floor is inert.
- **Cap**: the walk's limit on one step, 0.3 of min(alpha_1, 1 - alpha_1).
- **Closure**: the rule that says how much energy the interfacial work moves from one phase to the other.
- **Forward EOS / inversion**: forward is (density, temperature) to pressure and energy, a closed form. Inversion is (density, energy) to temperature, a bracketed root find. The inversion is the expensive call.
- **Entropy check**: a relaxation with no heat and no mass exchange should not lower either phase's entropy.
- **REF**: the walk with cap 0.001 and the work taken at the mean of each step's two ends. It is the limit of today's operator as the cap goes to zero.

## 2. What the fix must do, and what the candidates were

Section 12 of `docs/PLAN_jet3d.md` names three ingredients of the defect: the floor hides the liquid's stiffness from the slope; the cap lets the first step compress the liquid 30 %; the work is booked at each step's start, so a route that overshoots and returns does not give the energy back.

Candidates built and run (all in `fable.cpp`; names as in the tables):

| Name | What it is |
|---|---|
| T30, T10, T03 | Today's walk, cap 0.3 (the code's), 0.1, 0.03 |
| F30 | The walk with the see-through pressure in residual, slope and work |
| H30 | F30 plus the work at the mean of each step's ends (trapezoid) |
| G30 | The trapezoid work alone, floored pressure |
| N0f | End state by equations, work at the entry interface pressure; bracketed 1-D solve on alpha_1 with the analytic slope from the sound speeds; floored residual |
| N0n | N0f with the see-through residual |
| Nhf | As N0f with the Saurel-Petitpas-Berry work; outer loop on the work pressure |
| X3 | The reaction step's entry projection as it stands in `hem_relax_x3f.H`, ported line for line |
| PP | The candidate: X3 plus changes (1) and (2) of section 3 |
| PPf | PP without change (1), so without any EOS change |
| HYB | Today's walk kept wherever it never caps and never meets the floor; PP otherwise |

## 3. The recommended fix

### 3.1 The end state

Given the entry state (alpha_1, m_1, m_2, e_1, e_2), find (alpha_1', T_1', T_2') with

    P_1(m_1/alpha_1', T_1') = P_2(m_2/(1-alpha_1'), T_2')
    m_1 e_1(m_1/alpha_1', T_1') = m_1 e_1 - W
    m_2 e_2(m_2/(1-alpha_1'), T_2') = m_2 e_2 + W
    W = P_mid (alpha_1' - alpha_1),  P_mid = (P_I + P')/2
    P_I = (P_1 + P_2)/2 at entry,  P' = (P_1' + P_2')/2 at the end

These are three equations in three unknowns. No walk appears in them, so no cap and no starting guess can change the answer.

This is `hem_relax_x3f.H:269-303` with n = 3, the system the production reaction step (mode 6) solves at entry. The stage projection and the reaction step would then project onto the same manifold by the same rule. Today they do not.

### 3.2 The solve

One Newton, as X3F's: analytic Jacobian from the forward query's (dP/drho)_T, (dP/dT)_rho, (de/drho)_T and c_v; step caps of 0.3 of the alpha margin and 0.3 of each temperature; a line search that halves the step up to 10 times until the residual norm falls; one retry of an iterate with a finite-difference Jacobian. Alpha stays inside the density-domain barrier [a_bar_lo, a_bar_hi], temperatures inside the forward window.

Two changes from X3F's solve, both about a floored phase:

1. **The balance uses the see-through pressure.** `F0 = (P_1,nf - P_2,nf)/P_s`. The solve then sees how far a liquid in tension is from the vapour, and its real stiffness. At the solution P1 = P2 is above the floor, where the see-through pressure is the reported pressure, so the floor changes no answer. This needs one new output of the forward EOS query (section 3.4).
2. **The work keeps the floored pressures, and its Jacobian says so.** W uses the reported (floored) pressures, as the model does everywhere else. A floored phase then contributes nothing to dW in the Jacobian. X3F's Jacobian uses the analytic slope there although W is flat; with change (1) alone that mismatch drives the vapour temperature down 30 % an iteration until it reaches 1 K (traced on a sample state; 120 failures become 27).

Why the work does not use the see-through pressure: tried (F30, H30). A liquid at -250 bar makes the interface pressure negative, and the expanding vapour is then given energy: one sample state ends with the vapour at 1466 K. With the floored pressure the liquid is charged a little more than its own P dv work, which raises its entropy; the error is on the dissipative side.

Other details:

- **Entry.** Same gates as the walk, in the same order (finite alpha, single-phase threshold, positive masses, density barrier, the optional saturation barrier). The entry states come from the inverse query, as the walk's first iterate. A cell already at P1 = P2 within `tol_P_rel` returns by the walk's own test and write-back, so such cells stay bitwise.
- **Stop test.** The scaled residual norm below `min(tol_P_rel, 1e-8)`, with each energy equation scaled by its own phase's thermal energy m_k c_v T_k. With X3F's cell-wide energy scale a caller at 1e-4 could commit a state whose pressures differ by 13 %; with the per-phase scale the worst is 1.6e-6. The line search keeps the cell-wide scale (the per-phase scale there cost 38 more failures).
- **Stall.** `stall_accept` keeps its meaning: a solve that ends above the tolerance is kept only if its residual is below the caller's bound. Not exercised once in the sample: no solve ended between 1e-10 and 3e-3.
- **Write-back.** alpha_1, E_1 from the forward state, E_2 as the total minus E_1, so the mixture energy is exact. As X3F's commit.
- **Failure.** False with U untouched and the walk's reason codes. A solve that cannot converge refuses the cell; it does not write a wrong one.

### 3.3 Where it lives and what each caller sees

`hem::ps_pressure_relax_cell` has these callers (grep of `Source/`):

| Caller | Site | Tolerance | Under dial 1 | Under dial 2 |
|---|---|---|---|---|
| Stage projection | `PS_relax.H:1019` via `ps_mechanical_relax_cell` and `:235` | 1e-10, stall 1e-6 | new kernel | new kernel |
| Stage projection, point form (`ps_rk_project_pt`, default 0) | `PS_relax.H:1061` | 1e-10 | new kernel | new kernel |
| Mode-0 relaxation (`ps_relax_mode=0`) | `PS_relax.H:926, 1265, 1314` | 1e-4 | walk | new kernel |
| Mode-5 nested operator, its constraint | `hem_relax_x3.H:732, 737` | 1e-4 | walk | new kernel |
| Mass transfer, nested pressure relaxation | `hem_mass_transfer.H:167` | 1e-4 | walk | new kernel |
| Reprojection after the flash moved mass | `PS_sources.H:151, 201, 327, 370` | 1e-4 | walk | new kernel |
| 0-D corner sweep | `PS_zerod_test.H:326` | 1e-4 | walk | new kernel |

- Every caller sees the same contract: true and U written, or false and U untouched, with the same reason codes.
- Every caller that switches sees: an end state that no longer depends on the route; a tighter pressure balance (at most 1e-8, where the 1e-4 callers got 1e-4); different phase energies where the relaxation is large (section 4.3).
- The reaction step in mode 6 does not call this kernel. It has its own entry projection, which already uses this closure.
- Which decks reach the mode-0, mode-5, mass-transfer and flash callers was not counted. In the five 1-D order-4 decks run here dial 1 and dial 2 are bitwise the same, so none of those callers acted.

I recommend the dispatch inside `ps_pressure_relax_cell` rather than a second call site per caller: one switch, one place, and the walk stays in the tree untouched for comparison.

### 3.4 The patch

`/private/tmp/claude-501/s/261054679990/scratchpad/fable/ps_pr_closure.diff`:

| File | Change |
|---|---|
| `Source/EOS/PR/hem_pr_state.H` | `state_from_T_v` gets an optional last argument, the pressure before the floor |
| `Source/EOS/PR/pr_contract.H` | `RTY2PESCv_phase` gets the same optional argument (PRTab includes this file) |
| `Source/EOS/GERG/EOS.H` | the same argument, set to the pressure it reports (whether GERG's guard layer floors was not checked) |
| `Source/Hydro/PelantiShyue/hem_eos_api.H` | `PsPhase::P_nf`, filled by the forward query; the dial `PSAMR.ps_pr_closure` (default 0) in `PsKernelDials` |
| `Source/Hydro/PelantiShyue/hem_relax_x3.H` | the kernel `ps_pressure_project_cell`; the dispatch; `PsPressureRelaxParams::stage_proj` |
| `Source/Hydro/PelantiShyue/PS_relax.H` | the stage projection's two call paths set `stage_proj` |

The patched tree was built (1-D, llvm, host) from a scratch copy and run; see section 5.

## 4. Off-line evidence

Harness: `fable.cpp` (candidates), `gen.cpp` (the sample), `ana.py` (the tables). The EOS is the solver's own `hem_pr_state.H`, from a scratch copy with one added field for the see-through pressure. Today's walk in the harness reproduces `proj_walk` and the trace (hit at step 527: alpha_1 0.0093839373, e_1 -147119.94).

### 4.1 The 72 traced hits

Entry: every liquid floored; its see-through pressure is -0.4 to -114 bar (median -31). The vapour is at 12 to 15 bar.

| Candidate | Converged | Iterations (median, most) | Sum of the liquid's energy change, kJ/kg | Largest single change, J/kg | Distance from REF, J/kg (median, most) | Liquid entropy falls in | CPU, microseconds a cell |
|---|---|---|---|---|---|---|---|
| T30 (today) | 72 | 10, 10 | -1882.5 | 34 266 | 27 700, 34 300 | 72 | 44.4 |
| T10 | 72 | 7, 7 | -83.8 | 1 355 | 1 180, 1 360 | 72 | |
| T03 | 72 | 6, 7 | -2.4 | 134 | 51, 153 | 40 | |
| REF | 72 | 18, 37 | +0.9 | 19 | 0 | 0 | |
| F30 | 72 | 5, 5 | -3.6 | 194 | 26, 213 | 46 | 20.8 |
| H30 | 72 | 5, 5 | -0.8 | 60 | 8, 79 | 0 | 26.4 |
| G30 | 72 | 10, 11 | +1317.3 | 31 609 | 18 400, 31 600 | 0 (vapour: 72) | 61.1 |
| N0f | 72 | 9, 23 | +0.8 | 18 | 1.2, 4.1 | 0 | 15.3 |
| X3 | 72 | 6, 13 | +1.1 | 27 | 3.3, 8.3 | 0 | 8.3 |
| **PP** | 72 | 4, 4 | +1.1 | 27 | 3.3, 8.3 | 0 | **5.6** |
| PPf | 72 | 6, 13 | +1.1 | 27 | 3.3, 8.3 | 0 | 8.3 |

- The liquid's density change at the answer is up to 3.4 % (not the 0.8 % of the one hit in section 12; the deeper hits need more).
- PP, X3, PPf and Nhf reach the same end state to 4e-8 J/kg: four different solvers, one answer.
- The trapezoid work alone (G30) is no fix: +1317 kJ/kg, and the vapour's entropy falls in all 72.
- The see-through pressure alone (F30) removes the capped step on these hits, but its answer still moves with the cap elsewhere (section 4.2).

### 4.2 The broad sample

6732 states (`gen.cpp`), all with alpha_1 inside the single-phase threshold [0.005, 0.995]:

- Vapour temperature 225, 250, 275, 295 K; vapour density 0.3, 0.8, 1.0, 1.3, 2.0 times saturation (the last two towards and past the vapour's stability edge).
- Liquid temperature the vapour's, 15 K colder, 10 K warmer; liquid density 0.85, 0.92, 0.97, 0.99, 0.997, 1.0, 1.003, 1.02, 1.08, 1.2 times saturation (from 15 % stretched, far past the liquid's stability edge, to 2000 bar).
- alpha_1 = 0.0055, 0.01, 0.03, 0.1, 0.3, 0.5, 0.7, 0.9, 0.97, 0.99, 0.9945.
- 132 states with dense supercritical fluid in slot 1 (310 and 330 K, 500 to 900 kg/m3) against 100 and 250 kg/m3 in slot 2.

This is a stress sample: it holds pressure ratios of 1000 and states no run should meet. 1540 states enter with the liquid floored. Today's walk caps a step in 2171.

Today's walk converges on 6729 of 6732.

| Candidate | New failures against today's walk | Iterations (median, 99th) | Distance from REF, J/kg (median, 99th, most) | Spread of e_1 between caps or starts, J/kg (99th, most) | CPU on 1980 mild states, microseconds a cell |
|---|---|---|---|---|---|
| T30 (today) | 0 | 5, 13 | 4.6, 63 800, 68 600 | 63 800, 68 400 (caps 0.3, 0.1, 0.03) | 19.1 |
| F30 | 44 | 5, 11 | 4.6, 2 650, 2 890 | 365, 1 490 (caps 0.3, 0.1) | 17.6 |
| H30 | 44 | 5, 11 | 0.17, 374, 755 | 56, 336 (caps 0.3, 0.1) | 23.0 |
| G30 | 642 | 5, 13 | 0.11, 80 500, 149 000 | | 22.5 |
| N0f | 1 | 6, 21 | 2.0, 3 660, 7 420 | 1e-7, 10 (start) | 9.3 |
| N0n | 82 | 6, 16 | 1.9, 3 680, 7 420 | | 8.5 |
| Nhf | 1128 | 15, 31 | 0.10, 410, 1 810 | | 23.0 |
| X3 | 380 | 4, 22 | 0.16, 714, 1 810 | | 5.8 |
| PPf | 378 | 4, 22 | 0.16, 714, 1 810 | | 5.8 |
| **PP** | **27** | 4, 14 | 0.22, 703, 1 810 | **1.8e-8, 1.3e-6** (caps 0.1, 0.3, 1.0); 1.2e-6, 2.2e-5 (start alpha x 0.9, 1.1) | **5.5** |
| HYB | 27 | 4, 14 | 2.6, 1 650, 2 800 | | 20.5 |

"Mild states" for the timing: liquid 0.99 to 1.02 and vapour 0.3 to 1.0 times saturation. Mac, one core, -O2.

**The subset where today's walk never caps and never meets the floor (4561 states).**

| | Failures | Iterations (median, 99th, most) | Distance from REF, J/kg (median, 99th, most) | Spread between caps, J/kg (99th, most) |
|---|---|---|---|---|
| T30 | 0 | 4, 7, 30 | 1.9, 1 750, 2 800 | 774, 1 940 (0.3, 0.1, 0.03) |
| PP | 0 | 3, 7, 14 | 0.03, 726, 1 810 | 1.5e-8, 1.3e-6 |

- PP against T30 on this subset: e_1 differs by 1.9 J/kg at the median, 998 J/kg at the 99th percentile, 1 020 J/kg at most. So even where today's walk behaves, the two do not agree to round-off: bitwise is not achievable on cells that move.
- Today's walk depends on its cap even here (1.9 kJ/kg between caps 0.3 and 0.03): the route dependence is the operator's, not only the tension case's.

**Entropy, on the 1980 states where both phases enter stable** (liquid at or above saturation density, vapour at or below; elsewhere the extended pressure is not the entropy's own, and the check means nothing):

| | Liquid entropy falls | Vapour entropy falls | Worst, J/(kg K) |
|---|---|---|---|
| T30 | 3 | 31 | -1.16 |
| REF | 0 | 0 | |
| N0f (work at the entry pressure) | 577 | 0 | -18.1 |
| H30 | 0 | 0 | |
| PP | 0 | 0 | |

**The 27 new failures of PP.**

- 25 are a liquid 15 % stretched that fills 99.45 % of the cell, with the vapour needing to grow about 15 times in volume. 2 are a liquid at 2088 bar against 1 % and 0.55 % of vapour, which it compresses 30 times.
- On these today's walk "converges" with the vapour at 119 to 4741 K (median 332 K), and its own answers at cap 0.3, cap 0.03 and REF differ by 1 to 2047 K (median 117 K).
- Traced on one state of each kind: in the first the solve's vapour temperature falls towards the EOS's 1 K bound, in the second it reaches the 5000 K bound. I read that as no solution inside the EOS window; it is not proven. PP refuses the cell.
- None is a trace liquid. At alpha_1 0.0055 to 0.97 PP fails on none of the 5508 states.

**Other robustness questions.**

- *Near-pure cells.* alpha_1 = 0.0055 and 0.9945 are in the sample (1224 states). No failure at 0.0055; 26 of the 27 failures are at 0.9945 and are the two classes above. Below the threshold the kernel returns at once, as the walk.
- *Vapour near its stability edge.* 2640 states with the vapour at 1.3 and 2.0 times saturation: 10 failures, all in the class above.
- *Two roots.* One state of 6702 (vapour at twice saturation, 295 K, 75 bar) has a second solution 10 J/kg away, reached only from a start displaced by -25 % in alpha at fixed temperatures. From the entry state every variant gives the same root.
- *Floored residual.* N0f "converges" on 26 states with both phases reporting 1000 Pa: with a floored residual two floored phases look balanced anywhere on an interval. The see-through residual cannot do this.
- *Committed pressure balance* (pressures recomputed by inversion from the written state): PP at most 4e-8 at tolerance 1e-10 and 1.6e-6 at 1e-4; today's walk 4e-8 and 1e-4.

### 4.3 What PP is not

PP is not the small-cap limit of today's walk. It is the production closure. The two agree to 0.2 J/kg at the median of the sample and 3.3 J/kg at the median of the hits, and differ by up to 1.8 kJ/kg where the relaxation is large. H30 is closer to today's limit (0.17 J/kg median, 755 at most) but still moves 336 J/kg with the cap and fails 44 states.

## 5. In-solver checks made (scratch copy, 1-D, host, llvm)

A copy of `Source/` and of the RiemannSuite build files was built twice under the scratch directory: unpatched (`tree/`) and patched (`treep/`). Both build clean.

- **0-D self-tests** (`ps_ptg_selftest`, `ps_relax_sweep`, `ps_x3_test`, `max_step=0`):
  - dial 0: text output identical to the unpatched build in all three;
  - dial 2: the corner sweep passes, 0 unsafe; all 15 of the kernel's rows converge and are valid; in the 9 rows that move, |P1-P2|/P is 1e-13 to 6e-10 (the walk: 4e-8 to 4e-5);
  - `ps_x3_test` exits 1 with one failing state ("route spread") in the unpatched build too, and the same under dial 2. Pre-existing; not looked into.
- **Five order-4 decks**: the E2(b) deck of section 12 at the R5 settings, N = 256, to 1.5 ms (`run1d.sh`), with the band at alpha_1 0.05, 0.02 and 0.3 in the rarefaction and 0.05 and 0.3 in the shock.

  | Deck | Dial 0 against unpatched | Dial 1 | Projection time, walk then new, s | Band liquid mean e_1, J/kg: projection off / walk / new |
  |---|---|---|---|---|
  | X, 0.05 | bitwise | exit 0 | 0.157, 0.038 | -107 293.7 / -107 317.8 / -107 294.6 |
  | S, 0.05 | bitwise | exit 0 | 0.119, 0.029 | -89 112.9 / -89 111.4 / -89 111.4 |
  | X, 0.02 | bitwise | exit 0 | 0.161, 0.047 | -109 673.7 / -109 673.6 / -109 673.5 |
  | X, 0.3 | bitwise | exit 0 | 0.198, 0.044 | -97 072.1 / -97 074.8 / -97 073.1 |
  | S, 0.3 | bitwise | exit 0 | 0.163, 0.035 | -83 916.0 / -83 914.6 / -83 914.5 |

  - In deck X, 0.05 the coldest band liquid is -112 169 J/kg with the walk, -111 827 with the new kernel, -111 825 with the projection off.
  - Dial 1 against dial 0: fields differ by 5e-5 of the density in L1 (X, 0.05), at most 1.5e-3 at a point.
  - These decks do not reproduce the jet's defect (no liquid crosses the gate in tension). They show the kernel runs inside the order-4 stages, is inert at dial 0, and is cheaper.

## 6. Alternatives rejected

- **A slope that sees through the floor, the walk otherwise as it is (F30).** Removes the capped first step on the 72 hits. But the answer still moves with the cap (1.5 kJ/kg in the sample), 44 new failures, and the liquid's entropy still falls. It treats one of the three ingredients.
- **The same with the work at the step's mid point (H30).** The best walk tried: entropy clean, 0.17 J/kg from REF at the median. Still a walk: 336 J/kg between caps, 44 new failures, and dearer than today's (two more inversions a step).
- **Mid-point work alone (G30).** Worse than today on the hits (+1317 kJ/kg) and 642 new failures.
- **A smaller cap, or a cap on the density change.** For a trace liquid the cap of 0.3 alpha already is a cap on the liquid's density change (30 %). Cap 0.1 still gives -84 kJ/kg over the hits and 29 non-converged states; cap 0.03 gives -2.4 kJ/kg at up to 119 iterations. A cap tunes the error; it does not remove it.
- **End state by equations with the work at the entry interface pressure (N0f).** Simple, one unknown, bracketed. But the liquid's entropy falls in 577 of 1980 stable states (down to -18 J/(kg K)) and it is 7.4 kJ/kg from REF at worst. It is also not the production closure.
- **The same closure as PP by a bracketed 1-D solve with inversions (Nhf).** Reaches PP's answer (to 4e-7 J/kg at the 99th percentile where both converge), which is what it was built to show. As a kernel it needs an outer loop on the work pressure, costs four times PP, and my version runs out of iterations on 1128 states.
- **X3F's entry projection unchanged (X3), or PP without the EOS output (PPf).** Right answer on the 72 hits. But with a floored residual each iteration can only gain the vapour's pressure, so deep tension runs out of iterations: 380 failures in the sample. These are safe failures (the cell is refused), not wrong answers.
- **The hybrid (HYB).** Keeps today's walk, bitwise, wherever it never caps and never floors, and calls PP otherwise. Same failures as PP. Rejected as the end point: two closures in one operator with a switch between them, today's route dependence kept in the ordinary cells, and no cost gain (20.5 against 5.5 microseconds). It remains the option if bitwise on the ordinary cells is wanted; it is not in the patch.
- **Cap handling that re-solves the temperatures at a capped alpha step.** Built and measured: no gain once change (2) is in (27 failures with and without). Left out.

## 7. GPU implications

- Not built with CUDA and not built with gnu. Only llvm on the Mac, host.
- The kernel is `AMREX_GPU_HOST_DEVICE` and follows `ps_x3f_relax_cell`, which runs on the device today: local lambdas capturing by reference, a local struct, fixed-size arrays (3 by 3), no static, no print, counters under `PS_COUNT` (empty on the device).
- Every loop is bounded: `max_iter` (30) Newton steps, at most 10 halvings each, one Jacobian retry per solve. The worst case is about 30 x 14 forward pairs; the measured mean is 6 pairs.
- `PsPhase` grows by one double (`P_nf`). It is carried by every kernel that holds a `PsPhase`, X3F's included. The new kernel holds up to 8 `PsPhase` at once, fewer than X3F's 5-unknown solve.
- `PsKernelDials` grows by one int, carried by value to the device as its other fields.
- The forward query past a stability edge makes one extra state evaluation for (dP/dT). X3F pays the same today.
- Cost: no inversion inside the loop. Off line 3.5 to 8 times cheaper a cell than the walk; in the 1-D host build 3.4 to 4.7 times on the projection's timer. On the device the ratio is not measured. Iteration counts differ cell to cell, as the walk's do.
- Device against host: the end state no longer depends on the route, so a last-bit difference in a step cannot be amplified through a different sequence of capped steps. I expect device-host differences on order-4 decks to be no larger than today's. Not shown.

## 8. Predictions for the in-solver test, with falsifiers

Stated before any run. Settings: R5 exactly (order 4, `ps_rk_project=1`), plus `PSAMR.ps_pr_closure=1`.

1. **Dial 0 is inert.** Every regression deck and reference is bitwise with the patch applied and the dial at 0. Falsifier: any difference.
2. **The jet trace (host, cell level 2 (27, 106, 104), steps 420 to 599).** The projection's summed change of e_1 on that cell is within 5 kJ/kg of zero (today -1882; the replay of the 72 traced entry states gives +1.1). Falsifier: beyond -50 kJ/kg.
3. **R5 to 2 ms.** No liquid (alpha_1 > 1e-6) below -160, -225 or -140 kJ/kg at any plotfile, as the projection-off run (today: 358 cells and 1.95e-4 kg below -160, 1080 cells below -140). Mass below -110 and -120 kJ/kg within 20 % of the projection-off run's. Liquid 0.1668 kg. Falsifier: any cell below -160 kJ/kg.
4. **The order-4 jet to 10.5 ms** (if 3 holds). Under 1 % of the liquid with no root, none below the triple point, mean e_1 within 5 kJ/kg of order 2's -133. Falsifier: more than 1 % rootless.
5. **Failures.** The stage projection's failure counters (`proj_fail_*`) summed over the 2 ms run are no more than twice today's. Falsifier: more than 1e-4 of the projected cells refused. (In the sample the kernel refuses only bulk liquid 15 % stretched, or at 2000 bar, against 1 % or less of vapour; the jet's defect cells are trace liquid.)
6. **Cost.** The stage projection's time falls by 3 times or more on the host; the jet's step time lies between the projection-off 14.6 s and today's 20.5 s, nearer the first. Falsifier: slower than today.
7. **Not predicted to change:** the head lag and the steep gradient near the nozzle. Section 12 puts them in the reconstruction.

## 9. Test plan

Order, cheapest first. Mac is llvm, peart is gnu.

1. **Apply the patch on a branch. Dial 0.** Rebuild 1-D, 2-D, 3-D. Run the 0-D self-tests and the regression cycle (all 22). All bitwise. This is prediction 1.
2. **0-D, dial 2.** `PSAMR.ps_relax_sweep=1`: 0 unsafe. Add to the sweep's table the entry state of step 527 and a liquid 5 % stretched at alpha_1 0.01; the kernel's row must give e_1 within 30 J/kg of entry for the first. (`ps_x3_test` fails one state today; decide separately.)
3. **1-D, dial 1.** The five decks of section 5 (`run1d.sh` shows the line). Then B5 self-convergence at order 4 with dial 1: the orders must hold (4th with the conversions settings, as recorded).
4. **Jet trace, dial 1 (host on peart, as R5t).** Prediction 2.
5. **R5 to 2 ms, dial 1 (peart GPU).** Predictions 3, 5, 6. This is also the first CUDA build of the kernel.
6. **Order-4 jet to 10.5 ms, dial 1.** Prediction 4.
7. **If Marc makes dial 1 the default:** the references of every deck that runs with `ps_rk_project=1` change and are re-recorded; order-2 decks do not call the stage projection and stay bitwise.
8. **Dial 2 is a separate decision**, after counting which decks reach the mode-0, mode-5, mass-transfer and flash callers (`ps_pres_diag`). Those decks change.

Expected to stay bitwise at dial 1: everything at order 2; every deck with `ps_rk_project=0`. Expected to change at dial 1: every order-4 deck with the projection on, at about 5e-5 of the density in L1 on the decks run here.

## 10. Open risks

- **The jet is not run.** The 72 hits are one cell's entry states, replayed one by one. After the first corrected hit the later states differ.
- **Refusals.** A refused cell stays unprojected for that stage, as a failed walk does today. If the jet holds bulk liquid far stretched against under 1 % of vapour, the kernel refuses it where the walk writes something. Prediction 5 watches this.
- **The work on a floored liquid** is charged at the floored interface pressure, not the liquid's own negative pressure. Over the 72 hits that is +1.1 kJ/kg to the liquid in sum (REF +0.9). It is the model's choice today, kept.
- **Closure change for large relaxations.** Where the pressures differ by a large factor, PP and today's walk differ by up to 1 kJ/kg in e_1 even without a capped step. The reaction step already uses PP's closure; the order-4 verification decks were all recorded with the walk.
- **X3F's own entry projection** has the floored residual (X3 in the tables). It gives the right answer where it converges and refuses otherwise (380 of 6729 in the sample, all in deep tension). Whether the jet's reaction step refuses cells for this (`X3_PROJ_ENTRY`) was not counted. The two changes of section 3.2 would apply there unchanged.
- **GERG.** The new argument returns GERG's reported pressure. If GERG floors, the kernel under GERG behaves as PPf (safe, slower in tension).
- **One compiler, one dimension, host only.**

## 11. Files

All under `/private/tmp/claude-501/s/261054679990/scratchpad/fable/`:

- `DESIGN.md`: this file.
- `ps_pr_closure.diff`: the patch, not applied.
- `fable.cpp`, `gen.cpp`, `ana.py`, `q.py`: the harness, the sample generator, the tables. Build lines in the headers; `pr/` is the scratch copy of the EOS headers.
- `hits_cases.txt`, `hits_out.txt`, `hits_table.txt`: the 72 hits.
- `broad_cases.txt`, `broad_out.txt`, `broad_table.txt`, `broad_clean_table.txt`, `broad_dirty_table.txt`: the sample.
- `tree/`, `treep/`: the unpatched and patched scratch copies with their 1-D builds.
- `run1d.sh`, `band.py`, `cmp1d.py`, `runs/`: the 1-D decks and the 0-D self-tests.
