# Audit of follow-up 31 (the J5 order-4 jet-orifice blow-up)

8 December 2026. Read-and-report: no source edited, nothing run except
`grep`/`sed` on the logs and the tree. Not committed. Device logs are not on
the Mac, so every device number below is taken from the record, not checked.

## 1. The causal chain

**Verdict: the chain from the planted ghost value to the refusal is shown by
runs and the numbers hold. The description of the trigger is too narrow, and
its origin is not in the record.**

| Link | Shown by | Checked |
|---|---|---|
| Device refuses in ctoprim at (96,140,94), substep 5694 | run (C3, device) | not checkable here |
| The floor writes e2 = -128733 after the resync spreads a mixture energy of -5.69e12 | run (`fu31_d3host`) | yes: A3 gives e1 = e2 = -5.689e12, A7 gives e2 = -128733.285, emix = -1.9725e9 |
| Stage 1 alone is wrong; stages 2 and 3 only carry it | run | yes: -3.41358e13, -8.53251e12, -5.68927e12 |
| The low x face's energy flux gives the whole increment | run (`fu31_d4p`) | yes: F_E = -3.33698e18, increment -1.46186e15; y and z faces identical to the unplanted run |
| The ghost's own high edge is the bad state | run | yes: a1 = 3.62856e-6, rho1 = 226.422, e1 = -3.7235e21, UE1 = -3.05917e18 |
| Unplanted, ghost and cell fall back and the face is ordinary | run (`fu31_d4u`) | yes: fb=1, F_E = 9.29984e6 |
| Planting the device's value on the host reproduces the device | run (D3) | see weak link 2 |
| Where the residue comes from | **nobody; not in the record** | my reading below, from the code |

### What the record gets wrong or leaves out

1. **The host makes the same residue.** `run_d2host.log` and `run_d4u.log`
   (unplanted host) show the same ghost (95,140,94) at substep 5689, stage 1,
   with m1 = 3.28973375e-19, rho1 = 5.19e-13, e1 = -1.19e21. The host survived
   that stage only because cell 97 had no liquid at all (a1 = 0), so every
   stencil saw a presence front and fell back (fb=1 on the ghost and the cell).
   "Zero on the host, a residue on the device" is true of substep 5693 only.
   The event is not device-only; the host is exposed in the same way.

2. **"To every printed digit" proves less than it says.** e2 = -128733.2848 is
   the floor's output and depends only on rho2, which the event never touched;
   it would match whatever the route. The number that discriminates is the
   stage-1 mixture energy: host planted -3.41358e13, device -3.41361e13, equal
   to five digits. That is good agreement, not identity.

3. **"The same liquid energy on both" holds to five digits only.** The
   injection line reads `UE1 -413.078058 -> -413.07935`: host and device differ
   by 3e-6 of the value in that slot before the event. So the ghost had already
   drifted between host and device beyond round-off. This fits C2's twenty
   cells that differ by up to 3e-7 of range one step after the common
   checkpoint, the largest at the event cell (see point 5).

4. **The origin of the residue (read from the code, no run).**
   `CFInterp.cpp` writes `vmean + theta*(v - vmean)` with
   `theta = (mn - vmean)/d`. Where a coarse neighbour has no liquid, mn = 0 and
   the limiting fine value is 0 in exact arithmetic, and plus or minus one unit
   in the last place of vmean in floating point. `rk_repair_ghosts` then calls
   `clean_state`, which sets a negative m1 to exactly 0 and leaves a positive
   one. So the ghost's liquid mass is exactly 0 or about 1e-19 according to the
   sign of a rounding error. Both sizes on record (8.7e-20, 3.3e-19) are of
   that order for a coarse value of 1e-4 to 1e-3 kg/m3.

5. **Consequence of 4.** At these ghosts the scheme takes a first-order
   fallback or a fourth-order reconstruction according to a rounding sign.
   Host and device then differ by truncation error, not round-off, wherever a
   trace-liquid front crosses a coarse-fine boundary. This is the likely source
   of C2's twenty cells. Not shown by a run.

6. **The ghost's liquid is degenerate at every stage, on the host.** Through
   substeps 5689-5696 the ghost holds m1 of 2.6e-5 to 9.8e-5 with rho1 of 30 to
   130 kg/m3 (liquid is about 1100) and e1 of -4.4e6 to -1.5e7 J/kg (ordinary
   is -2.3e5). UE1 stays near -413 whatever m1 is. These are reconstructed
   through (fb=0; the ghost's stage-2 edge reads rho1 = 316, e1 = -3.5e6) and
   are harmless only by size. The limiter clips each component with its own
   factor, so alpha1, m1 and UE1 of one phase stop belonging together.

7. **Valid cells are protected; ghosts are not.** `ps_apply_vanish_fold`
   removes a phase with m_k <= rho_min*alpha_k (the vacuum fold) or with
   E_k/m_k outside [-2e6, 2e7] (the energy reap). It runs on valid cells after
   every stage. No ghost fill calls it: `expand_state` and `rk_repair_ghosts`
   call `clean_state` only. Either test would have removed this ghost's liquid.

8. **The floor writes a state the EOS refuses.** e2 = -128733 at rho2 = 42.8 is
   below the vapour branch's coldest state (-24026), and check B passed it.
   That is a second defect, downstream, and still open.

9. **The positivity limiter helped.** It throttled the ghost's liquid mass
   flux to 6e-17 and its phase-energy terms, and left the mixture energy flux
   whole (by design, follow-up 27). The mixture energy took the hit with no
   mass to go with it.

10. Small: "increments of E1 of ordinary size" is loose (d_E1 = -101.6, 3 % of
    E1, against -0.34 unplanted). The edge check's density bound cannot fire
    here (rho_min = 1e-6, rho_max about 1617; the edge had 226); only the
    energy band does the work.

### Not ruled out

- That the device differs from the host elsewhere in the stencil. Only five
  cells along i were traced; cell 93 and the transverse neighbours were not.
  D3 shows the planted value is sufficient, which is what matters.
- Why UE1 is -413 when m1 is 0. "Each component on its own" is the reading;
  no run looked at the level-1 cells under the ghost.
- Whether J4's and J4b's earlier failures share this trigger. Not looked at.
- The order-2 path. Its ghosts are equally unfolded; I did not audit what it
  does with them.

## 2. The remedies

| | Removes this failure | Removes the class | Risk to existing results | Leaves open |
|---|---|---|---|---|
| (a) edge check | Yes (e1 = -3.7e21 is outside the band) | No: it bounds the damage | Low. Dial off is inert. Dial on: none where no edge leaves the band | below |
| (b) classifier | Yes (rho1 = 1e-13 < 1e-6) | No | Medium: `ps_regime` is called from every gate, fold, relaxation and validator | below |
| (c) ghost fill | Depends on the form | The fold form: yes for ghosts | Medium: changes every AMR run at trace fronts on coarse-fine boundaries | below |

**(a) The edge check.** It removes this failure and any like it where the
energy is far out. What it leaves:
- It caps a bad edge at alpha_k * rho_max * e_band instead of removing it. At
  alpha1 = 1e-6 that is 1e5 J/m3, 2 % of this cell's energy. At alpha1 = 1e-2
  it is many times the cell's energy. A ghost whose mass and energy are both
  residues has an e1 that is a ratio of two rounding errors, quite possibly in
  the band; its edge then carries a borrowed density with nothing behind it.
- The rounding-sign split of point 5 stays. Host and device keep differing by
  truncation error at these ghosts. This is the GPU implication of (a) alone.
- On J5 it will fire often, not rarely: the host's ordinary stage-2 and
  stage-3 ghosts already have edges at e1 = -3.5e6. That is correct behaviour,
  but the counter will not be near zero on AMR order-4 runs with trace liquid
  at a coarse-fine boundary. The record's prediction 2 (counter 0 on the
  reference set) is at risk on any two-level order-4 reference for that reason.
- The band is on internal energy at the edge; the fold's is on total energy.
  The difference is the kinetic energy, small against the band.

**(b) The classifier.** It makes `ps_regime` agree with the vacuum fold's own
rule, which is tidy. It misses a window: a ghost with m1 between about 1e-12
and 3e-11 at alpha1 = 8e-7 has rho1 above rho_min and e1 beyond -1e13, enough
for an increment larger than the cell's energy. It does nothing for the
degenerate energies of point 6. It touches every device kernel that classifies.
Valid cells are folded by the same rule already, so it should be nearly inert
there, but "nearly" needs the full reference cycle.

**(c) The ghost fill.** "Fill energy with mass" as one shared limiter factor
per phase does not work on its own: with the mass clipped to 0 the energy is
still not 0 unless the two deviations are proportional. The form that works is
the one the valid cells already get: run `ps_apply_vanish_fold` over the ghost
cells in `rk_repair_ghosts` (and, if wanted, `expand_state`). Then:
- this ghost's liquid is folded by the vacuum rule whether m1 is 0 or 1e-19,
  so the rounding sign no longer decides anything, on either machine;
- the degenerate ghosts of point 6 are folded by the energy reap;
- cost: the two valid cells beside such a ghost fall back to first order in
  that direction where they now reconstruct. That is a loss of order at trace
  fronts on coarse-fine boundaries, and it will change AMR reference runs.
  Physical-boundary ghosts go through the same call; the NSCBC ghosts
  (follow-up 16) would need excluding or checking. GPU: one more cheap,
  division-free kernel per stage fill on the grown boxes.

**Options the record missed.**
- (d) **Clamp in the limiter.** Write `min(mx, max(mn, value))` in
  `CFInterp.cpp`. The clipped value becomes exactly the bound, so the mass is
  exactly 0 on both machines and the ghost is Absent, as on the passing host.
  One line; it also makes the header's "a non-negative field stays
  non-negative" true. It changes `quartic_limited` runs only where a value now
  lands an ulp outside its bound. It removes the trigger for the exact-zero
  clip only; the degenerate ghosts of point 6 remain.
- (e) **Reconstruct alpha_k*rho_k and alpha_k*rho_k*e_k** (or check the edge's
  products against the stencil's). This bounds the edge's phase energy by its
  neighbours' and is the principled cure for "borrowed density times own
  energy". It gives up the property the primitive set was chosen for (a
  contact uniform in everything but alpha), so it is a redesign with a full
  re-verification, not a patch. A cheaper relative: refuse an edge whose
  |UE_k| exceeds the largest |UE_k| in its stencil by a set factor.
- (f) **A band on e_k in `ps_phase_quot`** (no state if e_k is outside the
  band). Covers what (b) misses, with the same wide reach as (b), and it would
  make the ghost's liquid a phase that is present but has no state, which the
  reconstruction's front test (keyed on Absent) does not see. Not recommended.
- (g) **A tripwire at the resync.** The resync trusts UEDEN without limit. It
  cannot repair a mixture energy of -5.7e12 J/kg, but it can stop the run
  there, naming the cell, one substep before the ctoprim refusal and at the
  operator that last saw the cause. Reads only; uses follow-up 29's channel on
  the device. Not a remedy; worth having whatever is chosen.
- (h) Scale the liquid's share of the mixture energy flux in the positivity
  limiter. Follow-up 27 refuted scaling the whole flux; I would not reopen it.

## 3. Recommendation

Keep (a) as chosen: it is the cheapest net and it stops the worst case
whatever produces the bad pair. Do not record it as removing the class. Add
(g). Then decide between (d) and the fold form of (c) for the ghosts, behind
dials at 0; my preference is (c)-as-fold, because it treats 0 and 1e-19 alike
and uses an operator already proven on valid cells, with (d) as the smaller
step if the first-order cells at coarse-fine boundaries are unwelcome.
The defaults and the choice are Marc's.

### Runs to tell the options apart (Mac, the D3 replay with the existing
injection hook, about 3 minutes each; mpirun, so Marc's)

**R1, the window (b) misses.** Plant m1 = 1e-11, UE1 = -413.07935 at
(95,140,94), substep 5693, stage 1. Then rho1 = 1.2e-5 (above rho_min) and
e1 = -4.1e13.
- No remedy. Prediction: the stage-1 energy increment is about -1.3e7 J/m3,
  the cell's mixture energy goes negative, and the run refuses or floors at
  (96,140,94). Falsifier: mixture energy stays within 1 % of 112943 J/kg.
- (a) on. Prediction: the ghost falls back, counter fires, mixture energy
  stays near 112943. Falsifier: it moves by more than 1 %.
- (b) alone. Prediction: no change from "no remedy". Falsifier: it passes.
- Fold on ghosts. Prediction: passes, by the energy reap. Falsifier: it fails.

**R2, what (a) lets through.** Plant m1 = 8.69018701e-20, UE1 = +1e-14
(e1 = +1.15e5, in the band).
- (a) on. Prediction: the counter does not fire for the ghost; its high edge
  shows rho1 of order 100 kg/m3 with a1 near 3.6e-6, liquid mass 1e15 times
  the ghost's; the face energy flux differs from the unplanted run's by less
  than 1 % (harmless at this alpha). Falsifier: the edge falls back, or rho1
  at the edge is below 1e-6.
- (b), (d) or the fold. Prediction: ghost Absent, both sides fb=1, as
  unplanted. Falsifier: fb=0 on the ghost.

**R3, the origin (reads only, host).** In `rk_repair_ghosts`, before
`clean_state`, count level-2 ghost cells with m1 < 0 and with
0 < m1 < rho_min*alpha1, and print m1 at (95,140,94).
- Prediction: both counts are nonzero in most substeps and of similar size;
  at substep 5693 the host's value there is 0 or negative and tiny, at 5689
  it is 3.29e-19. Falsifier: the positive count is 0, or the 5693 value is
  an ordinary number; then the limiter is not the source.

**R4, the device parity claim (one step from `chk_c101422`, Mac and peart).**
- With (a) alone. Prediction: the step-1423 host-device difference stays near
  3e-7 of range at about twenty cells. Falsifier: it falls below 1e-9.
- With (d) or the fold. Prediction: it falls below 1e-9 everywhere.
  Falsifier: it stays; those cells then have another source.

GPU implications of this audit: none; nothing was built or run.
