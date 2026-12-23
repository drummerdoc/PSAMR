# docs/ — index

The documents describe the current tree; git history holds the past.

| Document | One line |
|---|---|
| `GROUND_RULES.md` | Binding working rules: no new thresholds without derivation, prevent bad states at creation, measure quality not survival, prove liveness before editing, predictions before runs, `PSAMR.*` dials only, branch and commit hygiene, plus the traps appendix. |
| `MODEL_AND_ALGORITHM.md` | What is implemented and why, publication style: wave propagation vs Godunov, the relaxed-α star state, the wp limiter and contact taper, presence regimes, extinction and the coexistence gate, the X3 relaxation operator, EOS backends and contract, guards, GPU discipline. |
| `psamr_ps_model.tex` / `psamr_ps_model.pdf` | The six-equation model as the code solves it: state vector, equations, closures, sources, star states, NSCBC, runtime option table. Build with `pdflatex` twice. |
| `DESIGN_DECISIONS.md` | Decision register: landed choices with their argument, refuted ideas as "Rejected: … Why: …" (do not re-derive), open `[DECIDE]` items, dormant features. |
| `VERIFICATION.md` | Validation philosophy and every test with its numbers: the 1-D battery gate, HEM limit, DT7 shock tube, flashing front, convergence, 0-D self-tests, the 2-D cases. |
| `RUNNING.md` | Build lines per case, table generation, deck inventory, the complete dial table (one row per `PSAMR.*` key), diagnostics and validator output, restart recipes, the two relaxation configurations. |
| `FUTURE_WORK.md` | Parked work with its scoping: interfacial-area transport as a seventh scalar, 3-D jet, solid phase, the morphology length, and the smaller carried-over items. |
| `PLAN_cleanup_for_sharing.md` | The plan this tree was cleaned against and its `[DECIDE]` register. |
| `PLAN_high_order.tex` / `PLAN_high_order.pdf` | Design note, staged plan and record for fourth-order face reconstruction, SSPRK(3,3) time stepping and the matching AMR coupling: options, the chosen scheme, what bounds the order, dials, predictions and falsifiers per stage, and in §11 the measured record of every stage with Marc's decisions (15–16 Nov 2026; the code is an option, `ps_wp_order = 4`, the defaults unchanged). Build with `pdflatex` twice. |
| `PLAN_jet3d.md` | Plan and record of the 3-D under-expanded jet at both orders (J1 to J5): the device demo, the order-4 blow-ups and their causes, the defect found and fixed by `ps_pr_closure` (sections 11 and 12), and the head-lag study ending at the nozzle wake under refinement (section 13). |
| `PLAN_hygiene.md` | The state hygiene pass of 27 Nov 2026: the EOS calls made per cell per step outside the two kernels, each skip proven bitwise; the bench from 109 to 23.5 s. |
| `PLAN_fu33_switch.tex` / `PLAN_fu33_switch.pdf` | Follow-up 33: the two all-or-nothing tests in the hydro rate that turned last-bit differences into percent-level ones in cold liquid traces, and the continuous forms now on by default (`ps_wp_pos_cont`, `ps_rk_project_stall`). |
| `DESIGN_ps_pr_closure.md` | Design note of the `ps_pr_closure` fix (17 Dec 2026): why the stage projection's walk drove a liquid in tension to impossible energies, the remedy, its off-line evidence and test plan. |
| `AUDIT_high_order.md` | Audit of the `high-order` branch (18 Nov 2026): three independent reads of the relaxation kernel, the reconstruction and the time stepping; the cleanups applied in three bitwise-proven batches. |
| `AUDIT_fu31.md` | Audit of follow-up 31 (8 Dec 2026), the order-4 jet-orifice blow-up: the device logs read against the code, the causes named. |
| `REVIEW_phase_categories.tex` / `REVIEW_phase_categories.pdf` | How the code moves phases between presence categories (Independent, Corridor, Absent) and how it repairs phase states: every rule and where it lives. |
| `PLAN_reflux.md`, `PLAN_limiter_denormal.md`, `PLAN_onset.md` | Plans and records of three earlier `main` items: the coarse–fine volume-fraction correction without a limit (O-17), the limiter's denormal slot (O-31), the state-dependent nucleation onset. |

## Read in this order

A newcomer who wants to understand and run the code: `../README.md`, then `MODEL_AND_ALGORITHM.md` chapter 1 (the primer on wave propagation) and the `psamr_ps_model.pdf` sections on the state vector, equations and sources, then `RUNNING.md` for the build and decks, then `VERIFICATION.md` to see what a passing run looks like. `FUTURE_WORK.md` last, to know what is not there.

A developer about to change the solver: `GROUND_RULES.md` first and in full, then `DESIGN_DECISIONS.md` (the refuted list before anything else), then the `MODEL_AND_ALGORITHM.md` chapter for the operator being touched, then the matching section of `psamr_ps_model.pdf` for the formal statement, then `VERIFICATION.md` for the gate the change must pass and `RUNNING.md` for the dial the change will need to default to previous behaviour.

Module READMEs (`Source/Hydro/PelantiShyue/`, `Source/EOS/*/`, `Exec/CO2_*/`) are file inventories and run recipes; they point back here for the argument.
