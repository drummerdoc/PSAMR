// =====================================================================
//  hem_relax_x3.H -- the relaxation kernels of the Pelanti-Shyue
//  six-equation model: the alpha-adjusting mechanical projector
//  (ps_pressure_relax_cell, PsPressureRelaxParams, PsRelaxFail), the
//  isochoric pressure and thermal kernels (ps_iso_pressure_relax_cell,
//  ps_iso_thermal_relax_cell, ps_iso_thermal_relax_cell_finite), and the
//  coupled X3 operator (PsX3Params, ps_x3_relax_cell: the production default,
//  PSAMR.ps_relax_mode=5).  AMREX_GPU_HOST_DEVICE; every kernel either
//  converges and writes U or returns false with U untouched.  Part of the
//  hem_pelanti_shyue.H umbrella.  docs/MODEL_AND_ALGORITHM.md §5.1-§5.3.
// =====================================================================
#ifndef HEM_RELAX_X3_H
#define HEM_RELAX_X3_H

#include "hem_eos_api.H"
#include "hem_flash.H"   // co2_sat_state, for PSAMR.ps_rho_sat_barrier

namespace hem {

// ---- iso-pressure-relaxation instrumentation -----------------------------
//  PsPrStats (PS_counters.H): does the Newton converge, or fall through to
//  the validity-guarded bracketing scan?  Counted, not reported.
inline PsPrStats& ps_pr_stats() { return ps_counters().pr_stats; }

// =====================================================================
//  Relaxation kernels.
// =====================================================================

struct PsPressureRelaxParams {
    double tol_P_rel = 1.0e-4;   // stop when |P_1-P_2|/max(|P_1|,|P_2|)<tol
    int    max_iter  = 30;
    double alpha_min = ps_const::ALPHA_NEWTON_MIN;   // hard bound on alpha to keep rho_k finite
    double step_cap_frac = 0.3;  // Newton step capped to this fraction of
                                 //   min(alpha, 1-alpha) to avoid overshoot
    // The single-phase skip threshold is eos.dials.single_phase_threshold.
    //  The trace (follow-up 21; host builds, PSAMR.ps_relax_trace): the
    //  first trace_max failing or barrier-reaching walks of a run print
    //  their entry state and every iteration, tagged with the cell index
    //  the caller sets here (-1 when unknown).
    int    trace_max = 0;
    int    ci = -1, cj = -1, ck = -1;
    //  PSAMR.ps_rho_sat_barrier (0; draft, FUTURE_WORK.md section 6.1):
    //  1 = the alpha-walk's entry gate also refuses a phase whose density
    //  sits outside [sat_margin, 1/sat_margin] times its own saturation
    //  density at its entry temperature (co2_sat_state), tighter than the
    //  bare EOS validity window (PsPhaseAPI::rho_dom_*) that a phase can
    //  satisfy while already far from anything the branch should mean
    //  physically.  Default off, bit-identical to today's barrier.
    bool   sat_barrier = false;
    double sat_margin  = 0.5;
    //  PSAMR.ps_rk_project_stall (default 1e-6 since 14 December 2026, set
    //  by the caller; the struct default 0 is off; follow-up 33, the stage projection's
    //  own): > 0 = a walk that ends its max_iter iterations without meeting
    //  tol_P_rel is not discarded when the smallest residual it visited is
    //  below this bound: that iterate is written back.  A tolerance at the
    //  round-off of the liquid's pressure leaves the Newton stepping between
    //  two neighbouring alpha with the residual just above the tolerance at
    //  both; whether it ends there or converges turns on a last bit, and a
    //  discarded walk leaves the cell unprojected (1e-4 of alpha_1).  0 =
    //  the walk is discarded, as before.
    double stall_accept = 0.0;
    //  Set by the stage projection's caller (ps_apply_mechanical_projection):
    //  under PSAMR.ps_pr_closure=1 only such a call takes the pressure
    //  projection (ps_pressure_project_cell); under 2 every call does.
    bool   stage_proj = false;
};

// Instantaneous mechanical relaxation (Saurel-Petitpas-Berry): Newton on
// alpha_1 until P_1(rho_1(alpha), e_1(alpha)) = P_2(...) within tol.
// Masses alpha_k rho_k are invariant; the interfacial work moves the
// phase energies equally and oppositely,
//     e_k <- e_k -/+ P_I d(alpha_1) / (alpha_k rho_k),  P_I = (P_1+P_2)/2,
// so mixture mass, momentum and total energy are preserved.  The walk
// is confined to the EOS density domain (PsPhaseAPI::rho_dom_*).
// Returns true on convergence; false leaves U unchanged, with the
// cause in *out_reason (PsRelaxFail) when non-null so the driver can
// tell an off-domain EOS state from a singular slope or an iteration miss.
// docs/MODEL_AND_ALGORITHM.md §5.2.
enum PsRelaxFail {
    PSR_OK = 0,         // converged
    PSR_BAD_INPUT = 1,  // eos/alpha/m_k/rho invalid on entry
    PSR_BAD_EOS = 2,    // per-phase EOS state invalid at an iterate (metastable)
    PSR_SLOPE = 3,      // no usable dP/dalpha even with one-sided + shrink
    PSR_MAXITER = 4     // did not converge within max_iter
};
// ---------------------------------------------------------------------
//  The pressure projection (PSAMR.ps_pr_closure; docs/PLAN_jet3d.md
//  section 12): the same operator as ps_pressure_relax_cell below --
//  P1 = P2 at fixed phase masses, the interfacial work moving the phase
//  energies equally and oppositely -- with the end state DEFINED by
//  equations in the entry state, not by the route of a walk:
//
//      P_1(rho_1', T_1') = P_2(rho_2', T_2')
//      m_1 e_1(rho_1', T_1') = m_1 e_1 - W,   m_2 e_2(rho_2', T_2') = m_2 e_2 + W
//      W = P_mid (alpha_1' - alpha_1),   P_mid = (P_I + P')/2,
//      P_I = (P_1 + P_2)/2 at entry,  P' = (P_1' + P_2')/2 at the end
//
//  which is the entry projection of the flattened reaction operator
//  (hem_relax_x3f.H, n = 3) and the Saurel-Petitpas-Berry closure.  One
//  Newton in z = (alpha_1', T_1', T_2') on the forward EOS (no inversion
//  inside the iteration), analytic Jacobian, the 30 % step caps and the
//  line search of X3F, a finite-difference Jacobian as the retry.
//
//  Two things differ from the X3F entry projection, both about a phase
//  whose pressure the EOS has floored (a liquid in tension reports
//  P_pos_floor, hem_pr_state.H):
//    (1) the balance P_1 = P_2 is asked of PsPhase::P_nf, the pressure
//        before the floor, so the solve sees how far the liquid is from
//        the vapour and how stiff it is.  The solution has P_1 = P_2
//        above the floor, where P_nf = P: the floor changes no answer.
//    (2) the work uses the floored (model) pressures, and a floored
//        phase contributes no slope to dW in the Jacobian, as it
//        contributes none to W.
//  The alpha walk met the floor as a flat liquid pressure: its slope saw
//  the vapour alone, its first step was the full cap, and the work booked
//  along that route did not return on the way back (the order-4 jet's
//  trace-liquid defect).
//
//  Contract as ps_pressure_relax_cell: true = converged and U written
//  (U[0], U[4], U[5]; mixture energy exact); false = U untouched, the
//  cause in *out_reason.  A cell already at P1 = P2 within tol_P_rel on
//  entry returns as the walk does, by the same test and the same
//  write-back.  Device-safe: fixed-size locals, every loop bounded
//  (max_iter Newton steps, 10 halvings each, one Jacobian retry).
// ---------------------------------------------------------------------
namespace ps_pp_detail {
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
bool solve3(double A[3][3], double b[3], double x[3])
{
    for (int c = 0; c < 3; ++c) {
        int pv = c;
        for (int r = c + 1; r < 3; ++r) if (std::abs(A[r][c]) > std::abs(A[pv][c])) pv = r;
        if (!(std::abs(A[pv][c]) > 1.0e-300)) return false;
        if (pv != c) {
            for (int k = 0; k < 3; ++k) { const double t = A[c][k]; A[c][k] = A[pv][k]; A[pv][k] = t; }
            const double t = b[c]; b[c] = b[pv]; b[pv] = t;
        }
        for (int r = c + 1; r < 3; ++r) {
            const double f = A[r][c] / A[c][c];
            for (int k = c; k < 3; ++k) A[r][k] -= f * A[c][k];
            b[r] -= f * b[c];
        }
    }
    for (int r = 2; r >= 0; --r) {
        double sum = b[r];
        for (int k = r + 1; k < 3; ++k) sum -= A[r][k] * x[k];
        x[r] = sum / A[r][r];
    }
    return std::isfinite(x[0]) && std::isfinite(x[1]) && std::isfinite(x[2]);
}
}

AMREX_GPU_HOST_DEVICE
inline bool ps_pressure_project_cell(V6& U, const PsPhaseAPI& eos,
                                     const PsPressureRelaxParams& p,
                                     int* out_reason = nullptr)
{
    if (out_reason) *out_reason = PSR_OK;
    if (!eos.valid()) { if (out_reason) *out_reason = PSR_BAD_INPUT; return false; }

    // ---- entry: the walk's own gates, in the walk's own order ----------
    double alpha1 = U[0];
    if (!std::isfinite(alpha1)) { if (out_reason) *out_reason = PSR_BAD_INPUT; return false; }
    alpha1 = std::max(p.alpha_min, std::min(1.0 - p.alpha_min, alpha1));
    const double spt = eos.dials.single_phase_threshold;
    if (alpha1 < spt || alpha1 > 1.0 - spt) return true;   // single-phase skip, U unchanged
    const double m1 = U[1], m2 = U[2];
    if (m1 <= 0.0 || m2 <= 0.0) { if (out_reason) *out_reason = PSR_BAD_INPUT; return false; }
    const double rho_mix = m1 + m2;
    double a_bar_lo = p.alpha_min, a_bar_hi = 1.0 - p.alpha_min;
    if (eos.has_rho_dom()) {
        a_bar_lo = std::max(a_bar_lo, m1 / eos.rho_dom_hi);
        a_bar_hi = std::min(a_bar_hi, m1 / eos.rho_dom_lo);
        a_bar_lo = std::max(a_bar_lo, 1.0 - m2 / eos.rho_dom_lo);
        a_bar_hi = std::min(a_bar_hi, 1.0 - m2 / eos.rho_dom_hi);
        if (!(a_bar_lo < a_bar_hi) || alpha1 < a_bar_lo || alpha1 > a_bar_hi) {
            if (out_reason) *out_reason = PSR_BAD_INPUT;
            return false;
        }
    }
    const double u  = U[3] / rho_mix;
    const double ke = 0.5 * u * u;
    const double e1 = U[4] / m1 - ke, e2 = U[5] / m2 - ke;
    const double rho_1 = m1 / alpha1, rho_2 = m2 / (1.0 - alpha1);

    //  Entry states by the inverse query, as the walk's first iterate.
    PsPhase q1, q2;
    q1.alpha = alpha1; q2.alpha = 1.0 - alpha1;
    eos.state_from_rho_e_phase(1, rho_1, e1, q1);
    eos.state_from_rho_e_phase(2, rho_2, e2, q2);
    if (!q1.valid || !q2.valid) {
        PS_COUNT(if (!q1.valid) ++ps_pr_stats().eos_fail_liq; if (!q2.valid) ++ps_pr_stats().eos_fail_vap;);
        if (out_reason) *out_reason = PSR_BAD_EOS; return false;
    }
    if (!std::isfinite(q1.P) || !std::isfinite(q2.P)) { if (out_reason) *out_reason = PSR_BAD_EOS; return false; }
    if (p.sat_barrier) {   // PSAMR.ps_rho_sat_barrier, the walk's entry gate
        double rhoL_sat1 = 0.0, rhoV_unused = 0.0, rhoL_unused = 0.0, rhoV_sat2 = 0.0;
        co2_sat_state(q1.T, rhoL_sat1, rhoV_unused);
        co2_sat_state(q2.T, rhoL_unused, rhoV_sat2);
        const bool liquid_bad = (rho_1 < p.sat_margin * rhoL_sat1) || (rho_1 > rhoL_sat1 / p.sat_margin);
        const bool vapor_bad  = (rho_2 < p.sat_margin * rhoV_sat2) || (rho_2 > rhoV_sat2 / p.sat_margin);
        if (liquid_bad || vapor_bad) { if (out_reason) *out_reason = PSR_BAD_INPUT; return false; }
    }
    {
        const double P_max = std::max(std::abs(q1.P), std::abs(q2.P));
        if (P_max < 1.0) { if (out_reason) *out_reason = PSR_BAD_EOS; return false; }
        if (std::abs(q1.P - q2.P) < p.tol_P_rel * P_max) {
            //  Already on the constraint: the walk's return, bit for bit.
            U[0] = alpha1;
            U[4] = m1 * (e1 + 0.5 * u * u);
            U[5] = m2 * (e2 + 0.5 * u * u);
            PS_COUNT(++ps_pressure_relax_count());
            return true;
        }
    }

    // ---- the base: forward states at the entry temperatures ------------
    PsPhase b1, b2;
    eos.state_from_rho_T_phase(1, rho_1, q1.T, b1);
    eos.state_from_rho_T_phase(2, rho_2, q2.T, b2);
    if (!b1.valid || !b2.valid) { if (out_reason) *out_reason = PSR_BAD_EOS; return false; }
    const double U1b = m1 * e1, U2b = m2 * e2;       // phase internal energies per volume, exact
    const double P_s = std::max(std::max(std::abs(b1.P), std::abs(b2.P)), 1.0);
    const double E_s = std::abs(U1b) + std::abs(U2b) + 1.0;
    const double P_Ib = 0.5 * (b1.P + b2.P);          // the model's (floored) pressures
    //  The stop test asks each phase's energy equation to its own thermal
    //  energy m_k c_v,k T_k, so the tolerance bounds each phase's specific
    //  energy however small its mass; the line search keeps the cell scale.
    const double sc1 = E_s / (m1 * b1.cv * q1.T), sc2 = E_s / (m2 * b2.cv * q2.T);
    const double tol = std::min(p.tol_P_rel, 1.0e-8);
    const double T_lo = double(EOS::fwd_T_min()), T_hi = double(EOS::fwd_T_max());

    struct Trial { PsPhase p1, p2; };
    auto residual = [&](const double z[3], double F[3], Trial& t) -> bool {
        const double a = z[0];
        if (!(a > 0.0) || !(a < 1.0)) return false;
        eos.state_from_rho_T_phase(1, m1 / a, z[1], t.p1);
        eos.state_from_rho_T_phase(2, m2 / (1.0 - a), z[2], t.p2);
        if (!t.p1.valid || !t.p2.valid) return false;
        const double W = 0.5 * (P_Ib + 0.5 * (t.p1.P + t.p2.P)) * (a - alpha1);
        F[0] = (t.p1.P_nf - t.p2.P_nf) / P_s;                 // (1): the pressures before the floor
        F[1] = (m1 * t.p1.e - (U1b - W)) / E_s;
        F[2] = (m2 * t.p2.e - (U2b + W)) / E_s;
        return std::isfinite(F[0]) && std::isfinite(F[1]) && std::isfinite(F[2]);
    };
    auto jacobian = [&](const double z[3], const Trial& t, double J[3][3]) {
        const double a = z[0], a2 = 1.0 - a;
        const double r1_a = -m1 / (a * a), r2_a = m2 / (a2 * a2);
        const double P1_a = t.p1.dPdrho * r1_a, P2_a = t.p2.dPdrho * r2_a;
        const double e1_a = t.p1.dedrho * r1_a, e2_a = t.p2.dedrho * r2_a;
        const double P_mid = 0.5 * (P_Ib + 0.5 * (t.p1.P + t.p2.P)), da = a - alpha1;
        //  (2): a phase on the floor has a constant P in W.
        const double w1 = (t.p1.P_nf < t.p1.P) ? 0.0 : 1.0, w2 = (t.p2.P_nf < t.p2.P) ? 0.0 : 1.0;
        const double W_a  = P_mid + 0.25 * (w1 * P1_a + w2 * P2_a) * da;
        const double W_T1 = 0.25 * w1 * t.p1.dPdT * da, W_T2 = 0.25 * w2 * t.p2.dPdT * da;
        J[0][0] = (P1_a - P2_a) / P_s;       J[0][1] = t.p1.dPdT / P_s;                 J[0][2] = -t.p2.dPdT / P_s;
        J[1][0] = (m1 * e1_a + W_a) / E_s;   J[1][1] = (m1 * t.p1.cv + W_T1) / E_s;     J[1][2] = W_T2 / E_s;
        J[2][0] = (m2 * e2_a - W_a) / E_s;   J[2][1] = -W_T1 / E_s;                     J[2][2] = (m2 * t.p2.cv - W_T2) / E_s;
    };
    auto clamp = [&](double z[3]) {
        if (z[0] < a_bar_lo) z[0] = a_bar_lo; if (z[0] > a_bar_hi) z[0] = a_bar_hi;
        if (z[1] < T_lo) z[1] = T_lo; if (z[1] > T_hi) z[1] = T_hi;
        if (z[2] < T_lo) z[2] = T_lo; if (z[2] > T_hi) z[2] = T_hi;
    };
    auto merit = [](const double F[3]) { return std::max(std::abs(F[0]), std::max(std::abs(F[1]), std::abs(F[2]))); };
    auto stopn = [&](const double F[3]) { return std::max(std::abs(F[0]), std::max(std::abs(F[1]) * sc1, std::abs(F[2]) * sc2)); };

    double z[3] = {alpha1, q1.T, q2.T}, F[3] = {0.0, 0.0, 0.0};
    Trial t;
    clamp(z);
    if (!residual(z, F, t)) { if (out_reason) *out_reason = PSR_BAD_EOS; return false; }
    double Nc = merit(F);
    bool use_fd = false, conv = false;
    for (int iter = 0; iter < p.max_iter; ++iter) {
        if (stopn(F) < tol) { conv = true; break; }
        PS_COUNT(++ps_mt_stats().pr_iters);
        double J[3][3], rhs[3], dz[3];
        bool jac_ok = true;
        if (!use_fd) {
            jacobian(z, t, J);
        } else {
            const double hh[3] = {1.0e-6 * std::min(z[0], 1.0 - z[0]), 1.0e-6 * z[1], 1.0e-6 * z[2]};
            for (int j = 0; j < 3 && jac_ok; ++j) {
                double zp[3] = {z[0], z[1], z[2]}, Fp[3] = {0.0, 0.0, 0.0}; Trial tp;
                zp[j] += hh[j];
                if (!residual(zp, Fp, tp)) {
                    zp[j] = z[j] - hh[j];
                    if (!residual(zp, Fp, tp)) { jac_ok = false; break; }
                    for (int i = 0; i < 3; ++i) J[i][j] = (F[i] - Fp[i]) / hh[j];
                } else {
                    for (int i = 0; i < 3; ++i) J[i][j] = (Fp[i] - F[i]) / hh[j];
                }
            }
        }
        if (!jac_ok) { if (out_reason) *out_reason = PSR_SLOPE; return false; }
        for (int i = 0; i < 3; ++i) rhs[i] = -F[i];
        if (!ps_pp_detail::solve3(J, rhs, dz)) { if (out_reason) *out_reason = PSR_SLOPE; return false; }
        //  Step caps: step_cap_frac of the alpha margin, 30 % of each T.
        double lam = 1.0;
        {
            const double capa = p.step_cap_frac * std::min(z[0], 1.0 - z[0]);
            if (std::abs(dz[0]) > capa) lam = std::min(lam, capa / std::abs(dz[0]));
            if (std::abs(dz[1]) > 0.3 * z[1]) lam = std::min(lam, 0.3 * z[1] / std::abs(dz[1]));
            if (std::abs(dz[2]) > 0.3 * z[2]) lam = std::min(lam, 0.3 * z[2] / std::abs(dz[2]));
        }
        double zn[3], Fn[3] = {0.0, 0.0, 0.0}; Trial tn;
        for (int i = 0; i < 3; ++i) zn[i] = z[i] + lam * dz[i];
        if (zn[0] < a_bar_lo) { PS_COUNT(++ps_pr_stats().barrier_lo); }
        if (zn[0] > a_bar_hi) { PS_COUNT(++ps_pr_stats().barrier_hi); }
        clamp(zn);
        int h = 0;
        for (;;) {   // line search on the residual norm
            if (residual(zn, Fn, tn) && merit(Fn) < Nc) break;
            if (h++ >= 10) break;
            for (int i = 0; i < 3; ++i) zn[i] = 0.5 * (zn[i] + z[i]);
        }
        if (h > 10) {
            if (!use_fd) { use_fd = true; continue; }   // retry this iterate with the FD Jacobian
            break;
        }
        for (int i = 0; i < 3; ++i) { z[i] = zn[i]; F[i] = Fn[i]; }
        t = tn; Nc = merit(F);
    }
    const double N_end = stopn(F);
    //  A solve that ends above the tolerance is kept only under the
    //  caller's stall bound (PSAMR.ps_rk_project_stall), as the walk's.
    if (!conv && !(N_end < tol) && !(p.stall_accept > 0.0 && N_end < p.stall_accept)) {
        if (out_reason) *out_reason = PSR_MAXITER;
        return false;
    }
    //  Admissibility of the end state, as X3F asks it of its projected base.
    if (!(t.p1.c > 0.0) || !(t.p2.c > 0.0) || !(z[0] * t.p1.P + (1.0 - z[0]) * t.p2.P > 0.0)) {
        if (out_reason) *out_reason = PSR_BAD_EOS;
        return false;
    }
    const double E_tot = U[4] + U[5];
    U[0] = z[0];
    U[4] = m1 * (t.p1.e + ke);
    U[5] = E_tot - U[4];                     // exact mixture energy
    PS_COUNT(++ps_pressure_relax_count());
    return true;
}

AMREX_GPU_HOST_DEVICE
inline bool ps_pressure_relax_cell(V6& U, const PsPhaseAPI& eos,
                                    const PsPressureRelaxParams& p =
                                        PsPressureRelaxParams{},
                                    int* out_reason = nullptr)
{
    //  PSAMR.ps_pr_closure: 1 = the stage projection, 2 = every caller,
    //  answered by the pressure projection above.
    if (eos.dials.pr_closure >= 2 || (eos.dials.pr_closure == 1 && p.stage_proj))
        return ps_pressure_project_cell(U, eos, p, out_reason);
    if (out_reason) *out_reason = PSR_OK;
    if (!eos.valid()) { if (out_reason) *out_reason = PSR_BAD_INPUT; return false; }

    // Extract primitives.
    double alpha1 = U[0];
    if (!std::isfinite(alpha1)) { if (out_reason) *out_reason = PSR_BAD_INPUT; return false; }
    alpha1 = std::max(p.alpha_min, std::min(1.0 - p.alpha_min, alpha1));

    // Single-phase skip: returning true (as-if converged) leaves U unchanged.
    const double spt = eos.dials.single_phase_threshold;
    if (alpha1 < spt || alpha1 > 1.0 - spt) {
        return true;
    }
    const double m1 = U[1];   // alpha_1 * rho_1, invariant
    const double m2 = U[2];   // alpha_2 * rho_2, invariant
    if (m1 <= 0.0 || m2 <= 0.0) { if (out_reason) *out_reason = PSR_BAD_INPUT; return false; }
    const double rho_mix = m1 + m2;
    if (rho_mix <= 0.0) { if (out_reason) *out_reason = PSR_BAD_INPUT; return false; }
    // Domain barrier on the alpha walk (PsPhaseAPI::rho_dom_*):
    //   rho_1 = m1/alpha     in [lo,hi]  ->  alpha in [m1/hi, m1/lo]
    //   rho_2 = m2/(1-alpha) in [lo,hi]  ->  alpha in [1-m2/lo, 1-m2/hi]
    double a_bar_lo = p.alpha_min, a_bar_hi = 1.0 - p.alpha_min;
    if (eos.has_rho_dom()) {
        a_bar_lo = std::max(a_bar_lo, m1 / eos.rho_dom_hi);
        a_bar_hi = std::min(a_bar_hi, m1 / eos.rho_dom_lo);
        a_bar_lo = std::max(a_bar_lo, 1.0 - m2 / eos.rho_dom_lo);
        a_bar_hi = std::min(a_bar_hi, 1.0 - m2 / eos.rho_dom_hi);
        if (!(a_bar_lo < a_bar_hi) ||
            alpha1 < a_bar_lo || alpha1 > a_bar_hi) {
            // No in-domain alpha exists, or the entry state is already
            // outside it (a vacuum-corner cell): the vacuum fold owns it.
            if (out_reason) *out_reason = PSR_BAD_INPUT;
            return false;
        }
    }
    const double u = U[3] / rho_mix;
    const double E1_tot = U[4] / m1;   // per-unit-mass phase total energies
    const double E2_tot = U[5] / m2;
    const double e1 = E1_tot - 0.5 * u * u;
    const double e2 = E2_tot - 0.5 * u * u;

    (void)(m1 * e1 + m2 * e2);   // mixture internal energy, conserved by construction

    double alpha    = alpha1;
    double rho_1    = m1 / alpha;
    double rho_2    = m2 / (1.0 - alpha);
    double e_1      = e1;
    double e_2      = e2;

    //  PSAMR.ps_rho_sat_barrier (draft, FUTURE_WORK.md section 6.1): a
    //  phase whose entry density has already left [sat_margin, 1/sat_margin]
    //  times its own saturation density at its entry temperature is refused
    //  here, before any iteration -- the bare EOS validity window above
    //  does not catch this (a "liquid" root can sit at a vapour-range
    //  density and still be in [rho_dom_lo, rho_dom_hi]).  One EOS query
    //  per phase, entry-only; same cost class as the trace's own queries.
    if (p.sat_barrier) {
        PsPhase ph1e{}, ph2e{};
        eos.state_from_rho_e_phase(1, rho_1, e_1, ph1e);
        eos.state_from_rho_e_phase(2, rho_2, e_2, ph2e);
        if (!ph1e.valid || !ph2e.valid) { if (out_reason) *out_reason = PSR_BAD_INPUT; return false; }
        double rhoL_sat1 = 0.0, rhoV_sat1_unused = 0.0;
        double rhoL_sat2_unused = 0.0, rhoV_sat2 = 0.0;
        co2_sat_state(ph1e.T, rhoL_sat1, rhoV_sat1_unused);
        co2_sat_state(ph2e.T, rhoL_sat2_unused, rhoV_sat2);
        const bool liquid_bad = (rho_1 < p.sat_margin * rhoL_sat1) || (rho_1 > rhoL_sat1 / p.sat_margin);
        const bool vapor_bad  = (rho_2 < p.sat_margin * rhoV_sat2) || (rho_2 > rhoV_sat2 / p.sat_margin);
        if (liquid_bad || vapor_bad) { if (out_reason) *out_reason = PSR_BAD_INPUT; return false; }
    }

#if !defined(AMREX_USE_GPU)
    //  The trace (follow-up 21): the walk is buffered and printed at the end
    //  when it failed or reached the barrier, for the first trace_max such
    //  walks of the run.
    static int n_traced = 0;
    const bool tracing = (p.trace_max > 0) && (n_traced < p.trace_max);
    constexpr int TR_MAX = 64;
    double tr[TR_MAX][7]; char trs[TR_MAX]; int ntr = 0; bool tr_clamped = false;
    double tr_T1 = 0.0, tr_T2 = 0.0, tr_P1e = 0.0, tr_P2e = 0.0;
    auto tr_print = [&] (const char* why) {
        if (!tracing) return;
        ++n_traced;
        std::printf("[RELAX-TRACE] cell %d %d %d: %s after %d iterations; entry alpha1=%.6g rho1=%.6g rho2=%.6g e1=%.6g e2=%.6g P1=%.6g P2=%.6g T1=%.4g T2=%.4g a_bar=[%.6g,%.6g]\n",
                    p.ci, p.cj, p.ck, why, ntr, alpha1, m1 / alpha1, m2 / (1.0 - alpha1), e1, e2, tr_P1e, tr_P2e, tr_T1, tr_T2, a_bar_lo, a_bar_hi);
        for (int q = 0; q < ntr; ++q)
            std::printf("[RELAX-TRACE]   it %2d alpha=%.8g rho1=%.6g rho2=%.6g P1=%.6g P2=%.6g slope=%c step=%.4g%s\n",
                        q, tr[q][0], tr[q][1], tr[q][2], tr[q][3], tr[q][4], trs[q], tr[q][5], (tr[q][6] != 0.0) ? " CLAMPED" : "");
    };
#endif

    //  The best iterate visited (p.stall_accept; follow-up 33).
    double best_res = std::numeric_limits<double>::max();
    double best_alpha = alpha, best_e1 = e_1, best_e2 = e_2;
    for (int iter = 0; iter < p.max_iter; ++iter) {
        PS_COUNT(++ps_mt_stats().pr_iters);   // PSAMR.ps_mt_diag: the nesting multiplier
        // Query per-phase P at current state.
        PsPhase ph1, ph2;
        ph1.alpha = alpha; ph2.alpha = 1.0 - alpha;
        eos.state_from_rho_e_phase(1, rho_1, e_1, ph1);
        eos.state_from_rho_e_phase(2, rho_2, e_2, ph2);
#if !defined(AMREX_USE_GPU)
        if (iter == 0) {
            tr_T1 = ph1.T; tr_T2 = ph2.T; tr_P1e = ph1.P; tr_P2e = ph2.P;
            //  Entry states valid below the triple point (follow-up 22), and
            //  the first trace_max of them printed with their cell.
            const bool st1 = ph1.valid && ph1.T < double(EOS::T_triple());
            const bool st2 = ph2.valid && ph2.T < double(EOS::T_triple());
            if (st1) ++ps_pr_stats().entry_subtrip_liq;
            if (st2) ++ps_pr_stats().entry_subtrip_vap;
            static int n_sub_traced = 0;
            if ((st1 || st2) && p.trace_max > 0 && n_sub_traced < p.trace_max) {
                ++n_sub_traced;
                std::printf("[RELAX-TRACE] subtrip entry cell %d %d %d: alpha1=%.6g | liquid rho=%.6g e=%.6g T=%.4g P=%.6g%s | vapour rho=%.6g e=%.6g T=%.4g P=%.6g%s\n",
                            p.ci, p.cj, p.ck, alpha, rho_1, e_1, ph1.T, ph1.P, st1 ? " SUB-TRIPLE" : "", rho_2, e_2, ph2.T, ph2.P, st2 ? " SUB-TRIPLE" : "");
            }
        }
#endif
        if (!ph1.valid || !ph2.valid) {
            PS_COUNT(if (!ph1.valid) ++ps_pr_stats().eos_fail_liq; if (!ph2.valid) ++ps_pr_stats().eos_fail_vap;);
#if !defined(AMREX_USE_GPU)
            if (tracing && ntr < TR_MAX) { tr[ntr][0] = alpha; tr[ntr][1] = rho_1; tr[ntr][2] = rho_2; tr[ntr][3] = ph1.valid ? ph1.P : -1.0; tr[ntr][4] = ph2.valid ? ph2.P : -1.0; tr[ntr][5] = 0.0; tr[ntr][6] = 0.0; trs[ntr] = ph1.valid ? 'V' : 'L'; ++ntr; }
            tr_print(ph1.valid ? "EOS failure (vapour invalid)" : (ph2.valid ? "EOS failure (liquid invalid)" : "EOS failure (both invalid)"));
#endif
            if (out_reason) *out_reason = PSR_BAD_EOS; return false;
        }
        const double P1 = ph1.P;
        const double P2 = ph2.P;
        if (!std::isfinite(P1) || !std::isfinite(P2)) { if (out_reason) *out_reason = PSR_BAD_EOS; return false; }

        const double P_max = std::max(std::abs(P1), std::abs(P2));
        if (P_max < 1.0) { if (out_reason) *out_reason = PSR_BAD_EOS; return false; }
        const double P_diff = P1 - P2;
        if (std::abs(P_diff) < p.tol_P_rel * P_max) {
#if !defined(AMREX_USE_GPU)
            if (tr_clamped) tr_print("converged at the barrier");
#endif
            // Converged.  Write back to U.
            U[0] = alpha;
            // alpha*rho_k unchanged (mass conservation).
            // alpha*rho_k*E_k: E_k = e_k + 0.5*u^2 (u unchanged).
            U[4] = m1 * (e_1 + 0.5 * u * u);
            U[5] = m2 * (e_2 + 0.5 * u * u);
            PS_COUNT(++ps_pressure_relax_count());
            return true;
        }

        if (p.stall_accept > 0.0 && std::abs(P_diff) < best_res * P_max) {
            best_res = std::abs(P_diff) / P_max; best_alpha = alpha; best_e1 = e_1; best_e2 = e_2;
        }

        const double P_I = 0.5 * (P1 + P2);   // interface pressure: arithmetic mean

        // dP_diff/dalpha by central FD; when one probe lands off the EOS
        // domain (NaN) fall back to a one-sided difference against the
        // centre value, and when both do, shrink the probe and retry, so
        // the Newton keeps progressing at near-single-phase interface cells.
        auto compute_P_diff = [&](double a_test) -> double {
            const double r1t = m1 / a_test;
            const double r2t = m2 / (1.0 - a_test);
            const double e1t = e_1 - P_I * (a_test - alpha) / (alpha * rho_1);
            const double e2t = e_2 + P_I * (a_test - alpha) /
                                    ((1.0 - alpha) * rho_2);
            PsPhase p1t, p2t;
            p1t.alpha = a_test; p2t.alpha = 1.0 - a_test;
            eos.state_from_rho_e_phase(1, r1t, e1t, p1t);
            eos.state_from_rho_e_phase(2, r2t, e2t, p2t);
            if (!p1t.valid || !p2t.valid)
                return std::numeric_limits<double>::quiet_NaN();
            return p1t.P - p2t.P;
        };
        double slope = 0.0;
        bool have_slope = false;
        char slope_form = 'N';   // C central, F forward, B backward (the trace, follow-up 21)
        double da = 1.0e-4 * std::min(alpha, 1.0 - alpha);
        for (int trial = 0; trial < 4 && !have_slope; ++trial, da *= 0.25) {
            if (da < 1.0e-14) break;
            const double alpha_p = std::min(alpha + da, a_bar_hi);   // domain barrier
            const double alpha_m = std::max(alpha - da, a_bar_lo);
            const double dPd_p = (alpha_p > alpha)
                ? compute_P_diff(alpha_p)
                : std::numeric_limits<double>::quiet_NaN();
            const double dPd_m = (alpha_m < alpha)
                ? compute_P_diff(alpha_m)
                : std::numeric_limits<double>::quiet_NaN();
            const bool okp = std::isfinite(dPd_p);
            const bool okm = std::isfinite(dPd_m);
            if (okp && okm) {
                slope = (dPd_p - dPd_m) / (alpha_p - alpha_m);   // central
                slope_form = 'C';
            } else if (okp) {
                slope = (dPd_p - P_diff) / (alpha_p - alpha);    // forward
                slope_form = 'F';
            } else if (okm) {
                slope = (P_diff - dPd_m) / (alpha - alpha_m);    // backward
                slope_form = 'B';
            } else {
                continue;   // both probes bad → shrink da and retry
            }
            if (std::isfinite(slope) && std::abs(slope) > 1.0e-30)
                have_slope = true;
        }
        if (!have_slope) {
#if !defined(AMREX_USE_GPU)
            tr_print("no slope");
#endif
            if (out_reason) *out_reason = PSR_SLOPE; return false;
        }

        // Damped Newton step.
        double step = -P_diff / slope;
        const double cap = p.step_cap_frac * std::min(alpha, 1.0 - alpha);
        if (step >  cap) step =  cap;
        if (step < -cap) step = -cap;
        double alpha_new = alpha + step;
        if (alpha_new < a_bar_lo) { PS_COUNT(++ps_pr_stats().barrier_lo); }   // the barrier reached (follow-up 17)
        if (alpha_new > a_bar_hi) { PS_COUNT(++ps_pr_stats().barrier_hi); }
#if !defined(AMREX_USE_GPU)
        {
            const bool cl = (alpha_new < a_bar_lo) || (alpha_new > a_bar_hi);
            if (cl) tr_clamped = true;
            if (tracing && ntr < TR_MAX) {
                tr[ntr][0] = alpha; tr[ntr][1] = rho_1; tr[ntr][2] = rho_2; tr[ntr][3] = P1; tr[ntr][4] = P2; tr[ntr][5] = step; tr[ntr][6] = cl ? 1.0 : 0.0;
                trs[ntr] = slope_form; ++ntr;
            }
        }
#endif
        alpha_new = std::max(a_bar_lo, std::min(a_bar_hi, alpha_new));  // domain barrier

        // Energies via mechanical work; densities via mass.
        const double d_alpha = alpha_new - alpha;
        e_1 = e_1 - P_I * d_alpha / (alpha * rho_1);
        e_2 = e_2 + P_I * d_alpha / ((1.0 - alpha) * rho_2);
        alpha = alpha_new;
        rho_1 = m1 / alpha;
        rho_2 = m2 / (1.0 - alpha);
        // Sanity: internal energy shouldn't go NaN.
        if (!std::isfinite(e_1) || !std::isfinite(e_2)) {
            if (out_reason) *out_reason = PSR_BAD_EOS; return false;
        }
    }
    //  A stalled walk (p.stall_accept): its best iterate is the answer.
    if (p.stall_accept > 0.0 && best_res < p.stall_accept) {
#if !defined(AMREX_USE_GPU)
        tr_print("stalled, best iterate kept");
#endif
        U[0] = best_alpha;
        U[4] = m1 * (best_e1 + 0.5 * u * u);
        U[5] = m2 * (best_e2 + 0.5 * u * u);
        PS_COUNT(++ps_pressure_relax_count());
        return true;
    }
    // Failed to converge within max_iter; leave U unchanged.
#if !defined(AMREX_USE_GPU)
    tr_print("not converged");
#endif
    if (out_reason) *out_reason = PSR_MAXITER;
    return false;
}


// ---------------------------------------------------------------------
//  Isochoric pressure relaxation (the real-fluid analogue of Pelanti-
//  Shyue eq. (5)): alpha_1, rho_1, rho_2 fixed, e_1 and e_2 re-
//  partitioned under m_1 e_1 + m_2 e_2 = const until P_1 = P_2, by a
//  1-D Newton on e_1 with a validity-guarded bracketing fallback.
//  Used by relaxation modes 1 and 2 (the 2-D production configuration).
//  Keeping alpha fixed suits a material-indicator alpha; it also means a
//  cross-critical cell far from equilibrium can be driven to a common P
//  at unphysical T_2 (a smeared contact at P_1 = 100 bar, P_2 = 50 bar,
//  rho_2 = 91 kg/m^3 needs T_2 ~ 570 K) -- the reason X3 uses the
//  alpha-adjusting kernel instead.  Returns true on a committed
//  fully-valid state; false leaves U unchanged.
// ---------------------------------------------------------------------
AMREX_GPU_HOST_DEVICE
inline bool ps_iso_pressure_relax_cell(V6& U, const PsPhaseAPI& eos,
                                        double tol_rel = 1.0e-5,
                                        int    max_iter = 30)
{
    if (!eos.valid()) return false;
    const double single_phase_thr = eos.dials.single_phase_threshold;
    PS_COUNT(++ps_pr_stats().seen);
    double alpha1 = U[0];
    if (!std::isfinite(alpha1)) { PS_COUNT(++ps_pr_stats().trivial); return false; }
    // Skip trivially-single-phase cells (no minority phase to relax).
    if (alpha1 < single_phase_thr || alpha1 > 1.0 - single_phase_thr) {
        PS_COUNT(++ps_pr_stats().trivial); return true; }

    const double m1 = U[1];
    const double m2 = U[2];
    if (m1 <= 0.0 || m2 <= 0.0) return false;
    const double rho_mix = m1 + m2;
    if (rho_mix <= 0.0) return false;
    const double u = U[3] / rho_mix;
    const double alpha2 = 1.0 - alpha1;
    const double rho_1  = m1 / alpha1;
    const double rho_2  = m2 / alpha2;

    // e_k from conservative energy (subtract kinetic).
    const double e1_init = U[4] / m1 - 0.5 * u * u;
    const double e2_init = U[5] / m2 - 0.5 * u * u;

    // Total internal energy per unit mixture volume, a conservation
    // invariant of iso relaxation (only re-partitioned between phases).
    const double rho_e_mix = m1 * e1_init + m2 * e2_init;

    // Solve for e_1 such that P_1(rho_1, e_1) = P_2(rho_2, e_2(e_1)),
    // with e_2 = (rho_e_mix - m_1 e_1) / m_2  (conservation).
    auto e2_of_e1 = [&](double e1) { return (rho_e_mix - m1 * e1) / m2; };

    auto residual = [&](double e1) -> double {
        const double e2 = e2_of_e1(e1);
        PsPhase p1{}, p2{};
        p1.alpha = alpha1; p2.alpha = alpha2;
        eos.state_from_rho_e_phase(1, rho_1, e1, p1);
        eos.state_from_rho_e_phase(2, rho_2, e2, p2);
        if (!p1.valid || !p2.valid)
            return std::numeric_limits<double>::quiet_NaN();
        return p1.P - p2.P;
    };

    // Full validity of a candidate partition: both phases valid with
    // P > 0 and c > 0 (not inside the spinodal).  The bare residual only
    // needs p.valid, so at cold near-triple states the Newton can
    // "converge" to a c <= 0 state; such a state is never committed.
    constexpr double P_pos_floor = 1.0;   // Pa
    auto fully_valid = [&](double e1v, double& P1o, double& P2o, double& Pref) -> bool {
        const double e2 = e2_of_e1(e1v);
        PsPhase p1{}, p2{}; p1.alpha = alpha1; p2.alpha = alpha2;
        eos.state_from_rho_e_phase(1, rho_1, e1v, p1);
        eos.state_from_rho_e_phase(2, rho_2, e2,  p2);
        if (!p1.valid || !p2.valid) return false;
        if (!std::isfinite(p1.P) || !std::isfinite(p2.P)) return false;
        if (!(p1.P > P_pos_floor) || !(p2.P > P_pos_floor)) return false;
        if (!(p1.c > 0.0) || !(p2.c > 0.0)) return false;   // reject unstable branch
        P1o = p1.P; P2o = p2.P; Pref = std::max(1.0e4, std::abs(p1.P));
        return true;
    };
    // Fused residual + validity from one pair of inversions (residual and
    // fully_valid evaluate the same two EOS calls; the NaN residual case
    // is exactly fully_valid's first rejection).
    auto eval_rv = [&](double e1v, double& r, double& P1o, double& P2o,
                       double& Pref) -> bool {
        const double e2 = e2_of_e1(e1v);
        PsPhase p1{}, p2{}; p1.alpha = alpha1; p2.alpha = alpha2;
        eos.state_from_rho_e_phase(1, rho_1, e1v, p1);
        eos.state_from_rho_e_phase(2, rho_2, e2,  p2);
        if (!p1.valid || !p2.valid) {
            r = std::numeric_limits<double>::quiet_NaN();
            return false;
        }
        r = p1.P - p2.P;
        if (!std::isfinite(p1.P) || !std::isfinite(p2.P)) return false;
        if (!(p1.P > P_pos_floor) || !(p2.P > P_pos_floor)) return false;
        if (!(p1.c > 0.0) || !(p2.c > 0.0)) return false;
        P1o = p1.P; P2o = p2.P; Pref = std::max(1.0e4, std::abs(p1.P));
        return true;
    };
    auto commit = [&](double e1v) {
        const double e2 = e2_of_e1(e1v);
        U[4] = m1 * (e1v + 0.5 * u * u);
        U[5] = m2 * (e2 + 0.5 * u * u);
        PS_COUNT(++ps_pressure_relax_count());
    };

    double e1 = e1_init;
    const double r0 = residual(e1);
    if (!std::isfinite(r0)) return false;

    // Newton with FD derivative and step cap; on breakdown (non-finite,
    // singular slope) break to the bracketing fallback rather than fail.
    for (int iter = 0; iter < max_iter; ++iter) {
        PS_COUNT(++ps_pr_stats().nt_iters);
        double r, P1, P2, P_ref;
        const bool fv = eval_rv(e1, r, P1, P2, P_ref);   // fused: 2 inversions
        if (!std::isfinite(r)) break;
        if (fv && std::abs(r) < tol_rel * P_ref) {
            PS_COUNT(++ps_pr_stats().nt_ok); commit(e1); return true; }
        const double de = 1.0e-4 * std::max(1.0e3, std::abs(e1));
        // PSAMR.ps_pr_fd1 (documented at its accessor).
        const bool fd_one_sided = eos.dials.pr_fd1 != 0;
        const double rp = residual(e1 + de);
        double drde;
        if (fd_one_sided) {
            if (!std::isfinite(rp)) break;
            drde = (rp - r) / de;
        } else {
            const double rm = residual(e1 - de);
            if (!std::isfinite(rp) || !std::isfinite(rm)) break;
            drde = (rp - rm) / (2.0 * de);
        }
        if (!std::isfinite(drde) || std::abs(drde) < 1.0e-20) break;
        double step = -r / drde;
        const double cap = 0.20 * std::max(1.0e3, std::abs(e1));
        if (step >  cap) step =  cap;
        if (step < -cap) step = -cap;
        e1 += step;
        if (!std::isfinite(e1)) break;
    }

    // Bracketing fallback: the Newton did not converge or converged to an
    // invalid (c <= 0 / sub-floor-P) state.  Scan e1 over a physical range,
    // keep only fully-valid samples, bisect a sign change bracketed by
    // valid endpoints; if no stable equilibrium exists at this alpha,
    // leave the cell unchanged.
    {
        const double Escale = std::max({std::abs(e1_init), std::abs(e2_init), 1.0e5});
        const int NS = 64;
        PS_COUNT(++ps_pr_stats().fb);
        bool have_prev = false; double e_prev = 0.0, r_prev = 0.0;
        for (int s = 0; s <= NS; ++s) {
            PS_COUNT(++ps_pr_stats().fb_samples);
            const double es = e1_init + (2.0 * (double(s) / NS) - 1.0) * Escale;
            double P1, P2, Pref;
            if (!fully_valid(es, P1, P2, Pref)) { have_prev = false; continue; }
            const double rs = P1 - P2;
            if (std::abs(rs) < tol_rel * Pref) {
                PS_COUNT(++ps_pr_stats().fb_ok); commit(es); return true; }
            if (have_prev && ((r_prev < 0.0) != (rs < 0.0))) {
                double a = e_prev, b = es, ra = r_prev;
                for (int it = 0; it < 60; ++it) {
                    PS_COUNT(++ps_pr_stats().fb_bisect);
                    const double mid = 0.5 * (a + b);
                    double Pa, Pb, Pr;
                    if (!fully_valid(mid, Pa, Pb, Pr)) break;   // validity broke inside bracket
                    const double rmid = Pa - Pb;
                    if (std::abs(rmid) < tol_rel * Pr) {
                        PS_COUNT(++ps_pr_stats().fb_ok); commit(mid); return true; }
                    if ((ra < 0.0) != (rmid < 0.0)) b = mid; else { a = mid; ra = rmid; }
                }
            }
            e_prev = es; r_prev = rs; have_prev = true;
        }
        PS_COUNT(++ps_pr_stats().refused);
        return false;   // no stable P1=P2 at this alpha -> leave unchanged (safe)
    }
}


// ---------------------------------------------------------------------
//  Isochoric thermal equilibration: T_1 = T_2 by re-partitioning the
//  phase internal energies at fixed alpha and rho_k (m_1 e_1 + m_2 e_2
//  conserved), Newton on e_1: the equilibrium target of the finite-rate
//  thermal kernel below and of the theta <= 0 branch of X3.  Thermal
//  disequilibrium across a smeared contact can freeze a rarefaction
//  plateau at the critical pressure; equalising T releases it.
//  Returns true on convergence; false leaves U unchanged.
// ---------------------------------------------------------------------
AMREX_GPU_HOST_DEVICE
inline bool ps_iso_thermal_relax_cell(V6& U, const PsPhaseAPI& eos,
                                       double tol_rel = 1.0e-5,
                                       int    max_iter = 30)
{
    if (!eos.valid()) return false;
    const double single_phase_thr = eos.dials.single_phase_threshold;

    double alpha1 = U[0];
    if (!std::isfinite(alpha1)) return false;
    if (alpha1 < single_phase_thr || alpha1 > 1.0 - single_phase_thr) return true;

    const double m1 = U[1];
    const double m2 = U[2];
    if (m1 <= 0.0 || m2 <= 0.0) return false;
    const double rho_mix = m1 + m2;
    if (rho_mix <= 0.0) return false;
    const double u = U[3] / rho_mix;
    const double alpha2 = 1.0 - alpha1;
    const double rho_1  = m1 / alpha1;
    const double rho_2  = m2 / alpha2;

    const double e1_init = U[4] / m1 - 0.5 * u * u;
    const double e2_init = U[5] / m2 - 0.5 * u * u;
    const double rho_e_mix = m1 * e1_init + m2 * e2_init;

    auto e2_of_e1 = [&](double e1) { return (rho_e_mix - m1 * e1) / m2; };

    // Residual = T_1(rho_1, e_1) - T_2(rho_2, e_2(e_1))
    auto residual = [&](double e1) -> double {
        const double e2 = e2_of_e1(e1);
        PsPhase p1{}, p2{};
        p1.alpha = alpha1; p2.alpha = alpha2;
        eos.state_from_rho_e_phase(1, rho_1, e1, p1);
        eos.state_from_rho_e_phase(2, rho_2, e2, p2);
        if (!p1.valid || !p2.valid)
            return std::numeric_limits<double>::quiet_NaN();
        return p1.T - p2.T;
    };

    double e1 = e1_init;

    for (int iter = 0; iter < max_iter; ++iter) {
        const double r = residual(e1);
        if (!std::isfinite(r)) return false;
        // Reference scale from |T_1| itself.
        PsPhase pref1{}; pref1.alpha = alpha1;
        eos.state_from_rho_e_phase(1, rho_1, e1, pref1);
        if (!pref1.valid) return false;
        const double T_ref = std::max(1.0, std::abs(pref1.T));
        if (std::abs(r) < tol_rel * T_ref) {
            const double e2 = e2_of_e1(e1);
            U[4] = m1 * (e1 + 0.5 * u * u);
            U[5] = m2 * (e2 + 0.5 * u * u);
            return true;
        }
        const double de = 1.0e-4 * std::max(1.0e3, std::abs(e1));
        const double rp = residual(e1 + de);
        const double rm = residual(e1 - de);
        if (!std::isfinite(rp) || !std::isfinite(rm)) return false;
        const double drde = (rp - rm) / (2.0 * de);
        if (!std::isfinite(drde) || std::abs(drde) < 1.0e-20) return false;
        double step = -r / drde;
        const double cap = 0.20 * std::max(1.0e3, std::abs(e1));
        if (step >  cap) step =  cap;
        if (step < -cap) step = -cap;
        e1 += step;
        if (!std::isfinite(e1)) return false;
    }
    return false;
}


// ---------------------------------------------------------------------
//  Finite-rate thermal relaxation (relaxation mode 2): move a fraction
//  frac = 1 - exp(-dt/theta) of the way from U toward the isochoric
//  T_1 = T_2 partition Ueq.  Exact-exponential, so unconditionally
//  stable and non-overshooting for any dt/theta; a convex blend of two
//  energy-conserving states conserves mixture rho e exactly.  theta <= 0
//  is the instantaneous limit.  Instantaneous equilibrium re-pins every
//  two-phase cell on the dome each step and starves mass transfer,
//  while no thermal coupling lets a phase energy run away; the finite
//  rate is the middle ground (docs/MODEL_AND_ALGORITHM.md §5.3).
// ---------------------------------------------------------------------
AMREX_GPU_HOST_DEVICE
inline bool ps_iso_thermal_relax_cell_finite(V6& U, const PsPhaseAPI& eos,
                                             double dt, double theta,
                                             double tol_rel = 1.0e-5,
                                             int    max_iter = 30)
{
    if (theta <= 0.0) return ps_iso_thermal_relax_cell(U, eos, tol_rel, max_iter);
    if (!(dt > 0.0))  return true;   // no time advanced -> no relaxation
    V6 Ueq = U;
    if (!ps_iso_thermal_relax_cell(Ueq, eos, tol_rel, max_iter)) return false;
    const double frac = -std::expm1(-dt / theta);   // 1 - exp(-dt/theta) in [0,1)
    U[4] += frac * (Ueq[4] - U[4]);
    U[5] += frac * (Ueq[5] - U[5]);
    return true;
}


// =====================================================================
//  X3 -- the coupled relaxation operator (PSAMR.ps_relax_mode=5, the
//  production default; grid wrapper ps_x3_grid_relax_cell in
//  PS_relax.H).  docs/MODEL_AND_ALGORITHM.md §5.1, §5.3, §5.4.
//
//  The mechanical closure P1 = P2 is a constraint imposed by the
//  alpha-adjusting projector at every path evaluation (T1 = T2 joins it
//  when theta <= 0); the thermal and mass-transfer legs are simultaneous
//  finite rates integrated by backward Euler on that manifold, so the
//  order-dependence of a sequential chain of three projections does not
//  arise.  Unknowns x = (q, dm): heat and mass moved from phase 1 to
//  phase 2 over a sub-step, rates at the projected trial state:
//      dq/dt    = (T1 - T2) / (theta (1/(m1 cv1) + 1/(m2 cv2)))
//                 (linearised T1-T2 decay time exactly theta; cv by
//                  centred difference; the fixed point T1 = T2 is
//                  rate-model-independent)
//      d(dm)/dt = Gamma_SRT, signed (vapour prefactor, a_geom by direction).
//  Path admissibility: projection succeeds, phases valid, c_k > 0,
//  vol-weighted P_mix > 0; an inadmissible Newton trial backtracks toward
//  the last admissible iterate.  Conservation is by construction
//  (antisymmetric transfers, conservative projector).  Fixed point:
//  q = dm = 0 with P1 = P2, T1 = T2, g1 = g2 -- the full-equilibrium
//  flash of the cell's invariants; both rates vanish there, so the BE
//  solution cannot cross it at any dt.  0-D acceptance harness:
//  PSAMR.ps_x3_test (PS_zerod_test.H).
// =====================================================================
//  [PS-X3] outcome counters (PsX3Stats, PS_counters.H).
inline PsX3Stats&  ps_x3_stats()  { return ps_counters().x3_stats; }

struct PsX3Params {
    double theta      = 1.0e-3;   // thermal relaxation time [s]
    double h_w        = 0.5;      // MT carrier weight (ps_mt_h_weight rule)
    double srt_D      = 0.1;      // SRT geometry scale [m]
    double srt_delta  = 0.01;     // SRT receiving-phase seed
    bool   spin_boost = false;    // PSAMR.ps_mt_spin_boost: sending-phase spinodal floor
    bool   sat_barrier = false;   // PSAMR.ps_rho_sat_barrier: saturation-relative alpha barrier
    double sat_margin  = 0.5;     // PSAMR.ps_rho_sat_margin
    bool   dome_gate  = true;     // the one eligibility question
    int    max_newton = 40;
    //  Band-exit policy (PSAMR.ps_coexist_action, read in PS_relax.H;
    //  default 0): 0 stand, counted; 1 abort with the cell context.  The
    //  runaway clause below is always active.
    int    coexist_action = 0;
    //  Optional band-exit out-param: bit 1 lo-side exit, bit 2 hi-side
    //  exit, bit 4 continued, bit 8 runaway clause; 0 = in-band.
    int*   exit_code = nullptr;
    //  [PS-DT] out-params: |T1-T2| at the post-projection entry state and
    //  at the manifold exit state, set only when the operator runs.
    double* dT_pre  = nullptr;
    double* dT_post = nullptr;
    //  Per-cell cost and outcome out-params (device-safe, one cell each),
    //  for the replay bench: Newton iterations, sub-steps, path
    //  evaluations, and the outcome class (PsX3Status).
    int* it_out   = nullptr;
    int* sub_out  = nullptr;
    int* path_out = nullptr;
    int* status   = nullptr;
};

//  Outcome classes of one operator call, shared by X3 and X3F.
enum PsX3Status : int {
    X3_OK = 0, X3_ENTRY_REFUSED = 1, X3_STOOD = 2, X3_PROJ_ENTRY = 3,
    X3_NEWTON = 4, X3_DEAD = 5, X3_SUBCAP = 6, X3_FIXED_NONCONV = 7
};

AMREX_GPU_HOST_DEVICE
inline bool ps_x3_relax_cell(V6& U, const PsPhaseAPI& eos, double dt,
                             const PsX3Params& xp)
{
#if !defined(AMREX_USE_GPU)
    PsX3Stats& x3s = ps_x3_stats();
#endif
    PS_COUNT(++x3s.n_calls);
    auto set_status = [&](int st) { if (xp.status) *xp.status = st; };
    set_status(X3_ENTRY_REFUSED);
    if (!eos.valid() || !(dt > 0.0)) { PS_COUNT(++x3s.n_entry_refused); return false; }
    constexpr double alpha_floor = ps_const::ALPHA_ROUNDOFF;
    if (!std::isfinite(U[0])) { PS_COUNT(++x3s.n_entry_refused); return false; }
    if (U[0] <= alpha_floor || U[0] >= 1.0 - alpha_floor) {
        PS_COUNT(++x3s.n_entry_refused); return false; }
    if (U[1] <= 0.0 || U[2] <= 0.0) { PS_COUNT(++x3s.n_entry_refused); return false; }
    const double rho_mix = U[1] + U[2];
    if (!(rho_mix > 0.0)) { PS_COUNT(++x3s.n_entry_refused); return false; }
    const double u_mix = U[3] / rho_mix;
    const double ke    = 0.5 * u_mix * u_mix;

    // The constraint: P1 = P2 always; T1 = T2 as well when theta <= 0
    // (a zero relaxation time means instantaneous).  With T1 = T2 held
    // the thermal rate is identically zero, q collapses (residual q - 0,
    // Jacobian entry 1) and the 2x2 Newton becomes a 1-D solve in dm.
    // The joint P-T Picard is inlined because hem cannot call PS_relaxation.
    const bool joint_pt = !(xp.theta > 0.0);
    PsPressureRelaxParams prp{};
    prp.sat_barrier = xp.sat_barrier;
    prp.sat_margin  = xp.sat_margin;
    auto constrain = [&](V6& W, int* why) -> bool {
        if (!ps_pressure_relax_cell(W, eos, prp, why))
            return false;
        if (!joint_pt) return true;
        for (int it = 0; it < 5; ++it) {
            if (!ps_iso_thermal_relax_cell(W, eos)) return false;
            if (!ps_pressure_relax_cell(W, eos, prp, why))
                return false;
        }
        return true;
    };

    // Constraint at entry; the projector's own cause is kept.
    V6 W0 = U;
    {
        int pr_why = PSR_OK;
        if (!constrain(W0, &pr_why)) {
            set_status(X3_PROJ_ENTRY);
            PS_COUNT(++x3s.n_proj_entry);
            if      (pr_why == PSR_BAD_INPUT) PS_COUNT(++x3s.n_pr_input);
            else if (pr_why == PSR_BAD_EOS)   PS_COUNT(++x3s.n_pr_eos);
            else if (pr_why == PSR_SLOPE)     PS_COUNT(++x3s.n_pr_slope);
            else if (pr_why == PSR_MAXITER)   PS_COUNT(++x3s.n_pr_maxiter);
            return false;
        }
    }

    struct X3SS { PsPhase p1, p2; bool ok; };
    auto recon = [&](const V6& W) -> X3SS {
        X3SS s{}; s.ok = false;
        const double a1 = W[0];
        if (!(a1 > 0.0) || !(a1 < 1.0)) return s;
        if (!(W[1] > 0.0) || !(W[2] > 0.0)) return s;
        const double e1 = W[4] / W[1] - ke, e2 = W[5] / W[2] - ke;
        if (!std::isfinite(e1) || !std::isfinite(e2)) return s;
        s.p1.alpha = a1; s.p2.alpha = 1.0 - a1;
        eos.state_from_rho_e_phase(1, W[1] / a1,       e1, s.p1);
        eos.state_from_rho_e_phase(2, W[2] / (1.0-a1), e2, s.p2);
        if (!s.p1.valid || !s.p2.valid) return s;
        if (!std::isfinite(s.p1.g) || !std::isfinite(s.p2.g)) return s;
        if (!(s.p1.c > 0.0) || !(s.p2.c > 0.0)) return s;             // admissibility
        if (!(a1 * s.p1.P + (1.0 - a1) * s.p2.P > 0.0)) return s;     // admissibility
        s.ok = true; return s;
    };
    const X3SS s0 = recon(W0);
    if (!s0.ok) { PS_COUNT(++x3s.n_entry_refused); return false; }

    // The one eligibility question (post-projection): both T_k inside
    // (T_triple, T_crit).  A stand is not a failure -- the cell is not this
    // operator's to relax -- and it stands on the projected state.
    // Because one predicate gates heat exchange, mass transfer and (via
    // the driver) the flash, a cell whose vapour leaves the band has no
    // conversion channel left; the policy below and the runaway clause
    // are the responses (docs/MODEL_AND_ALGORITHM.md §5.3).
    if (xp.dome_gate) {
        const double Ttr = eos.t_triple(), Tcr = eos.t_crit();
        const bool lo = (s0.p1.T <= Ttr) || (s0.p2.T <= Ttr);
        const bool hi = (s0.p1.T >= Tcr) || (s0.p2.T >= Tcr);
        if (lo || hi) {
            bool cont = false;
            // Runaway clause (always active): a hi-side-only exit whose
            // supercritical phase sits above RUNAWAY_TCR_FACTOR * T_crit is
            // not a material cross-critical contact but a dilute sliver the
            // projection compresses adiabatically every step with its heat
            // channel vetoed, ratcheting toward the EOS band edge.  Running
            // the rates drains it.  Temperature separates the two with
            // wide margin (the hottest legitimate phase is ~1.3 T_crit);
            // mass ratio does not.  Counted as exit-code bit 8.
            constexpr double RUNAWAY_TCR_FACTOR = 2.0;   // [-] on T_crit
            const bool runaway = hi && !lo &&
                (std::max(s0.p1.T, s0.p2.T) > RUNAWAY_TCR_FACTOR * Tcr);
            if (runaway) cont = true;
            if (xp.exit_code)
                *xp.exit_code = (lo ? 1 : 0) | (hi ? 2 : 0) | (cont ? 4 : 0)
                              | (runaway ? 8 : 0);
            if (!cont) {
                // action 1: abort with the full cell context, for diagnosis.
                if (xp.coexist_action == 1) {
#if !AMREX_DEVICE_COMPILE
                    amrex::AllPrint()
                        << "\n[PS-X3] COEXISTENCE BAND EXIT (ps_coexist_action=1 -> abort)\n"
                        << "  side: " << (lo ? "below T_triple" : "")
                        << (lo && hi ? " AND " : "") << (hi ? "at/above T_crit" : "") << "\n"
                        << "  alpha1 = " << s0.p1.alpha
                        << "  T1 = " << s0.p1.T << " K  T2 = " << s0.p2.T << " K\n"
                        << "  P1 = " << s0.p1.P << " Pa  P2 = " << s0.p2.P << " Pa"
                        << "  g1-g2 = " << (s0.p1.g - s0.p2.g) << " J/kg\n"
                        << "  band = (" << Ttr << ", " << Tcr << ") K\n";
#endif
                    amrex::Abort("PS-X3: phase left the coexistence band "
                                 "(PSAMR.ps_coexist_action=1)");
                }
                PS_COUNT(++x3s.n_gate_stood);
                set_status(X3_STOOD);
                for (int n = 0; n < 6; ++n) U[n] = W0[n];
                return true;
            }
        }
    }

    auto cv_of = [&](int ph, double rho, double e) -> double {
        const double de = std::max(1.0e-4 * std::abs(e), 10.0);
        PsPhase a{}, b{};
        eos.state_from_rho_e_phase(ph, rho, e + de, a);
        eos.state_from_rho_e_phase(ph, rho, e - de, b);
        if (!a.valid || !b.valid) return 0.0;
        const double dT = a.T - b.T;
        return (dT > 0.0) ? (2.0 * de / dT) : 0.0;
    };

    constexpr double two_pi = 6.283185307179586;
    const double R_u = eos.r_gas();                 // J/(mol K)
    auto rates = [&](const V6& W, const X3SS& s,
                     double& rT, double& rM) -> bool {
        const double a1 = W[0], a2 = 1.0 - a1;
        const double m1 = W[1], m2 = W[2];
        const double cv1 = cv_of(1, m1 / a1, W[4] / m1 - ke);
        const double cv2 = cv_of(2, m2 / a2, W[5] / m2 - ke);
        if (!(cv1 > 0.0) || !(cv2 > 0.0)) return false;
        const double inv = 1.0 / (m1 * cv1) + 1.0 / (m2 * cv2);
        // theta <= 0 is instantaneous (T1 = T2 held by `constrain`), never
        // "thermal off": mass transfer with no thermal channel lets the
        // donor's energy walk out of the reachable set (evaporation draws
        // latent heat from a phase that cannot be re-heated) and is not a
        // configuration.
        rT = joint_pt ? 0.0 : (s.p1.T - s.p2.T) / (xp.theta * inv);
        const bool sends1 = (s.p1.g > s.p2.g);
        //  PSAMR.ps_mt_spin_boost (FUTURE_WORK.md §6.1, option b, draft):
        //  a floor on the SENDING phase's own factor, srt_delta*(1-prox)^2,
        //  prox = clamp(dPdrho/(R_specific T), 0, 1) of that phase -- 0
        //  (today's formula exactly) away from its spinodal, growing as
        //  (dP/drho)_T collapses toward zero there.  Default off.
        double spin_term = 0.0;
        if (xp.spin_boost) {
            const double dPdrho_s = sends1 ? s.p1.dPdrho : s.p2.dPdrho;
            const double T_s      = sends1 ? s.p1.T      : s.p2.T;
            const double Rsp = R_u / eos.molar_mass();
            const double prox = std::min(std::max(dPdrho_s / (Rsp * T_s), 0.0), 1.0);
            const double f = 1.0 - prox;
            spin_term = xp.srt_delta * f * f;
        }
        const double a_geom = sends1
                            ? (a2 + xp.srt_delta) * a1 + spin_term
                            : (a1 + xp.srt_delta) * a2 + spin_term;
        const double Sig = (32.0 / two_pi) * a_geom / xp.srt_D;
        if (!(s.p2.T > 0.0)) return false;
        rM = Sig * (m2 / a2)
           * std::sqrt(eos.molar_mass() / (two_pi * R_u * s.p2.T))
           * (s.p1.g - s.p2.g);
        return std::isfinite(rT) && std::isfinite(rM);
    };
    if (xp.dT_pre) *xp.dT_pre = std::abs(s0.p1.T - s0.p2.T);   // [PS-DT]

    // Sub-stepped backward Euler: a cold start at one large constant step
    // stalls the coupled Newton on strong-flash states, while a ladder
    // that halves on non-convergence and grows on success converges in
    // about twenty sub-steps everywhere.  The fixed point is
    // dt-independent, so sub-stepping reshapes only the transient.
    V6   Wc = W0;
    X3SS scur = s0;
    const double E_scale = std::abs(W0[4]) + std::abs(W0[5]) + 1.0;
    const double tol_q   = 1.0e-12 * E_scale;
    const double tol_m   = 1.0e-13 * rho_mix;

    // One implicit solve over dtl from the projected base (Wc, scur);
    // advances them on success.  rc 0 = advanced; 1 = Newton did not
    // converge (caller halves dtl); 2 = structurally dead entry.
    auto be_once = [&](double dtl) -> int {
        const V6   Wb = Wc;
        const X3SS sb = scur;
        double rT0 = 0.0, rM0 = 0.0;
        if (!rates(Wb, sb, rT0, rM0)) return 2;
        if (std::abs(dtl * rT0) < tol_q && std::abs(dtl * rM0) < tol_m)
            return 0;                 //  at the triple equilibrium already
        // Carrier frozen per sub-step, sign fixed by the base driving
        // force (the rate vanishes at g1 = g2).
        const double sm  = (sb.p1.g - sb.p2.g > 0.0) ? 1.0 : -1.0;
        const double h_c = (xp.h_w < 0.0) ? ((sm > 0.0) ? sb.p1.h : sb.p2.h)
                                          : (1.0 - xp.h_w) * sb.p1.h
                                            + xp.h_w * sb.p2.h;
        const double H_c = h_c + ke;
        const double rho1_b = Wb[1] / Wb[0];   // (E.1) donor density
        // The Newton box: dm bracketed by 0.9 donor / 2x receiver in the
        // base-rate direction; q boxed loosely (admissibility is the bound).
        const double dm_hi = (rM0 > 0.0) ? std::min(0.9 * Wb[1], 2.0 * Wb[2])
                                         : 0.0;
        const double dm_lo = (rM0 < 0.0) ? -std::min(0.9 * Wb[2], 2.0 * Wb[1])
                                         : 0.0;
        const double q_box = 0.5 * E_scale;
        auto clampx = [&](double& q, double& dm) {
            if (q  >  q_box) q  =  q_box;
            if (q  < -q_box) q  = -q_box;
            if (dm >  dm_hi) dm =  dm_hi;
            if (dm <  dm_lo) dm =  dm_lo;
        };
        auto path = [&](double q, double dm, V6& W, X3SS& s) -> bool {
            PS_COUNT(++x3s.n_path);
            if (xp.path_out) ++*xp.path_out;
            W = Wb;
            const double m1p = Wb[1] - dm, m2p = Wb[2] + dm;
            if (!(m1p > 0.0) || !(m2p > 0.0)) return false;
            const double a1p = Wb[0] - dm / rho1_b;
            if (!(a1p > 0.0) || !(a1p < 1.0)) return false;
            W[0] = a1p; W[1] = m1p; W[2] = m2p;
            W[4] = Wb[4] - dm * H_c - q;
            W[5] = Wb[5] + dm * H_c + q;
            if (!std::isfinite(W[4]) || !std::isfinite(W[5])) return false;
            if (!constrain(W, nullptr)) {                          // constraint
                PS_COUNT(++x3s.n_proj_path); return false; }
            s = recon(W);
            return s.ok;
        };
        // Damped 2x2 Newton with numerical Jacobian; inadmissible trials
        // backtrack toward the last admissible iterate.
        // Predictor: the backward-Euler solution of the linearised thermal
        // channel.  d(T1 - T2)/dq = -inv, so rT(q) = rT0 - q/theta and
        // q = dtl rT0 / (1 + dtl/theta); the explicit value dtl rT0
        // overshoots by the stiffness ratio dtl/theta.  The mass channel is
        // not stiff (J22 ~ 1), so its explicit predictor stands.
        double q  = joint_pt ? 0.0 : dtl * rT0 / (1.0 + dtl / xp.theta);
        double dm = dtl * rM0;
        clampx(q, dm);
        V6 Wl; X3SS sl;
        {   // Make the starting iterate admissible (halve toward 0).
            int h = 0;
            while (!path(q, dm, Wl, sl) && h++ < 12) { q *= 0.5; dm *= 0.5; }
            if (h > 12) return 1;
        }
        double rTc = 0.0, rMc = 0.0;
        if (!rates(Wl, sl, rTc, rMc)) return 1;
        for (int it = 0; it < xp.max_newton; ++it) {
            PS_COUNT(++x3s.n_nit);
            if (xp.it_out) ++*xp.it_out;
            const double R1 = q  - dtl * rTc;
            const double R2 = dm - dtl * rMc;
            if (std::abs(R1) <= tol_q && std::abs(R2) <= tol_m) {
                Wc = Wl; scur = sl; return 0;
            }
            const double hq = std::max(1.0e-6 * std::abs(q),
                                       1.0e-9 * E_scale);
            const double hm = std::max(1.0e-6 * std::abs(dm),
                                       1.0e-12 * rho_mix);
            V6 Wp; X3SS sp;
            double J11 = 1.0, J12 = 0.0, J21 = 0.0, J22 = 1.0;
            double rTp, rMp;
            if (path(q + hq, dm, Wp, sp) && rates(Wp, sp, rTp, rMp)) {
                J11 = 1.0 - dtl * (rTp - rTc) / hq;
                J21 =     - dtl * (rMp - rMc) / hq;
            }
            if (path(q, dm + hm, Wp, sp) && rates(Wp, sp, rTp, rMp)) {
                J12 =     - dtl * (rTp - rTc) / hm;
                J22 = 1.0 - dtl * (rMp - rMc) / hm;
            }
            const double det = J11 * J22 - J12 * J21;
            double dq, ddm;
            if (std::isfinite(det) && std::abs(det) > 1.0e-14) {
                dq  = -( J22 * R1 - J12 * R2) / det;
                ddm = -(-J21 * R1 + J11 * R2) / det;
            } else {          // identity-preconditioned fallback
                dq = -R1; ddm = -R2;
            }
            double qn = q + dq, dmn = dm + ddm;
            clampx(qn, dmn);
            // Line search: a trial must be admissible and must not increase
            // the scaled residual norm; otherwise it is halved toward the
            // current iterate.  Without the second condition the undamped
            // step on this residual settles into a two-cycle straddling the
            // root (the local slope in q is about half the secant slope
            // across it) and runs to the iteration cap.
            V6 Wn; X3SS sn;
            double rTn = 0.0, rMn = 0.0;
            const double Nc = std::abs(R1) / E_scale + std::abs(R2) / rho_mix;
            int h = 0;
            for (;;) {
                if (path(qn, dmn, Wn, sn) && rates(Wn, sn, rTn, rMn)) {
                    const double Nn = std::abs(qn  - dtl * rTn) / E_scale
                                    + std::abs(dmn - dtl * rMn) / rho_mix;
                    if (Nn < Nc) break;
                }
                if (h++ >= 10) break;
                qn  = 0.5 * (qn  + q);
                dmn = 0.5 * (dmn + dm);
            }
            if (h > 10) return 1;
            const bool tiny = (std::abs(qn - q) <= tol_q &&
                               std::abs(dmn - dm) <= tol_m);
            q = qn; dm = dmn; Wl = Wn; sl = sn; rTc = rTn; rMc = rMn;
            if (tiny) {
                // A tiny increment (iterate pinned at the box or collapsed
                // by the backtrack) is committed even when the residual is
                // unmet: committing moves the base state and the next
                // sub-step's fresh Jacobian restarts progress toward the
                // dt-independent fixed point, whereas refusing (halving
                // dtl) stalls short of thermal equality.  Such commits are
                // counted (n_tiny_nonconv) so reliance on them is visible.
                {
                    double rTt = 0.0, rMt = 0.0;
                    if (rates(Wl, sl, rTt, rMt)) {
                        const double R1t = q  - dtl * rTt;
                        const double R2t = dm - dtl * rMt;
                        const double S1 = std::abs(q)  + std::abs(dtl * rTt) + tol_q;
                        const double S2 = std::abs(dm) + std::abs(dtl * rMt) + tol_m;
                        if (std::abs(R1t) > 1.0e-2 * S1 ||
                            std::abs(R2t) > 1.0e-2 * S2)
                            PS_COUNT(++x3s.n_tiny_nonconv);
                    }
                }
                Wc = Wl; scur = sl; return 0;
            }
        }
        return 1;
    };

    double t_done = 0.0, dt_try = dt;
    int  nsub = 0;
    bool ok   = true;
    set_status(X3_OK);
    bool stood_on_path = false;
    while (t_done < dt * (1.0 - 1.0e-12)) {
        if (++nsub > 64) { ok = false; PS_COUNT(++x3s.n_subcap); set_status(X3_SUBCAP); break; }
        //  The coexistence gate along the path (B12 decision, 2026-10-27;
        //  the same rule as the entry gate, on the current projected base):
        //  a phase that leaves the band during the step ends the step there.
        if (xp.dome_gate && nsub > 1) {
            const double Ttr = eos.t_triple(), Tcr = eos.t_crit();
            const bool lo = (scur.p1.T <= Ttr) || (scur.p2.T <= Ttr);
            const bool hi = (scur.p1.T >= Tcr) || (scur.p2.T >= Tcr);
            if (lo || hi) {
                const bool runaway = hi && !lo && (std::max(scur.p1.T, scur.p2.T) > 2.0 * Tcr);
                if (!runaway) {
                    if (xp.exit_code) *xp.exit_code |= (lo ? 1 : 0) | (hi ? 2 : 0) | 16;
                    stood_on_path = true;
                    break;
                }
            }
        }
        PS_COUNT(++x3s.n_sub);
        if (xp.sub_out) ++*xp.sub_out;
        const int rc = be_once(dt_try);
        if (rc == 1) PS_COUNT(++x3s.n_newton);
        else if (rc == 2) PS_COUNT(++x3s.n_dead);
        if (rc == 0) {
            t_done += dt_try;
            const double rem = dt - t_done;
            if (!(rem > 0.0)) break;
            dt_try = std::min(2.0 * dt_try, rem);
        } else if (rc == 2) {
            ok = false; set_status(X3_DEAD); break;
        } else {
            dt_try *= 0.5;
            if (dt_try < 1.0e-10 * dt) { ok = false; set_status(X3_NEWTON); break; }
        }
    }
    // Write back the last admissible projected state (conservative and
    // on-manifold even on a bail-out).
    for (int n = 0; n < 6; ++n) U[n] = Wc[n];
    if (xp.dT_post) *xp.dT_post = std::abs(scur.p1.T - scur.p2.T);  // [PS-DT]
    if (stood_on_path) { PS_COUNT(++x3s.n_gate_stood); set_status(X3_STOOD); return true; }
    if (ok) PS_COUNT(++x3s.n_ok);
    return ok;
}

} // namespace hem

#endif // HEM_RELAX_X3_H
