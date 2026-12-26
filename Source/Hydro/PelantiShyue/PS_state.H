#ifndef PS_STATE_H
#define PS_STATE_H
// =====================================================================
//  PS_state.H  —  the per-cell phase state of the Pelanti-Shyue model
//                 from one conserved NVAR array.
//
//  ps_cell_state is the single constructor of (alpha_k, m_k, rho_k, e_k,
//  P_k, regime, host, P_mix) that the flux path uses; every consumer that
//  needs this state builds it here and reads the fields it needs.  The
//  construction is the checked one of docs/MODEL_AND_ALGORITHM.md §4.6:
//  every conserved read goes through ps_finite_or, alpha is clamped to
//  its definitional box [0, 1], the partial masses to [0, inf), the
//  mixture density is floored at RHO_MIX_MIN, and (rho_k, e_k) come from
//  ps_phase_quot with an `exists` flag; a phase with no state carries
//  the mixture (rho, e_mix) as placeholders.  Per-phase pressures are
//  branch-locked (phase 1 = EOS::REY2P_liquid, phase 2 = EOS::REY2P_vapor)
//  under the presence dispatch: the host phase (larger alpha) is queried
//  unconditionally and floored (G3, PS_guards.H); the minority phase is
//  queried only if it exists and is Independent after checked promotion
//  (PS_promote.H), and its pressure is substituted by the host's when it
//  fails the floor; otherwise it takes the host's pressure by definition.
//  P_mix = alpha_1 P_1 + alpha_2 P_2 unconditionally.  The outcome flags
//  (queried_k, host_floored, p_k_substituted) let a consumer add the
//  sound speed of exactly the phases that were queried, and count the
//  G3 outcomes, without re-running any test.
//
//  Device-safe: no statics, no ParmParse; the EOS calls carry the
//  portability of the backend.  Dials: none read here directly;
//  PSAMR.ps_host_eos_safe (0) arrives already resolved in pr.host_eos_safe
//  (PS_presence.H) and gates the host-phase query below, which then also
//  carries the host's sound speed (host_c) out of the same solve, so a
//  consumer needing it (face_from_state, PS_hllc.H) never re-queries the
//  host branch at this (rho,e) on its own.
// =====================================================================
#ifdef USE_PS_HYDRO

#include <AMReX_REAL.H>
#include <AMReX_Algorithm.H>
#include <AMReX_GpuQualifiers.H>
#include <cmath>

#include "IndexDefines.H"
#include "EOS.H"
#include "PS_guards.H"
#include "PS_presence.H"
#include "PS_promote.H"
#include "PS_constants.H"
#include "PS_util.H"

struct PsCellState {
    amrex::Real rho;              // floored mixture density (URHO)
    amrex::Real inv_r;            // 1 / rho
    amrex::Real ux, uy, uz;       // mixture velocity
    amrex::Real ke;               // ½|u|²
    amrex::Real rhoe;             // finite-guarded UEINT
    amrex::Real e_mix;            // UEINT / rho
    amrex::Real alpha1, alpha2;   // clamped volume fractions
    amrex::Real m1, m2;           // non-negative partial masses
    PsRegime    rg1, rg2;         // ps_regime of each phase
    bool        exists1, exists2; // ps_phase_quot exists flags
    amrex::Real rho1, rho2;       // per-phase densities (mixture placeholder if !exists)
    amrex::Real e1, e2;           // per-phase specific internal energies (e_mix if !exists)
    bool        host_is_1;        // alpha1 >= alpha2
    bool        queried1, queried2;   // this phase's branch EOS was queried
    amrex::Real P1, P2;           // branch-locked per-phase pressures after G3
    bool        host_floored;     // the host's P was below P_FLOOR_PA and floored
    bool        host_no_root;     // PSAMR.ps_host_eos_safe: the host phase had no
                                   // EOS root at all (host_floored is also set)
    amrex::Real host_c;           // the host phase's sound speed from the same solve
                                   // that set P1/P2 (REY2PCs_* at the default; the
                                   // try under PSAMR.ps_host_eos_safe), so a
                                   // consumer (face_from_state, PS_hllc.H) never
                                   // re-queries the host branch at this (rho,e) --
                                   // a second, independent solve of the same no-root
                                   // state is exactly what aborted (follow-up 28).
                                   // C_MIN on host_no_root.
    amrex::Real minority_c;       // the minority phase's sound speed from the solve
                                   // that set its P (REY2PCs_* at the default).
                                   // Under PSAMR.ps_host_eos_safe: from the same try ps_regime_reach
                                   // (PS_promote.H) already used to confirm it
                                   // Independent, so a consumer never re-queries it
                                   // either -- the reachability probe and the
                                   // production REY2Cs_* entry are different
                                   // solvers and can disagree even when the probe
                                   // passed (follow-up 28).  Valid iff queried_k is
                                   // true for the minority phase; unset otherwise.
    bool        minority_no_root; // PSAMR.ps_host_eos_safe: the minority phase passed
                                   // the checked promotion but its try then had no
                                   // root (P and c took the host's / C_MIN)
    bool        p1_substituted, p2_substituted;   // minority P replaced by the host's
    amrex::Real P_mix;            // alpha1 P1 + alpha2 P2
};

//  Contract: U is one cell's NVAR conserved array, pr the presence
//  parameters.  Returns the checked phase state described in the header;
//  every guard it applies is one of PS_guards.H's counted ones (ps_regime,
//  ps_regime_reach and sanitize_phase_pressure count on host builds).
//  The EOS is queried once for the host phase and at most once for the
//  minority phase; no single-fluid mixture query is made.
//  ps_cell_prims: the part of the state before any EOS call (the
//  mixture primitives, the clamped alpha, the checked phase quotients
//  with the mixture placeholders), shared with the reconstruction's
//  primitive set (PS_recon.H).  Fills those fields of s and no other.
AMREX_GPU_HOST_DEVICE
AMREX_FORCE_INLINE
void
ps_cell_prims(const amrex::Real U[NVAR], const PsPres& pr, PsCellState& s) noexcept
{
    using amrex::Real;

    // Mixture primitives.
    s.rho    = amrex::max(ps_finite_or(U[URHO], Real(ps_const::RHO_MIX_MIN)), Real(ps_const::RHO_MIX_MIN));
    s.inv_r  = Real(1.0) / s.rho;
    s.ux     = ps_finite_or(U[UMX], Real(0.0)) * s.inv_r;
#if (AMREX_SPACEDIM >= 2)
    s.uy     = ps_finite_or(U[UMY], Real(0.0)) * s.inv_r;
#else
    s.uy     = Real(0.0);
#endif
#if (AMREX_SPACEDIM == 3)
    s.uz     = ps_finite_or(U[UMZ], Real(0.0)) * s.inv_r;
#else
    s.uz     = Real(0.0);
#endif
    s.rhoe   = ps_finite_or(U[UEINT], Real(0.0));
    s.e_mix  = s.rhoe * s.inv_r;

    // Per-phase primitives.
    Real alpha_1 = ps_finite_or(U[UALPHA1], Real(1.0));
    if (alpha_1 < Real(0.0)) alpha_1 = Real(0.0);
    if (alpha_1 > Real(1.0)) alpha_1 = Real(1.0);
    s.alpha1 = alpha_1;
    s.alpha2 = Real(1.0) - alpha_1;

    s.m1 = amrex::max(ps_finite_or(U[UM1RHO1], Real(0.0)), Real(0.0));
    s.m2 = amrex::max(ps_finite_or(U[UM2RHO2], Real(0.0)), Real(0.0));
    // Phase state is a checked construction (ps_regime + ps_phase_quot),
    // never a repaired quotient.
    s.rg1 = ps_regime(s.alpha1, s.m1, pr);
    s.rg2 = ps_regime(s.alpha2, s.m2, pr);
    s.ke  = ps_kinetic_energy(s.ux, s.uy, s.uz);
    const PsPhaseQuot q1 = ps_phase_quot(s.alpha1, s.m1,
                                         ps_finite_or(U[UE1], Real(0.0)), s.ke, pr);
    const PsPhaseQuot q2 = ps_phase_quot(s.alpha2, s.m2,
                                         ps_finite_or(U[UE2], Real(0.0)), s.ke, pr);
    s.exists1 = q1.exists;
    s.exists2 = q2.exists;
    // A phase with no state takes the mixture values by definition; its
    // alpha weight in the mixture pressure below is zero.
    s.rho1 = q1.exists ? q1.rho : s.rho;
    s.rho2 = q2.exists ? q2.rho : s.rho;
    s.e1   = q1.exists ? q1.e   : s.e_mix;
    s.e2   = q2.exists ? q2.e   : s.e_mix;
}

//  ps_cell_eos: the part of ps_cell_state that queries the EOS, on a state
//  whose ps_cell_prims fields are set: the host and minority phase
//  pressures and sound speeds, the flags, and P_mix.
AMREX_GPU_HOST_DEVICE
AMREX_FORCE_INLINE
void
ps_cell_eos(PsCellState& s, const PsPres& pr) noexcept
{
    using amrex::Real;
    Real Y[NUM_SPECIES];
    ps_pure_species(Y);

    // Branch-locked per-phase pressures (phase 1 liquid, phase 2 vapour/SC);
    // no single-fluid mixture query, which can have no root in a two-phase
    // cell.  Host dispatch: the host phase (larger alpha) always has a state
    // and defines the cell; a phase whose own pressure is unavailable (no
    // state, not Independent, or a non-physical branch result) takes the
    // host's, which is the same substitution sanitize_phase_pressure makes.
    s.host_is_1 = (s.alpha1 >= s.alpha2);
    s.p1_substituted = false;
    s.p2_substituted = false;
    s.host_no_root = false;
    s.minority_no_root = false;
    if (s.host_is_1) {
        s.queried1 = true;
        if (pr.host_eos_safe) {
            // PSAMR.ps_host_eos_safe: the same non-aborting query the
            // minority-phase reachability gate already uses (PS_promote.H),
            // now also covering the host, which has no gate of its own.  A
            // no-root state is floored exactly as an in-range-but-below-
            // floor one already is (host_floored), never aborted.  The P,T,S
            // try's sibling that also returns c (REY2PTSc_phase_try) is used
            // rather than a bare P try, so a consumer needing the host's
            // sound speed (face_from_state, PS_hllc.H) reads it from this
            // same solve instead of re-querying the host branch at this
            // (rho,e) independently -- a second, different-solver query of
            // an already-confirmed state is exactly what still aborted the
            // first time this was tried (follow-up 28).
            Real Th, Sh;
            s.host_no_root = !EOS::REY2PTSc_phase_try(s.rho1, s.e1, Y, hem::Phase3::Liquid, s.P1, Th, Sh, s.host_c);
            if (s.host_no_root) s.host_c = ps_const::C_MIN;
        } else {
            EOS::REY2PCs_liquid(s.rho1, s.e1, Y, s.P1, s.host_c);   // P and c from one solve
        }
        // phase_pressure_ok ignores its second argument; 0 asks only
        // "is this above P_FLOOR_PA?" without restating the constant.
        s.host_floored = s.host_no_root || !ps_guard::phase_pressure_ok(s.P1, Real(0.0));
        s.P1 = s.host_no_root ? Real(ps_guard::P_FLOOR_PA)
                               : ps_guard::sanitize_stock_pressure(s.P1);   // host: floor only
        // The minority phase's P and c come out of the reachability test's
        // own solve (ps_regime_reach_pc, item A2): the same values a second
        // solve of this (rho,e) gave before, at both settings of
        // PSAMR.ps_host_eos_safe, so it cannot fail where the test passed.
        s.queried2 = s.exists2
                  && ps_regime_reach_pc(s.rg2, s.rho2, s.e2, /*liquid=*/false, pr,
                                        s.P2, s.minority_c) == PsRegime::Independent;
        if (s.queried2) {
            s.p2_substituted = ps_guard::sanitize_phase_pressure(s.P2, s.P1);
        } else { s.P2 = s.P1; }
    } else {
        s.queried2 = true;
        if (pr.host_eos_safe) {
            Real Th, Sh;
            s.host_no_root = !EOS::REY2PTSc_phase_try(s.rho2, s.e2, Y, hem::Phase3::Vapor, s.P2, Th, Sh, s.host_c);
            if (s.host_no_root) s.host_c = ps_const::C_MIN;
        } else {
            EOS::REY2PCs_vapor(s.rho2, s.e2, Y, s.P2, s.host_c);   // P and c from one solve
        }
        s.host_floored = s.host_no_root || !ps_guard::phase_pressure_ok(s.P2, Real(0.0));
        s.P2 = s.host_no_root ? Real(ps_guard::P_FLOOR_PA)
                               : ps_guard::sanitize_stock_pressure(s.P2);
        s.queried1 = s.exists1
                  && ps_regime_reach_pc(s.rg1, s.rho1, s.e1, /*liquid=*/true, pr,
                                        s.P1, s.minority_c) == PsRegime::Independent;
        if (s.queried1) {
            s.p1_substituted = ps_guard::sanitize_phase_pressure(s.P1, s.P2);
        } else { s.P1 = s.P2; }
    }
    s.P_mix = s.alpha1 * s.P1 + s.alpha2 * s.P2;
}

AMREX_GPU_HOST_DEVICE
AMREX_FORCE_INLINE
PsCellState
ps_cell_state(const amrex::Real U[NVAR], const PsPres& pr) noexcept
{
    PsCellState s;
    ps_cell_prims(U, pr, s);
    ps_cell_eos(s, pr);
    return s;
}

//  The stored EOS part of a cell state (GPU review item B1, 23 Dec 2026):
//  what ps_cell_eos computes, kept per cell so the order-2 faces rebuild a
//  side's state from its cell average (ps_cell_prims, no EOS query) plus
//  these, instead of solving the same cell once per face.  The rebuilt
//  state is the one ps_cell_state returns: host_is_1 and P_mix are the
//  same expressions of the same values.
namespace PsEosStore {
    enum { P1 = 0, P2, HOST_C, MINORITY_C, FLAGS, NCOMP };
}

AMREX_GPU_HOST_DEVICE
AMREX_FORCE_INLINE
void
ps_cell_eos_store(const PsCellState& s, amrex::Array4<amrex::Real> const& a,
                  int i, int j, int k) noexcept
{
    using amrex::Real;
    a(i,j,k, PsEosStore::P1)         = s.P1;
    a(i,j,k, PsEosStore::P2)         = s.P2;
    a(i,j,k, PsEosStore::HOST_C)     = s.host_c;
    a(i,j,k, PsEosStore::MINORITY_C) = (s.host_is_1 ? s.queried2 : s.queried1) ? s.minority_c : Real(0.0);
    const int f = (s.queried1 ? 1 : 0) | (s.queried2 ? 2 : 0) | (s.host_floored ? 4 : 0)
                | (s.host_no_root ? 8 : 0) | (s.minority_no_root ? 16 : 0)
                | (s.p1_substituted ? 32 : 0) | (s.p2_substituted ? 64 : 0)
                | (s.host_is_1 ? 128 : 0);   // read only by ps_edge_state (ps_wp_edge_eos)
    a(i,j,k, PsEosStore::FLAGS) = Real(f);
}

AMREX_GPU_HOST_DEVICE
AMREX_FORCE_INLINE
PsCellState
ps_cell_state_stored(const amrex::Real U[NVAR], const PsPres& pr,
                     amrex::Array4<const amrex::Real> const& a,
                     int i, int j, int k) noexcept
{
    PsCellState s;
    ps_cell_prims(U, pr, s);
    s.host_is_1  = (s.alpha1 >= s.alpha2);
    s.P1         = a(i,j,k, PsEosStore::P1);
    s.P2         = a(i,j,k, PsEosStore::P2);
    s.host_c     = a(i,j,k, PsEosStore::HOST_C);
    s.minority_c = a(i,j,k, PsEosStore::MINORITY_C);
    const int f  = int(a(i,j,k, PsEosStore::FLAGS));
    s.queried1         = (f & 1)  != 0;
    s.queried2         = (f & 2)  != 0;
    s.host_floored     = (f & 4)  != 0;
    s.host_no_root     = (f & 8)  != 0;
    s.minority_no_root = (f & 16) != 0;
    s.p1_substituted   = (f & 32) != 0;
    s.p2_substituted   = (f & 64) != 0;
    s.P_mix = s.alpha1 * s.P1 + s.alpha2 * s.P2;
    return s;
}

//  ps_edge_state (PSAMR.ps_wp_edge_eos=1, order 4): the side state of a
//  face from a reconstructed edge with no EOS query.  The primitives are
//  the edge's own (ps_cell_prims of its conserved array, as ps_cell_state
//  makes them); the phase pressures P1e, P2e are the edge values the
//  reconstruction made of the cells' stored pressures; the sound speeds and
//  the query flags are those of the cell the edge belongs to (its store,
//  a).  The host is decided again from the edge's own alpha, as
//  ps_cell_state decides it, and the cell's c_k are handed to it by phase,
//  so ps_cell_speeds returns the cell's c1, c2.  A phase the cell did not
//  query takes the other's pressure, as ps_cell_eos substitutes it.
AMREX_GPU_HOST_DEVICE
AMREX_FORCE_INLINE
PsCellState
ps_edge_state(const amrex::Real U[NVAR], const PsPres& pr,
              amrex::Array4<const amrex::Real> const& a,
              int i, int j, int k,
              amrex::Real P1e, amrex::Real P2e) noexcept
{
    using amrex::Real;
    PsCellState s;
    ps_cell_prims(U, pr, s);
    s.host_is_1  = (s.alpha1 >= s.alpha2);
    const int f  = int(a(i,j,k, PsEosStore::FLAGS));
    s.queried1         = (f & 1)  != 0;
    s.queried2         = (f & 2)  != 0;
    s.host_floored     = (f & 4)  != 0;
    s.host_no_root     = (f & 8)  != 0;
    s.minority_no_root = (f & 16) != 0;
    s.p1_substituted   = (f & 32) != 0;
    s.p2_substituted   = (f & 64) != 0;
    const bool cell_h1 = (f & 128) != 0;
    const Real hc = a(i,j,k, PsEosStore::HOST_C);
    const Real mc = a(i,j,k, PsEosStore::MINORITY_C);
    const Real c1 = cell_h1 ? hc : (s.queried1 ? mc : hc);
    const Real c2 = cell_h1 ? (s.queried2 ? mc : hc) : hc;
    s.host_c     = s.host_is_1 ? c1 : c2;
    s.minority_c = s.host_is_1 ? c2 : c1;
    s.P1 = P1e;
    s.P2 = P2e;
    if (!s.queried2)      { s.P2 = s.P1; }
    else if (!s.queried1) { s.P1 = s.P2; }
    s.P_mix = s.alpha1 * s.P1 + s.alpha2 * s.P2;
    return s;
}

//  ps_cell_speeds: the per-phase sound speeds of a cell state, on the
//  phases ps_cell_state queried, by the same dispatch (follow-up 32: the
//  one copy of what face_from_state and ps_phase_speeds_from_state each
//  wrote out).  A phase the core did not query takes the host's c, as it
//  takes the host's P.  The c of each queried phase is the one ps_cell_state
//  stored from the solve that set its P (host_c, minority_c): REY2PCs_* at
//  the default, the tries under PSAMR.ps_host_eos_safe.  Until the GPU
//  review's item A1 (23 Dec 2026) the default re-solved the same (rho_k,
//  e_k) through REY2Cs_* here, the same value from a second solve.  Both
//  c_k are floored to C_MIN on a non-finite or non-positive return.
AMREX_GPU_HOST_DEVICE
AMREX_FORCE_INLINE
void
ps_cell_speeds(const PsCellState& s, const PsPres& pr,
               amrex::Real& c1, amrex::Real& c2) noexcept
{
    using amrex::Real;
    amrex::ignore_unused(pr);
    // Each queried phase's c was stored by ps_cell_state from the solve
    // that set its P (REY2PCs_* at the default, the tries under
    // PSAMR.ps_host_eos_safe), so no phase is solved a second time here.
    if (s.host_is_1) {
        c1 = s.host_c;
        c2 = s.queried2 ? s.minority_c : c1;
    } else {
        c2 = s.host_c;
        c1 = s.queried1 ? s.minority_c : c2;
    }
    if (!std::isfinite(c1) || c1 <= Real(0.0)) c1 = ps_const::C_MIN;
    if (!std::isfinite(c2) || c2 <= Real(0.0)) c2 = ps_const::C_MIN;
}

//  ps_cell_cmix_safe: the frozen mixture sound speed of a cell through the
//  non-aborting tries only (ps_cell_state with host_eos_safe forced on),
//  for the time step under PSAMR.ps_dt_safe_eos and the dt-collapse
//  locator.  Returns false when the host, or a minority phase that passed
//  the checked promotion, has no root; then rho_nr, e_nr and liquid_nr name
//  that phase's state (the host first) and cmix is not set.  The c_k are
//  the tries' own, unfloored.  Follow-up 32: the one copy of the dispatch
//  ps_safe_frozen_cmix_from_state and PSAMR_locate_dt_cell each wrote out.
AMREX_GPU_HOST_DEVICE
AMREX_FORCE_INLINE
bool
ps_cell_cmix_safe(const amrex::Real U[NVAR], const PsPres& pr, PsCellState& s,
                  amrex::Real& cmix, amrex::Real& rho_nr, amrex::Real& e_nr,
                  bool& liquid_nr) noexcept
{
    using amrex::Real;
    PsPres prs = pr;
    prs.host_eos_safe = true;
    s = ps_cell_state(U, prs);
    if (s.host_no_root || s.minority_no_root) {
        const bool host_side = s.host_no_root;
        const bool one = host_side ? s.host_is_1 : !s.host_is_1;   // the failing phase is slot 1
        rho_nr = one ? s.rho1 : s.rho2;
        e_nr   = one ? s.e1   : s.e2;
        liquid_nr = one;
        return false;
    }
    const bool qm = s.host_is_1 ? s.queried2 : s.queried1;
    const Real c_h = s.host_c;
    const Real c_m = qm ? s.minority_c : c_h;   // minority default: mirrors the host's c
    const Real c1 = s.host_is_1 ? c_h : c_m;
    const Real c2 = s.host_is_1 ? c_m : c_h;
    const Real Y1 = s.m1 / s.rho;
    const Real Y2 = Real(1.0) - Y1;
    const Real c2mix = ps_cmix2(Y1, Y2, c1, c2);
    cmix = (c2mix > Real(0.0)) ? std::sqrt(c2mix) : amrex::max(c1, c2);
    return true;
}

#endif  // USE_PS_HYDRO
#endif  // PS_STATE_H
