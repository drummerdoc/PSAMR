#ifndef PS_GUARDS_H
#define PS_GUARDS_H
// =====================================================================
//  PS_guards.H  --  single-source guards and guard counters for the
//  Pelanti-Shyue module.
//
//  Principle (docs/MODEL_AND_ALGORITHM.md §8.2): Category A constants
//  (triple point, critical point, covolume, validity box) come from the
//  EOS backend's domain metadata and are never tuned; Category B guards
//  (against the structural singularities rho_k = m_k/alpha_k,
//  e_k = E_k/m_k, branch-locked calls outside their domain) are fluid-
//  independent and defined exactly ONCE here, called from every site.
//  Every early return and every substitution is counted: a guard that is
//  never reached and a guard that is reached but never trips look
//  identical from outside and need different fixes, so `seen` is counted
//  alongside `reject`.  No upper caps: a discrete accept/reject predicate
//  on near-pole trace states flips cell-to-cell and step-to-step, which
//  injects grid-scale pressure noise (the "pepper" mechanism); only
//  lower bounds survive, and the pole-adjacent state itself is prevented
//  by the presence representation (ch. 4).
//
//  Device-clean: no ParmParse, no statics in the guard functions; the
//  count_*() wrappers increment the PsCounters store (PS_counters.H) on
//  host builds and compile to no-ops under AMREX_USE_GPU.
//  Reported on the [PS-GUARD] line at the ps_diag_mass cadence.
//  Inventory and justification per guard: docs/MODEL_AND_ALGORITHM.md §8.3.
// =====================================================================
#ifdef USE_PS_HYDRO

#include <AMReX_REAL.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_Extension.H>
#include <cmath>

#include "PS_counters.H"

namespace ps_guard {

// ---------------------------------------------------------------------
//  Phase-pressure guard counters, split by bound: `seen` per call,
//  `reject_low` per substitution (there is no upper cap).
// ---------------------------------------------------------------------
#if !defined(AMREX_USE_GPU)
inline void  count_seen()        { ++ps_counters().guard_seen; }
inline void  count_reject_low()  { ++ps_counters().guard_reject_low; }
#else
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void count_seen()        noexcept {}
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void count_reject_low()  noexcept {}
#endif

// ---------------------------------------------------------------------
//  G3: per-phase pressure floor.  P_FLOOR_PA [Pa] = 1: real-fluid cubics
//  return negative P for deeply compressed or dome-adjacent states, and
//  the wave-speed estimate takes sqrt(gamma P / rho), which NaNs on P < 0.
//  Lower bound only; the upper (ratio) cap is rejected, see the header.
// ---------------------------------------------------------------------
constexpr amrex::Real P_FLOOR_PA  = amrex::Real(1.0);

// ---------------------------------------------------------------------
//  Is this per-phase pressure usable?  A positive test, so NaN propagates
//  to "not ok" without a separate isfinite() call.  The reference argument
//  is unused: the decision depends on P alone.
// ---------------------------------------------------------------------
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
bool phase_pressure_ok(amrex::Real P, amrex::Real /*P_stock*/) noexcept
{
    return (P >= P_FLOOR_PA);
}

// ---------------------------------------------------------------------
//  Sanitize one per-phase pressure in place against the reference
//  pressure P_stock (the host phase's pressure at every caller).  Returns
//  true if it was out of range and has been replaced.  Recovery is
//  substitution by the reference rather than clamping to the floor, which
//  would manufacture a large pressure gradient at the recovered cell.
// ---------------------------------------------------------------------
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
bool sanitize_phase_pressure(amrex::Real& P, amrex::Real P_stock) noexcept
{
    count_seen();
    if (phase_pressure_ok(P, P_stock)) return false;
    count_reject_low();
    P = P_stock;
    return true;
}

// ---------------------------------------------------------------------
//  Floor the reference pressure itself before it is used as the
//  substitution target.
// ---------------------------------------------------------------------
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real sanitize_stock_pressure(amrex::Real P_stock) noexcept
{
    return (P_stock >= P_FLOOR_PA) ? P_stock : P_FLOOR_PA;
}

// ---------------------------------------------------------------------
//  G1: per-phase density, lower bound only.  The bound is the backend's
//  declared EOS::rho_min() (Category A metadata), so nothing here is tuned
//  or CO2-specific; rho_max() stays metadata for the validator's V6 check.
//  An upper clamp at rho_max before an EOS call would replace an
//  off-domain evaluation, whose garbage the pressure test discards, with
//  an on-domain evaluation whose garbage passes as trustworthy, and the
//  clamped/unclamped decision flips cell-to-cell (the pepper mechanism).
//  The clamp acts at evaluation time: the stored (alpha_k, m_k) pair is
//  left alone.
// ---------------------------------------------------------------------
#if !defined(AMREX_USE_GPU)
//  clean_state repairs: a negative or non-finite partial mass is set to
//  zero, which makes that phase Absent (a representable state) rather than
//  a fictitious sliver; a non-finite alpha is not repaired, it aborts.
//  mass_neg_kg bounds as well as counts: the summed mass created by zeroing.
inline void  count_mass_neg()       { ++ps_counters().mass_neg; }
inline void  add_mass_neg(double dm) { ps_counters().mass_neg_kg += dm; }
inline void  count_mass_nonfinite() { ++ps_counters().mass_nonfinite; }
inline void  count_rho_lo()   { ++ps_counters().rho_clamp_lo; }
#else
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void count_rho_lo() noexcept {}
#endif

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real clamp_phase_density(amrex::Real rho,
                               amrex::Real rho_min, amrex::Real rho_max) noexcept
{
    amrex::ignore_unused(rho_max);
    if (!(rho >= rho_min)) { count_rho_lo(); return rho_min; }  // also catches NaN
    return rho;
}

// ---------------------------------------------------------------------
//  Silent-limiter counters:
//    flux_sanit   : a non-finite flux component was zeroed in the flux
//                   sanitiser.  Every input is already finite-guarded, so
//                   a hit means the arithmetic itself produced inf*0 or
//                   the like, a class the input guards cannot see.
//    lim_slot_denorm, lim_wave_drop, lim_face_drop (PS_umeth.cpp, the
//                   second-order limiter, docs/DESIGN_DECISIONS.md O-31):
//                   a slot scale below the smallest normal number, which is
//                   not inverted (its reciprocal would be infinite); a wave
//                   whose theta is not finite, taken at first order; a face
//                   whose summed correction is not finite, the correction
//                   dropped whole with the first-order flux untouched.  The
//                   first is expected wherever round-off products reach the
//                   denormals; the other two are expected to read zero.
//    reflux_absent: the reflux alpha_1 co-move (PSAMR::reflux) found a
//                   present phase whose refluxed mass is <= 0; alpha_1 is
//                   written as computed (at or beyond 0 or 1) and the vanish
//                   fold removes the phase.
//    reflux_sliver: the reflux gave mass to a phase absent before it; the
//                   mass is left at alpha_k = 0 for the fold to return.
//    reflux_badrho: a pre-reflux phase density or the total volume was not
//                   positive (an inadmissible input state); skipped.
//    reflux_emove:  the reflux energy co-move (PSAMR.ps_bl_reflux_e) carried
//                   a present phase's specific internal energy with its
//                   refluxed mass; reflux_emove_max is the largest relative
//                   correction it made, |e_k_slot - e_k_pre| / |e_k_pre|,
//                   e_k_slot being what the untouched slot would have given
//                   (follow-up 25; order one at a trace on XC2D).
//  The reflux counters accumulate in post_timestep and appear on the
//  following step's [PS-GUARD] line.
// ---------------------------------------------------------------------
#if !defined(AMREX_USE_GPU)
inline void  count_flux_sanit()   { ++ps_counters().flux_sanit; }
inline void  count_lim_slot_denorm() { ++ps_counters().lim_slot_denorm; }
inline void  count_lim_wave_drop()   { ++ps_counters().lim_wave_drop; }
inline void  count_lim_face_drop()   { ++ps_counters().lim_face_drop; }
inline void  count_lim_slot_floor()  { ++ps_counters().lim_slot_floor; }
inline void  count_lim_wave_noise()  { ++ps_counters().lim_wave_noise; }
inline void  count_recon_fallback()  { ++ps_counters().recon_fallback; }
inline void  count_wp_pos_cell(double th) { auto& c = ps_counters(); ++c.wp_pos_cells; if (th < c.wp_pos_theta_min) c.wp_pos_theta_min = th; }
inline void  count_wp_pos_face()     { ++ps_counters().wp_pos_faces; }
inline void  count_recon_thinc()     { ++ps_counters().recon_thinc; }
inline void  count_recon_mc_raw()    { ++ps_counters().recon_mc_raw; }
inline void  count_recon_mc_face()   { ++ps_counters().recon_mc_face; }
inline void  count_recon_mc_bdry()   { ++ps_counters().recon_mc_bdry; }
inline void  count_recon_edge_dom()  { ++ps_counters().recon_edge_dom; }
inline void  count_recon_edge_p()    { ++ps_counters().recon_edge_p; }
inline void  count_reflux_absent() { ++ps_counters().reflux_absent; }
inline void  count_reflux_sliver() { ++ps_counters().reflux_sliver; }
inline void  count_reflux_badrho() { ++ps_counters().reflux_badrho; }
inline void  count_reflux_emove(double rel) {
    auto& c = ps_counters(); ++c.reflux_emove;
    if (rel > c.reflux_emove_max) c.reflux_emove_max = rel;
}
#else
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void count_flux_sanit()   noexcept {}
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void count_lim_slot_denorm() noexcept {}
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void count_lim_wave_drop()   noexcept {}
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void count_lim_face_drop()   noexcept {}
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void count_lim_slot_floor()  noexcept {}
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void count_lim_wave_noise()  noexcept {}
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void count_recon_fallback()  noexcept {}
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void count_wp_pos_cell(double) noexcept {}
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void count_wp_pos_face()     noexcept {}
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void count_recon_thinc()     noexcept {}
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void count_recon_mc_raw()    noexcept {}
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void count_recon_mc_face()   noexcept {}
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void count_recon_mc_bdry()   noexcept {}
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void count_recon_edge_dom()  noexcept {}
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void count_recon_edge_p()    noexcept {}
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void count_reflux_absent() noexcept {}
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void count_reflux_sliver() noexcept {}
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void count_reflux_badrho() noexcept {}
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void count_reflux_emove(double) noexcept {}
#endif

// ---------------------------------------------------------------------
//  NSCBC ghost-cell zero-gradient refusals, split by cause (PS_nscbc.H,
//  docs/MODEL_AND_ALGORITHM.md §6.3).  A fallback ghost is a legitimate
//  safe exit, but each cause needs its own tally or "ran everywhere" and
//  "fell back everywhere" are indistinguishable from outside:
//    c     : the impedance sound speed came back non-finite/non-positive.
//    sup   : supersonic inflow at the face; every characteristic enters
//            and nothing is well-posed without a full ambient state.
//    slots : six-equation slots inconsistent with the mixture (m1+m2 far
//            from rho).
//    pack  : the sub-stepped isentropic pack refused (more than PACK_NMAX
//            substeps needed, or a phase state left the EOS domain).
//    flash : the flash-aware ghost closure fired (the ghost's mixture
//            enthalpy fell inside the dome and it was re-closed as a
//            saturated mixture); a diagnostic count, not a fallback.
//    pmix_fail : the stencil-only single-fluid mixture inversion in
//            _cell_primitives failed (non-finite or sub-1 Pa) and the
//            stencil P was set to 1 Pa; counted, never silent.
// ---------------------------------------------------------------------
#if !defined(AMREX_USE_GPU)
inline void  count_nscbc_zg_c()     { ++ps_counters().nscbc_zg_c; }
inline void  count_nscbc_zg_sup()   { ++ps_counters().nscbc_zg_sup; }
inline void  count_nscbc_zg_slots() { ++ps_counters().nscbc_zg_slots; }
inline void  count_nscbc_zg_pack()  { ++ps_counters().nscbc_zg_pack; }
inline void  count_nscbc_flash()    { ++ps_counters().nscbc_flash; }
inline void  count_nscbc_pmix_fail(){ ++ps_counters().nscbc_pmix_fail; }
inline void  count_nscbc_fan(int steps) { ++ps_counters().nscbc_fan_cells; ps_counters().nscbc_fan_steps += steps; }
inline void  count_nscbc_locked()   { ++ps_counters().nscbc_locked; }
inline void  count_nscbc_branch(int br) { if (br == 1) ++ps_counters().nscbc_br_sup; else if (br == 2) ++ps_counters().nscbc_br_small; }
inline void  count_nscbc_ghost_nostate() { ++ps_counters().nscbc_ghost_nostate; }
#else
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void count_nscbc_zg_c()     noexcept {}
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void count_nscbc_zg_sup()   noexcept {}
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void count_nscbc_zg_slots() noexcept {}
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void count_nscbc_zg_pack()  noexcept {}
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void count_nscbc_flash()    noexcept {}
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void count_nscbc_pmix_fail() noexcept {}
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void count_nscbc_fan(int) noexcept {}
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void count_nscbc_locked() noexcept {}
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void count_nscbc_branch(int) noexcept {}
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void count_nscbc_ghost_nostate() noexcept {}
#endif

// ---------------------------------------------------------------------
//  ctoprim pressure-reference counters (ps_augment_primitives).  The
//  reference for an Independent minority phase is the host phase's
//  pressure, not the single-fluid mixture query: for a two-phase cell
//  (rho_mix, e_mix) pairs one phase's volume with the other's mass and the
//  inversion can have no root, and a reference that can refuse cannot
//  serve as a fallback.
//    ctop_seen       : every visit to the reference.
//    ctop_sub        : a minority phase's pressure rejected and replaced.
//    ctop_host_floor : the host's own pressure (it is the reference, so
//                      it cannot be substituted) floored to P_FLOOR_PA.
// ---------------------------------------------------------------------
#if !defined(AMREX_USE_GPU)
inline void  count_ctop_seen()       { ++ps_counters().ctop_seen; }
inline void  count_ctop_sub()        { ++ps_counters().ctop_sub; }
inline void  count_ctop_host_floor() { ++ps_counters().ctop_host_floor; }
#else
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void count_ctop_seen()       noexcept {}
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void count_ctop_sub()        noexcept {}
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void count_ctop_host_floor() noexcept {}
#endif

} // namespace ps_guard

#endif  // USE_PS_HYDRO
#endif  // PS_GUARDS_H
