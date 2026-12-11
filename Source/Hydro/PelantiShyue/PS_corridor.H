#ifndef PS_CORRIDOR_H
#define PS_CORRIDOR_H
// =====================================================================
//  PS_corridor.H — the Corridor saturation projection: a phase too thin
//  to have dynamics of its own is carried on its own saturation curve at
//  the host's temperature.
//
//  Algorithm (docs/MODEL_AND_ALGORITHM.md §4.8): for a cell whose phase
//  pair is (Corridor, Independent) and whose Corridor phase k has a
//  quotient state (rho_k, e_k) with no root on its own branch, the
//  phase's volume fraction is reset so that its density is a state of
//  its branch: alpha_k = m_k / rho_target, with rho_target the saturated
//  density of branch k at the host temperature (or the host's density
//  above the critical temperature, where the branches are one fluid).
//  Mass and energy of both phases are untouched, so the mixture and the
//  host state are exactly what they were.  Rejected: exchanging energy
//  with the host to put e_k at saturation as well — it hands the
//  corrupted phase-energy split of the cell to the host, which then has
//  no root itself (measured: the resumed demo2 run aborted on the vapour
//  host at rho = 26, e = -65 kJ/kg).
//
//  Contract: called for every cell of the relaxation sweep before the
//  mode dispatch; returns without writing when the pair is not
//  (Corridor, Independent), when the host inversion fails, or when the
//  target branch has no root (both counted).  Device-safe: EOS calls only,
//  PsPres by value; counters host-only.
// =====================================================================
#ifdef USE_PS_HYDRO

#include <AMReX_REAL.H>
#include <AMReX_Array4.H>
#include <AMReX_GpuQualifiers.H>
#include <cmath>
#include <limits>
#include "IndexDefines.H"
#include "EOS.H"
#include "PS_presence.H"
#include "PS_util.H"
#include "PS_counters.H"
#include "PS_constants.H"
#if !defined(AMREX_USE_GPU)
#include <AMReX_Print.H>
#include <AMReX_ParallelDescriptor.H>
#include <iomanip>
#include "PS_dials.H"
#include "PS_cell_trace.H"
#endif

//  The projection's exit audit (PSAMR.ps_corridor_audit, default 0;
//  follow-up 31, the review's measurement).  Host builds only: it counts
//  every (Corridor, Independent) cell the projection meets by exit, and
//  for every projection probes the written (rho_t, e_k) on the own branch
//  (a pure EOS query; nothing is written), so the dial changes no number.
//  Exits 0-1 and 5-9 partition the cells met; 2-4 split the probe's
//  refusals (which go on to 5-9); 10-11 are the projections of 8-9 that
//  leave the phase with no root; 12 are the host-density writes the
//  post-check refused (PSAMR.ps_corridor_postcheck), not in 9.
enum PsCorrExit : int {
    PS_CX_KEPT_CACHED = 0, PS_CX_KEPT = 1,
    PS_CX_REF_NONFINITE = 2, PS_CX_REF_DENSITY = 3, PS_CX_REF_ENERGY = 4,
    PS_CX_HOST_FAIL = 5, PS_CX_SAT_NOROOT = 6, PS_CX_ALPHA_OUT = 7,
    PS_CX_PROJ_SAT = 8, PS_CX_PROJ_HOST = 9,
    PS_CX_ROOTLESS_SAT = 10, PS_CX_ROOTLESS_HOST = 11,
    PS_CX_POSTCHECK_SKIP = 12,   // PSAMR.ps_corridor_postcheck: a host-density write refused (no root)
    PS_CX_N = 13
};
static_assert(sizeof(PsCounters::corr_audit) / sizeof(long) == PS_CX_N, "PsCounters::corr_audit has one slot per PsCorrExit");
#if !defined(AMREX_USE_GPU)
inline int ps_corridor_audit_on() { static const int v = ps_dial_int("ps_corridor_audit", 0); return v; }
inline const char* ps_corr_exit_name(int x)
{
    static const char* n[PS_CX_N] = {"kept_cached", "kept", "ref_nonfinite", "ref_density", "ref_energy",
                                     "host_fail", "sat_noroot", "alpha_out", "proj_sat", "proj_host",
                                     "rootless_sat", "rootless_host", "postcheck_skip"};
    return (x >= 0 && x < PS_CX_N) ? n[x] : "?";
}
//  The traced cell's exit (PSAMR.ps_trace_cell on PSAMR.ps_trace_level).
inline void ps_corr_audit_trace(int i, int j, int k, int kc, const char* what,
                                amrex::Real rk, amrex::Real ek, amrex::Real rt, amrex::Real Th)
{
    const int lev = ps_counters().corr_audit_level;
    if (!ps_trace_cell_on(lev)) return;
    const amrex::IntVect& iv = ps_trace_cell_iv();
    if (iv[0] != i || iv[1] != j || (AMREX_SPACEDIM == 3 && iv[AMREX_SPACEDIM-1] != k)) return;
    amrex::AllPrint() << std::setprecision(10) << "[PS-CORRAUDIT] trace L" << lev << " cell (" << i << "," << j << "," << k
                      << ") slot " << kc << " exit " << what << " rho_k=" << rk << " e_k=" << ek
                      << " rho_t=" << rt << " T_host=" << Th << "\n";
}
//  Reduced over ranks, printed and reset; called after each reaction sweep.
inline void ps_corridor_audit_report(int level, int step)
{
    if (ps_corridor_audit_on() == 0) return;
    long* c = ps_counters().corr_audit;
    amrex::ParallelDescriptor::ReduceLongSum(c, PS_CX_N);
    long tot = 0; for (int x = 0; x < PS_CX_N; ++x) { tot += c[x]; }
    if (tot > 0) {
        amrex::Print() << "[PS-CORRAUDIT] L" << level << " step " << step;
        for (int x = 0; x < PS_CX_N; ++x) { amrex::Print() << " " << ps_corr_exit_name(x) << "=" << c[x]; }
        amrex::Print() << "\n";
    }
    for (int x = 0; x < PS_CX_N; ++x) { c[x] = 0; }
}
#endif

//  The cached form (docs/PLAN_hygiene.md item 3, PSAMR.ps_corridor_cache):
//  C holds, per cell, the (rho_k, e_k, k) of the last own-branch probe
//  that kept its phase (NaN where none did).  The probe is a pure
//  function of that triple, so a cell whose triple is bitwise the cached
//  one takes the kept verdict without the inversion; any change, and a
//  projected cell, run the probe as before.  use_cache false = the
//  behaviour before, C unread.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void ps_corridor_project(int i, int j, int k,
                         amrex::Array4<amrex::Real> const& U,
                         const PsPres& pr,
                         amrex::Array4<amrex::Real> const& C,
                         bool use_cache) noexcept
{
    using amrex::Real;
    const Real a1 = U(i,j,k, UALPHA1);
    if (!std::isfinite(a1)) return;
    const Real a2 = Real(1.0) - a1;
    const Real m1 = U(i,j,k, UM1RHO1), m2 = U(i,j,k, UM2RHO2);
    const PsRegime r1 = ps_regime(a1, m1, pr), r2 = ps_regime(a2, m2, pr);
    int kc;                                   // the Corridor phase
    if      (r1 == PsRegime::Corridor && r2 == PsRegime::Independent) kc = 1;
    else if (r2 == PsRegime::Corridor && r1 == PsRegime::Independent) kc = 2;
    else return;
    //  The hysteresis band of the relax gate treats an upper-corridor phase
    //  as relaxable; those cells belong to the relaxation, not to this.
    const Real rho_mix = m1 + m2;
    if (!(rho_mix > Real(0.0))) return;
    const Real ke = ps_kinetic_energy(U, i, j, k, rho_mix);
    if (ps_presence_relax_gate(a1, m1, m2,
                               (m1 > Real(0.0)) ? U(i,j,k, UE1) / m1 - ke : Real(0.0), pr)) return;

    Real Yq[NUM_SPECIES]; ps_pure_species(Yq);

    //  A Corridor phase whose own (rho_k, e_k) has a root on its branch
    //  keeps its state (a smeared real phase, or a trace the hydro can
    //  evaluate); the projection replaces only a state the branch has no
    //  root for.  Projecting every Corridor phase was measured to move B4
    //  and B10 and abort B7: at a cross-critical contact the Corridor
    //  liquid is resolved liquid, and giving it the host's density is wrong.
    {
        const Real ak = (kc == 1) ? a1 : a2, mk0 = (kc == 1) ? m1 : m2;
        const Real rk = mk0 / ak, ek = U(i,j,k, (kc == 1) ? UE1 : UE2) / mk0 - ke;
        Real Pk, Tk, Sk;
        const hem::Phase3 own_br = (kc == 1) ? hem::Phase3::Liquid : hem::Phase3::Vapor;
        if (use_cache && C(i,j,k,0) == rk && C(i,j,k,1) == ek && C(i,j,k,2) == Real(kc)) {
#if !defined(AMREX_USE_GPU)
            ++ps_counters().corridor_cached;   // the kept verdict of an identical triple
            if (ps_corridor_audit_on() != 0) { ++ps_counters().corr_audit[PS_CX_KEPT_CACHED]; }
#endif
            return;
        }
#if !defined(AMREX_USE_GPU)
        ++ps_counters().corridor_probed;   // one own-branch inversion per (Corridor, Independent) cell
#endif
        if (std::isfinite(rk) && std::isfinite(ek)
            && EOS::REY2PTS_phase_try(rk, ek, Yq, own_br, Pk, Tk, Sk)) {
#if !defined(AMREX_USE_GPU)
            //  The kept probes, and the liquids kept above T_c (follow-up 17).
            ++ps_counters().corridor_kept;
            if (kc == 1 && Tk > EOS::T_crit()) ++ps_counters().corridor_kept_sc;
            if (ps_corridor_audit_on() != 0) { ++ps_counters().corr_audit[PS_CX_KEPT]; }
#endif
            if (use_cache) { C(i,j,k,0) = rk; C(i,j,k,1) = ek; C(i,j,k,2) = Real(kc); }
            return;
        }
        if (use_cache) { C(i,j,k,0) = std::numeric_limits<Real>::quiet_NaN(); }   // not kept: never a skip
#if !defined(AMREX_USE_GPU)
        if (ps_corridor_audit_on() != 0) {
            const int why = !(std::isfinite(rk) && std::isfinite(ek)) ? PS_CX_REF_NONFINITE
                          : !EOS::rho_in_domain(rk) ? PS_CX_REF_DENSITY : PS_CX_REF_ENERGY;
            ++ps_counters().corr_audit[why];
            ps_corr_audit_trace(i, j, k, kc, ps_corr_exit_name(why), rk, ek, Real(-1.0), Real(-1.0));
        }
#endif
    }
    const Real ah = (kc == 1) ? a2 : a1, mh = (kc == 1) ? m2 : m1;
    const Real Eh = U(i,j,k, (kc == 1) ? UE2 : UE1);
    const Real rho_h = mh / ah, e_h = Eh / mh - ke;
    if (!std::isfinite(rho_h) || !std::isfinite(e_h)) return;

    //  Host temperature on the host's branch.
    Real Ph, Th, Sh;
    const hem::Phase3 host_br = (kc == 1) ? hem::Phase3::Vapor : hem::Phase3::Liquid;
    if (!EOS::REY2PTS_phase_try(rho_h, e_h, Yq, host_br, Ph, Th, Sh)) {
#if !defined(AMREX_USE_GPU)
        ++ps_counters().corridor_host_fail;
        if (ps_corridor_audit_on() != 0) {
            ++ps_counters().corr_audit[PS_CX_HOST_FAIL];
            ps_corr_audit_trace(i, j, k, kc, "host_fail", rho_h, e_h, Real(-1.0), Real(-1.0));
        }
#endif
        return;
    }
    //  Target density on the Corridor phase's own branch: the saturated
    //  state at T_host below the critical temperature; above it the two
    //  branches are one fluid and the target is the host's density.
    Real rt;
    if (Th < EOS::T_crit()) {
        const bool want_liquid = (kc == 1);
        Real et, ct; bool has_root;
        EOS::PYT2REc_phase_checked(EOS::Psat(Th), Th, want_liquid, rt, et, ct, has_root);
        if (!has_root || !(rt > Real(0.0))) {
#if !defined(AMREX_USE_GPU)
            ++ps_counters().corridor_noroot;
            if (ps_corridor_audit_on() != 0) {
                ++ps_counters().corr_audit[PS_CX_SAT_NOROOT];
                ps_corr_audit_trace(i, j, k, kc, "sat_noroot", Real(-1.0), Real(-1.0), Real(-1.0), Th);
            }
#endif
            return;
        }
    } else {
        rt = rho_h;
    }
    //  Volume only: the phase mass and energy are kept, alpha_k = m_k / rho_t.
    //  Nothing is exchanged with the host, so the mixture and the host state
    //  are untouched.  (Exchanging energy with the host was measured to hand
    //  a corrupted phase-energy split to the host, which then aborted.)
    const Real mk = (kc == 1) ? m1 : m2;
    const Real ak_new = mk / rt;
    if (!(ak_new > Real(0.0)) || !(ak_new < Real(1.0))) {
#if !defined(AMREX_USE_GPU)
        if (ps_corridor_audit_on() != 0) {
            ++ps_counters().corr_audit[PS_CX_ALPHA_OUT];
            ps_corr_audit_trace(i, j, k, kc, "alpha_out", Real(-1.0), Real(-1.0), rt, Th);
        }
#endif
        return;
    }
    //  The post-check (PSAMR.ps_corridor_postcheck, default 1 by Marc,
    //  11 December 2026; follow-up 31):
    //  onto a supercritical host's density, write only if the phase's kept
    //  energy has a root there on its own branch.  Measured (fu31_ca): every
    //  such write in J5 left the phase rootless, and those phases are the
    //  floor's rootless liquids and the step-1436 host.  The saturated target
    //  is not checked.
    if (pr.corridor_postcheck && !(Th < EOS::T_crit())) {
        const Real ek_pc = U(i,j,k, (kc == 1) ? UE1 : UE2) / mk - ke;
        Real Pq, Tq, Sq;
        const hem::Phase3 own_pc = (kc == 1) ? hem::Phase3::Liquid : hem::Phase3::Vapor;
        if (!EOS::REY2PTS_phase_try(rt, ek_pc, Yq, own_pc, Pq, Tq, Sq)) {
#if !defined(AMREX_USE_GPU)
            if (ps_corridor_audit_on() != 0) {
                ++ps_counters().corr_audit[PS_CX_POSTCHECK_SKIP];
                ps_corr_audit_trace(i, j, k, kc, "postcheck_skip", mk / ((kc == 1) ? a1 : a2), ek_pc, rt, Th);
            }
#endif
            return;
        }
    }
    U(i,j,k, UALPHA1) = (kc == 1) ? ak_new : Real(1.0) - ak_new;
#if !defined(AMREX_USE_GPU)
    ++ps_counters().corridor_projected;
    if (ps_corridor_audit_on() != 0) {
        const bool to_host = !(Th < EOS::T_crit());
        ++ps_counters().corr_audit[to_host ? PS_CX_PROJ_HOST : PS_CX_PROJ_SAT];
        //  The written state on the own branch: a pure query, nothing written.
        const Real ek_out = U(i,j,k, (kc == 1) ? UE1 : UE2) / mk - ke;
        Real Pq, Tq, Sq;
        const hem::Phase3 own_q = (kc == 1) ? hem::Phase3::Liquid : hem::Phase3::Vapor;
        const bool root_out = EOS::REY2PTS_phase_try(rt, ek_out, Yq, own_q, Pq, Tq, Sq);
        if (!root_out) {
            ++ps_counters().corr_audit[to_host ? PS_CX_ROOTLESS_HOST : PS_CX_ROOTLESS_SAT];
            if (ps_counters().corr_audit_printed < 20) {
                ++ps_counters().corr_audit_printed;
                amrex::AllPrint() << std::setprecision(10) << "[PS-CORRAUDIT] rootless L" << ps_counters().corr_audit_level
                                  << " cell (" << i << "," << j << "," << k << ") slot " << kc
                                  << (to_host ? " target host" : " target sat")
                                  << " m_k=" << mk << " e_k=" << ek_out << " rho_t=" << rt
                                  << " T_host=" << Th << " rho_host=" << rho_h << " alpha_k=" << ak_new << "\n";
            }
        }
        ps_corr_audit_trace(i, j, k, kc, root_out ? (to_host ? "proj_host root" : "proj_sat root")
                                                  : (to_host ? "proj_host ROOTLESS" : "proj_sat ROOTLESS"),
                            mk / ((kc == 1) ? a1 : a2), ek_out, rt, Th);
    }
#endif
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void ps_corridor_project(int i, int j, int k,
                         amrex::Array4<amrex::Real> const& U,
                         const PsPres& pr) noexcept
{
    ps_corridor_project(i, j, k, U, pr, amrex::Array4<amrex::Real>{}, false);
}

//  Sweep over a MultiFab (post-regrid: cells filled by coarse-fine
//  interpolation reach the next step's hydro before the relaxation sweep).
#include <AMReX_MultiFab.H>
#include <AMReX_MFIter.H>
inline void ps_apply_corridor_projection(amrex::MultiFab& S, int nghost)
{
    const PsPres pr = ps_presence_params();
    for (amrex::MFIter mfi(S); mfi.isValid(); ++mfi) {
        const amrex::Box bx = mfi.growntilebox(nghost);
        amrex::Array4<amrex::Real> const& U = S.array(mfi);
        amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
#if !defined(AMREX_USE_GPU)
            hem::hem_diag::set(i, j, k, "the corridor projection (PS_corridor.H), the cell");
#endif
            HEM_DEVFAIL_SCOPE(ps_dfs, i, j, k, hem::devfail::SITE_CORRIDOR);   // the device failure channel (follow-up 29)
            ps_corridor_project(i, j, k, U, pr);
        });
    }
}

#endif  // USE_PS_HYDRO
#endif  // PS_CORRIDOR_H
