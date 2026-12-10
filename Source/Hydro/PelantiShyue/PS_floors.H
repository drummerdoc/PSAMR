#ifndef PS_FLOORS_H
#define PS_FLOORS_H
// =====================================================================
//  PS_floors.H — the identity resyncs and the positivity floor of the
//  six-equation Pelanti–Shyue model on the PSAMR grid:
//  ps_resync_mixture_mass (URHO == m1 + m2), ps_resync_phase_energy
//  (UE1 + UE2 == UEDEN, with the ps_phase_e_cap credibility test) and
//  ps_apply_floor (ps_pres_floor / ps_temp_floor, 0 = off).  These are
//  the named exceptions to the invariance of URHO, momentum and UEDEN.
//  Algorithm: docs/MODEL_AND_ALGORITHM.md §8.3, §4.5.  Included through
//  the PS_relaxation.H umbrella.
// =====================================================================

#ifdef USE_PS_HYDRO

#include "IndexDefines.H"
#include "EOS.H"
#include "hem_pelanti_shyue.H"
#include "PS_presence.H"   // PsPres, ps_regime, the fold thresholds
#include "PS_promote.H"    // ps_regime_reach (checked promotion)
#include "PS_constants.H"  // ps_const:: shared numeric floors
#include "PS_util.H"       // ps_kinetic_energy, ps_pack_v6 / ps_unpack_v6
#include "PS_counters.H"   // PsCounters (fold audit, floor and sweep counters)
#include "PS_dials.H"      // ps_dial_int / ps_dial_real (PSAMR.* reads)
#include "PS_floor_table.H" // the pre-test table (PLAN_hygiene item 2)
#include <AMReX_Array4.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_Print.H>
#include <iomanip>
#include <AMReX_BLProfiler.H>
#include <cmath>
#include <algorithm>   // std::max / std::min
#include <cstdint>
#include <string>
#include <fstream>
#include <unordered_map>

// PSAMR.ps_pres_floor (0 Pa = off): ps_apply_floor raises each Independent
// phase's internal energy so its EOS pressure is at least this — the
// positivity net for the near-vacuum crater of a strong vent, which would
// otherwise collapse dt (the 2-D decks set 1e5).  The wp path floors
// pressure nowhere else (small_pres is unused there).
inline amrex::Real ps_pres_floor()
{
    static const amrex::Real v = ps_dial_real("ps_pres_floor", amrex::Real(0.0));
    return v;
}

// PSAMR.ps_temp_floor (0 K = off): ps_apply_floor likewise raises e_k so the
// phase temperature is at least this (the 2-D decks set 216.6 K, the
// triple point): strong-vent expansion cools CO2 below the triple point,
// where the branch EOS is extrapolated and T oscillates.
inline amrex::Real ps_temp_floor()
{
    static const amrex::Real v = ps_dial_real("ps_temp_floor", amrex::Real(0.0));
    return v;
}

// -----------------------------------------------------------------
//  ps_resync_mixture_mass — enforce URHO == UM1RHO1 + UM2RHO2.  Mixture
//  mass is stored twice, and the hydro update and coarse-fine
//  interpolation advance the copies apart (the drift arises only across
//  that interval, is bit-stable through the reaction sequence, and grows
//  without bound in a runaway).  The phase pair is the trusted copy —
//  global conservation holds for sum(m1+m2) while sum(URHO) gains mass
//  from nowhere — so URHO is re-derived from the phases, never the
//  reverse, which would rescale the phases onto a corrupt URHO.  Acts
//  only on a finite, non-negative, positive-sum pair; the folds handle
//  the rest.  Runs before ps_resync_phase_energy so u = mom/URHO sees
//  the corrected density.  Docs/MODEL_AND_ALGORITHM.md §8.3.
// -----------------------------------------------------------------
inline void
ps_resync_mixture_mass(amrex::MultiFab& S_new, int nghost = 0)
{
    BL_PROFILE("PS::ps_resync_mixture_mass()");
    using amrex::Real;
    for (amrex::MFIter mfi(S_new); mfi.isValid(); ++mfi) {
        const amrex::Box bx = mfi.growntilebox(nghost);
        amrex::Array4<amrex::Real> const& U = S_new.array(mfi);
        amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
#if !defined(AMREX_USE_GPU)
            hem::hem_diag::set(i, j, k, "the floors (PS_floors.H), the cell");
#endif
            HEM_DEVFAIL_SCOPE(ps_dfs, i, j, k, hem::devfail::SITE_FLOORS);   // the device failure channel (follow-up 29)
            const Real m1 = U(i,j,k, UM1RHO1);
            const Real m2 = U(i,j,k, UM2RHO2);
            const Real s  = m1 + m2;
            // Well-posed phase pair only; otherwise the folds decide.
            if (!std::isfinite(s) || !(s > Real(0.0))) return;
            if (!(m1 >= Real(0.0)) || !(m2 >= Real(0.0)))  return;
            U(i,j,k, URHO) = s;
        });
    }
}


// -----------------------------------------------------------------
//  ps_resync_phase_energy — enforce UE1 + UE2 == UEDEN.  UEDEN is the
//  conserved, refluxed quantity; the split UE1/UE2 is auxiliary, and
//  independent coarse-fine interpolation / regrid (each slot with its own
//  limiter) breaks the identity by a few % at a flash front, which the
//  downstream state construction turns into NaN.  The defect
//  d = UEDEN - (UE1 + UE2) is added to the phase energies in proportion
//  to their masses: total energy is exact, interior cells are a no-op,
//  and each e_k moves by d / (m1 + m2), bounded by the defect.  Rejected:
//  rescaling UE1 and UE2 by the common factor UEDEN / (UE1 + UE2) so the
//  split ratio is kept.  Why: when the two phase energies nearly cancel —
//  a Corridor liquid whose energy slot has drifted negative against a
//  vapour host, |UE1| + |UE2| measured up to 1200 |UE1 + UE2| in
//  production — the factor is unbounded and a few-percent defect flips
//  both phases by orders of magnitude; the vapour host of such a cell
//  then has no root (docs §4.8).  A split with |UE_k|/m_k above
//  ps_phase_e_cap is noise (a trace phase's UE_k and m_k advance
//  independently) and takes the mass-fraction split of UEDEN, as a
//  degenerate sum does.  Runs before the floor and the relaxation.
//  Docs §8.3.
// -----------------------------------------------------------------
inline void
ps_resync_phase_energy(amrex::MultiFab& S_new, int nghost = 0)
{
    BL_PROFILE("PS::ps_resync_phase_energy()");
    using amrex::Real;
    // PSAMR.ps_phase_e_cap (1e9 J/kg): credibility bound on |UE_k|/m_k.
    // Physical CO2 runs 1e5-1e6 J/kg including kinetic energy, so three
    // orders of headroom; <= 0 disables the test.
    static const Real e_cap_dial = ps_dial_real("ps_phase_e_cap", Real(1.0e9));
    const Real e_cap = e_cap_dial;   // captured by value
    // PSAMR.ps_resync_trip (1): the tripwire (follow-up 31, the audit of
    // 8 December 2026).  The resync trusts UEDEN; a mixture internal
    // energy outside the presence band [e_deg_lo, e_deg_hi] is no state of
    // CO2, and spreading it into the phases only hides where it came from
    // (J5: -5.7e12 J/kg from one face flux, spread at A3, cut by the floor,
    // refused one substep later).  1 = stop: on the host, an abort naming
    // the cell; on the device, a record in the failure channel (cause
    // CAUSE_EMIX), read at the next check.  Changes no value; 0 = off.
    static const int trip_dial = ps_dial_int("ps_resync_trip", 1);
    const int trip = trip_dial;
    const Real trip_lo = ps_presence_params().e_deg_lo, trip_hi = ps_presence_params().e_deg_hi;
    for (amrex::MFIter mfi(S_new); mfi.isValid(); ++mfi) {
        const amrex::Box bx = mfi.growntilebox(nghost);
        amrex::Array4<amrex::Real> const& U = S_new.array(mfi);
        amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
#if !defined(AMREX_USE_GPU)
            hem::hem_diag::set(i, j, k, "the floors (PS_floors.H), the cell");
#endif
            HEM_DEVFAIL_SCOPE(ps_dfs, i, j, k, hem::devfail::SITE_FLOORS);   // the device failure channel (follow-up 29)
            const Real ue1 = U(i,j,k, UE1);
            const Real ue2 = U(i,j,k, UE2);
            const Real ued = U(i,j,k, UEDEN);
            if (!std::isfinite(ued)) return;
            const Real m1 = U(i,j,k, UM1RHO1);
            const Real m2 = U(i,j,k, UM2RHO2);
            const Real mm = m1 + m2;
            if (trip != 0 && std::isfinite(mm) && mm > Real(0.0)) {
                const Real mx = U(i,j,k, UMX);
#if (AMREX_SPACEDIM >= 2)
                const Real my = U(i,j,k, UMY);
#else
                const Real my = Real(0.0);
#endif
#if (AMREX_SPACEDIM == 3)
                const Real mz = U(i,j,k, UMZ);
#else
                const Real mz = Real(0.0);
#endif
                const Real em = (ued - Real(0.5) * (mx*mx + my*my + mz*mz) / mm) / mm;
                if (!(em >= trip_lo && em <= trip_hi)) {
                    AMREX_IF_ON_DEVICE((hem::devfail::record_cause(mm, em, hem::devfail::CAUSE_EMIX, 0);))
                    AMREX_IF_ON_HOST((
                        amrex::AllPrint() << std::setprecision(9)
                            << "[PS-RESYNC-TRIP] cell (" << i << "," << j << "," << k << "): the mixture internal energy "
                            << em << " J/kg is outside the presence band [" << trip_lo << ", " << trip_hi << "]"
                            << " (rho " << mm << ", UEDEN " << ued << ", UE1 " << ue1 << ", UE2 " << ue2
                            << ", m1 " << m1 << ", m2 " << m2 << ", alpha1 " << U(i,j,k, UALPHA1) << ")\n";
                        amrex::Abort("PSAMR: the phase-energy resync's tripwire (PSAMR.ps_resync_trip; follow-up 31)");
                    ))
                }
            }
            // Split credibility test (see the block comment).
            bool split_ok = true;
            if (e_cap > Real(0.0)) {
                if (m1 > Real(0.0) && std::abs(ue1) > e_cap * m1) split_ok = false;
                if (m2 > Real(0.0) && std::abs(ue2) > e_cap * m2) split_ok = false;
            }
            const Real s = ue1 + ue2;
            if (split_ok && std::isfinite(s) && std::isfinite(mm) && mm > Real(0.0)) {
                const Real d = ued - s;                 // identity defect, mass-weighted
                U(i,j,k, UE1) = ue1 + d * (m1 / mm);
                U(i,j,k, UE2) = ue2 + d * (m2 / mm);
            } else {
                // Degenerate or incredible split: mass-fraction split of the
                // trusted total — an equal-specific-energy assumption, the
                // right call for a cell whose split was noise.
                if (std::isfinite(mm) && mm > Real(0.0)) {
                    U(i,j,k, UE1) = ued * (m1 / mm);
                    U(i,j,k, UE2) = ued * (m2 / mm);
                }
            }
        });
    }
}

//  Follow-up 31, step 2: the caller of ps_apply_floor, for the count's
//  print (host only).  The reaction sets it per level; the regrid and
//  average-down calls in PSAMR.cpp leave the default.
inline std::string& ps_floor_where()
{
    static std::string w = "regrid or average-down (PSAMR.cpp)";
    return w;
}

// -----------------------------------------------------------------
//  ps_apply_floor — opt-in positivity floor (ps_pres_floor, ps_temp_floor).
//  For each Independent phase, raise e_k at fixed rho_k so that P_k and
//  T_k are at least the floors; then UEDEN = UE1 + UE2 and UEINT are
//  re-synced.  Mass and momentum untouched.  Energy is added
//  non-conservatively at floored near-vacuum cells only: a robustness net
//  for the vent crater, not a conservative operation, and the largest
//  cost of the 2-D step.  Runs post-hydro after the folds and before the
//  relaxation, and after every AMR transfer.  Docs §4.5, §8.3.
// -----------------------------------------------------------------
inline void
ps_apply_floor(amrex::MultiFab& S_new, int nghost = 0)
{
    using amrex::Real;
    // EOS-heavy when a floor is active; the timer aggregates the reaction
    // path, post_regrid and avgDown call sites.
    BL_PROFILE("PS::ps_apply_floor()");
    const Real pfloor = ps_pres_floor();
    const Real tfloor = ps_temp_floor();
    if (pfloor <= Real(0.0) && tfloor <= Real(0.0)) return;
    constexpr Real alpha_floor = ps_const::ALPHA_ROUNDOFF;
    // Presence params for the per-phase Independent gate, read once.
    const PsPres l_floor_pr = ps_presence_params();
    // PSAMR.ps_floor_pretest (1): 1 = a phase whose (rho_k, e_k) provably
    // puts it above both floors is skipped without the evaluations
    // (PS_floor_table.H: the derivation and the table), counted
    // floor_pre_skip; the evaluated phases counted floor_eval.
    static const int l_pre = ps_dial_int("ps_floor_pretest", 1);   // default 1, Marc 27 Nov 2026
    const ps_floor_table::View l_view = (l_pre != 0 && tfloor > Real(0.0)) ? ps_floor_table::view(tfloor) : ps_floor_table::View{};
    // PSAMR.ps_floor_reach (0; default 1 from 10 Dec 2026, back to 0 the same day, Marc): 1 = the floor classifies a phase as every
    // branch-querying site does (ps_regime_reach, PS_promote.H): a phase
    // whose (rho_k, e_k) has no root on its slot's branch is demoted to
    // Corridor there, host-slaved and never queried on its branch, so the
    // floor skips it too (counted floor_skip).  At 0 the floor raises such
    // a phase to its target energy and, through the UEDEN reset below,
    // adds that energy to the mixture (follow-up 31: about 84 J in four
    // steps of the 3-D order-4 jet, 4.2e-6 of the domain's energy).  The test is the same
    // non-aborting query, made directly so the promotion counters are not
    // touched.  Only a minority phase is skipped: ps_cell_state (ctoprim)
    // calls the phase with the larger volume fraction the host and always
    // queries it, it cannot be demoted, and for it the floor is the
    // robustness net it was made to be (a rootless host floored to a root
    // passes; skipped, ctoprim refuses it: J5's restart, step 1436).  The
    // host rule is ps_cell_state's, alpha1 >= alpha2.
    static const int l_reach_dial = ps_dial_int("ps_floor_reach", 0);   // default 0 (Marc, 10 Dec 2026: at 1 J5 cannot pass step 1436)
    const int l_reach = l_reach_dial;   // a plain local: a device lambda cannot capture a function-local static

    for (amrex::MFIter mfi(S_new); mfi.isValid(); ++mfi) {
        const amrex::Box bx = mfi.growntilebox(nghost);
        amrex::Array4<amrex::Real> const& U = S_new.array(mfi);
#if !defined(AMREX_USE_GPU)
        const amrex::Box vbx = mfi.validbox();   // follow-up 31, step 2: ghost or valid, for the print
        const std::string where = ps_floor_where();
#endif
        amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
#if !defined(AMREX_USE_GPU)
            hem::hem_diag::set(i, j, k, "the floors (PS_floors.H), the cell");
#endif
            HEM_DEVFAIL_SCOPE(ps_dfs, i, j, k, hem::devfail::SITE_FLOORS);   // the device failure channel (follow-up 29)
            Real alpha1 = U(i,j,k, UALPHA1);
            if (!std::isfinite(alpha1)) return;
            alpha1 = std::max(alpha_floor, std::min(Real(1.0) - alpha_floor, alpha1));
            const Real m1 = U(i,j,k, UM1RHO1);
            const Real m2 = U(i,j,k, UM2RHO2);
            if (m1 <= Real(0.0) || m2 <= Real(0.0)) return;
            const Real rho_mix = m1 + m2;

            const Real px = U(i,j,k, UMX);
#if (AMREX_SPACEDIM >= 2)
            const Real py = U(i,j,k, UMY);
#else
            const Real py = Real(0.0);
#endif
#if (AMREX_SPACEDIM == 3)
            const Real pz = U(i,j,k, UMZ);
#else
            const Real pz = Real(0.0);
#endif
            const Real p2   = px*px + py*py + pz*pz;
            const Real kesp = Real(0.5) * p2 / (rho_mix * rho_mix);   // ½u²

            amrex::Real Y[NUM_SPECIES];
            ps_pure_species(Y);

            bool floored = false;
            for (int ph = 1; ph <= 2; ++ph) {
                const Real mk  = (ph == 1) ? m1 : m2;
                const Real alk = (ph == 1) ? alpha1 : (Real(1.0) - alpha1);
                const int  ue  = (ph == 1) ? UE1 : UE2;
                //  A non-Independent phase is host-slaved and never
                //  branch-queried, so flooring its e_k only manufactures
                //  UE_k drift: skip and count.  The UEDEN/UEINT reset below
                //  still fires if the other phase is floored.
                if (ps_regime(alk, mk, l_floor_pr) != PsRegime::Independent) {
#if !defined(AMREX_USE_GPU)
                    ++ps_counters().floor_skip;
#endif
                    continue;
                }
                const Real rhok = mk / alk;
                const Real ek   = U(i,j,k, ue) / mk - kesp;   // phase internal e
                if (l_view.cannot_bind(rhok, ek, pfloor)) {
#if !defined(AMREX_USE_GPU)
                    ++ps_counters().floor_pre_skip;
#endif
                    continue;
                }
                const bool is_host = (ph == 1) ? (alpha1 >= Real(1.0) - alpha1) : !(alpha1 >= Real(1.0) - alpha1);
                if (l_reach != 0 && !is_host) {
                    const hem::Phase3 brq = (ph == 1) ? hem::Phase3::Liquid : hem::Phase3::Vapor;
                    Real Pr, Tr, Sr;
                    if (!EOS::REY2PTS_phase_try(rhok, ek, Y, brq, Pr, Tr, Sr)) {
#if !defined(AMREX_USE_GPU)
                        ++ps_counters().floor_skip;
#endif
                        continue;
                    }
                }
#if !defined(AMREX_USE_GPU)
                ++ps_counters().floor_eval;
#endif

                // Continuous, symmetry-preserving floor: a pure clamp
                //     e_new = max(ek, e_pf, e_tf)
                // with e_pf / e_tf the branchless base-EOS inverse energies
                // that put this phase at P = pfloor and T = tfloor.  Both are
                // smooth, always-finite functions of rho_k and max() is
                // continuous, so mirror cells differing by round-off receive
                // corrections differing by round-off: the floor cannot seed a
                // reflection asymmetry.  A branch-locked predicate does — the
                // liquid branch goes non-finite at the vapour-like density a
                // phase reaches at the orifice lip, and the cliff flips
                // between mirror cells.
                Real e_floor = ek;

                // Temperature floor, one direct evaluation: REY2T is monotone
                // increasing in e at fixed rho, so the smallest e reaching
                // tfloor is exactly the auto-surface energy at (tfloor, rho_k),
                // RTY2PE_auto.  This replaces a nested bisection that was the
                // dominant cost of a 2-D step and agrees with it to 2e-13.
                bool have_Ptf = false;
                Real P_tf = Real(0.0);
                if (tfloor > Real(0.0)) {
                    Real e_tf;
                    EOS::RTY2PE_auto(rhok, tfloor, Y, P_tf, e_tf);
                    have_Ptf = std::isfinite(P_tf);
                    if (std::isfinite(e_tf) && e_tf > e_floor) e_floor = e_tf;
                }

                // Pressure floor, skipped when it provably cannot bind:
                // e_pf <= e_tf exactly when P(tfloor, rho_k) >= pfloor, and
                // P_tf came free above (for CO2 at 1 bar / 216.6 K the
                // crossing is rho ~ 2.5 kg/m3, so real two-phase cells skip
                // the RYP2E inversion).
                const bool skip_pfloor = have_Ptf && (P_tf >= pfloor);
                if (pfloor > Real(0.0) && !skip_pfloor) {
                    // Auto-detect inverse (state_from_P_rho): smooth in rho_k,
                    // hence symmetry-safe.  For a phase held on the "wrong"
                    // locked branch it undershoots the branch-locked mixture
                    // pressure; a branch-consistent target root-jumps between
                    // mirror cells near the dome, so symmetry wins.
                    Real e_pf;
                    EOS::RYP2E(rhok, Y, pfloor, e_pf);
                    if (std::isfinite(e_pf) && e_pf > e_floor) e_floor = e_pf;
                }
                if (e_floor > ek) {
#if !defined(AMREX_USE_GPU)
                    //  Follow-up 31, step 2: is the floored energy a state
                    //  on this slot's branch, and was the input?  Host
                    //  only, read only; no value changes.
                    {
                        const hem::Phase3 ph3 = (ph == 1) ? hem::Phase3::Liquid : hem::Phase3::Vapor;
                        Real Pq, Tq, Sq;
                        const bool ok_new = EOS::REY2PTS_phase_try(rhok, e_floor, Y, ph3, Pq, Tq, Sq);
                        const Real T_new = Tq;
                        const bool ok_old = std::isfinite(ek) && EOS::REY2PTS_phase_try(rhok, ek, Y, ph3, Pq, Tq, Sq);
                        PsCounters& pcf = ps_counters();
                        const char* kind = nullptr;
                        if (!ok_new) {
                            if (ok_old) { ++pcf.floor_noroot_made[ph-1]; kind = "made rootless"; }
                            else        { ++pcf.floor_noroot_in[ph-1];   kind = "input already rootless"; }
                        } else if (tfloor > Real(0.0) && T_new < tfloor * (Real(1.0) - Real(1.0e-9))) {
                            ++pcf.floor_below_tgt[ph-1]; kind = "root below the temperature floor";
                        }
                        if (kind != nullptr) {
                            //  The energy the floor adds, per volume, against
                            //  the cell's total energy per volume before it.
                            const Real dE = mk * (e_floor - ek);
                            pcf.floor_dE_sum += dE;
                            const Real rel = dE / std::max(std::abs(U(i,j,k, UEDEN)), Real(1.0e-300));
                            if (rel > pcf.floor_dE_rel_max) pcf.floor_dE_rel_max = rel;
                        }
                        static int n_printed = 0;
                        if (kind != nullptr && n_printed < 20) {
                            ++n_printed;
                            amrex::AllPrint() << std::setprecision(10)
                                << "[PS-FLOORROOT] " << where << (vbx.contains(amrex::IntVect(AMREX_D_DECL(i,j,k))) ? " valid" : " ghost")
                                << " cell (" << i << "," << j << "," << k << ") slot " << ph << (is_host ? " host" : " minority")
                                << " (" << ((ph == 1) ? "liquid" : "vapour") << " branch): " << kind
                                << "; alpha_k " << alk << " m_k " << mk
                                << " rho_k " << rhok << " e_k " << ek << " -> " << e_floor
                                << "; energy added " << mk * (e_floor - ek) << " J/m3, the cell's total " << U(i,j,k, UEDEN)
                                << (ok_new ? " T " : "") ;
                            if (ok_new) amrex::AllPrint() << T_new;
                            amrex::AllPrint() << "\n";
                        }
                    }
#endif
                    U(i,j,k, ue) = mk * (e_floor + kesp);
                    floored = true;
                }
            }
            if (floored) {
                U(i,j,k, UEDEN) = U(i,j,k, UE1) + U(i,j,k, UE2);
                U(i,j,k, UEINT) = U(i,j,k, UEDEN) - Real(0.5) * p2 / rho_mix;
            }
        });
    }
#if !defined(AMREX_USE_GPU)
    {   //  Follow-up 31, step 2: this call's counts, per rank, when non-zero.
        PsCounters& pcf = ps_counters();
        const long n = pcf.floor_noroot_in[0] + pcf.floor_noroot_in[1] + pcf.floor_noroot_made[0]
                     + pcf.floor_noroot_made[1] + pcf.floor_below_tgt[0] + pcf.floor_below_tgt[1];
        if (n > 0) {
            amrex::AllPrint() << "[PS-FLOORROOT] rank " << amrex::ParallelDescriptor::MyProc()
                << ": floored phases with no root on the slot's branch, input already rootless (liq,vap) = "
                << pcf.floor_noroot_in[0] << "," << pcf.floor_noroot_in[1]
                << "  made rootless by the floor (liq,vap) = "
                << pcf.floor_noroot_made[0] << "," << pcf.floor_noroot_made[1]
                << "  root below the temperature floor (liq,vap) = "
                << pcf.floor_below_tgt[0] << "," << pcf.floor_below_tgt[1]
                << "  energy added " << pcf.floor_dE_sum << " J/m3 summed over cells, largest share of a cell's total "
                << pcf.floor_dE_rel_max << "  (" << ps_floor_where() << ")\n";
            for (int s = 0; s < 2; ++s) { pcf.floor_noroot_in[s] = 0; pcf.floor_noroot_made[s] = 0; pcf.floor_below_tgt[s] = 0; }
            pcf.floor_dE_sum = 0.0; pcf.floor_dE_rel_max = 0.0;
        }
    }
#endif
}

#endif // USE_PS_HYDRO
#endif // PS_FLOORS_H
