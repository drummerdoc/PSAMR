// =====================================================================
//  hem_pr_state.H — Peng-Robinson thermodynamic state machinery on top
//  of hem_saturation_amrex.H.  Per-mass SI units in and out (rho
//  [kg/m^3], P [Pa], e [J/kg], s [J/(kg K)], h [J/kg], c [m/s]);
//  ideal-gas c_p^ig/R is a NASA 7-coefficient polynomial in T.
//
//  Entries: pureParams2 (a, a', a'', b); ideal-gas integrals per mole;
//  departureFunctions; state_from_T_v (closed form, with the spinodal
//  extension); state_from_T_P / _metastable; Psat; satStateL/V;
//  state_from_T_x (two-phase, equilibrium sound speed); classify_T_rho;
//  state_from_P_rho; state_from_rho_e (auto-detect); state_from_rho_e_
//  phase[_try] (branch-locked); state_from_P_s.
//
//  Contract (docs/MODEL_AND_ALGORITHM.md §7.2): the (rho,e)->T
//  inversions are bracket-or-refuse on [T_MIN, T_MAX] = [1, 5000] K.
//  e_PR(T) at fixed molar volume is monotone in T, so a sign change over
//  the bracket is necessary and sufficient for a root; no sign change is
//  a verdict ("this (rho,e) is not a state on this branch"), reported by
//  the _try entry and an unconditional abort elsewhere.  No state is
//  manufactured: the only floors are the covolume fence and the positive
//  pressure floor in state_from_T_v, both counted under PSAMR_PS_DIAG.
//
//  All entries are AMREX_GPU_HOST_DEVICE.  The HEM_NO_AMREX shim from
//  hem_saturation_amrex.H is inherited.  Dial: PSAMR.ps_strict_eos (0),
//  read by strict() below (PSAMR_PS_DIAG host builds only).
// =====================================================================
#pragma once

#include "pr_edge.H"   // the branch-edge table (startup), read by state_from_T_v
#include "hem_saturation_amrex.H"
#if !defined(HEM_NO_AMREX)
#include "../../Utils/hem_devfail.H"   // the device failure channel (follow-up 29)
#endif
#if defined(PSAMR_PS_DIAG) && !defined(HEM_NO_AMREX)
#include <AMReX_ParmParse.H>
#include <AMReX_Print.H>
#include <string>
#endif
#include <cmath>

//  GPU review item I: the build option PS_EOS_NOINLINE=TRUE (Exec/Make.PSAMR)
//  compiles the two (rho,e) inversions, state_from_rho_e and
//  state_from_rho_e_phase_try, as out-of-line device functions instead of
//  inlining them at every call site.  Default off (inlined, as before).
//  No effect on CPU builds.
#if (defined(AMREX_USE_CUDA) || defined(AMREX_USE_HIP)) && defined(PSAMR_EOS_NOINLINE)
#define PS_EOS_NOINLINE __noinline__
#else
#define PS_EOS_NOINLINE
#endif

namespace hem {

// ---------------------------------------------------------------------
//  Floor census (PSAMR_PS_DIAG host builds).  Counts every repair and
//  refusal in this file so the [PS-FLOOR] line can be read to zero: the
//  1 K Newton-iterate clamp, Newton non-convergence (branch-locked and
//  phase-detect sites separately), the P_pos_floor substitution, and the
//  no-root verdicts.  In-use pressure floors and bracket-end probe floors
//  are counted apart: the probe at T_MIN = 1 K has negative PR pressure at
//  liquid-like densities by construction, so counting it as a floor in
//  use would make the census line unable to reach zero.
// ---------------------------------------------------------------------
#if defined(PSAMR_PS_DIAG) && !defined(AMREX_USE_GPU)
namespace floor_census {
inline long& n_T_clamp()   { static long n = 0; return n; }
inline long& n_T_nonconv() { static long n = 0; return n; }   // branch-locked site
inline long& n_T_nonconv_det() { static long n = 0; return n; } // phase-detect site
inline long& n_P_floor()   { static long n = 0; return n; }   // floors on states in use
inline long& n_P_floor_probe() { static long n = 0; return n; } // floors inside bracket-end probes
inline long& n_noroot_lo() { static long n = 0; return n; }
inline long& n_noroot_hi() { static long n = 0; return n; }
inline long& n_calls()     { static long n = 0; return n; }
inline void  reset() { n_T_clamp()=0; n_T_nonconv()=0; n_T_nonconv_det()=0; n_P_floor()=0; n_P_floor_probe()=0; n_calls()=0; n_noroot_lo()=0; n_noroot_hi()=0; }
}
// PSAMR.ps_strict_eos (0): bitmask turning repairs into aborts on first
// occurrence, printing the EOS input for reproduction with probe_pr.
//   1  Newton non-convergence at the branch-locked site (a missing root)
//   2  P_pos_floor substitution (the solve succeeded; its P was overridden)
//   4  the 1 K Newton-iterate clamp (an iteration-level step limiter)
//   8  Newton non-convergence at the phase-detect site
// Bits 1 and 2 are different failures: a missing root versus a correct
// answer being overridden.  Off by default because the floors it traps
// are counted, and the census is the acceptance instrument.
inline int& strict_level() { static int v = -1; return v; }
inline int  strict() {
    if (strict_level() < 0) {
        int t = 0; amrex::ParmParse pp("PSAMR");
        pp.query("ps_strict_eos", t); strict_level() = t;
    }
    return strict_level();
}
inline void strict_abort(const char* site, const char* what, double rho,
                         double e, double T, int phase)
{
    amrex::Print() << "\n[PS-STRICT] ABORT -- silent EOS repair at: " << site
                   << "\n  EOS INPUT : rho = " << rho << " kg/m^3"
                   << "   e = " << e << " J/kg"
                   << "   phase = " << (phase == 1 ? "LIQUID" : (phase == 2 ? "VAPOR" : "UNKNOWN (see Backtrace.0 for the branch-locked caller)"))
                   << "\n  T at failure = " << T << " K"
                   << "\n  Reproduce   : echo \"" << rho << " " << e
                   << " 1.0 0.0\" | ./probe_pr"
                   << "\n  WHAT       : " << what
                   << "\n  Fix the DATA GOING IN, not the repair.\n\n";
    amrex::Abort("PS-STRICT: silent EOS repair (PSAMR.ps_strict_eos)");
}
#define PS_CENSUS(x) (++hem::floor_census::x())
#else
#define PS_CENSUS(x) ((void)0)
#endif

//  Unconditional no-root reporter.  A (rho,e) that no temperature on the
//  requested branch reproduces is a data defect, not a numerical one, so
//  it stops the run in every build: no dial, no clamp, no substitution.
//  Reached from device-annotated code: on the device it traps without
//  the host-only diagnostic print.
#if !defined(HEM_NO_AMREX) && !defined(AMREX_USE_GPU)
//  Host-only diagnostic slot (instrument, 30 Nov 2026): the cell (i, j, k)
//  and level the caller is working on, set by the per-cell drivers that
//  know it (ps_augment_primitives sets the cell, construct_hydro_source
//  the level) and printed by the no-root abort below, which has no other
//  way to name its cell.  -1 = unset.
namespace hem_diag {
    inline thread_local int cell[4] = {-1, -1, -1, -1};   // i, j, k, level
    inline thread_local const char* site = "unset";        // the caller that set the cell
    inline thread_local int extra[2] = {-1, -1};           // the face solve: direction, side (0 = the left edge, 1 = the right edge)
    inline void set(int i, int j, int k, const char* s, int d = -1, int side = -1)
    { cell[0] = i; cell[1] = j; cell[2] = k; site = s; extra[0] = d; extra[1] = side; }
}
#endif
AMREX_GPU_HOST_DEVICE inline void
ps_eos_noroot(const char* what, double rho, double e,
              double e_bound, double T_bound, int phase)
{
#if !defined(HEM_NO_AMREX)
    AMREX_IF_ON_DEVICE((
        amrex::ignore_unused(what, rho, e, e_bound, T_bound, phase);
#if defined(AMREX_USE_CUDA)
        hem::devfail::record(rho, e, e_bound, phase);   // amrex::Abort below is a no-op under NDEBUG
#endif
        amrex::Abort();
    ))
    AMREX_IF_ON_HOST((
    amrex::AllPrint() << "\n[PS-EOS] NO ROOT -- this (rho,e) is not a state.\n"
#if !defined(AMREX_USE_GPU)
        << "  caller's cell (i,j,k) = (" << hem_diag::cell[0] << "," << hem_diag::cell[1] << "," << hem_diag::cell[2] << ")  level " << hem_diag::cell[3] << "  (-1 = unset)\n"
        << "  set by: " << hem_diag::site
        << (hem_diag::extra[0] >= 0 ? (hem_diag::extra[1] == 0 ? " -- direction " : " -- direction ") : "")
        << (hem_diag::extra[0] >= 0 ? std::to_string(hem_diag::extra[0]) : std::string(""))
        << (hem_diag::extra[0] >= 0 ? (hem_diag::extra[1] == 0 ? ", the LEFT edge (the high edge of the cell one lower along the direction); (i,j,k) is the face's nodal index" : ", the RIGHT edge (the low edge of the cell (i,j,k)); (i,j,k) is the face's nodal index") : "")
        << "\n"
#else
        //  The host pass of a GPU build (AMREX_USE_GPU, RDC) compiles this
        //  branch too, but hem_diag is a host-only instrument (not declared
        //  here, above) and the host side of a device build never calls
        //  ps_eos_noroot through a path that set it, so there is no cell to
        //  name; the message below still gives rho, e and the branch.
#endif
                   << "  " << what << "\n"
                   << "  rho = " << rho << " kg/m^3    e = " << e << " J/kg"
                   << "    branch = " << (phase == 1 ? "LIQUID" : "VAPOR") << "\n"
                   << "  reachable bound at T = " << T_bound << " K is e = "
                   << e_bound << " J/kg  (gap " << (e - e_bound) << ")\n"
                   << "  Reproduce: echo \"" << rho << " " << e
                   << " 1.0 0.0\" | ./probe_pr\n"
                   << "  Fix the data going in.  The EOS will not invent a state.\n\n";
    amrex::Abort("PS-EOS: (rho,e) has no root on the requested branch");
    ))
#else
    (void)what; (void)rho; (void)e; (void)e_bound; (void)T_bound; (void)phase;
#endif
}

// ---------------------------------------------------------------------
//  Fluid description: PR cubic + molar mass + ideal-gas c_p^ig + optional
//  Peneloux volume translation v_real = v_PR + c_shift (Peneloux et al.
//  1982): P, e, s, c_v, c_p unchanged at corresponding states;
//  rho_real = M/(v_PR + c_shift); h_real = h_PR + P c_shift / M per mass;
//  c^2 = -(v_real^2/M) gamma (dP/dv)_T.  c_shift = 0 is untranslated PR.
// ---------------------------------------------------------------------
struct PRFluid {
    PR          pr;          // PR EOS struct (Tc, Pc, omega, kappa)
    amrex::Real M;           // molar mass [kg/mol]
    amrex::Real a_cp[5];     // c_p^ig / R = sum a_i T^i ,  i = 0..4
    amrex::Real c_shift;     // Peneloux volume shift [m^3/mol]; 0 disables.

    AMREX_GPU_HOST_DEVICE
    static PRFluid make(amrex::Real Tc, amrex::Real Pc, amrex::Real omega,
                        amrex::Real M_kg_per_mol,
                        amrex::Real a0, amrex::Real a1,
                        amrex::Real a2, amrex::Real a3, amrex::Real a4,
                        amrex::Real c_shift_in = amrex::Real(0))
    {
        PRFluid f{};
        f.pr      = PR::make(Tc, Pc, omega);
        f.M       = M_kg_per_mol;
        f.a_cp[0] = a0;
        f.a_cp[1] = a1;
        f.a_cp[2] = a2;
        f.a_cp[3] = a3;
        f.a_cp[4] = a4;
        f.c_shift = c_shift_in;
        return f;
    }
};

// Convenience: convert between PR molar volume and per-mass density.
AMREX_GPU_HOST_DEVICE
inline amrex::Real rho_from_v_PR(const PRFluid& f, amrex::Real v_PR) {
    return f.M / (v_PR + f.c_shift);
}
AMREX_GPU_HOST_DEVICE
inline amrex::Real v_PR_from_rho(const PRFluid& f, amrex::Real rho) {
    return f.M/rho - f.c_shift;
}

// ---------------------------------------------------------------------
//  Phase classification used by state inversions.
// ---------------------------------------------------------------------
enum class Phase3 { Liquid, Vapor, TwoPhase };

// ---------------------------------------------------------------------
//  Full thermodynamic state, per mass.
// ---------------------------------------------------------------------
struct State {
    amrex::Real T;     // temperature             [K]
    amrex::Real P;     // pressure                [Pa]
    amrex::Real rho;   // density                 [kg/m^3]
    amrex::Real e;     // specific internal energy [J/kg]
    amrex::Real s;     // specific entropy        [J/(kg.K)]
    amrex::Real h;     // specific enthalpy       [J/kg]
    amrex::Real c;     // sound speed             [m/s]
    amrex::Real x;     // vapor mass fraction (0=L, 1=V; in two-phase 0<x<1)
    Phase3      phase;
};

// =====================================================================
//  Ideal-gas helpers (per mole; differences are what enter physics)
// =====================================================================
AMREX_GPU_HOST_DEVICE
inline amrex::Real cp_ig_over_R(const PRFluid& f, amrex::Real T) {
    return f.a_cp[0] + T*(f.a_cp[1]
         + T*(f.a_cp[2] + T*(f.a_cp[3] + T*f.a_cp[4])));
}

// h_ig(T)/R = a0 T + a1 T^2/2 + a2 T^3/3 + a3 T^4/4 + a4 T^5/5
AMREX_GPU_HOST_DEVICE
inline amrex::Real h_ig_per_mole(const PRFluid& f, amrex::Real T) {
    return R_gas*T*(f.a_cp[0] + T*(f.a_cp[1]*amrex::Real(0.5)
         + T*(f.a_cp[2]*amrex::Real(1.0/3.0)
         + T*(f.a_cp[3]*amrex::Real(0.25)
         + T*f.a_cp[4]*amrex::Real(0.2)))));
}

AMREX_GPU_HOST_DEVICE
inline amrex::Real e_ig_per_mole(const PRFluid& f, amrex::Real T) {
    return h_ig_per_mole(f, T) - R_gas*T;
}

// s_ig(T, v_m)/R = a0 ln T + a1 T + a2 T^2/2 + a3 T^3/3 + a4 T^4/4
//                  - ln T + ln v_m  + const
//                = (a0-1) ln T + a1 T + ... + ln v_m + const
AMREX_GPU_HOST_DEVICE
inline amrex::Real s_ig_per_mole(const PRFluid& f, amrex::Real T,
                                 amrex::Real v_m)
{
    amrex::Real lnT = std::log(T);
    amrex::Real lnv = std::log(v_m);
    amrex::Real I = (f.a_cp[0] - amrex::Real(1))*lnT
                  + T*(f.a_cp[1]
                  + T*(f.a_cp[2]*amrex::Real(0.5)
                  + T*(f.a_cp[3]*amrex::Real(1.0/3.0)
                  + T*f.a_cp[4]*amrex::Real(0.25))));
    return R_gas*(I + lnv);
}

AMREX_GPU_HOST_DEVICE
inline amrex::Real cv_ig_over_R(const PRFluid& f, amrex::Real T) {
    return cp_ig_over_R(f, T) - amrex::Real(1);
}

// =====================================================================
//  Extended PR parameters: a(T), da/dT, d2a/dT2, b
// =====================================================================
AMREX_GPU_HOST_DEVICE
inline void pureParams2(const PR& e, amrex::Real T,
                        amrex::Real& a, amrex::Real& dadT,
                        amrex::Real& d2adT2, amrex::Real& b)
{
    amrex::Real Tc = e.Tc, kappa = e.kappa;
    amrex::Real sqTTc   = std::sqrt(T*Tc);
    amrex::Real sqrt_a  = amrex::Real(1) + kappa*(amrex::Real(1) - std::sqrt(T/Tc));
    amrex::Real alpha   = sqrt_a*sqrt_a;
    amrex::Real ac      = PR_Omega_a * R_gas*R_gas * Tc*Tc / e.Pc;

    a       = ac * alpha;
    dadT    = ac * (-kappa * sqrt_a / sqTTc);

    // d2alpha/dT2 = (kappa/(2T)) * (kappa/Tc + sqrt_alpha / sqrt(T Tc))
    amrex::Real d2alpha = (kappa/(amrex::Real(2)*T))
                        * (kappa/Tc + sqrt_a/sqTTc);
    d2adT2  = ac * d2alpha;

    b = PR_Omega_b * R_gas * Tc / e.Pc;
}

// =====================================================================
//  PR departure functions (per mole)
//      L(v) = ln[(v + (1+sqrt 2) b) / (v + (1-sqrt 2) b)]
//      e_dep  = -(a - T a') L / (2 sqrt 2 b)
//      s_dep  =  R ln((v-b)/v) + a' L / (2 sqrt 2 b)
//      cv_dep =  T a'' L / (2 sqrt 2 b)
// =====================================================================
//  departure_from_params: the departure functions from parameters the
//  caller already has (pureParams2 at the same T); v_m fenced as below.
//  state_from_T_v uses it so one forward state builds a, b once.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void departure_from_params(amrex::Real T, amrex::Real v_m,
                           amrex::Real a, amrex::Real dadT, amrex::Real d2adT2,
                           amrex::Real b,
                           amrex::Real& e_dep, amrex::Real& s_dep,
                           amrex::Real& cv_dep)
{
    // Covolume fence: PR is defined only for v_m > b (rho < M/b ~ 1650
    // kg/m3 for CO2).  A per-phase density rho_k = m_k/alpha_k can pass
    // the pole transiently; without the fence log((v_m-b)/v_m) is NaN and
    // the T solve is lost.  The fence keeps the state finite so the
    // validator can see and count it.  Same fence in state_from_T_v
    // (idempotent: a fenced v_m passes unchanged).
    v_m = amrex::max(v_m, b * amrex::Real(1.000001));

    amrex::Real L = std::log((v_m + PR_sigma1*b)/(v_m + PR_sigma2*b));
    amrex::Real K = amrex::Real(1) / (PR_sdiff * b);

    e_dep  = -(a - T*dadT) * L * K;
    s_dep  =  R_gas * std::log((v_m - b)/v_m) + dadT * L * K;
    cv_dep =  T * d2adT2 * L * K;
}

AMREX_GPU_HOST_DEVICE
inline void departureFunctions(const PRFluid& f, amrex::Real T, amrex::Real v_m,
                               amrex::Real& e_dep, amrex::Real& s_dep,
                               amrex::Real& cv_dep)
{
    amrex::Real a, dadT, d2adT2, b;
    pureParams2(f.pr, T, a, dadT, d2adT2, b);
    departure_from_params(T, v_m, a, dadT, d2adT2, b, e_dep, s_dep, cv_dep);
}

// =====================================================================
//  pr_edge_march — the spinodal edge of the requested branch at T: the
//  volume where (dP/drho)_T first falls to csq_floor marching up from
//  the deep liquid (first crossing: liquid edge; second crossing, coming
//  back above the floor: vapour edge).  Query-independent, fluid-agnostic
//  (the local cubic only).  Returns -1 when no edge is found.  Called on
//  every forward evaluation until the startup table (pr_edge.H) is
//  filled, and by that table's fill.
// =====================================================================
AMREX_GPU_HOST_DEVICE
inline amrex::Real pr_edge_march(const PRFluid& f, amrex::Real T, amrex::Real a, amrex::Real b,
                                 bool want_liq)
{
    const amrex::Real csq_floor = amrex::Real(2500.0);
    auto dpdv_at = [&](amrex::Real vv) {
        amrex::Real Dv = vv*vv + amrex::Real(2)*b*vv - b*b;
        return -R_gas*T/((vv-b)*(vv-b)) + amrex::Real(2)*a*(vv+b)/(Dv*Dv);
    };
    auto dPdrho_at = [&](amrex::Real vv) {                 // (dP/drho)_T, Peneloux-aware
        amrex::Real vr = vv + f.c_shift;
        return -vr*vr / f.M * dpdv_at(vv);
    };
    amrex::Real vprev = b * amrex::Real(1.05);
    bool above_prev   = (dPdrho_at(vprev) > csq_floor);    // true (deep liquid stiff)
    amrex::Real v_edge = amrex::Real(-1.0);
    bool have_liq_edge = false;
    for (int it = 0; it < 200; ++it) {
        amrex::Real vn    = vprev * amrex::Real(1.25);
        bool above        = (dPdrho_at(vn) > csq_floor);
        if (above_prev && !above && !have_liq_edge) {      // 1st crossing: liquid edge
            amrex::Real lo = vprev, hi = vn;
            for (int b2 = 0; b2 < 34; ++b2) {
                amrex::Real m = amrex::Real(0.5)*(lo+hi);
                if (dPdrho_at(m) > csq_floor) lo = m; else hi = m;
            }
            have_liq_edge = true;
            if (want_liq) { v_edge = hi; break; }          // liquid: done
        } else if (!above_prev && above && have_liq_edge) {// 2nd crossing: vapor edge
            amrex::Real lo = vprev, hi = vn;
            for (int b2 = 0; b2 < 34; ++b2) {
                amrex::Real m = amrex::Real(0.5)*(lo+hi);
                if (dPdrho_at(m) > csq_floor) hi = m; else lo = m;
            }
            if (!want_liq) { v_edge = hi; }                // vapor: this is the edge
            break;
        }
        vprev = vn; above_prev = above;
    }
    return v_edge;
}

// =====================================================================
//  state_from_T_v — closed-form single-phase PR state at (T, v_m) on the
//  requested branch; no iteration.  c^2 = -v^2 gamma (dP/dv)_T / M.
//  Past the branch's spinodal edge the pressure is continued monotonically
//  (below); below P_pos_floor it is floored.  probe=true marks a
//  bracket-end evaluation so its floors are censused separately.
// =====================================================================
AMREX_GPU_HOST_DEVICE
inline State state_from_T_v(const PRFluid& f, amrex::Real T, amrex::Real v_m,
                            Phase3 phase = Phase3::Vapor,
                            bool probe = false,   // true = bracket-end probe
                            //  Optional partials for an analytic Jacobian
                            //  (hem_relax_x3f.H): (dP/dv)_T after the spinodal
                            //  extension, (dP/dT)_v of the raw cubic, and the
                            //  raw-cubic P (for (de/dv)_T = T (dP/dT)_v - P_raw).
                            amrex::Real* dPdv_T_out = nullptr,
                            amrex::Real* dPdT_v_out = nullptr,
                            amrex::Real* P_raw_out  = nullptr,
                            int*         extended_out = nullptr,   // 1 = past the branch edge
                            //  The pressure after the spinodal extension and BEFORE the
                            //  positive floor below: what the pressure projection
                            //  (hem::ps_pressure_project_cell) balances, so that a liquid
                            //  in tension is seen at its own pressure.  Equal to State::P
                            //  wherever the floor is inert.
                            amrex::Real* P_nofloor_out = nullptr,
                            //  The departure part of c_v per mole (cv_dep of
                            //  departureFunctions at the same (T, v_m)).
                            amrex::Real* cv_dep_out = nullptr)
{
    if (extended_out) *extended_out = 0;
    amrex::Real a, dadT, d2adT2, b;
    pureParams2(f.pr, T, a, dadT, d2adT2, b);

    // Covolume fence (see departureFunctions): keeps R T/(v_m-b), dP/dv
    // and c finite and consistent with the fenced departure functions.
    v_m = amrex::max(v_m, b * amrex::Real(1.000001));

    // PR pressure and its isothermal volume derivative (raw cubic).
    amrex::Real D    = v_m*v_m + amrex::Real(2)*b*v_m - b*b;     // (v+s1 b)(v+s2 b)
    amrex::Real P    = R_gas*T/(v_m - b) - a/D;
    amrex::Real dPdv_T = -R_gas*T/((v_m-b)*(v_m-b))
                       + amrex::Real(2)*a*(v_m+b)/(D*D);
    if (P_raw_out) *P_raw_out = P;

    // -------- Spinodal extension ---------------------------------------
    //  Inside the dome the PR cubic has a van der Waals loop where
    //  (dP/drho)_T < 0: anti-restoring pressure and imaginary sound speed,
    //  which amplifies per-phase pressure noise into blow-up when a
    //  two-phase solver drives a phase past its spinodal.  The requested
    //  branch is continued monotonically past its edge: beyond the density
    //  where (dP/drho)_T falls to csq_floor, P is linear in rho with that
    //  slope, so P is C1 and c real.  States before the edge are untouched
    //  byte for byte.  One upward march from deep liquid crosses the floor
    //  twice (liquid edge, then vapour edge), query-independent, so the
    //  extension is consistent between cells.  Only the local cubic is
    //  used: fluid-agnostic.
    if (T < f.pr.Tc) {                       // no loop above Tc
        const amrex::Real csq_floor = amrex::Real(2500.0);     // (dP/drho)_T floor, (m/s)^2
        const bool want_liq = (phase == Phase3::Liquid);
        //  The branch edge: from the startup table (pr_edge.H) when it is
        //  initialised, else by the march below (the same function fills
        //  the table).
        amrex::Real v_edge = amrex::Real(-1.0);
        {
            double ve = 0.0;
            if (pr_edge::lookup(double(T), want_liq, ve)) v_edge = amrex::Real(ve);
            else v_edge = pr_edge_march(f, T, a, b, want_liq);
        }
        auto p_at = [&](amrex::Real vv) {
            amrex::Real Dv = vv*vv + amrex::Real(2)*b*vv - b*b;
            return R_gas*T/(vv-b) - a/Dv;
        };
        // Extend only if the query lies PAST the requested phase's edge.
        if (v_edge > amrex::Real(0.0)) {
            const bool past = want_liq ? (v_m > v_edge)        // liquid: lower density
                                       : (v_m < v_edge);       // vapor : higher density
            if (past) {
                if (extended_out) *extended_out = 1;
                const amrex::Real rho_q = f.M / (v_m   + f.c_shift);
                const amrex::Real rho_e = f.M / (v_edge + f.c_shift);
                P      = p_at(v_edge) + csq_floor * (rho_q - rho_e);   // monotone in rho
                // slope in v for the sound speed: (dP/dv)_T = -M/v_real^2 * csq_floor
                dPdv_T = -f.M / ((v_m+f.c_shift)*(v_m+f.c_shift)) * csq_floor;
            }
        }
    }
    // -------------------------------------------------------------------

    // departure functions
    amrex::Real e_dep, s_dep, cv_dep;
    departure_from_params(T, v_m, a, dadT, d2adT2, b, e_dep, s_dep, cv_dep);
    if (cv_dep_out) *cv_dep_out = cv_dep;

    // ideal-gas part (per mole)
    amrex::Real e_ig = e_ig_per_mole(f, T);
    amrex::Real s_ig = s_ig_per_mole(f, T, v_m);
    amrex::Real cv_ig = R_gas * cv_ig_over_R(f, T);

    // totals (per mole).  h uses the (possibly regularized) pressure.
    amrex::Real e_mol  = e_ig + e_dep;
    amrex::Real s_mol  = s_ig + s_dep;
    amrex::Real h_mol  = e_mol + P*v_m;
    amrex::Real cv_mol = cv_ig + cv_dep;

    // single-phase sound speed (uses v_real^2 prefactor with Peneloux shift).
    // dPdv_T is the regularized isothermal slope (capped negative in the loop).
    amrex::Real dPdT_v =  R_gas/(v_m-b) - dadT/D;
    if (dPdv_T_out) *dPdv_T_out = dPdv_T;
    if (dPdT_v_out) *dPdT_v_out = dPdT_v;

    // c_p - c_v = -T (dP/dT)^2 / (dP/dv)_T
    amrex::Real cp_mol = cv_mol - T*dPdT_v*dPdT_v / dPdv_T;
    amrex::Real gamma  = cp_mol / cv_mol;

    // (dP/drho)_s = -v_real^2 gamma (dP/dv)_T / M ; v_real = v_PR + c_shift.
    // dv_real/dv_PR = 1, so (dP/dv)_T is identical in either variable.
    amrex::Real v_real = v_m + f.c_shift;
    amrex::Real csq    = -v_real*v_real * gamma * dPdv_T / f.M;
    amrex::Real c_snd  = (csq > amrex::Real(0)) ? std::sqrt(csq) : amrex::Real(0);

    // Peneloux: h_real = h_PR + P * c_shift  (per mole)
    amrex::Real h_mol_real = h_mol + P*f.c_shift;

    // Positive per-phase pressure floor.  The spinodal extension can
    // return a large negative P for a phase driven far past its edge (a
    // "liquid" at mixture-vapour density in a dilute slug); a negative
    // per-phase P would disable the mixture rule a1 P1 + a2 P2 slug-wide.
    // The floor keeps the rule active (the phase's tiny volume fraction
    // weights it negligibly) and is inert on every state with P above
    // 0.01 bar.  Counted; bit 2 of ps_strict_eos traps it.
    constexpr amrex::Real P_pos_floor = amrex::Real(1.0e3);   // 0.01 bar
    if (P_nofloor_out) *P_nofloor_out = P;
    if (!(P > P_pos_floor)) {
        P = P_pos_floor;
        if (probe) { PS_CENSUS(n_P_floor_probe); } else { PS_CENSUS(n_P_floor); }
#if defined(PSAMR_PS_DIAG) && !defined(AMREX_USE_GPU)
        if ((hem::strict() & 2))
            hem::strict_abort("P floored to P_pos_floor (0.01 bar)",
                "the EOS SOLVED; its pressure was simply below 0.01 bar and was overridden",
                double(f.M/v_real), double(e_mol/f.M), double(T),
                (phase == Phase3::Liquid) ? 1 : 2);
#endif
    }

    State st;
    st.T     = T;
    st.P     = P;
    st.rho   = f.M / v_real;
    st.e     = e_mol / f.M;            // e unchanged
    st.s     = s_mol / f.M;            // s unchanged
    st.h     = h_mol_real / f.M;       // h shifted
    st.c     = c_snd;
    st.x     = (phase == Phase3::Vapor) ? amrex::Real(1) : amrex::Real(0);
    st.phase = phase;
    return st;
}

// =====================================================================
//  e_from_T_v — specific internal energy only, bitwise equal to
//  state_from_T_v(f, T, v_m, ...).e: e depends on (T, v_m) through the
//  ideal-gas part and the (fenced) departure function, never on the
//  spinodal extension, which only reshapes P and c.  For iterations that
//  need only e; the full state_from_T_v runs the spinodal march below Tc.
// =====================================================================
AMREX_GPU_HOST_DEVICE
inline amrex::Real e_from_T_v(const PRFluid& f, amrex::Real T, amrex::Real v_m)
{
    amrex::Real e_dep, s_dep, cv_dep;
    departureFunctions(f, T, v_m, e_dep, s_dep, cv_dep);
    return (e_ig_per_mole(f, T) + e_dep) / f.M;
}

// =====================================================================
//  state_from_T_P -- solve cubic, pick requested phase root
// =====================================================================
AMREX_GPU_HOST_DEVICE
inline State state_from_T_P(const PRFluid& f,
                            amrex::Real T, amrex::Real P, Phase3 phase)
{
    amrex::Real a, dadT, d2adT2, b;
    pureParams2(f.pr, T, a, dadT, d2adT2, b);
    amrex::Real A = a*P / (R_gas*R_gas*T*T);
    amrex::Real B = b*P / (R_gas*T);
    amrex::Real roots[3];
    int nroots = solveCubicRoots(A, B, roots);

    amrex::Real zL, zV;
    selectPhysicalRoots(roots, nroots, B, zL, zV);
    amrex::Real Z = (phase == Phase3::Vapor) ? zV : zL;
    amrex::Real v_m = Z*R_gas*T / P;
    return state_from_T_v(f, T, v_m, phase);
}


// =====================================================================
//  state_from_T_P_ig — ideal-gas state at (T, P), the fallback when the
//  requested PR branch has no real root at (T, P) (vapour at 270 K,
//  100 bar, say).  Uses the same ideal-gas helpers and reference frame
//  as state_from_T_v, so e, h, s are continuous with PR near ideal-gas
//  conditions.
// =====================================================================
AMREX_GPU_HOST_DEVICE
inline State state_from_T_P_ig(const PRFluid& f,
                                amrex::Real T, amrex::Real P,
                                Phase3 phase = Phase3::Vapor)
{
    // Ideal-gas molar volume: v_m = R T / P
    amrex::Real v_m = R_gas * T / P;
    amrex::Real rho = f.M / v_m;   // no Peneloux shift for ideal gas

    amrex::Real e_mol = e_ig_per_mole(f, T);
    amrex::Real s_mol = s_ig_per_mole(f, T, v_m);
    amrex::Real h_mol = e_mol + P * v_m;   // h = e + P v = e + R T for ideal gas

    amrex::Real cv_mol = R_gas * cv_ig_over_R(f, T);
    amrex::Real cp_mol = cv_mol + R_gas;   // cp - cv = R for ideal gas
    amrex::Real gamma  = cp_mol / cv_mol;

    amrex::Real c_snd = std::sqrt(gamma * P / rho);

    State st;
    st.T     = T;
    st.P     = P;
    st.rho   = rho;
    st.e     = e_mol / f.M;
    st.s     = s_mol / f.M;
    st.h     = h_mol / f.M;
    st.c     = c_snd;
    st.x     = (phase == Phase3::Vapor) ? amrex::Real(1) : amrex::Real(0);
    st.phase = phase;
    return st;
}


// =====================================================================
//  state_from_T_P_metastable — state_from_T_P when the requested branch
//  has a real PR root at (T, P); otherwise the ideal-gas state as the
//  metastable extrapolation of the absent branch.  With three real roots
//  both branches exist; with one, it is assigned to liquid when its
//  volume lies below the midpoint of b and R T / P.
// =====================================================================
AMREX_GPU_HOST_DEVICE
inline State state_from_T_P_metastable(const PRFluid& f,
                                        amrex::Real T, amrex::Real P,
                                        Phase3 phase)
{
    amrex::Real a, dadT, d2adT2, b;
    pureParams2(f.pr, T, a, dadT, d2adT2, b);
    amrex::Real A = a*P / (R_gas*R_gas*T*T);
    amrex::Real B = b*P / (R_gas*T);
    amrex::Real roots[3];
    int nroots = solveCubicRoots(A, B, roots);

    if (nroots == 3) {
        return state_from_T_P(f, T, P, phase);
    }

    // One real root (roots[0] by solveCubicRoots convention).
    amrex::Real Z_single = roots[0];
    amrex::Real v_single = Z_single * R_gas * T / P;

    const bool single_is_liquid = (v_single < amrex::Real(0.5) * (b + R_gas*T/P));

    const bool requested_is_liquid = (phase == Phase3::Liquid);
    const bool requested_matches   = (single_is_liquid == requested_is_liquid);

    if (requested_matches) {
        return state_from_T_v(f, T, v_single, phase);
    }

    return state_from_T_P_ig(f, T, P, phase);
}

// =====================================================================
//  Psat(T) — saturation pressure by Newton on
//  h(P) = lnphi_L(T,P) - lnphi_V(T,P) at fixed T, from a Wilson estimate,
//  with a one-sided finite-difference dh/dP (enough for a quadratic
//  iteration) and a 30 % step cap.
// =====================================================================
AMREX_GPU_HOST_DEVICE
inline amrex::Real Psat(const PR& e, amrex::Real T,
                        amrex::Real P_init   = amrex::Real(-1),
                        int         max_iter = 60,
                        amrex::Real tol      = amrex::Real(1e-9))
{
    amrex::Real P;
    if (P_init > amrex::Real(0) && std::isfinite(P_init)) {
        P = P_init;
    } else {
        // Wilson estimate
        P = e.Pc * std::exp(amrex::Real(5.373)*(amrex::Real(1) + e.omega)
                          * (amrex::Real(1) - e.Tc/T));
        if (P < amrex::Real(1) || !std::isfinite(P)) P = amrex::Real(1);
        if (P > e.Pc)                                 P = amrex::Real(0.95)*e.Pc;
    }

    for (int it = 0; it < max_iter; ++it) {
        amrex::Real lnphiL, lnphiV, junk;
        lnPhi(e, T, P, Phase::Liquid, lnphiL, junk);
        lnPhi(e, T, P, Phase::Vapor , lnphiV, junk);
        amrex::Real h = lnphiL - lnphiV;
        if (amrex::Math::abs(h) < tol) return P;

        amrex::Real dP = amrex::Real(1e-4) * P;
        amrex::Real lnL2, lnV2;
        lnPhi(e, T, P+dP, Phase::Liquid, lnL2, junk);
        lnPhi(e, T, P+dP, Phase::Vapor , lnV2, junk);
        amrex::Real dh_dP = ((lnL2 - lnV2) - h)/dP;

        amrex::Real step = -h/dh_dP;
        if (amrex::Math::abs(step) > amrex::Real(0.3)*P)
            step = (step > amrex::Real(0) ? amrex::Real(1) : amrex::Real(-1))
                 * amrex::Real(0.3)*P;
        P += step;
        if (P < amrex::Real(1))   P = amrex::Real(1);
        if (P > e.Pc)             P = amrex::Real(0.95)*e.Pc;
    }
    return P;
}

// =====================================================================
//  Saturated liquid / vapor states at given T
// =====================================================================
AMREX_GPU_HOST_DEVICE
inline State satStateL(const PRFluid& f, amrex::Real T, amrex::Real Psat_hint = amrex::Real(-1))
{
    amrex::Real Ps = Psat(f.pr, T, Psat_hint);
    State s = state_from_T_P(f, T, Ps, Phase3::Liquid);
    s.x = amrex::Real(0);
    return s;
}

AMREX_GPU_HOST_DEVICE
inline State satStateV(const PRFluid& f, amrex::Real T, amrex::Real Psat_hint = amrex::Real(-1))
{
    amrex::Real Ps = Psat(f.pr, T, Psat_hint);
    State s = state_from_T_P(f, T, Ps, Phase3::Vapor);
    s.x = amrex::Real(1);
    return s;
}

// =====================================================================
//  state_from_T_x — two-phase HEM state with the equilibrium sound speed.
//      1/rho = (1-x)/rho_L + x/rho_V,   e = (1-x) e_L + x e_V  (s, h alike)
//      c_e^2 = -(dPsat/dT) / (rho^2 dv/dT|_s)
//      dv/dT|_s = x v_V' + (1-x) v_L' + (v_V - v_L) dx/dT|_s
//      dx/dT|_s = -(x s_V' + (1-x) s_L') / (s_V - s_L)
//      dPsat/dT = (s_V - s_L) / (v_V - v_L)        (Clausius-Clapeyron)
//  The saturated-branch derivatives v'(T), s'(T) come from implicit
//  differentiation of P_sat(T) = P_PR(T, v_sat(T)) on each branch.
// =====================================================================
AMREX_GPU_HOST_DEVICE
inline State state_from_T_x(const PRFluid& f, amrex::Real T, amrex::Real x)
{
    if (x < amrex::Real(0)) x = amrex::Real(0);
    if (x > amrex::Real(1)) x = amrex::Real(1);

    amrex::Real Ps = Psat(f.pr, T);

    // saturated phase states (single-phase quantities at Psat)
    State Lst = state_from_T_P(f, T, Ps, Phase3::Liquid);
    State Vst = state_from_T_P(f, T, Ps, Phase3::Vapor );

    // PR molar volumes (used inside the cubic derivative formulae) and the
    // real (Peneloux-translated) molar volumes used for the mixing rule.
    amrex::Real v_real_L = f.M / Lst.rho;
    amrex::Real v_real_V = f.M / Vst.rho;
    amrex::Real v_L      = v_real_L - f.c_shift;  // PR volume - used for cubic
    amrex::Real v_V      = v_real_V - f.c_shift;

    // PR derivatives at each branch (per mole)
    amrex::Real a, dadT, d2adT2, b;
    pureParams2(f.pr, T, a, dadT, d2adT2, b);

    auto branchDeriv = [&](amrex::Real v_m,
                           amrex::Real& dvdT_sat,
                           amrex::Real& dsdT_sat)
    {
        amrex::Real D = v_m*v_m + amrex::Real(2)*b*v_m - b*b;
        amrex::Real dPdv_T = -R_gas*T/((v_m-b)*(v_m-b))
                           + amrex::Real(2)*a*(v_m+b)/(D*D);
        amrex::Real dPdT_v =  R_gas/(v_m-b) - dadT/D;

        // dv_sat/dT = (dPsat/dT - dPdT_v) / dPdv_T, with Clausius-Clapeyron
        // dPsat/dT = (s_V - s_L)/(v_V - v_L) (the same value on both branches).
        amrex::Real dPsatdT = (Vst.s*f.M - Lst.s*f.M) / (v_V - v_L);
        dvdT_sat = (dPsatdT - dPdT_v) / dPdv_T;

        // s along sat branch: ds/dT|_sat = c_v/T + dPdT_v * dv_sat/dT
        amrex::Real e_dep, s_dep, cv_dep;
        departureFunctions(f, T, v_m, e_dep, s_dep, cv_dep);
        amrex::Real cv_mol = R_gas*cv_ig_over_R(f, T) + cv_dep;
        dsdT_sat = cv_mol/T + dPdT_v * dvdT_sat;
    };

    amrex::Real dvL_dT, dsL_dT, dvV_dT, dsV_dT;
    branchDeriv(v_L, dvL_dT, dsL_dT);
    branchDeriv(v_V, dvV_dT, dsV_dT);

    // mixture per-mole quantities (using v_real for volume, h already shifted)
    amrex::Real v_mix_real = (amrex::Real(1) - x)*v_real_L + x*v_real_V;
    amrex::Real e_L_mol   = Lst.e * f.M;
    amrex::Real e_V_mol   = Vst.e * f.M;
    amrex::Real s_L_mol   = Lst.s * f.M;
    amrex::Real s_V_mol   = Vst.s * f.M;
    amrex::Real h_L_mol   = Lst.h * f.M;   // already Peneloux-shifted
    amrex::Real h_V_mol   = Vst.h * f.M;

    amrex::Real e_mol = (amrex::Real(1) - x)*e_L_mol + x*e_V_mol;
    amrex::Real s_mol = (amrex::Real(1) - x)*s_L_mol + x*s_V_mol;
    amrex::Real h_mol = (amrex::Real(1) - x)*h_L_mol + x*h_V_mol;

    // equilibrium sound speed.  dv_real/dT = dv_PR/dT (c_shift constant),
    // and Clausius-Clapeyron is unchanged by Peneloux:
    //   dPsat/dT = (s_V - s_L)/(v_real_V - v_real_L).
    amrex::Real dPsatdT = (s_V_mol - s_L_mol)/(v_real_V - v_real_L);
    amrex::Real dxdT_s  = -(x*dsV_dT + (amrex::Real(1)-x)*dsL_dT)
                         / (s_V_mol - s_L_mol);
    amrex::Real dvdT_s  = (x*dvV_dT + (amrex::Real(1)-x)*dvL_dT)
                         + (v_real_V - v_real_L)*dxdT_s;

    amrex::Real rho_mix = f.M / v_mix_real;
    // c_e^2 = -(dPsat/dT) / (rho^2 dv_mass/dT|_s); dvdT_s is molar
    // (m^3/(mol K)), so one division by M makes it per mass.
    amrex::Real csq     = -dPsatdT / (rho_mix*rho_mix * dvdT_s / f.M);

    State st;
    st.T     = T;
    st.P     = Ps;
    st.rho   = rho_mix;
    st.e     = e_mol / f.M;
    st.s     = s_mol / f.M;
    st.h     = h_mol / f.M;
    st.c     = (csq > amrex::Real(0)) ? std::sqrt(csq) : amrex::Real(0);
    st.x     = x;
    st.phase = Phase3::TwoPhase;
    return st;
}

// =====================================================================
//  classify_T_rho   -- given T and per-mass density, return phase region.
//      At T >= Tc : single phase (Liquid label, but really supercritical).
//      Otherwise : compare 1/rho with [v_L(T), v_V(T)] at saturation.
// =====================================================================
AMREX_GPU_HOST_DEVICE
inline Phase3 classify_T_rho(const PRFluid& f, amrex::Real T, amrex::Real rho)
{
    if (T >= f.pr.Tc) return Phase3::Liquid;          // supercritical
    State L = satStateL(f, T);
    State V = satStateV(f, T);
    if (rho >= L.rho) return Phase3::Liquid;          // subcooled / sat L
    if (rho <= V.rho) return Phase3::Vapor;           // superheated / sat V
    return Phase3::TwoPhase;
}

// =====================================================================
//  state_from_P_rho — phase-detected state from (P, rho).  Above Pc:
//  single phase, Newton on T at fixed v_m for P.  Below: the saturated
//  densities at Tsat(P) classify; liquid and vapour solve Newton on T,
//  in-between is two-phase at Tsat(P) with lever-rule x.  Used off the
//  solution path (initial data, derives).
// =====================================================================
AMREX_GPU_HOST_DEVICE
inline State state_from_P_rho(const PRFluid& f, amrex::Real P, amrex::Real rho)
{
    amrex::Real v_m_target = v_PR_from_rho(f, rho);

    if (P >= f.pr.Pc) {
        // Both cubic roots collapse to one above Pc; Tc is the initial guess.
        amrex::Real T = f.pr.Tc;
        for (int it = 0; it < 60; ++it) {
            amrex::Real a, dadT, d2adT2, b;
            pureParams2(f.pr, T, a, dadT, d2adT2, b);
            amrex::Real D = v_m_target*v_m_target
                          + amrex::Real(2)*b*v_m_target - b*b;
            amrex::Real P_PR = R_gas*T/(v_m_target - b) - a/D;
            amrex::Real dPdT_v = R_gas/(v_m_target - b) - dadT/D;
            amrex::Real r = P_PR - P;
            if (amrex::Math::abs(r) < amrex::Real(1e-3)) break;
            T -= r/dPdT_v;
            if (T < amrex::Real(10)) T = amrex::Real(10);
        }
        return state_from_T_v(f, T, v_m_target, Phase3::Liquid);   // label arbitrary
    }

    // Subcritical: compare to saturation
    amrex::Real T_sat = satTemperature(f.pr, P).T;
    State L = satStateL(f, T_sat, P);
    State V = satStateV(f, T_sat, P);

    if (rho >= L.rho) {
        // subcooled (or saturated) liquid: Newton on T at fixed v_m
        amrex::Real T = T_sat;
        for (int it = 0; it < 60; ++it) {
            amrex::Real a, dadT, d2adT2, b;
            pureParams2(f.pr, T, a, dadT, d2adT2, b);
            amrex::Real D = v_m_target*v_m_target
                          + amrex::Real(2)*b*v_m_target - b*b;
            amrex::Real P_PR = R_gas*T/(v_m_target - b) - a/D;
            amrex::Real dPdT_v = R_gas/(v_m_target - b) - dadT/D;
            amrex::Real r = P_PR - P;
            if (amrex::Math::abs(r) < amrex::Real(1e-3)) break;
            amrex::Real dT = -r/dPdT_v;
            // damp toward T < T_sat
            if (T + dT >= f.pr.Tc) dT = amrex::Real(0.5)*(f.pr.Tc - T);
            if (T + dT <= amrex::Real(1)) dT = amrex::Real(0.5)*(amrex::Real(1) - T);
            T += dT;
        }
        return state_from_T_v(f, T, v_m_target, Phase3::Liquid);
    }
    if (rho <= V.rho) {
        // superheated vapor
        amrex::Real T = T_sat;
        for (int it = 0; it < 60; ++it) {
            amrex::Real a, dadT, d2adT2, b;
            pureParams2(f.pr, T, a, dadT, d2adT2, b);
            amrex::Real D = v_m_target*v_m_target
                          + amrex::Real(2)*b*v_m_target - b*b;
            amrex::Real P_PR = R_gas*T/(v_m_target - b) - a/D;
            amrex::Real dPdT_v = R_gas/(v_m_target - b) - dadT/D;
            amrex::Real r = P_PR - P;
            if (amrex::Math::abs(r) < amrex::Real(1e-3)) break;
            amrex::Real dT = -r/dPdT_v;
            if (T + dT <= amrex::Real(1)) dT = amrex::Real(0.5)*(amrex::Real(1) - T);
            T += dT;
        }
        return state_from_T_v(f, T, v_m_target, Phase3::Vapor);
    }

    // two-phase: x by lever rule on per-mass specific volume (Peneloux-safe;
    // 1/L.rho and 1/V.rho are real specific volumes already).
    amrex::Real v_L_mass = amrex::Real(1)/L.rho;
    amrex::Real v_V_mass = amrex::Real(1)/V.rho;
    amrex::Real v_mix    = amrex::Real(1)/rho;
    amrex::Real x = (v_mix - v_L_mass)/(v_V_mass - v_L_mass);
    return state_from_T_x(f, T_sat, x);
}

// ---------------------------------------------------------------------
//  ps_newton_solve_T — damped Newton on T for e_PR(T, v_m) = e_target;
//  the fast path state_from_rho_e tries inside a proven bracket.
//  Returns false at max_iter (a missing root on this branch).
//
//  Convergence needs both a step test |dT| < T_rtol T + T_atol and a
//  residual test |e_mol - e_target| < e_rtol R T.  The residual is scaled
//  by the ideal-gas thermal energy R T, never by |e|: liquid CO2 has
//  e < 0 and passes through zero, and an |e|-relative stop lets the
//  accepted T depend on the seed.  Requiring both keeps a spuriously
//  small step near the critical point (huge c_v) from passing as
//  convergence.  Step capped at 30 % of T; the 1 K iterate clamp is the
//  step limiter that keeps the cubic evaluable, and it is censused.
// ---------------------------------------------------------------------
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
bool ps_newton_solve_T(const PRFluid& f, amrex::Real v_m,
                       amrex::Real e_mol_target, amrex::Real& T,
                       int site = 0,   // 1 = phase-DETECT, 2 = branch-LOCKED
                       int req_phase = 0)  // 1 = LIQUID, 2 = VAPOR, 0 = unknown
{
    constexpr int         max_iter = 100;
    constexpr amrex::Real T_rtol   = amrex::Real(1e-12);
    constexpr amrex::Real T_atol   = amrex::Real(1e-10);   // K
    constexpr amrex::Real e_rtol   = amrex::Real(1e-12);
    for (int it = 0; it < max_iter; ++it) {
        amrex::Real e_dep, s_dep, cv_dep;
        departureFunctions(f, T, v_m, e_dep, s_dep, cv_dep);
        const amrex::Real e_mol        = e_ig_per_mole(f, T) + e_dep;
        const amrex::Real cv_mol_total = R_gas * cv_ig_over_R(f, T) + cv_dep;
        const amrex::Real r            = e_mol - e_mol_target;

        amrex::Real dT = -r / cv_mol_total;
        if (amrex::Math::abs(dT) > amrex::Real(0.3)*T)
            dT = (dT > amrex::Real(0) ? amrex::Real(1) : amrex::Real(-1))
               * amrex::Real(0.3)*T;

        const bool res_ok  = amrex::Math::abs(r)  < e_rtol * (R_gas * T);
        const bool step_ok = amrex::Math::abs(dT) < T_rtol * T + T_atol;
        if (res_ok && step_ok) return true;

        T += dT;
        if (T < amrex::Real(1)) { T = amrex::Real(1); PS_CENSUS(n_T_clamp);
#if defined(PSAMR_PS_DIAG) && !defined(AMREX_USE_GPU)
            if ((hem::strict() & 4))
                hem::strict_abort("Newton T-iterate clamped to 1 K",
                    "iteration step limiter; signature of a solve walking "
                    "toward a nonexistent root",
                    f.M/v_m, e_mol_target/f.M, double(T), 0);
#endif
        }
    }
#if defined(PSAMR_PS_DIAG) && !defined(AMREX_USE_GPU)
    if (site == 1) ++hem::floor_census::n_T_nonconv_det(); else PS_CENSUS(n_T_nonconv);
    // Site 1 (phase-detect) is trapped under bit 8, site 2 (branch-locked)
    // under bit 1; site 0 (the bracketed fast path, whose result is
    // checked by its caller) is counted only.
    if (((site == 2) && (hem::strict() & 1)) || ((site == 1) && (hem::strict() & 8)))
        hem::strict_abort(site == 2 ? "Newton non-convergence, BRANCH-LOCKED entry"
                                    : "Newton non-convergence, phase-DETECT entry (by design)",
            "no root for this (rho,e) on the requested branch; T was left "
            "wherever the iteration stopped and the state marked VALID",
            f.M/v_m, e_mol_target/f.M, double(T), req_phase);
#endif
#if !defined(PSAMR_PS_DIAG) || defined(AMREX_USE_GPU)
    PS_CENSUS(n_T_nonconv);
#endif
    return false;   // max_iter reached: no root found on this branch
}

// =====================================================================
//  state_from_rho_e — auto-detect (rho,e) -> State: the mixture query
//  used outside the solution path (docs/MODEL_AND_ALGORITHM.md §7.2).
//  Classifies against the dome-clamped saturation locus, which is
//  monotone in T over [T_triple, Tc], then solves inside a proven
//  bracket: single-phase on [T_MIN, T_MAX] on the classified branch, or
//  two-phase along the locus.  No step depends on a divergent iteration
//  and "no root" is a reported verdict, not a floor.  T_init is accepted
//  for signature compatibility and not used: the solve is seed-free.
// =====================================================================
AMREX_GPU_HOST_DEVICE PS_EOS_NOINLINE
inline State state_from_rho_e(const PRFluid& f, amrex::Real rho, amrex::Real e_target,
                              amrex::Real /*T_init*/ = amrex::Real(-1.0))
{
    constexpr amrex::Real T_TRIPLE = T_triple_CO2;
    constexpr amrex::Real T_MIN    = amrex::Real(1.0);
    constexpr amrex::Real T_MAX    = amrex::Real(5000.0);
    const amrex::Real Tc  = f.pr.Tc;
    const amrex::Real v_m = v_PR_from_rho(f, rho);
    const amrex::Real v   = amrex::Real(1.0)/rho;

    // Dome-clamped locus: clamping x to [0,1] keeps it defined and monotone
    // outside the dome too (it degenerates to e_satL / e_satV), so one
    // bracket covers the whole range.  Classification only, never an answer.
    struct Locus { amrex::Real e, x, rhoL, rhoV; };
    auto locus_at = [&](amrex::Real T) -> Locus {
        State L = satStateL(f, T), V = satStateV(f, T);
        amrex::Real vL = amrex::Real(1.0)/L.rho, vV = amrex::Real(1.0)/V.rho;
        amrex::Real x  = (v - vL)/(vV - vL);
        if (x < amrex::Real(0)) x = amrex::Real(0);
        if (x > amrex::Real(1)) x = amrex::Real(1);
        return { (amrex::Real(1)-x)*L.e + x*V.e, x, L.rho, V.rho };
    };

    // Bracketed single-phase solve on branch ph.  The bracket ends are
    // probed first; no sign change is a no-root verdict and an abort.
    // Nearest-reachable substitution is deliberately absent: it would hand
    // back a plausible answer for an impossible input that nothing
    // downstream could tell apart.
    auto solve_single = [&](Phase3 ph, amrex::Real Ta, amrex::Real Tb) -> State {
        //  The bracket ends' energies only (e_from_T_v, bitwise the full
        //  state's e; GPU review item D): the rest of a bracket-end state
        //  is never read.
        const amrex::Real ea = e_from_T_v(f, Ta, v_m);   // bracket end
        const amrex::Real eb = e_from_T_v(f, Tb, v_m);   // bracket end
        if (e_target <= ea) {
#if defined(PSAMR_PS_DIAG) && !defined(AMREX_USE_GPU)
            PS_CENSUS(n_noroot_lo);
#endif
            ps_eos_noroot("below the coldest reachable state on this branch",
                          double(rho), double(e_target), double(ea), double(Ta),
                          (ph == Phase3::Liquid) ? 1 : 2);
        }
        if (e_target >= eb) {
#if defined(PSAMR_PS_DIAG) && !defined(AMREX_USE_GPU)
            PS_CENSUS(n_noroot_hi);
#endif
            ps_eos_noroot("above the hottest reachable state on this branch",
                          double(rho), double(e_target), double(eb), double(Tb),
                          (ph == Phase3::Liquid) ? 1 : 2);
        }
        // A root is proven in (Ta,Tb).  The fast Newton is accepted only if
        // it lands inside the bracket and satisfies the residual; otherwise
        // Illinois (bracketed false position), which cannot leave the bracket.
        {
            amrex::Real Tn = f.pr.Tc * amrex::Real(0.8);
            if (ps_newton_solve_T(f, v_m, e_target*f.M, Tn, 0, 0) &&
                Tn > Ta && Tn < Tb) {
                State mn = state_from_T_v(f, Tn, v_m, ph);
                if (std::abs(mn.e - e_target) <=
                    amrex::Real(1e-10)*std::abs(e_target) + amrex::Real(1e-6))
                    return mn;
            }
        }
        amrex::Real a = Ta, b = Tb, fa = ea - e_target, fb = eb - e_target;
        amrex::Real T = amrex::Real(0.5)*(a+b);
        for (int it = 0; it < 100; ++it) {
            amrex::Real c = (a*fb - b*fa)/(fb - fa);
            amrex::Real lo_ = (a < b) ? a : b, hi_ = (a < b) ? b : a;
            if (!(c > lo_ && c < hi_)) c = amrex::Real(0.5)*(a+b);
            amrex::Real fc = e_from_T_v(f, c, v_m) - e_target;
            T = c;
            if (std::abs(fc) <= amrex::Real(1e-12)*std::abs(e_target) + amrex::Real(1e-9) ||
                std::abs(b - a) < amrex::Real(1e-13)*std::abs(c) + amrex::Real(1e-14)) break;
            if (fc*fb < amrex::Real(0)) { a = b; fa = fb; } else { fa *= amrex::Real(0.5); }
            b = c; fb = fc;
        }
        return state_from_T_v(f, T, v_m, ph);
    };

    // Cheap exit: the dome is widest at the triple point (rho_L(T)
    // decreasing, rho_V(T) increasing), so rho outside [rho_V, rho_L](T_tr)
    // is never two-phase and the locus search (two Psat inversions per
    // iteration) is skipped.  Near-vacuum and compressed liquid land here.
    {
        State Ltr = satStateL(f, T_TRIPLE), Vtr = satStateV(f, T_TRIPLE);
        if (rho >= Ltr.rho) return solve_single(Phase3::Liquid, T_MIN, T_MAX);
        if (rho <= Vtr.rho) return solve_single(Phase3::Vapor,  T_MIN, T_MAX);
    }

    Locus lo = locus_at(T_TRIPLE);
    Locus hi = locus_at(amrex::Real(0.999999)*Tc);

    // Outside the locus in energy: the phase is set by where rho sits in
    // the dome at that endpoint.  The endpoints classify the phase but do
    // not bound T (a rarefied vapour sits above the saturated-vapour
    // energy at Tc while far colder), so the single-phase solve always
    // gets the full bracket.
    if (e_target <= lo.e)
        return solve_single((rho >= lo.rhoL) ? Phase3::Liquid : Phase3::Vapor, T_MIN, T_MAX);
    if (e_target >= hi.e)
        return solve_single((rho >= hi.rhoL) ? Phase3::Liquid : Phase3::Vapor, T_MIN, T_MAX);

    // Inside: Illinois (bracketed false position) on the monotone locus.
    amrex::Real a = T_TRIPLE, b = amrex::Real(0.999999)*Tc;
    amrex::Real fa = lo.e - e_target, fb = hi.e - e_target;
    amrex::Real T = amrex::Real(0.5)*(a+b), xq = amrex::Real(0.5);
    for (int it = 0; it < 100; ++it) {
        amrex::Real c = (a*fb - b*fa)/(fb - fa);
        amrex::Real lo_ = (a < b) ? a : b, hi_ = (a < b) ? b : a;
        if (!(c > lo_ && c < hi_)) c = amrex::Real(0.5)*(a+b);
        Locus m = locus_at(c);
        amrex::Real fc = m.e - e_target;
        T = c; xq = m.x;
        if (std::abs(fc) <= amrex::Real(1e-12)*std::abs(e_target) + amrex::Real(1e-9) ||
            std::abs(b - a) < amrex::Real(1e-13)*std::abs(c) + amrex::Real(1e-14)) break;
        if (fc*fb < amrex::Real(0)) { a = b; fa = fb; } else { fa *= amrex::Real(0.5); }
        b = c; fb = fc;
    }
    if (xq > amrex::Real(0) && xq < amrex::Real(1)) return state_from_T_x(f, T, xq);
    // locus degenerated at the solution -> genuinely single phase
    return solve_single((xq <= amrex::Real(0)) ? Phase3::Liquid : Phase3::Vapor, T_MIN, T_MAX);
}

// =====================================================================
//  state_from_rho_e_try — non-aborting twin of state_from_rho_e, exactly
//  as state_from_rho_e_phase_try is the non-aborting twin of
//  state_from_rho_e_phase: same dome-clamped classification and the same
//  bracketed solves, but a bracket miss returns false with the nearest
//  bracket-end state in `out` (for reporting, or for a caller to use
//  directly) instead of aborting.  A fresh copy of state_from_rho_e's
//  body rather than a refactor of it, so that function's already-proven
//  default path is untouched (follow-up 28: PSAMR.ps_host_eos_safe
//  reaches this mixture auto-detect entry too, from PSAMR::computeTemp's
//  single-phase UTEMP inversion -- a seventh independent no-root call
//  site, found still aborting with the dial on because this entry had no
//  non-aborting twin at all until now).
// =====================================================================
AMREX_GPU_HOST_DEVICE
inline bool state_from_rho_e_try(const PRFluid& f, amrex::Real rho, amrex::Real e_target,
                                 State& out)
{
    constexpr amrex::Real T_TRIPLE = T_triple_CO2;
    constexpr amrex::Real T_MIN    = amrex::Real(1.0);
    constexpr amrex::Real T_MAX    = amrex::Real(5000.0);
    const amrex::Real Tc  = f.pr.Tc;
    const amrex::Real v_m = v_PR_from_rho(f, rho);
    const amrex::Real v   = amrex::Real(1.0)/rho;

    struct Locus { amrex::Real e, x, rhoL, rhoV; };
    auto locus_at = [&](amrex::Real T) -> Locus {
        State L = satStateL(f, T), V = satStateV(f, T);
        amrex::Real vL = amrex::Real(1.0)/L.rho, vV = amrex::Real(1.0)/V.rho;
        amrex::Real x  = (v - vL)/(vV - vL);
        if (x < amrex::Real(0)) x = amrex::Real(0);
        if (x > amrex::Real(1)) x = amrex::Real(1);
        return { (amrex::Real(1)-x)*L.e + x*V.e, x, L.rho, V.rho };
    };

    // Bracketed single-phase solve, non-aborting: a bracket miss returns
    // false with the nearest bracket end in `o`, same formulas and order
    // of operations as solve_single above.
    auto solve_single_try = [&](Phase3 ph, amrex::Real Ta, amrex::Real Tb, State& o) -> bool {
        const amrex::Real ea = e_from_T_v(f, Ta, v_m);   // bracket end (item D)
        const amrex::Real eb = e_from_T_v(f, Tb, v_m);   // bracket end
        if (e_target <= ea) { o = state_from_T_v(f, Ta, v_m, ph, true); return false; }
        if (e_target >= eb) { o = state_from_T_v(f, Tb, v_m, ph, true); return false; }
        {
            amrex::Real Tn = f.pr.Tc * amrex::Real(0.8);
            if (ps_newton_solve_T(f, v_m, e_target*f.M, Tn, 0, 0) &&
                Tn > Ta && Tn < Tb) {
                State mn = state_from_T_v(f, Tn, v_m, ph);
                if (std::abs(mn.e - e_target) <=
                    amrex::Real(1e-10)*std::abs(e_target) + amrex::Real(1e-6)) {
                    o = mn; return true;
                }
            }
        }
        amrex::Real a = Ta, b = Tb, fa = ea - e_target, fb = eb - e_target;
        amrex::Real T = amrex::Real(0.5)*(a+b);
        for (int it = 0; it < 100; ++it) {
            amrex::Real c = (a*fb - b*fa)/(fb - fa);
            amrex::Real lo_ = (a < b) ? a : b, hi_ = (a < b) ? b : a;
            if (!(c > lo_ && c < hi_)) c = amrex::Real(0.5)*(a+b);
            amrex::Real fc = e_from_T_v(f, c, v_m) - e_target;
            T = c;
            if (std::abs(fc) <= amrex::Real(1e-12)*std::abs(e_target) + amrex::Real(1e-9) ||
                std::abs(b - a) < amrex::Real(1e-13)*std::abs(c) + amrex::Real(1e-14)) break;
            if (fc*fb < amrex::Real(0)) { a = b; fa = fb; } else { fa *= amrex::Real(0.5); }
            b = c; fb = fc;
        }
        o = state_from_T_v(f, T, v_m, ph);
        return true;
    };

    {
        State Ltr = satStateL(f, T_TRIPLE), Vtr = satStateV(f, T_TRIPLE);
        if (rho >= Ltr.rho) return solve_single_try(Phase3::Liquid, T_MIN, T_MAX, out);
        if (rho <= Vtr.rho) return solve_single_try(Phase3::Vapor,  T_MIN, T_MAX, out);
    }

    Locus lo = locus_at(T_TRIPLE);
    Locus hi = locus_at(amrex::Real(0.999999)*Tc);

    if (e_target <= lo.e)
        return solve_single_try((rho >= lo.rhoL) ? Phase3::Liquid : Phase3::Vapor, T_MIN, T_MAX, out);
    if (e_target >= hi.e)
        return solve_single_try((rho >= hi.rhoL) ? Phase3::Liquid : Phase3::Vapor, T_MIN, T_MAX, out);

    amrex::Real a = T_TRIPLE, b = amrex::Real(0.999999)*Tc;
    amrex::Real fa = lo.e - e_target, fb = hi.e - e_target;
    amrex::Real T = amrex::Real(0.5)*(a+b), xq = amrex::Real(0.5);
    for (int it = 0; it < 100; ++it) {
        amrex::Real c = (a*fb - b*fa)/(fb - fa);
        amrex::Real lo_ = (a < b) ? a : b, hi_ = (a < b) ? b : a;
        if (!(c > lo_ && c < hi_)) c = amrex::Real(0.5)*(a+b);
        Locus m = locus_at(c);
        amrex::Real fc = m.e - e_target;
        T = c; xq = m.x;
        if (std::abs(fc) <= amrex::Real(1e-12)*std::abs(e_target) + amrex::Real(1e-9) ||
            std::abs(b - a) < amrex::Real(1e-13)*std::abs(c) + amrex::Real(1e-14)) break;
        if (fc*fb < amrex::Real(0)) { a = b; fa = fb; } else { fa *= amrex::Real(0.5); }
        b = c; fb = fc;
    }
    if (xq > amrex::Real(0) && xq < amrex::Real(1)) { out = state_from_T_x(f, T, xq); return true; }
    // locus degenerated at the solution -> genuinely single phase
    return solve_single_try((xq <= amrex::Real(0)) ? Phase3::Liquid : Phase3::Vapor, T_MIN, T_MAX, out);
}

// =====================================================================
//  Build option PS_EOS_NEWTON (Exec/Make.PSAMR; GPU review item E): how
//  state_from_rho_e_phase_try finds T inside the proven bracket.
//    0            Illinois (bracketed false position) on [T_MIN, T_MAX].
//    1            safeguarded Newton with the analytic c_v, inside the
//                 same bracket, from a fixed seed by branch.
//    2 (default)  a single-precision Newton search first (the FP32 copy of
//                 the energy below), then the FP64 Newton of 1 as polish;
//                 the two bracket-end checks are made in FP32 first and in
//                 FP64 only near a bound or when the polish does not meet
//                 the residual test, so the no-root verdict is always the
//                 FP64 one of 0.
//  1 and 2 stop on the same FP64 test as 0, so T moves only within that
//  tolerance (offline replay of 6.2 M recorded queries, 25 Dec 2026:
//  |dT|/T <= 1e-12 on the jet and XC2D, <= 5.5e-11 on the tube; FP64
//  energy evaluations per solve 11.3-12 for 0, 6.0-6.9 for 1, 1.7-2.7
//  plus 5-7.4 FP32 ones for 2).  A build option rather than an inputs key:
//  the solve is inlined into many kernels, and a run-time switch would
//  compile all three into every one of them.
// =====================================================================
#ifndef PSAMR_EOS_NEWTON
#define PSAMR_EOS_NEWTON 2
#endif
#if (PSAMR_EOS_NEWTON != 0) && (PSAMR_EOS_NEWTON != 1) && (PSAMR_EOS_NEWTON != 2)
#error "PSAMR_EOS_NEWTON must be 0, 1 or 2"
#endif

#if PSAMR_EOS_NEWTON != 0
//  e and c_v per mass at (T, v_m): the departure functions' cv_dep, which
//  e_from_T_v computes and discards, is the Newton derivative.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void ps_e_cv_from_T_v(const PRFluid& f, amrex::Real T, amrex::Real v_m,
                      amrex::Real& e, amrex::Real& cv)
{
    amrex::Real e_dep, s_dep, cv_dep;
    departureFunctions(f, T, v_m, e_dep, s_dep, cv_dep);
    e  = (e_ig_per_mole(f, T) + e_dep) / f.M;
    cv = (R_gas * cv_ig_over_R(f, T) + cv_dep) / f.M;
}

//  Safeguarded Newton for e(T) = e_target in [lo, hi], e increasing in T.
//  Each evaluation tightens the bracket by the sign of the residual.  A
//  Newton step that leaves the bracket, or one after two steps in a row
//  that failed to halve the residual, is replaced by bisection.  Same stop
//  test as the Illinois loop.  r_out is the last residual, for the caller
//  that needs to know whether the residual test (not the bracket width)
//  ended the solve.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real ps_newton_bracketed_T(const PRFluid& f, amrex::Real v_m, amrex::Real e_target,
                                  amrex::Real lo, amrex::Real hi, amrex::Real T,
                                  amrex::Real& r_out)
{
    const amrex::Real tol = amrex::Real(1e-12)*std::abs(e_target) + amrex::Real(1e-9);
    if (!(T > lo && T < hi)) { T = amrex::Real(0.5)*(lo + hi); }
    amrex::Real rprev = amrex::Real(1e300);
    int slow = 0;
    amrex::Real r = amrex::Real(0);
    for (int it = 0; it < 100; ++it) {
        amrex::Real e, cv;
        ps_e_cv_from_T_v(f, T, v_m, e, cv);
        r = e - e_target;
        if (r > amrex::Real(0)) { hi = T; } else { lo = T; }
        if (std::abs(r) <= tol ||
            std::abs(hi - lo) < amrex::Real(1e-13)*std::abs(T) + amrex::Real(1e-14)) { break; }
        amrex::Real Tn = T - r/cv;
        if (std::abs(r) > amrex::Real(0.5)*rprev) { ++slow; } else { slow = 0; }
        rprev = std::abs(r);
        if (!(Tn > lo && Tn < hi) || slow >= 2) { Tn = amrex::Real(0.5)*(lo + hi); slow = 0; }
        T = Tn;
    }
    r_out = r;
    return T;
}
#endif

#if PSAMR_EOS_NEWTON == 2
//  FP32 copy of e and c_v per mass (the formulas of pureParams2,
//  departureFunctions, h_ig_per_mole and cv_ig_over_R), for the search
//  only: every answer is polished and checked in FP64.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void ps_e_cv_from_T_v_f32(const PRFluid& f, float T, float v, float& e, float& cv)
{
    const float Tc = float(f.pr.Tc), Pc = float(f.pr.Pc), kap = float(f.pr.kappa);
    const float R  = float(R_gas), M = float(f.M);
    const float ac = float(PR_Omega_a)*R*R*Tc*Tc/Pc;
    const float b  = float(PR_Omega_b)*R*Tc/Pc;
    const float sqTTc = std::sqrt(T*Tc);
    const float sa    = 1.0f + kap*(1.0f - std::sqrt(T/Tc));
    const float a     = ac*sa*sa;
    const float dadT  = ac*(-kap*sa/sqTTc);
    const float d2    = ac*(kap/(2.0f*T))*(kap/Tc + sa/sqTTc);
    v = (v > b*1.000001f) ? v : b*1.000001f;
    const float L = std::log((v + float(PR_sigma1)*b)/(v + float(PR_sigma2)*b));
    const float K = 1.0f/(float(PR_sdiff)*b);
    const float a0 = float(f.a_cp[0]), a1 = float(f.a_cp[1]), a2 = float(f.a_cp[2]),
                a3 = float(f.a_cp[3]), a4 = float(f.a_cp[4]);
    const float hig  = R*T*(a0 + T*(a1*0.5f + T*(a2*(1.0f/3.0f) + T*(a3*0.25f + T*a4*0.2f))));
    const float cvig = R*(a0 + T*(a1 + T*(a2 + T*(a3 + T*a4)))) - R;
    e  = (hig - R*T - (a - T*dadT)*L*K)/M;
    cv = (cvig + T*d2*L*K)/M;
}

//  FP32 safeguarded Newton to |dT| < 2e-6 T.  False on a non-finite value
//  or no convergence in 40 steps (then the FP64 search starts from the
//  branch seed instead).
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
bool ps_newton_T_f32(const PRFluid& f, float v, float e_target, float T0, float& T)
{
    float lo = 1.0f, hi = 5000.0f;
    T = T0;
    for (int it = 0; it < 40; ++it) {
        float e, cv;
        ps_e_cv_from_T_v_f32(f, T, v, e, cv);
        if (!(e == e) || !(cv > 0.0f) || !(cv < 3.0e38f)) { return false; }
        const float r = e - e_target;
        if (r > 0.0f) { hi = T; } else { lo = T; }
        float Tn = T - r/cv;
        if (!(Tn > lo && Tn < hi)) { Tn = 0.5f*(lo + hi); }
        if (std::abs(Tn - T) < 2.0e-6f*T) { T = Tn; return true; }
        T = Tn;
    }
    return false;
}
#endif

// =====================================================================
//  state_from_rho_e_phase_try — branch-locked (rho,e) -> State.  Skips
//  the dome check and evaluates the requested branch, continued
//  metastably past the saturation envelope: what the six-equation model
//  needs to represent each phase independently in a two-phase cell.  No
//  dome fallback: the requested branch or nothing.  A bracketed solve on
//  [T_MIN, T_MAX] (Illinois, or Newton under the build option
//  PS_EOS_NEWTON above); no sign change returns false with the nearest
//  bound in `out` for the diagnostic, and the caller decides (PsPhaseAPI's
//  ph.valid channel reports it; the wrapper below aborts).
// =====================================================================
AMREX_GPU_HOST_DEVICE PS_EOS_NOINLINE
inline bool state_from_rho_e_phase_try(const PRFluid& f, amrex::Real rho,
                                       amrex::Real e_target, Phase3 phase,
                                       State& out)
{
    constexpr amrex::Real T_MIN = amrex::Real(1.0);
    constexpr amrex::Real T_MAX = amrex::Real(5000.0);
    const amrex::Real v_m = v_PR_from_rho(f, rho);

    //  The no-root verdict on the FP64 bracket-end energies: the same test
    //  under every PS_EOS_NEWTON value (under 2 it is reached only near a
    //  bound or when the polish misses the residual test, below).
    auto noroot_check = [&](State& o) -> bool {
        //  The bracket ends' energies only (e_from_T_v, bitwise the full
        //  state's e; GPU review item D); the full end state is built only
        //  for the no-root report.
        const amrex::Real ea = e_from_T_v(f, T_MIN, v_m);   // bracket end
        const amrex::Real eb = e_from_T_v(f, T_MAX, v_m);   // bracket end
        if (e_target <= ea || e_target >= eb) {
#if defined(PSAMR_PS_DIAG) && !defined(AMREX_USE_GPU)
            if (e_target <= ea) PS_CENSUS(n_noroot_lo); else PS_CENSUS(n_noroot_hi);
#endif
            o = state_from_T_v(f, (e_target <= ea) ? T_MIN : T_MAX, v_m, phase, true);   // nearest bound, for reporting only
            return false;
        }
        return true;
    };

#if PSAMR_EOS_NEWTON == 0
    const amrex::Real ea = e_from_T_v(f, T_MIN, v_m);   // bracket end
    const amrex::Real eb = e_from_T_v(f, T_MAX, v_m);   // bracket end
    if (e_target <= ea || e_target >= eb) {
#if defined(PSAMR_PS_DIAG) && !defined(AMREX_USE_GPU)
        if (e_target <= ea) PS_CENSUS(n_noroot_lo); else PS_CENSUS(n_noroot_hi);
#endif
        out = state_from_T_v(f, (e_target <= ea) ? T_MIN : T_MAX, v_m, phase, true);   // nearest bound, for reporting only
        return false;
    }
    (void)noroot_check;

    amrex::Real a = T_MIN, b = T_MAX, fa = ea - e_target, fb = eb - e_target;
    amrex::Real T = amrex::Real(0.5)*(a+b);
    for (int it = 0; it < 100; ++it) {
        amrex::Real c = (a*fb - b*fa)/(fb - fa);
        amrex::Real lo_ = (a < b) ? a : b, hi_ = (a < b) ? b : a;
        if (!(c > lo_ && c < hi_)) c = amrex::Real(0.5)*(a+b);
        amrex::Real fc = e_from_T_v(f, c, v_m) - e_target;
        T = c;
        if (std::abs(fc) <= amrex::Real(1e-12)*std::abs(e_target) + amrex::Real(1e-9) ||
            std::abs(b - a) < amrex::Real(1e-13)*std::abs(c) + amrex::Real(1e-14)) break;
        if (fc*fb < amrex::Real(0)) { a = b; fa = fb; } else { fa *= amrex::Real(0.5); }
        b = c; fb = fc;
    }
#else
    const amrex::Real seed = (phase == Phase3::Liquid) ? amrex::Real(250.0) : amrex::Real(300.0);
#if PSAMR_EOS_NEWTON == 1
    if (!noroot_check(out)) { return false; }
    amrex::Real r = amrex::Real(0);
    const amrex::Real T = ps_newton_bracketed_T(f, v_m, e_target, T_MIN, T_MAX, seed, r);
    (void)r;
#else
    //  FP32 end checks, with a margin far above their rounding error; the
    //  FP64 verdict decides whenever the target is within it.
    bool checked = false;
    {
        float ea32, eb32, cv32;
        ps_e_cv_from_T_v_f32(f, float(T_MIN), float(v_m), ea32, cv32);
        ps_e_cv_from_T_v_f32(f, float(T_MAX), float(v_m), eb32, cv32);
        const amrex::Real mga = amrex::Real(1e-4)*std::abs(amrex::Real(ea32)) + amrex::Real(1.0);
        const amrex::Real mgb = amrex::Real(1e-4)*std::abs(amrex::Real(eb32)) + amrex::Real(1.0);
        if (!(e_target > amrex::Real(ea32) + mga && e_target < amrex::Real(eb32) - mgb)) {
            if (!noroot_check(out)) { return false; }
            checked = true;
        }
    }
    float T32 = float(seed);
    const bool ok32 = ps_newton_T_f32(f, float(v_m), float(e_target), float(seed), T32);
    amrex::Real r = amrex::Real(0);
    const amrex::Real T = ps_newton_bracketed_T(f, v_m, e_target, T_MIN, T_MAX,
                                                ok32 ? amrex::Real(T32) : seed, r);
    //  A solve that ended on the bracket width rather than the residual
    //  test gets the FP64 verdict too, so a target the FP32 ends misjudged
    //  can never come back as a state.
    if (!checked && !(std::abs(r) <= amrex::Real(1e-12)*std::abs(e_target) + amrex::Real(1e-9))) {
        if (!noroot_check(out)) { return false; }
    }
#endif
#endif
    out = state_from_T_v(f, T, v_m, phase);
    return true;
}

//  Aborting wrapper for callers with no validity channel.  T_init is
//  accepted for signature compatibility and not used.
AMREX_GPU_HOST_DEVICE
inline State state_from_rho_e_phase(const PRFluid& f, amrex::Real rho,
                                    amrex::Real e_target, Phase3 phase,
                                    amrex::Real /*T_init*/ = amrex::Real(-1.0))
{
    State out{};
    if (!state_from_rho_e_phase_try(f, rho, e_target, phase, out))
        ps_eos_noroot("no root on the requested branch (branch-locked entry)",
                      double(rho), double(e_target), double(out.e), double(out.T),
                      (phase == Phase3::Liquid) ? 1 : 2);
    return out;
}

// =====================================================================
//  state_from_P_s — state on the `hint` branch at (P, s): Newton on T
//  with ds/dT|_P = c_p/T from T = Tc, 20 % step cap.  Isentrope
//  integration for exact-solution tooling; not on the solution path.
// =====================================================================
AMREX_GPU_HOST_DEVICE
inline State state_from_P_s(const PRFluid& f, amrex::Real P, amrex::Real s_target,
                            Phase3 hint = Phase3::Vapor)
{
    amrex::Real T = f.pr.Tc;
    for (int it = 0; it < 80; ++it) {
        State st = state_from_T_P(f, T, P, hint);
        amrex::Real r = st.s - s_target;
        if (amrex::Math::abs(r) < amrex::Real(1e-6)*amrex::Math::abs(s_target) + amrex::Real(1e-3))
            return st;
        // ds/dT|_P = c_p / T per mass; need c_p
        amrex::Real a, dadT, d2adT2, b;
        pureParams2(f.pr, T, a, dadT, d2adT2, b);
        amrex::Real v_m = f.M / st.rho;
        amrex::Real D = v_m*v_m + amrex::Real(2)*b*v_m - b*b;
        amrex::Real dPdv_T = -R_gas*T/((v_m-b)*(v_m-b))
                           + amrex::Real(2)*a*(v_m+b)/(D*D);
        amrex::Real dPdT_v =  R_gas/(v_m-b) - dadT/D;
        amrex::Real e_dep, s_dep, cv_dep;
        departureFunctions(f, T, v_m, e_dep, s_dep, cv_dep);
        amrex::Real cv_mol = R_gas*cv_ig_over_R(f, T) + cv_dep;
        amrex::Real cp_mol = cv_mol - T*dPdT_v*dPdT_v/dPdv_T;
        amrex::Real cp_mass = cp_mol / f.M;
        amrex::Real dsdT_P  = cp_mass / T;
        amrex::Real step = -r/dsdT_P;
        if (amrex::Math::abs(step) > amrex::Real(0.2)*T)
            step = (step > amrex::Real(0) ? amrex::Real(1) : amrex::Real(-1))
                 * amrex::Real(0.2)*T;
        T += step;
        if (T < amrex::Real(1))   { T = amrex::Real(1); PS_CENSUS(n_T_clamp); }
    }
    return state_from_T_P(f, T, P, hint);
}

} // namespace hem
