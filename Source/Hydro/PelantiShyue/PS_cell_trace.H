#ifndef PS_CELL_TRACE_H
#define PS_CELL_TRACE_H
// =====================================================================
//  ps_cell_trace: one cell's PS state printed with a label (follow-up 24;
//  PSAMR.ps_trace_cell = i j k, PSAMR.ps_trace_level = 0).  Called from
//  the stage loop (PSAMR_advance.cpp) and from the coarse-fine sequence
//  (PSAMR.cpp: after the reflux, after the average-down, around the
//  regrid pass).  Host and device builds (device since follow-up 31,
//  D1); reads only; inert when the dial is absent.
// =====================================================================
#include <AMReX_MultiFab.H>
#include <AMReX_ParmParse.H>
#include <AMReX_Print.H>
#include <AMReX_VisMF.H>
#include <iomanip>
#include <vector>
#include <string>
#include <cstdint>
#include "IndexDefines.H"
#include "PS_dials.H"

inline const amrex::IntVect& ps_trace_cell_iv()
{
    static const amrex::IntVect iv = []() -> amrex::IntVect {
        amrex::ParmParse pp("PSAMR");
        std::vector<int> v;
        if (pp.queryarr("ps_trace_cell", v) && static_cast<int>(v.size()) >= AMREX_SPACEDIM) {
            return amrex::IntVect(AMREX_D_DECL(v[0], v[1], v[2]));
        }
        return amrex::IntVect(AMREX_D_DECL(-1000000, -1000000, -1000000));
    }();
    return iv;
}
inline int ps_trace_cell_level() { static const int l = ps_dial_int("ps_trace_level", 0); return l; }
// PSAMR.ps_trace_line_dir (-1 = off), ps_trace_line_n (0): the cells at
// offsets -n..n along that direction from the traced cell are printed
// too, each with its offset.
inline int ps_trace_line_dir() { static const int d = ps_dial_int("ps_trace_line_dir", -1); return d; }
inline int ps_trace_line_n()   { static const int n = ps_dial_int("ps_trace_line_n", 0); return n; }
// PSAMR.ps_trace_prec (9): the digits the cell trace and the face trace
// print (17 shows every bit of a double; follow-up 33).
inline int ps_trace_prec()     { static const int n = ps_dial_int("ps_trace_prec", 9); return n; }
inline bool ps_trace_cell_on(int level) { return ps_trace_cell_iv()[0] > -1000000 && level == ps_trace_cell_level(); }
// The level, level step and stage of the hydro rate being computed, set
// by the stage loop around rhs() (PSAMR_advance.cpp) and read by the
// face trace inside PS_umeth (follow-up 31, D4); level -1 outside.
// Host side only.
struct PsTraceCtx { int level = -1; int step = -1; int stage = 0; };
inline PsTraceCtx& ps_trace_ctx() { static PsTraceCtx c; return c; }

inline void ps_cell_trace(const amrex::MultiFab& S, int level, int step, const char* label)
{
#if defined(USE_PS_HYDRO)
    if (!ps_trace_cell_on(level)) return;
#if defined(AMREX_USE_GPU)
    //  Device builds (follow-up 31, D1): the state lives in device memory;
    //  wait for the kernels that write it, then copy the cell's components
    //  to the host one at a time.  Only with the dial set.
    amrex::Gpu::streamSynchronizeAll();
#endif
    const amrex::IntVect& iv0 = ps_trace_cell_iv();
    const int ld = ps_trace_line_dir(), ln = (ld >= 0 && ld < AMREX_SPACEDIM) ? ps_trace_line_n() : 0;
    for (int off = -ln; off <= ln; ++off) {
    amrex::IntVect iv = iv0; if (ln > 0) iv[ld] += off;
    //  Pass 0: the cell where it is valid (every such box).  Pass 1, only
    //  if no box has it valid: the first box whose ghost cells hold it,
    //  marked "ghost" (a coarse-fine ghost when S has ghost cells, e.g.
    //  Sborder; nothing when S has none).
    bool found = false;
    for (int pass = 0; pass < 2 && !found; ++pass) {
    for (amrex::MFIter mfi(S); mfi.isValid(); ++mfi) {
        const amrex::Box b = (pass == 0) ? mfi.validbox() : mfi.fabbox();
        if (!b.contains(iv)) continue;
        auto const& sa = S.const_array(mfi);
        const amrex::Dim3 d = iv.dim3();
        auto get = [&](int n) -> amrex::Real {
#if defined(AMREX_USE_GPU)
            amrex::Real v;
            amrex::Gpu::dtoh_memcpy(&v, sa.ptr(d.x, d.y, d.z, n), sizeof(amrex::Real));
            return v;
#else
            return sa(d.x, d.y, d.z, n);
#endif
        };
        const amrex::Real a1 = get(UALPHA1), m1 = get(UM1RHO1), m2 = get(UM2RHO2);
        const amrex::Real rho = get(URHO);
        const amrex::Real ux = get(UMX) / rho;
        amrex::Real ke = amrex::Real(0.5) * ux * ux;
#if (AMREX_SPACEDIM >= 2)
        const amrex::Real uy = get(UMY) / rho; ke += amrex::Real(0.5) * uy * uy;
#endif
#if (AMREX_SPACEDIM == 3)
        const amrex::Real uz = get(UMZ) / rho; ke += amrex::Real(0.5) * uz * uz;
#endif
        const amrex::Real e1 = (m1 > 0.0) ? get(UE1) / m1 - ke : 0.0;
        const amrex::Real e2 = (m2 > 0.0) ? get(UE2) / m2 - ke : 0.0;
        const amrex::Real em = get(UEDEN) / rho - ke;   // the mixture's (follow-up 31, D2)
        amrex::AllPrint() << std::setprecision(ps_trace_prec()) << "[CELL-TRACE] step " << step << " " << label
                          << (ln > 0 ? " off=" : "") << (ln > 0 ? std::to_string(off) : std::string(""))
                          << (pass == 1 ? " ghost" : "")
                          << ": a1=" << a1 << " m1=" << m1 << " rho1=" << (a1 > 0.0 ? m1 / a1 : -1.0) << " e1=" << e1
                          << " | m2=" << m2 << " rho2=" << (a1 < 1.0 ? m2 / (1.0 - a1) : -1.0) << " e2=" << e2
                          << " | rho=" << rho << " emix=" << em << " ux=" << ux << "\n";
        found = true;
        if (pass == 1) break;
    }
    }
    }
#else
    amrex::ignore_unused(S, level, step, label);
#endif
}

// =====================================================================
//  ps_ghost_residue (follow-up 31, R3; the audit's run): in a freshly
//  filled stage state, before the ghost repair (clean_state), count the
//  coarse-fine ghost cells (in the domain, not covered by the level's
//  grids) whose liquid mass is negative, exactly zero, or positive but
//  below rho_min * alpha_1 (no state at any EOS density), among those with
//  alpha_1 above alpha_vanish; and print the liquid mass and energy of the
//  traced cell's line where those cells are such ghosts.  Host builds
//  only; reads only; inert without PSAMR.ps_trace_cell on this level.
//  Collective (a sum over ranks) when active.
// =====================================================================
inline void ps_ghost_residue(const amrex::MultiFab& S, const amrex::BoxArray& ba,
                             const amrex::Box& domain, int level,
                             amrex::Real rho_min, amrex::Real alpha_vanish)
{
#if defined(USE_PS_HYDRO) && !defined(AMREX_USE_GPU)
    if (!ps_trace_cell_on(level)) return;
    const PsTraceCtx& tc = ps_trace_ctx();
    long nneg = 0, nzero = 0, ntiny = 0, nall = 0;
    amrex::Real mneg = 0.0, mtiny = 0.0;
    const amrex::IntVect& iv0 = ps_trace_cell_iv();
    const int ld = ps_trace_line_dir(), ln = (ld >= 0 && ld < AMREX_SPACEDIM) ? ps_trace_line_n() : 0;
    std::vector<bool> said(2 * ln + 1, false);
    for (amrex::MFIter mfi(S); mfi.isValid(); ++mfi) {
        auto const& sa = S.const_array(mfi);
        const amrex::Box gb = mfi.fabbox() & domain;
        const amrex::BoxList bl = ba.complementIn(gb);
        for (const amrex::Box& b : bl) {
            amrex::LoopOnCpu(b, [&] (int i, int j, int k) {
                const amrex::Real a1 = sa(i, j, k, UALPHA1), m1 = sa(i, j, k, UM1RHO1);
                if (!(a1 > alpha_vanish)) return;
                ++nall;
                if (m1 < 0.0) { ++nneg; mneg = amrex::min(mneg, m1); }
                else if (m1 == 0.0) { ++nzero; }
                else if (m1 < rho_min * a1) { ++ntiny; mtiny = amrex::max(mtiny, m1); }
            });
            for (int off = -ln; off <= ln; ++off) {
                amrex::IntVect iv = iv0; if (ln > 0) iv[ld] += off;
                if (said[off + ln] || !b.contains(iv)) continue;
                said[off + ln] = true;
                amrex::AllPrint() << std::setprecision(9) << "[GHOST-RESIDUE] step " << tc.step << " stage " << tc.stage
                                  << " off=" << off << " cell " << iv << " before repair: a1=" << sa(iv, UALPHA1)
                                  << " m1=" << sa(iv, UM1RHO1) << " UE1=" << sa(iv, UE1) << "\n";
            }
        }
    }
    amrex::ParallelDescriptor::ReduceLongSum(nneg); amrex::ParallelDescriptor::ReduceLongSum(nzero);
    amrex::ParallelDescriptor::ReduceLongSum(ntiny); amrex::ParallelDescriptor::ReduceLongSum(nall);
    amrex::ParallelDescriptor::ReduceRealMin(mneg); amrex::ParallelDescriptor::ReduceRealMax(mtiny);
    amrex::Print() << std::setprecision(6) << "[GHOST-RESIDUE] step " << tc.step << " stage " << tc.stage
                   << " level " << level << ": coarse-fine ghosts with a1 > alpha_vanish " << nall
                   << ", m1 < 0: " << nneg << " (most negative " << mneg << ")"
                   << ", m1 == 0: " << nzero
                   << ", 0 < m1 < rho_min*a1: " << ntiny << " (largest " << mtiny << ")\n";
#else
    amrex::ignore_unused(S, ba, domain, level, rho_min, alpha_vanish);
#endif
}

// =====================================================================
//  ps_cell_inject (follow-up 31, D3): a test hook.  Overwrites the
//  liquid mass and liquid energy of one cell in every box that holds it
//  (valid or ghost) of a stage's input state, just before that stage's
//  rate is computed, at one level step and one stage.  Plants the
//  device's coarse-fine ghost residue in a host replay.
//    PSAMR.ps_inject_cell  = i j k (off when absent)
//    PSAMR.ps_inject_level = level (default ps_trace_level)
//    PSAMR.ps_inject_step  = levelSteps(level) as the tracer prints it
//    PSAMR.ps_inject_stage = stage number, 1-based (default 1)
//    PSAMR.ps_inject_m1, PSAMR.ps_inject_ue1 = the values written
//    PSAMR.ps_inject_rel = r (0 = off): instead of the two values, the
//      cell's liquid mass is multiplied by (1 + r) and its liquid energy
//      left as it is (follow-up 33: a planted last-bit perturbation)
//  Host builds only; a device build aborts if the dial is set.  Inert
//  without PSAMR.ps_inject_cell.
// =====================================================================
inline void ps_cell_inject(amrex::MultiFab& S, int level, int step, int stage)
{
#if defined(USE_PS_HYDRO)
    static const std::vector<int> v = []() { std::vector<int> w; amrex::ParmParse pp("PSAMR"); pp.queryarr("ps_inject_cell", w); return w; }();
    if (static_cast<int>(v.size()) < AMREX_SPACEDIM) return;
#if defined(AMREX_USE_GPU)
    amrex::ignore_unused(S, level, step, stage);
    amrex::Abort("PSAMR.ps_inject_cell is a host-build test hook (follow-up 31, D3)");
#else
    static const int il = ps_dial_int("ps_inject_level", ps_trace_cell_level());
    static const int is = ps_dial_int("ps_inject_step", -1);
    static const int ig = ps_dial_int("ps_inject_stage", 1);
    if (level != il || step != is || stage != ig) return;
    static const amrex::Real m1v = ps_dial_real("ps_inject_m1", 0.0);
    static const amrex::Real e1v = ps_dial_real("ps_inject_ue1", 0.0);
    static const amrex::Real relv = ps_dial_real("ps_inject_rel", 0.0);
    const amrex::IntVect iv(AMREX_D_DECL(v[0], v[1], v[2]));
    for (amrex::MFIter mfi(S); mfi.isValid(); ++mfi) {
        if (!mfi.fabbox().contains(iv)) continue;
        auto const& sa = S.array(mfi);
        const amrex::Real m1n = (relv != 0.0) ? sa(iv, UM1RHO1) * (amrex::Real(1.0) + relv) : m1v;
        const amrex::Real e1n = (relv != 0.0) ? sa(iv, UE1) : e1v;
        amrex::AllPrint() << std::setprecision(relv != 0.0 ? 17 : 9) << "[CELL-INJECT] step " << step << " stage " << stage
                          << " cell " << iv << (mfi.validbox().contains(iv) ? " valid" : " ghost")
                          << " box " << mfi.validbox()
                          << ": m1 " << sa(iv, UM1RHO1) << " -> " << m1n
                          << ", UE1 " << sa(iv, UE1) << " -> " << e1n << "\n";
        sa(iv, UM1RHO1) = m1n;
        sa(iv, UE1) = e1n;
    }
#endif
#else
    amrex::ignore_unused(S, level, step, stage);
#endif
}
// =====================================================================
//  ps_state_noise (follow-up 33): a test hook.  Multiplies every chosen
//  component of every cell (valid and ghost) of a stage's input state by
//  (1 + r xi), xi in [-1, 1] a fixed function of the cell index, the
//  component, the level step, the stage and the seed (the same number in
//  every box that holds the cell), just before that stage's rate is
//  computed: last-bit differences planted everywhere, as a second
//  compiler's rounding would leave them.  The stage's own state is not
//  touched (the caller hands the bordered copy).
//    PSAMR.ps_noise_rel   = r (0 = off)
//    PSAMR.ps_noise_seed  = seed (1)
//    PSAMR.ps_noise_level = level (-1 = every level)
//    PSAMR.ps_noise_comp  = state component (-1 = every one)
//    PSAMR.ps_noise_step_lo, ps_noise_step_hi = the level steps of
//      ps_noise_level it acts in (-1 = unbounded; with ps_noise_level -1
//      the bounds are not applied)
//    PSAMR.ps_noise_stage = the stage it acts in (0 = every stage)
//  Host builds only; a device build aborts if the dial is set.  Inert
//  at r = 0.
// =====================================================================
inline void ps_state_noise(amrex::MultiFab& S, int level, int step, int stage)
{
#if defined(USE_PS_HYDRO)
    static const amrex::Real r = ps_dial_real("ps_noise_rel", 0.0);
    if (r == 0.0) return;
#if defined(AMREX_USE_GPU)
    amrex::ignore_unused(S, level, step, stage);
    amrex::Abort("PSAMR.ps_noise_rel is a host-build test hook (follow-up 33)");
#else
    static const int seed = ps_dial_int("ps_noise_seed", 1);
    static const int nl = ps_dial_int("ps_noise_level", -1);
    static const int nc = ps_dial_int("ps_noise_comp", -1);
    static const int slo = ps_dial_int("ps_noise_step_lo", -1);
    static const int shi = ps_dial_int("ps_noise_step_hi", -1);
    static const int nst = ps_dial_int("ps_noise_stage", 0);
    if (nl >= 0 && level != nl) return;
    if (nl >= 0 && slo >= 0 && step < slo) return;
    if (nl >= 0 && shi >= 0 && step > shi) return;
    if (nst > 0 && stage != nst) return;
    const int ncomp = S.nComp();
    for (amrex::MFIter mfi(S); mfi.isValid(); ++mfi) {
        auto const& sa = S.array(mfi);
        amrex::LoopOnCpu(mfi.fabbox(), ncomp, [&] (int i, int j, int k, int n) {
            if (nc >= 0 && n != nc) return;
            std::uint64_t z = (std::uint64_t(std::uint32_t(i)) * 0x9E3779B97F4A7C15ULL)
                            ^ (std::uint64_t(std::uint32_t(j)) * 0xC2B2AE3D27D4EB4FULL)
                            ^ (std::uint64_t(std::uint32_t(k)) * 0x165667B19E3779F9ULL)
                            ^ (std::uint64_t(n + 1) * 0xD6E8FEB86659FD93ULL)
                            ^ (std::uint64_t(seed) * 0xFF51AFD7ED558CCDULL)
                            ^ (std::uint64_t(step) * 0xC4CEB9FE1A85EC53ULL)
                            ^ (std::uint64_t(stage + 16 * level) * 0x2545F4914F6CDD1DULL);
            z ^= z >> 30; z *= 0xBF58476D1CE4E5B9ULL; z ^= z >> 27; z *= 0x94D049BB133111EBULL; z ^= z >> 31;
            const amrex::Real xi = amrex::Real(2.0) * (amrex::Real(z >> 11) / amrex::Real(9007199254740992.0)) - amrex::Real(1.0);
            sa(i, j, k, n) *= (amrex::Real(1.0) + r * xi);
        });
    }
#endif
#else
    amrex::ignore_unused(S, level, step, stage);
#endif
}
// =====================================================================
//  The stage dump (follow-up 33): a test instrument.  With
//  PSAMR.ps_stage_dump = <directory> (absent = off; host builds only),
//  every stage of every level writes one small MultiFab,
//  <directory>/L<level>_s<level step>_g<stage>, holding per cell: the
//  order-4 fall-back flag of each direction (comps 0..2; 1 raw averages,
//  3 for the edge domain alone, 4 limited when PSAMR.ps_wp_edge_limit is
//  on), the smaller of the positivity limiter's two theta (comp 3), and
//  alpha_1, the liquid mass and the liquid energy of the state the stage
//  made (comps 4..6).  Two runs' dumps are compared stage by stage to
//  find the first cell and stage at which they part.  PS_umeth writes
//  the flags through ps_stage_dump_mf(); the stage loop writes the file.
// =====================================================================
inline const std::string& ps_stage_dump_dir()
{
    static const std::string d = []() { std::string v; amrex::ParmParse pp("PSAMR"); pp.query("ps_stage_dump", v); return v; }();
    return d;
}
inline amrex::MultiFab*& ps_stage_dump_mf() { static amrex::MultiFab* p = nullptr; return p; }
//  The dump's fab that holds the box (no MFIter: the caller is inside one).
inline amrex::FArrayBox* ps_stage_dump_fab(const amrex::Box& bx)
{
    amrex::MultiFab* sd = ps_stage_dump_mf();
    if (sd == nullptr) return nullptr;
    for (int n = 0; n < sd->size(); ++n) {
        if (sd->DistributionMap()[n] == amrex::ParallelDescriptor::MyProc() && sd->boxArray()[n].contains(bx)) { return &((*sd)[n]); }
    }
    return nullptr;
}
constexpr int PS_SD_FB = 0, PS_SD_TH = 3, PS_SD_A1 = 4, PS_SD_M1 = 5, PS_SD_E1 = 6, PS_SD_NCOMP = 7;
#endif
