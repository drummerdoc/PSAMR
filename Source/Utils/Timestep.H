#ifndef TIMESTEP_H
#define TIMESTEP_H

#include <AMReX_FArrayBox.H>
#include "IndexDefines.H"
#include "PSAMR_Constants.H"

#ifdef AMREX_USE_EB
#include <AMReX_EBFArrayBox.H>
#include <AMReX_EBCellFlag.H>
#endif

#ifdef USE_PS_HYDRO
//  THE wave speed the PS flux propagates with.  Both loops below use it when
//  ps_hydro is on, so the estimator and its diagnostic twin cannot disagree
//  with each other or with the flux.
#include "PS_wavespeed.H"
//  PSAMR_locate_dt_cell's safe replay (below) needs the pre-EOS primitives
//  and the minority-phase reachability gate directly, not just the
//  branch-locked flux-path wrapper that calls them.
#include "PS_state.H"
#include "PS_promote.H"
#endif

// EstDt routines

#ifdef USE_PS_HYDRO
//  Sentinel returned by ps_safe_frozen_cmix_from_state on a no-root phase:
//  large enough that dx/(|u|+cmix) collapses to (numerically) zero for any
//  cell size and velocity this solver sees, so the cell's dt reflects what
//  it is -- already-bad data -- instead of aborting or (the device's
//  no-op amrex::Abort under NDEBUG) silently carrying on with whatever was
//  left in an unset output.  PSAMR.ps_dt_safe_eos, PSAMR_estdt_hydro below.
constexpr amrex::Real PSAMR_SAFE_DT_NOROOT_SPEED = amrex::Real(1.0e30);

//  Safe (non-aborting), GPU-capable twin of ps_frozen_cmix_from_state
//  (PS_wavespeed.H): the same host-phase query and checked-promotion
//  minority-phase gate as PSAMR_locate_dt_cell's own replay below, through
//  EOS::REY2PTSc_phase_try, so it can never trigger the abort it exists to
//  avoid.  Direction-independent (only |u_dir| varies by direction; the
//  caller adds that), unlike ps_max_wave_speed_from_state, which redoes
//  the whole EOS solve per direction for the same cell.
AMREX_GPU_HOST_DEVICE
AMREX_FORCE_INLINE
amrex::Real
ps_safe_frozen_cmix_from_state(const amrex::Real U[NVAR], const PsPres& pr) noexcept
{
  PsCellState cps{};
  ps_cell_prims(U, pr, cps);
  amrex::Real Yq[NUM_SPECIES];
  ps_pure_species(Yq);

  const bool host_is_1 = (cps.alpha1 >= cps.alpha2);
  const amrex::Real rho_h = host_is_1 ? cps.rho1 : cps.rho2;
  const amrex::Real e_h   = host_is_1 ? cps.e1   : cps.e2;
  const hem::Phase3 phase_h =
      host_is_1 ? hem::Phase3::Liquid : hem::Phase3::Vapor;

  amrex::Real Ph, Th, Sh, c_h;
  if (!EOS::REY2PTSc_phase_try(rho_h, e_h, Yq, phase_h, Ph, Th, Sh, c_h)) {
    return PSAMR_SAFE_DT_NOROOT_SPEED;
  }

  amrex::Real c_m = c_h;   // minority default: mirrors the host's c
  const bool exists_m = host_is_1 ? cps.exists2 : cps.exists1;
  if (exists_m) {
    const amrex::Real rho_m = host_is_1 ? cps.rho2 : cps.rho1;
    const amrex::Real e_m   = host_is_1 ? cps.e2   : cps.e1;
    const PsRegime rg_m     = host_is_1 ? cps.rg2  : cps.rg1;
    const bool want_liquid_m = !host_is_1;
    const hem::Phase3 phase_m =
        want_liquid_m ? hem::Phase3::Liquid : hem::Phase3::Vapor;
    if (ps_regime_reach(rg_m, rho_m, e_m, want_liquid_m, pr)
        == PsRegime::Independent) {
      amrex::Real Pm, Tm, Sm;
      if (!EOS::REY2PTSc_phase_try(rho_m, e_m, Yq, phase_m, Pm, Tm, Sm, c_m)) {
        return PSAMR_SAFE_DT_NOROOT_SPEED;
      }
    }
  }

  const amrex::Real c1 = host_is_1 ? c_h : c_m;
  const amrex::Real c2 = host_is_1 ? c_m : c_h;
  const amrex::Real Y1 = cps.m1 / cps.rho;
  const amrex::Real Y2 = amrex::Real(1.0) - Y1;
  const amrex::Real c2mix = ps_cmix2(Y1, Y2, c1, c2);
  return (c2mix > amrex::Real(0.0)) ? std::sqrt(c2mix) : amrex::max(c1, c2);
}
#endif

AMREX_GPU_HOST_DEVICE
AMREX_FORCE_INLINE
amrex::Real
PSAMR_estdt_hydro(
  const amrex::Box& bx,
  const amrex::Array4<const amrex::Real>& u,
#ifdef AMREX_USE_EB
  const amrex::Array4<const amrex::EBCellFlag>& flags,
#endif
#ifdef USE_PS_HYDRO
  const int l_ps_hydro,
  const int l_ps_dt_safe,
  const PsPres& pr,
#endif
  AMREX_D_DECL(
    const amrex::Real& dx,
    const amrex::Real& dy,
    const amrex::Real& dz)) noexcept
{
  amrex::Real dt = std::numeric_limits<amrex::Real>::max();

  amrex::Loop(bx, [=, &dt](int i, int j, int k) {
#ifdef AMREX_USE_EB
    if (!flags(i, j, k).isCovered()) {
#endif
#ifdef USE_PS_HYDRO
      //  PS: use the flux's own wave speed.  The single-fluid inversion below
      //  is not a characteristic speed of this system, and for a genuinely
      //  two-phase cell (rho_mix, e_mix) need not even BE a state -- measured
      //  on B7-Rupture-Sonic, where it aborted the run on a healthy state.
      if (l_ps_hydro != 0) {
        amrex::Real U[NVAR];
        for (int n = 0; n < NVAR; ++n) U[n] = u(i, j, k, n);
        if (l_ps_dt_safe != 0) {
          //  PSAMR.ps_dt_safe_eos = 1: the same safe, non-aborting replay
          //  PSAMR_locate_dt_cell already uses, computed once per cell (not
          //  once per direction, since cmix does not depend on direction).
          const amrex::Real cmix = ps_safe_frozen_cmix_from_state(U, pr);
          const amrex::Real rho  = amrex::max(ps_finite_or(U[URHO], amrex::Real(1.0)),
                                               amrex::Real(ps_const::RHO_MIX_MIN));
          const amrex::Real inv_r = amrex::Real(1.0) / rho;
          AMREX_D_TERM(
            { const amrex::Real lam = std::abs(ps_finite_or(U[UMX], amrex::Real(0.0)) * inv_r) + cmix;
              if (lam > 0.0) dt = std::min(dt, dx / lam); },
            { const amrex::Real lam = std::abs(ps_finite_or(U[UMY], amrex::Real(0.0)) * inv_r) + cmix;
              if (lam > 0.0) dt = std::min(dt, dy / lam); },
            { const amrex::Real lam = std::abs(ps_finite_or(U[UMZ], amrex::Real(0.0)) * inv_r) + cmix;
              if (lam > 0.0) dt = std::min(dt, dz / lam); });
          return;
        }
        AMREX_D_TERM(
          { const amrex::Real lam = ps_max_wave_speed_from_state(0, U, pr);
            if (lam > 0.0) dt = std::min(dt, dx / lam); },
          { const amrex::Real lam = ps_max_wave_speed_from_state(1, U, pr);
            if (lam > 0.0) dt = std::min(dt, dy / lam); },
          { const amrex::Real lam = ps_max_wave_speed_from_state(2, U, pr);
            if (lam > 0.0) dt = std::min(dt, dz / lam); });
        return;   // lambda body: skips the single-fluid path for this cell
      }
#endif
      const amrex::Real rho = u(i, j, k, URHO);
      const amrex::Real rhoInv = 1.0 / rho;
      amrex::Real massfrac[NUM_SPECIES];
      amrex::Real eint = u(i, j, k, UEINT)/rho;
      amrex::Real c, gam, pres;
      for (int n = 0; n < NUM_SPECIES; ++n) {
        massfrac[n] = u(i, j, k, UFS + n) * rhoInv;
      }
      EOS::REY2P(rho,eint,massfrac,pres);
      EOS::REY2Gam(rho,eint,massfrac,gam);
      c = std::sqrt(gam*pres/rho);
      AMREX_D_TERM(const amrex::Real ux = u(i, j, k, UMX) * rhoInv;
                   const amrex::Real dt1 = dx / (c + std::abs(ux));
                   dt = std::min(dt, dt1);
                   , const amrex::Real uy = u(i, j, k, UMY) * rhoInv;
                   const amrex::Real dt2 = dy / (c + std::abs(uy));
                   dt = std::min(dt, dt2);
                   , const amrex::Real uz = u(i, j, k, UMZ) * rhoInv;
                   const amrex::Real dt3 = dz / (c + std::abs(uz));
                   dt = std::min(dt, dt3););
#ifdef AMREX_USE_EB
    }
#endif
  });
  AMREX_ALWAYS_ASSERT_WITH_MESSAGE(dt > 0.0, "ERROR: dt needs to be positive.");
  return dt;
}

// --------------------------------------------------------------------
//  Follow-up 28 (FUTURE_WORK item 12): locate the cell whose wave speed
//  sets this rank's local hydro dt, for the collapse-abort message in
//  PSAMR::computeNewDt.  Always compiled (the production build carries
//  no PSAMR_PS_DIAG), but only ever called at the rare moment the guard
//  fires, so a host-serial reporter costs nothing that matters.  Mirrors
//  PSAMR_estdt_hydro's own formula exactly, so the named cell is the one
//  that actually set the dt, not a reimplementation that could disagree
//  with it; the two are compared for equality only across ranks (an
//  exact, order-independent min of the same per-cell values), never
//  against the pipeline's own cfl- or max_dt-adjusted result.
// --------------------------------------------------------------------
struct PSAMR_dt_locate_t {
  amrex::Real dt;
  int i, j, k;
  //  Set when a cell's (rho_k, e_k) has no EOS root on its branch: the
  //  real device path reached this cell too (ps_max_wave_speed_from_state,
  //  PS_wavespeed.H), but its host-phase query is unconditional and
  //  un-gated (only the minority phase is checked-promoted, PS_promote.H),
  //  so on the device -- where amrex::Abort is a no-op under NDEBUG -- it
  //  silently returned a garbage wave speed instead of aborting.  This is
  //  the state to report, not a dt.
  bool no_root = false;
  int nr_i = -1, nr_j = -1, nr_k = -1;
  amrex::Real nr_rho = 0.0, nr_e = 0.0;
  bool nr_is_liquid = false;
};

AMREX_FORCE_INLINE
PSAMR_dt_locate_t
PSAMR_locate_dt_cell(
  const amrex::MultiFab& u_mf,
#ifdef AMREX_USE_EB
  const amrex::FabArray<amrex::EBCellFlagFab>& flag_mf,
#endif
#ifdef USE_PS_HYDRO
  const int l_ps_hydro,
  const PsPres& pr,
#endif
  AMREX_D_DECL(
    const amrex::Real dx,
    const amrex::Real dy,
    const amrex::Real dz)) noexcept
{
  PSAMR_dt_locate_t best;
  best.dt = std::numeric_limits<amrex::Real>::max();
  best.i = best.j = best.k = -1;
#ifdef AMREX_USE_GPU
  amrex::FArrayBox hfab(amrex::The_Pinned_Arena());
#endif
  for (amrex::MFIter mfi(u_mf); mfi.isValid(); ++mfi) {
    const amrex::Box& bx = mfi.validbox();
#ifdef AMREX_USE_GPU
    hfab.resize(bx, u_mf.nComp());
    amrex::Gpu::dtoh_memcpy(hfab.dataPtr(), u_mf[mfi].dataPtr(), hfab.nBytes());
    auto const& u = hfab.const_array();
#else
    auto const& u = u_mf.const_array(mfi);
#endif
#ifdef AMREX_USE_EB
    auto const& flag = flag_mf.const_array(mfi);
#endif
    amrex::LoopOnCpu(bx, [&](int i, int j, int k) {
#ifdef AMREX_USE_EB
      if (flag(i, j, k).isCovered()) { return; }
#endif
      amrex::Real d = std::numeric_limits<amrex::Real>::max();
#ifdef USE_PS_HYDRO
      if (l_ps_hydro != 0) {
        amrex::Real U[NVAR];
        for (int n = 0; n < NVAR; ++n) { U[n] = u(i, j, k, n); }

        //  Safe (non-aborting) replay of ps_max_wave_speed_from_state
        //  (PS_wavespeed.H): same dispatch (host phase unconditional,
        //  minority phase gated by ps_regime_reach), same EOS solve, but
        //  through EOS::REY2PTSc_phase_try (pr_contract.H) -- the
        //  non-aborting twin ps_regime_reach itself already uses for the
        //  minority gate -- so this function can never trigger the abort
        //  it exists to explain.  A false here IS the finding: report the
        //  cell and move on rather than crash inside the diagnostic.
        PsCellState cps{};
        ps_cell_prims(U, pr, cps);
        amrex::Real Yq[NUM_SPECIES];
        ps_pure_species(Yq);

        const bool host_is_1 = (cps.alpha1 >= cps.alpha2);
        const amrex::Real rho_h = host_is_1 ? cps.rho1 : cps.rho2;
        const amrex::Real e_h   = host_is_1 ? cps.e1   : cps.e2;
        const hem::Phase3 phase_h =
            host_is_1 ? hem::Phase3::Liquid : hem::Phase3::Vapor;

        amrex::Real Ph, Th, Sh, c_h;
        if (!EOS::REY2PTSc_phase_try(rho_h, e_h, Yq, phase_h, Ph, Th, Sh, c_h)) {
          best.no_root = true;
          best.nr_i = i; best.nr_j = j; best.nr_k = k;
          best.nr_rho = rho_h; best.nr_e = e_h; best.nr_is_liquid = host_is_1;
          return;
        }

        amrex::Real c_m = c_h;   // minority default: mirrors the host's c
        const bool exists_m = host_is_1 ? cps.exists2 : cps.exists1;
        if (exists_m) {
          const amrex::Real rho_m = host_is_1 ? cps.rho2 : cps.rho1;
          const amrex::Real e_m   = host_is_1 ? cps.e2   : cps.e1;
          const PsRegime rg_m     = host_is_1 ? cps.rg2  : cps.rg1;
          const bool want_liquid_m = !host_is_1;
          const hem::Phase3 phase_m =
              want_liquid_m ? hem::Phase3::Liquid : hem::Phase3::Vapor;
          if (ps_regime_reach(rg_m, rho_m, e_m, want_liquid_m, pr)
              == PsRegime::Independent) {
            amrex::Real Pm, Tm, Sm;
            if (!EOS::REY2PTSc_phase_try(rho_m, e_m, Yq, phase_m, Pm, Tm, Sm, c_m)) {
              best.no_root = true;
              best.nr_i = i; best.nr_j = j; best.nr_k = k;
              best.nr_rho = rho_m; best.nr_e = e_m; best.nr_is_liquid = want_liquid_m;
              return;
            }
          }
        }

        const amrex::Real c1 = host_is_1 ? c_h : c_m;
        const amrex::Real c2 = host_is_1 ? c_m : c_h;
        const amrex::Real Y1 = cps.m1 / cps.rho;
        const amrex::Real Y2 = amrex::Real(1.0) - Y1;
        const amrex::Real c2mix = ps_cmix2(Y1, Y2, c1, c2);
        const amrex::Real cmix = (c2mix > amrex::Real(0.0))
            ? std::sqrt(c2mix) : amrex::max(c1, c2);
        AMREX_D_TERM(
          { const amrex::Real lam = std::abs(cps.ux) + cmix;
            if (lam > 0.0) { d = std::min(d, dx / lam); } },
          { const amrex::Real lam = std::abs(cps.uy) + cmix;
            if (lam > 0.0) { d = std::min(d, dy / lam); } },
          { const amrex::Real lam = std::abs(cps.uz) + cmix;
            if (lam > 0.0) { d = std::min(d, dz / lam); } });
      } else
#endif
      {
        const amrex::Real rho = u(i, j, k, URHO);
        const amrex::Real rhoInv = 1.0 / rho;
        amrex::Real massfrac[NUM_SPECIES];
        amrex::Real eint = u(i, j, k, UEINT) / rho;
        amrex::Real c, gam, pres;
        for (int n = 0; n < NUM_SPECIES; ++n) {
          massfrac[n] = u(i, j, k, UFS + n) * rhoInv;
        }
        EOS::REY2P(rho, eint, massfrac, pres);
        EOS::REY2Gam(rho, eint, massfrac, gam);
        c = std::sqrt(gam * pres / rho);
        AMREX_D_TERM(
          const amrex::Real ux = u(i, j, k, UMX) * rhoInv;
          d = std::min(d, dx / (c + std::abs(ux)));
          ,
          const amrex::Real uy = u(i, j, k, UMY) * rhoInv;
          d = std::min(d, dy / (c + std::abs(uy)));
          ,
          const amrex::Real uz = u(i, j, k, UMZ) * rhoInv;
          d = std::min(d, dz / (c + std::abs(uz))););
      }
      if (d < best.dt) { best.dt = d; best.i = i; best.j = j; best.k = k; }
    });
  }
  return best;
}

#ifdef PSAMR_PS_DIAG
// --------------------------------------------------------------------
//  Diagnostic (PSAMR.ps_dt_diag, default 0 = off): report which cell and
//  which state sets the hydro dt.  Host-side, serial, reads only.
//  Why it exists: dt = dx/(c+|u|) uses c from a single-fluid EOS call on
//  the mixture state, which is not a characteristic speed of the
//  six-equation system; this reporter shows which cell that choice binds.
//  See docs/MODEL_AND_ALGORITHM.md §8.6.
// --------------------------------------------------------------------
struct PSAMR_dt_diag_t {
  amrex::Real dt, rho, eint, pres, gam, c, ux, a1, m1, m2;
  int i;
};

AMREX_FORCE_INLINE
PSAMR_dt_diag_t
PSAMR_estdt_hydro_diag(
  const amrex::Box& bx,
  const amrex::Array4<const amrex::Real>& u,
#ifdef USE_PS_HYDRO
  const int l_ps_hydro,
  const PsPres& pr,
#endif
  const amrex::Real dxl) noexcept
{
  PSAMR_dt_diag_t best;
  best.dt = std::numeric_limits<amrex::Real>::max();
  best.i = -1;
  best.rho = best.eint = best.pres = best.gam = best.c = best.ux = 0.0;
  best.a1 = best.m1 = best.m2 = 0.0;
  amrex::LoopOnCpu(bx, [&](int i, int j, int k) {
    const amrex::Real rho = u(i, j, k, URHO);
    const amrex::Real rhoInv = 1.0 / rho;
    amrex::Real massfrac[NUM_SPECIES];
    amrex::Real eint = u(i, j, k, UEINT) / rho;
    amrex::Real c, gam, pres;
    for (int n = 0; n < NUM_SPECIES; ++n) {
      massfrac[n] = u(i, j, k, UFS + n) * rhoInv;
    }
    const amrex::Real ux = u(i, j, k, UMX) * rhoInv;
    amrex::Real d;
#ifdef USE_PS_HYDRO
    if (l_ps_hydro != 0) {
      //  Report the SAME speed the estimator now uses, else this reporter
      //  describes a dt nothing sets.  P and gam are left at 0: they are the
      //  single-fluid mixture quantities, which is exactly what is not defined
      //  for a two-phase cell.  c is recovered as lam - |u|.
      amrex::Real U[NVAR];
      for (int n = 0; n < NVAR; ++n) U[n] = u(i, j, k, n);
      const amrex::Real lam = ps_max_wave_speed_from_state(0, U, pr);
      pres = 0.0; gam = 0.0;
      c = lam - std::abs(ux);
      d = (lam > 0.0) ? dxl / lam : std::numeric_limits<amrex::Real>::max();
    } else
#endif
    {
      EOS::REY2P(rho, eint, massfrac, pres);
      EOS::REY2Gam(rho, eint, massfrac, gam);
      c = std::sqrt(gam * pres / rho);
      d = dxl / (c + std::abs(ux));
    }
    if (d < best.dt) {
      best.dt = d; best.i = i;
      best.rho = rho; best.eint = eint; best.pres = pres;
      best.gam = gam; best.c = c; best.ux = ux;
#ifdef USE_PS_HYDRO
      best.a1 = u(i, j, k, UALPHA1);
      best.m1 = u(i, j, k, UM1RHO1);
      best.m2 = u(i, j, k, UM2RHO2);
#endif
    }
  });
  return best;
}
#endif  // PSAMR_PS_DIAG
#endif
