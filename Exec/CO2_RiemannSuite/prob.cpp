#include "AMReX_PROB_AMR_F.H"
#include "AMReX_ParmParse.H"
#include "PSAMR.H"
#include "prob.H"

extern "C" {
    void amrex_probinit(const int* /*init*/,
                        const int* /*name*/,
                        const int* /*namelen*/,
                        const amrex_real* /*problo*/,
                        const amrex_real* /*probhi*/)
    {
        amrex::ParmParse pp("prob");

        // ---- Left state ----
        pp.query("p_L",      PSAMR::h_prob_parm->p_L);
        pp.query("T_L",      PSAMR::h_prob_parm->T_L);
        pp.query("u_L",      PSAMR::h_prob_parm->u_L);
        pp.query("x_qual_L", PSAMR::h_prob_parm->x_qual_L);
        pp.query("phase_L",  PSAMR::h_prob_parm->phase_L);

        // ---- Right state ----
        pp.query("p_R",      PSAMR::h_prob_parm->p_R);
        pp.query("T_R",      PSAMR::h_prob_parm->T_R);
        pp.query("u_R",      PSAMR::h_prob_parm->u_R);
        pp.query("x_qual_R", PSAMR::h_prob_parm->x_qual_R);
        pp.query("phase_R",  PSAMR::h_prob_parm->phase_R);

        pp.query("alpha_trace", PSAMR::h_prob_parm->alpha_trace);
        pp.query("x_diaph",     PSAMR::h_prob_parm->x_diaph);
        pp.query("band_alpha",  PSAMR::h_prob_parm->band_alpha);
        pp.query("band_lo",     PSAMR::h_prob_parm->band_lo);
        pp.query("band_hi",     PSAMR::h_prob_parm->band_hi);

        // Two-face NSCBC ambient targets default to same-side initial P.
        PSAMR::h_prob_parm->p_amb_lo = PSAMR::h_prob_parm->p_L;
        PSAMR::h_prob_parm->p_amb_hi = PSAMR::h_prob_parm->p_R;
        pp.query("p_amb_lo", PSAMR::h_prob_parm->p_amb_lo);
        pp.query("p_amb_hi", PSAMR::h_prob_parm->p_amb_hi);

        PSAMR::h_prob_parm->p_amb = PSAMR::h_prob_parm->p_amb_hi;
        pp.query("p_amb", PSAMR::h_prob_parm->p_amb);

        amrex::Gpu::copy(amrex::Gpu::hostToDevice,
                         PSAMR::h_prob_parm, PSAMR::h_prob_parm+1,
                         PSAMR::d_prob_parm);
    }
}
