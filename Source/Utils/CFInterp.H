#ifndef PSAMR_CFINTERP_H
#define PSAMR_CFINTERP_H

#include <AMReX_Interpolater.H>
#include <AMReX_MFInterpolater.H>

//  The McCorquodale--Colella limited quartic coarse-to-fine interpolant
//  (PSAMR.cf_interp = quartic_limited; docs/PLAN_high_order.pdf, Stage 2b).
//
//  Fine values come from AMReX's conservative quartic stencil
//  (ccquartic_interp: the degree-four tensor polynomial whose average over
//  every cell of the five-point stencil is that cell's value).  For each
//  coarse cell and component the 2^DIM fine values are the coarse average
//  plus deviations that sum to zero; the deviations are scaled by one
//  factor theta in [0,1], the largest for which every fine value lies
//  within the range of the coarse cell and its 3^DIM-1 neighbours
//  (McCorquodale and Colella, CAMCoS 6, 2011, section 3.2).  A common
//  factor on zero-mean deviations keeps conservation exactly; the bound
//  keeps every fine value inside the convex hull of its coarse
//  neighbourhood, so a non-negative field stays non-negative and a field
//  uniform in one direction stays uniform.  Away from extrema of a smooth
//  field the bound is inactive and the interpolant is the quartic; at an
//  extremum it clips to the neighbour range, second order there, as the
//  van Leer slope of cell_cons_interp does.  Refinement ratio 2 only.
//  A fine region not aligned to coarse cells (AMReX's derive for tagging
//  fills one ghost cell) is handled by evaluating every coarse cell it
//  touches in full and writing only the fine cells inside it.
class CFInterpQuarticLimited : public amrex::Interpolater
{
public:
    amrex::Box CoarseBox (const amrex::Box& fine, int ratio) override;
    amrex::Box CoarseBox (const amrex::Box& fine, const amrex::IntVect& ratio) override;
    void interp (const amrex::FArrayBox& crse,
                 int                     crse_comp,
                 amrex::FArrayBox&       fine,
                 int                     fine_comp,
                 int                     ncomp,
                 const amrex::Box&       fine_region,
                 const amrex::IntVect&   ratio,
                 const amrex::Geometry&  crse_geom,
                 const amrex::Geometry&  fine_geom,
                 amrex::Vector<amrex::BCRec> const& bcr,
                 int                     actual_comp,
                 int                     actual_state,
                 amrex::RunOn            runon) override;
};

extern CFInterpQuarticLimited psamr_quartic_limited_interp;

//  PSAMR.cf_interp = cons: AMReX's CellConservativeLinear without linear
//  limiting (the same object as amrex::cell_cons_interp: monotonized-central
//  slopes clipped to the 3^DIM neighbourhood), launched on the GPU one
//  thread per (coarse cell, component).  AMReX's launch is
//  ParallelFor(box, ncomp), one thread per cell looping over every
//  component; these launches are ghost-region patches, often one block,
//  so the components went serially on a nearly empty GPU (GPU review L1,
//  invcount/L1).  The per-value functions (mf_cell_cons_lin_interp_mcslope,
//  mf_cell_cons_lin_interp) are AMReX's own and per component, so the
//  results are the same.  On the CPU, and for non-Cartesian geometries,
//  this is AMReX's interp unchanged.
class PsCellConsLinear : public amrex::CellConservativeLinear
{
public:
    PsCellConsLinear () : amrex::CellConservativeLinear(false) {}
    void interp (const amrex::FArrayBox& crse,
                 int                     crse_comp,
                 amrex::FArrayBox&       fine,
                 int                     fine_comp,
                 int                     ncomp,
                 const amrex::Box&       fine_region,
                 const amrex::IntVect&   ratio,
                 const amrex::Geometry&  crse_geom,
                 const amrex::Geometry&  fine_geom,
                 amrex::Vector<amrex::BCRec> const& bcr,
                 int                     actual_comp,
                 int                     actual_state,
                 amrex::RunOn            runon) override;
};

extern PsCellConsLinear psamr_cell_cons_interp;

//  PSAMR.cf_interp = cons as the state descriptor sees it: AMReX's
//  multi-box MFCellConsLinInterp(false), the same interpolant as
//  cell_cons_interp, which AMReX's FillPatchInterp, FillPatcher and
//  FillCoarsePatch run as one launch per pass over all boxes of a fill
//  instead of two launches per box (GPU review, after item L: ~1700 small
//  launches per order-2 step).  It is also a PsCellConsLinear, the per-box
//  interpolater, for AmrLevel's fill of a level that is not properly nested
//  (FillPatchIteratorHelper accepts only a per-box interpolater; it finds
//  this one by dynamic_cast).  AMReX dispatches on the multi-box type first.
//  Hand it to the descriptor as psamr_cell_cons_interp_base().
class PsCellConsLinearMF : public amrex::MFCellConsLinInterp, public PsCellConsLinear
{
public:
    PsCellConsLinearMF () : amrex::MFCellConsLinInterp(false) {}
};

extern PsCellConsLinearMF psamr_cell_cons_interp_mf;
inline amrex::InterpBase* psamr_cell_cons_interp_base () noexcept
{ return static_cast<amrex::MFInterpolater*>(&psamr_cell_cons_interp_mf); }

#endif
