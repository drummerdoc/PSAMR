// hem_devfail.cpp -- the device failure channel's storage and host check
// (follow-up 29; hem_devfail.H has the design).

#include "hem_devfail.H"

#include <AMReX_Print.H>
#include <AMReX.H>
#include <algorithm>
#include <climits>
#include <sstream>
#include <string>

namespace hem {
namespace devfail {

#if defined(AMREX_USE_CUDA)
__device__ Slot  g_slot[NSLOT];
__device__ Store g_store = { ULLONG_MAX, 0ULL, {0ULL, 0ULL, 0ULL, 0ULL}, {} };

namespace {
const char* site_name(int s)
{
    switch (s) {
    case SITE_CTOPRIM:  return "ctoprim (ps_augment_primitives), the cell's own state";
    case SITE_FACE:     return "the face solve (ps_wp_face_core), a reconstructed edge state";
    case SITE_FLOORS:   return "the floors (PS_floors.H), the cell";
    case SITE_RELAX:    return "the relaxation (PS_relax.H), the cell";
    case SITE_CORRIDOR: return "the corridor projection (PS_corridor.H), the cell";
    case SITE_FACE_STATE: return "the order-2 face states (ps_wp_face_states), the cell's state for its faces";
    default:            return "unscoped (an operator without a Scope; the cell is not known)";
    }
}

std::string decode(unsigned long long w)
{
    const int k = int((w >> 38) & 0x1FFF) - OFF;
    const int j = int((w >> 25) & 0x1FFF) - OFF;
    const int i = int((w >> 12) & 0x1FFF) - OFF;
    const int site  = int((w >> 8) & 0xF);
    const int dir   = int((w >> 6) & 0x3) - 1;
    const int side  = int((w >> 4) & 0x3) - 1;
    const int cause = int(w & 0xF);
    std::ostringstream os;
    if (site == SITE_UNSCOPED) {
        os << "cell unknown";
    } else {
        os << "cell (i,j,k) = (" << i << "," << j << "," << k << ")";
    }
    os << ", set by: " << site_name(site);
    if (site == SITE_FACE) {
        os << " -- direction " << dir << (side == 0 ? ", the LEFT edge" : ", the RIGHT edge")
           << " ((i,j,k) is the face's nodal index)";
    }
    os << ", cause: " << (cause == CAUSE_NOROOT_LO ? "e below the coldest reachable state on the branch"
                        : cause == CAUSE_NOROOT_HI ? "e above the hottest reachable state on the branch"
                        : "the mixture internal energy outside the presence band (the phase-energy resync's tripwire)");
    return os.str();
}
}   // namespace
#endif

void check(const char* where, int level, int step)
{
#if defined(AMREX_USE_CUDA)
    amrex::Gpu::streamSynchronizeAll();
    Store h;
    AMREX_CUDA_SAFE_CALL(cudaMemcpyFromSymbol(&h, g_store, sizeof(Store)));
    if (h.nfail == 0) { return; }

    std::ostringstream os;
    const unsigned long long nroot = h.ncause[CAUSE_NOROOT_LO] + h.ncause[CAUSE_NOROOT_HI];
    const unsigned long long nemix = h.ncause[CAUSE_EMIX];
    os << "\n[PS-DEVFAIL] the device recorded " << h.nfail << " failure"
       << (h.nfail == 1 ? "" : "s") << ": " << nroot << " EOS quer" << (nroot == 1 ? "y" : "ies")
       << " refused (no root: " << h.ncause[CAUSE_NOROOT_LO] << " below, "
       << h.ncause[CAUSE_NOROOT_HI] << " above the branch's reachable range), "
       << nemix << " mixture energ" << (nemix == 1 ? "y" : "ies")
       << " outside the presence band at the phase-energy resync (its tripwire)\n"
       << "  found at the check \"" << where << "\", level " << level << ", level step " << step
       << " (the failure happened at or since the previous check)\n"
       << "  first by (k, j, i) order: " << decode(h.wmin) << "\n";
    const int nrec = int(std::min<unsigned long long>(h.nfail, NREC));
    std::sort(h.rec, h.rec + nrec, [](const Rec& a, const Rec& b) { return a.word < b.word; });
    const int nshow = std::min(nrec, 8);
    os << "  the first " << nshow << " of " << nrec << " recorded"
       << (h.nfail > (unsigned long long)NREC ? " (the first 64 to arrive; the cell above is the true first)" : "")
       << ", by (k, j, i):\n";
    for (int n = 0; n < nshow; ++n) {
        os << "    " << decode(h.rec[n].word) << "\n"
           << "      rho = " << h.rec[n].rho << " kg/m^3  e = " << h.rec[n].e << " J/kg  branch = "
           << (h.rec[n].phase == 1 ? "LIQUID" : h.rec[n].phase == 2 ? "VAPOR" : "none (the mixture)") << "\n";
    }
    os << "  On the host each of these aborts at once (a refused query in ps_eos_noroot,\n"
       << "  the tripwire as [PS-RESYNC-TRIP]); on the device amrex::Abort is a no-op\n"
       << "  under NDEBUG, so the run is stopped here.\n";
    amrex::AllPrint() << os.str();
    amrex::Abort(nemix == 0 ? "PS-DEVFAIL: a device kernel refused an EOS query"
                 : nroot == 0 ? "PS-DEVFAIL: the phase-energy resync's tripwire fired on the device"
                 : "PS-DEVFAIL: a device kernel refused an EOS query and the phase-energy resync's tripwire fired");
#else
    amrex::ignore_unused(where, level, step);
#endif
}

}   // namespace devfail
}   // namespace hem
