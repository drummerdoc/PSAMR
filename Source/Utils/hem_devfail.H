#ifndef HEM_DEVFAIL_H_
#define HEM_DEVFAIL_H_
// =====================================================================
//  hem_devfail.H -- the device failure channel (follow-up 29,
//  docs/PLAN_high_order.tex).
//
//  A device kernel's amrex::Abort is a no-op under NDEBUG, so on the
//  device an EOS no-root refusal (ps_eos_noroot) runs on with whatever
//  the failed query left behind.  This channel records each such
//  refusal in device memory, and the host reads the record at fixed
//  points of the advance (hem::devfail::check) and turns any refusal
//  into its own Abort, naming the cell, the operator and the cause.
//
//  The cell.  ps_eos_noroot is given (rho, e) only.  The per-cell
//  drivers that know their cell (the same sites that set hem_diag on
//  the host) open a Scope, which writes (i, j, k, site, direction,
//  side) into a per-thread slot; ps_eos_noroot reads its thread's slot.
//  A thread's slot is indexed by its hardware position (SM, warp,
//  lane), which is unique among resident threads, so concurrent
//  kernels on different streams do not share a slot.  The Scope clears
//  the slot's site when it ends, so a refusal from a kernel without a
//  Scope reports "unscoped" rather than a stale cell.  Caveat: the
//  hardware warp index can change if the device preempts a running
//  kernel (a debugger, a shared device); that can mislabel a cell, never
//  hide a refusal.
//
//  The record.  Each refusal packs (k, j, i, site, direction, side,
//  cause) into one 64-bit word, ordered k, then j, then i, and takes the
//  atomic minimum of it, so the reported cell is the first by that fixed
//  enumeration whatever the scheduling order (an atomic min is
//  order-independent in its result).  A count per cause, and the first
//  NREC refusals in arrival order with their (rho, e), complete it.  The
//  record is read, never fed back into a kernel (rule 9's diagnostic
//  use).  Nothing here changes a value any kernel computes.
//
//  Host builds: everything below compiles to nothing (the host already
//  aborts at the refusal, with hem_diag naming the cell).  CUDA only
//  for now (HIP has the same hardware registers; not wired).
// =====================================================================

#if !defined(HEM_NO_AMREX)
#include <AMReX_Gpu.H>

namespace hem {
namespace devfail {

enum Site : int {
    SITE_UNSCOPED  = 0,   // no Scope open in this thread: an operator without one
    SITE_CTOPRIM   = 1,   // ps_augment_primitives, the cell's own state
    SITE_FACE      = 2,   // the face solve, a reconstructed edge state (direction, side)
    SITE_FLOORS    = 3,   // PS_floors.H, the cell
    SITE_RELAX     = 4,   // PS_relax.H, the cell
    SITE_CORRIDOR  = 5,   // PS_corridor.H, the cell
    SITE_FACE_STATE = 6,  // the order-2 face states, solved once per cell (GPU review item B1)
    SITE_N         = 7
};

enum Cause : int {
    CAUSE_NOROOT_LO = 1,  // e below the coldest reachable state on the branch
    CAUSE_NOROOT_HI = 2,  // e above the hottest reachable state on the branch
    CAUSE_EMIX      = 3,  // the resync's tripwire: the mixture energy is outside the presence band (follow-up 31)
    CAUSE_N         = 4
};

constexpr int NREC = 64;

struct Rec {
    unsigned long long word;
    double rho, e;
    int phase;            // 1 liquid, 2 vapour
};

struct Store {
    unsigned long long wmin;            // atomic min of the packed words
    unsigned long long nfail;           // refusals since the run started
    unsigned long long ncause[CAUSE_N];
    Rec rec[NREC];                      // the first NREC, arrival order
};

struct Slot {
    short i, j, k;
    signed char site, dir, side, pad;
};

//  Packing: 13 bits each for k, j, i (offset by 64, so ghost and nodal
//  indices down to -64 stay non-negative), then site (4 bits),
//  direction (2), side (2), cause (4).
constexpr int OFF = 64;
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
unsigned long long pack(int i, int j, int k, int site, int dir, int side, int cause)
{
    const unsigned long long m13 = 0x1FFFULL, m4 = 0xFULL, m2 = 0x3ULL;
    return ((((unsigned long long)(k + OFF)) & m13) << 38)
         | ((((unsigned long long)(j + OFF)) & m13) << 25)
         | ((((unsigned long long)(i + OFF)) & m13) << 12)
         | ((((unsigned long long)site)      & m4)  << 8)
         | ((((unsigned long long)(dir + 1)) & m2)  << 6)
         | ((((unsigned long long)(side + 1))& m2)  << 4)
         |  (((unsigned long long)cause)     & m4);
}

#if defined(AMREX_USE_CUDA)
#if !defined(AMREX_USE_GPU_RDC)
#error "hem_devfail.H: the device failure channel needs relocatable device code (USE_GPU_RDC=TRUE)"
#endif
//  Up to 1024 SMs x 64 warps x 32 lanes; an SM index beyond that shares
//  the last slot (a mislabel at worst, never a missed refusal).
constexpr unsigned NSLOT = 1024u * 64u * 32u;
extern __device__ Slot  g_slot[NSLOT];
extern __device__ Store g_store;

#if defined(__CUDA_ARCH__)
__device__ __forceinline__ unsigned slot_index()
{
    unsigned sm, warp, lane;
    asm volatile("mov.u32 %0, %%smid;"   : "=r"(sm));
    asm volatile("mov.u32 %0, %%warpid;" : "=r"(warp));
    asm volatile("mov.u32 %0, %%laneid;" : "=r"(lane));
    const unsigned s = (sm * 64u + warp) * 32u + lane;
    return s < NSLOT ? s : NSLOT - 1u;
}
#endif

//  A per-cell driver's marker: open at the top of the cell's work, the
//  slot's site cleared at the end of the enclosing block.
struct Scope {
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    Scope(int i, int j, int k, int site, int dir = -1, int side = -1) noexcept
    { reset(i, j, k, site, dir, side); }
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    void reset(int i, int j, int k, int site, int dir = -1, int side = -1) noexcept
    {
        AMREX_IF_ON_DEVICE((
            Slot& s = g_slot[slot_index()];
            s.i = short(i); s.j = short(j); s.k = short(k);
            s.site = (signed char)site; s.dir = (signed char)dir; s.side = (signed char)side;
        ))
        AMREX_IF_ON_HOST((amrex::ignore_unused(i, j, k, site, dir, side);))
    }
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    ~Scope() noexcept
    {
        AMREX_IF_ON_DEVICE((g_slot[slot_index()].site = (signed char)SITE_UNSCOPED;))
    }
    Scope(const Scope&) = delete;
    Scope& operator=(const Scope&) = delete;
};

//  A refusal with its cause given (ps_eos_noroot through record below;
//  the resync's tripwire with CAUSE_EMIX, phase 0 = the mixture).
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void record_cause(double rho, double e, int cause, int phase) noexcept
{
    AMREX_IF_ON_DEVICE((
        const Slot s = g_slot[slot_index()];
        const bool scoped = (s.site != SITE_UNSCOPED);
        const unsigned long long w = scoped
            ? pack(s.i, s.j, s.k, s.site, s.dir, s.side, cause)
            : pack(8191 - OFF, 8191 - OFF, 8191 - OFF, SITE_UNSCOPED, -1, -1, cause);
        atomicMin(&g_store.wmin, w);
        atomicAdd(&g_store.ncause[cause], 1ULL);
        const unsigned long long n = atomicAdd(&g_store.nfail, 1ULL);
        if (n < (unsigned long long)NREC) {
            g_store.rec[n].word = w; g_store.rec[n].rho = rho;
            g_store.rec[n].e = e;    g_store.rec[n].phase = phase;
        }
    ))
    AMREX_IF_ON_HOST((amrex::ignore_unused(rho, e, cause, phase);))
}

//  Called by ps_eos_noroot on the device.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void record(double rho, double e, double e_bound, int phase) noexcept
{
    record_cause(rho, e, (e <= e_bound) ? CAUSE_NOROOT_LO : CAUSE_NOROOT_HI, phase);
}

#define HEM_DEVFAIL_SCOPE(name, ...) ::hem::devfail::Scope name(__VA_ARGS__)
#define HEM_DEVFAIL_RESET(name, ...) name.reset(__VA_ARGS__)
#else
#define HEM_DEVFAIL_SCOPE(name, ...) ((void)0)
#define HEM_DEVFAIL_RESET(name, ...) ((void)0)
#endif   // AMREX_USE_CUDA

//  Host: after the operators of a stage, read the record; any refusal
//  aborts the run with the cell, the operator and the cause.  `where`
//  names the check point.  No-op on host builds.
void check(const char* where, int level, int step);

}   // namespace devfail
}   // namespace hem

#else   // HEM_NO_AMREX
#define HEM_DEVFAIL_SCOPE(name, ...) ((void)0)
#define HEM_DEVFAIL_RESET(name, ...) ((void)0)
#endif

#endif
