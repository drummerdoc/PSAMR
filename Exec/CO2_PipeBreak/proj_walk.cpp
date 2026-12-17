// proj_walk.cpp -- replays the stage projection's Newton walk (hem::ps_pressure_relax_cell,
// hem_relax_x3.H) on one cell, off line, against the solver's PR branch inversion.
// J5 plan section 12.  Build:
//   g++ -O2 -std=c++17 -DHEM_NO_AMREX -I../../Source/EOS/PR proj_walk.cpp -o proj_walk
// Run:  [V=1] ./proj_walk alpha1 m1 m2 e1 e2 [step_cap_frac, default 0.3]
// (e1, e2 internal energies, J/kg; V=1 prints every iterate).
#include "hem_pr_state.H"
#include <cstdio>
#include <cmath>
#include <algorithm>
static const hem::PRFluid CO2 = hem::PRFluid::make(304.13, 7.3773e6, 0.22394, 0.04401,
    2.35681300e+00, 8.98412990e-03, -7.12206320e-06, 2.45730071e-09, -1.42885166e-13, 0.0);
static bool st(int b, double r, double e, double& P, double& T) {
  hem::State s; bool ok = hem::state_from_rho_e_phase_try(CO2, r, e, b==1?hem::Phase3::Liquid:hem::Phase3::Vapor, s);
  P = s.P; T = s.T; return ok && std::isfinite(s.P); }
int main(int argc, char** argv) {
  double a = atof(argv[1]), m1 = atof(argv[2]), m2 = atof(argv[3]), e1 = atof(argv[4]), e2 = atof(argv[5]);
  double tol = 1e-10, cap_frac = argc > 6 ? atof(argv[6]) : 0.3; double sumW1 = 0;
  for (int it = 0; it < 100000; ++it) {
    double r1 = m1/a, r2 = m2/(1-a), P1, P2, T1, T2;
    if (!st(1,r1,e1,P1,T1) || !st(2,r2,e2,P2,T2)) { printf("EOS fail\n"); return 1; }
    double Pd = P1-P2, Pm = std::max(fabs(P1),fabs(P2));
    if (getenv("V")) printf("it %2d a %.10f rho1 %.3f e1 %.1f P1 %.4e T1 %.2f | rho2 %.4f e2 %.1f P2 %.4e T2 %.2f\n", it, a, r1, e1, P1, T1, r2, e2, P2, T2);
    if (fabs(Pd) < tol*Pm) { { double P1,T1,P2,T2; st(1,m1/a,e1,P1,T1); st(2,m2/(1-a),e2,P2,T2); printf("cap %.3g: %d its, a %.10f rho1 %.3f e1 %.1f T1 %.2f | e2 %.1f T2 %.2f P %.5e, liquid dE %.4e J/m3\n", cap_frac, it, a, m1/a, e1, T1, e2, T2, P1, sumW1); } return 0; }
    double PI = 0.5*(P1+P2);
    auto pd = [&](double at) -> double { double P1t,P2t,T; double e1t = e1 - PI*(at-a)/(a*r1), e2t = e2 + PI*(at-a)/((1-a)*r2);
      if (!st(1,m1/at,e1t,P1t,T) || !st(2,m2/(1-at),e2t,P2t,T)) return NAN; return P1t-P2t; };
    double da = 1e-4*std::min(a,1-a), sl = (pd(a+da)-pd(a-da))/(2*da);
    double step = -Pd/sl, cap = cap_frac*std::min(a,1-a); step = std::max(-cap, std::min(cap, step));
    if (getenv("V")) printf("        PI %.4e slope %.4e step %.4e%s\n", PI, sl, step, fabs(step)==cap?" CAPPED":"");
    double an = a+step, d = an-a; e1 -= PI*d/(a*r1); e2 += PI*d/((1-a)*r2); sumW1 += -PI*d; a = an;
  }
  printf("not converged\n"); return 1;
}
