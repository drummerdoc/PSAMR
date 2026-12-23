#!/bin/zsh
# Run the 23-run regression set into $PSAMR_REG/<tag>: B5 at eight settings, the 21-case battery fingerprint,
# the blowdown tube at five (one with the mass limiter off), XC2D on four ranks at four, the fine-box advection at three.
# Usage: run_refs.sh [tag]   (default tag: ref).  EXTRA="..." adds inputs to every run.
H=${0:A:h:h:h}; REG=${PSAMR_REG:-$HOME/src/PSAMR-trial/regression}
R=$REG; TAG=${1:-ref}; EXTRA=${EXTRA:-}
cd $H/Exec/CO2_RiemannSuite
EXE=./PSAMR1d.llvm.TPROF.PS.PR.ex
B5="prob.phase_L=3 prob.phase_R=3 prob.T_L=270 prob.T_R=260 prob.x_qual_L=0.3 prob.x_qual_R=0.7 prob.u_L=0 prob.u_R=0 stop_time=2.466938e-3 amr.n_cell=256 PSAMR.ps_do_relax=1 PSAMR.ps_theta_tau=2.0e-6 PSAMR.ps_mt_tau=0 PSAMR.ps_flash_tau=0 amr.plot_int=-1 amr.plot_per=2.466938e-3 amr.check_int=-1 PSAMR.cfl=0.25"
O4B="PSAMR.do_mol=1 PSAMR.rk_order=3 PSAMR.ps_wp_order=4 PSAMR.ps_diag_mass=1 PSAMR.ps_pres_diag=1 PSAMR.ps_relax_mode=6"
run1d() { d=$R/$TAG/$1; rm -rf $d; mkdir -p $d; shift; $EXE inputs ${=B5} "$@" ${=EXTRA} amr.plot_file=$d/plt amr.check_file=$d/chk > $d/run.log 2>&1; echo "1d $(basename $d) exit $?"; }
run1d b5_o2      ${=O4B} PSAMR.ps_x3f_step_tol_a=-1
run1d b5_o2ctl   ${=O4B}
run1d b5_imex    ${=O4B} PSAMR.ps_imex=3
run1d b5_rk4     ${=O4B} PSAMR.rk_stages=4
run1d b5_heun    PSAMR.do_mol=1 PSAMR.rk_order=2 PSAMR.ps_wp_order=2 PSAMR.ps_relax_mode=6 PSAMR.ps_strang=1
run1d b5_m2      ${=O4B} PSAMR.ps_relax_mode=2
run1d b5_o4lie   ${=O4B} PSAMR.ps_strang=0 PSAMR.ps_rk_project=0
run1d b5_x3fo1   ${=O4B} PSAMR.ps_x3f_order=1
export EXE=$PWD/PSAMR1d.llvm.TPROF.PS.PR.ex PSAMR_EXE=$PWD/PSAMR1d.llvm.TPROF.PS.PR.ex
python3 characterize.py record aud_$TAG --defaults > $R/$TAG/char.log 2>&1; echo "fingerprint exit $?"
cd $H/Exec/CO2_TBlowdown
O4="PSAMR.do_mol=1 PSAMR.rk_order=3 PSAMR.ps_wp_order=4 PSAMR.ps_validate=1"
runtb() { d=$R/$TAG/$1; rm -rf $d; mkdir -p $d; shift; ./PSAMR2d.llvm.TPROF.PS.PR.ex inputs-x "$@" ${=EXTRA} amr.plot_int=300 amr.plot_file=$d/plt amr.check_file=$d/chk > $d/run.log 2>&1; echo "tb $(basename $d) exit $?"; }
runtb tb_bare    PSAMR.ps_validate=1
runtb tb_o4      ${=O4}
runtb tb_o4mp0   ${=O4} PSAMR.ps_wp_mass_pos=0
runtb tb_imex    ${=O4} PSAMR.ps_imex=3
runtb tb_rk4     ${=O4} PSAMR.rk_stages=4
cd $H/Exec/CO2_XC2D
O4X="PSAMR.do_mol=1 PSAMR.rk_order=3 PSAMR.ps_wp_order=4 PSAMR.cf_interp=quartic_limited"
runxc() { d=$R/$TAG/$1; rm -rf $d; mkdir -p $d; shift; mpirun -np 4 ./PSAMR2d.llvm.TPROF.MPI.PS.PR.ex inputs amr.max_level=1 max_step=40 amr.plot_int=40 "$@" ${=EXTRA} amr.plot_file=$d/plt amr.check_file=$d/chk > $d/run.log 2>&1; echo "xc $(basename $d) exit $?"; }
runxc xc_o4      ${=O4X}
runxc xc_imex    ${=O4X} PSAMR.ps_imex=3
runxc xc_rk4     ${=O4X} PSAMR.rk_stages=4
runxc xc_bare
cd $H/Exec/CO2_ADV2D
runfb() { d=$R/$TAG/$1; rm -rf $d; mkdir -p $d; shift; ./PSAMR2d.llvm.TPROF.PS.PR.ex inputs-fb-rk2 "$@" ${=EXTRA} amr.plot_files_output=1 amr.plot_int=-1 amr.plot_per=5.0e-4 amr.plot_file=$d/plt amr.check_file=$d/chk > $d/run.log 2>&1; echo "fb $(basename $d) exit $?"; }
runfb fb_o4   PSAMR.do_mol=1 PSAMR.rk_order=3 PSAMR.ps_wp_order=4 PSAMR.cf_interp=quartic_limited
runfb fb_rk4  PSAMR.do_mol=1 PSAMR.rk_order=3 PSAMR.ps_wp_order=4 PSAMR.cf_interp=quartic_limited PSAMR.rk_stages=4
runfb fb_q    PSAMR.do_mol=1 PSAMR.rk_order=3 PSAMR.ps_wp_order=4 PSAMR.cf_interp=quartic
echo DONE_REFS_$TAG
