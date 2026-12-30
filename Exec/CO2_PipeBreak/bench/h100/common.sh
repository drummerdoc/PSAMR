# Shared settings for the H100 round (sourced by build.sbatch, time.sbatch, prof.sbatch).
# Overridable: PSAMR_GPU_TREE (aarch64 checkout), H100_DATA (unpacked bundle), H100_OUT (results), AMREX_HOME.
export LMOD_PAGER=none PAGER=cat GIT_PAGER=cat
# The GH200 (accel) environment and launch, as in Marc's working PeleLMeX job on Olivia.
# Lmod's functions read unset variables, so -u is off around them.
set +u
module --quiet purge
module load NRIS/GPU
module load CUDA/12.6.0
module load OpenMPI/5.0.3-GCC-13.3.0
set -u
export OMPI_MCA_pml=cm OMPI_MCA_mtl=ofi OMPI_MCA_mtl_ofi_av=table PRTE_MCA_ras_base_launch_orted_on_hn=1
export FI_PROVIDER=cxi FI_CXI_RX_MATCH_MODE=hybrid FI_MR_CACHE_MAX_COUNT=0 FI_LOG_LEVEL=warn
unset SLURM_MEM_PER_NODE SLURM_MEM_PER_CPU
# One rank on the job's one GPU.
LAUNCH=(srun --ntasks=1 --gpu-bind=single:1 --unbuffered --kill-on-bad-exit=0 --cpu-bind=cores stdbuf -oL -eL)
export AMREX_HOME=${AMREX_HOME:-$HOME/src/amrex}
T=${PSAMR_GPU_TREE:-$HOME/src/PSAMR-gh200}
B=${H100_DATA:-$HOME/h100data}
OUT=${H100_OUT:-$HOME/h100out}
BIN=$OUT/bin
HERE=$T/Exec/CO2_PipeBreak/bench/h100
mkdir -p "$OUT" "$BIN"
log() { echo "$(date "+%d %H:%M:%S") $*" | tee -a "$OUT/$LOGNAME_H100"; }
# The 10-step 3-D jet restarts used on peart (p1.sh, l2c.sh): same deck, same command-line settings.
O2="PSAMR.ps_strang=1 PSAMR.ps_rk_project=1 PSAMR.ps_rk_project_stall=1e-6 PSAMR.ps_wp_pos_cont=0 PSAMR.ps_mu=0.2 PSAMR.ps_pr_closure=1"
O4="PSAMR.ps_strang=1 PSAMR.ps_rk_project=1 PSAMR.ps_rk_project_stall=1e-6 PSAMR.ps_wp_pos_cont=1 PSAMR.ps_mu=0.2 PSAMR.ps_wp_order=4 PSAMR.rk_order=3 PSAMR.ps_x3f_order=2 PSAMR.do_mol=1 PSAMR.cf_interp=quartic_limited PSAMR.ps_wp_mass_pos=1 PSAMR.ps_pr_closure=1"
GEOM='amr.n_cell=256 64 64'
setc() { if [ "$1" = o2 ]; then chk=$B/chk_o2; s0=410; S="$O2"; ar=16000000000; else chk=$B/chk_o4; s0=150; S="$O4"; ar=24000000000; fi; }
FCOMPARE=$AMREX_HOME/Tools/Plotfile/fcompare.gnu.ex
