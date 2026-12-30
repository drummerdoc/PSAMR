#!/usr/bin/env bash
#SBATCH --job-name=h100_prof
#SBATCH --account=nn12019k
#SBATCH --partition=accel
#SBATCH --qos=devel
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --gpus=1
#SBATCH --mem=64G
#SBATCH --time=02:00:00
#SBATCH --output=h100_prof_%j.out
# H100 round, part C: nsys timeline of def (3 steps, o2 and o4): steady step, idle share, launches, stream syncs,
# kernel groups and top kernels; ncu --set full on the relaxation (o2, o4) and PS_umeth (o4) kernels with the
# metrics of peart's 25 Dec capture. Plan and predictions: bench/h100/README.md.
set -euo pipefail
LOGNAME_H100=prof.log
source "${PSAMR_GPU_TREE:-$HOME/src/PSAMR-gh200}/Exec/CO2_PipeBreak/bench/h100/common.sh"
[ -x "$BIN/def.ex" ] || { log "missing $BIN/def.ex: run build.sbatch first"; exit 1; }
NSYS=$(command -v nsys || ls -d "${EBROOTCUDA:-/nonexistent}"/nsight-systems*/bin/nsys 2>/dev/null | head -1 || true)
NCU=$(command -v ncu || ls -d "${EBROOTCUDA:-/nonexistent}"/nsight-compute*/ncu 2>/dev/null | head -1 || true)
log "node $(hostname); nsys=${NSYS:-none} ncu=${NCU:-none}"
P=$OUT/prof; mkdir -p "$P"
for o in o2 o4; do
  [ -n "$NSYS" ] || break
  setc $o; d=$P/nsys_$o; rm -rf "$d"; mkdir -p "$d"; cd "$d"; cp "$B/inputs.satjet_demo3_3d" .
  set +e
  mpirun --bind-to none -np 1 "$NSYS" profile -f true -o "$d/nsys" --trace=cuda,nvtx,osrt --export=sqlite "$BIN/def.ex" \
    inputs.satjet_demo3_3d "$GEOM" "geometry.prob_hi=4.0 1.0 1.0" amr.restart="$chk" max_step=$((s0+3)) stop_time=0.1 $S \
    amrex.the_arena_init_size=$ar amr.plot_int=-1 amr.check_int=-1 < /dev/null > run.log 2>&1
  log "nsys $o exit $?"; set -e
  log "nsys $o: $(python3 "$HERE/kidle.py" "$d" 2>&1 | tail -1)"
  python3 "$HERE/l1a.py" "$d/nsys.sqlite" > "$d/groups.txt" 2>&1 || true
  python3 "$HERE/kdiff.py" "$d/nsys.sqlite" > "$d/top.txt" 2>&1 || true
  log "nsys $o groups:"; sed 's/^/    /' "$d/groups.txt" | tee -a "$OUT/prof.log"
  log "nsys $o top kernels:"; sed 's/^/    /' "$d/top.txt" | tee -a "$OUT/prof.log"
done
M=launch__registers_per_thread,launch__grid_size,gpu__time_duration.sum,sm__warps_active.avg.pct_of_peak_sustained_active,smsp__sass_inst_executed_op_local_ld.sum,smsp__sass_inst_executed_op_local_st.sum,sm__inst_executed_pipe_fp64.avg.pct_of_peak_sustained_active,sm__pipe_fp64_cycles_active.avg.pct_of_peak_sustained_active,smsp__thread_inst_executed_per_inst_executed.ratio,dram__throughput.avg.pct_of_peak_sustained_elapsed
cap() { # name, order, kernel regex, launches to skip, launches to capture
  local nm=$1 o=$2 re=$3 sk=$4 ct=$5; setc $o
  local d=$P/ncu_$nm; rm -rf "$d"; mkdir -p "$d"; cd "$d"; cp "$B/inputs.satjet_demo3_3d" .
  set +e
  mpirun --bind-to none -np 1 "$NCU" --set full --kernel-name-base demangled -k "regex:$re" --launch-skip $sk --launch-count $ct -f -o "$d/prof" \
    "$BIN/def.ex" inputs.satjet_demo3_3d "$GEOM" "geometry.prob_hi=4.0 1.0 1.0" amr.restart="$chk" max_step=$((s0+2)) stop_time=0.1 $S \
    amrex.the_arena_init_size=$ar amr.plot_int=-1 amr.check_int=-1 < /dev/null > run.log 2>&1
  log "ncu $nm exit $?, $(grep -ac '==PROF==' run.log) profiler lines$(grep -a 'ERR_NVGPUCTRPERM' run.log >/dev/null && echo ', NO COUNTER PERMISSION on this node')"
  "$NCU" -i "$d/prof.ncu-rep" --page details --csv > "$d/details.csv" 2>/dev/null
  "$NCU" -i "$d/prof.ncu-rep" --page raw --csv --metrics $M > "$d/raw.csv" 2>/dev/null
  set -e
}
if [ -n "$NCU" ]; then
  cap relax_o2 o2 "ps_apply_relaxation" 10 4
  cap umeth_o4 o4 "PS_umeth" 300 12
  cap relax_o4 o4 "ps_apply_relaxation" 10 4
fi
log DONE_PROF
