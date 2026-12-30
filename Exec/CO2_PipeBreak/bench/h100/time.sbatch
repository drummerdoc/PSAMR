#!/usr/bin/env bash
#SBATCH --job-name=h100_time
#SBATCH --account=nn12019k
#SBATCH --partition=accel
#SBATCH --qos=devel
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --gpus=1
#SBATCH --mem=64G
#SBATCH --time=02:00:00
#SBATCH --output=h100_time_%j.out
# H100 round, part B: 3-D jet restarts (10 steps; 50 for the box tests), each configuration twice, alternating.
# Wall time "Run time w/o init" per run in time.log; plotfiles of every variant compared with def's, and def's
# with peart's (sm_120) plotfiles from the bundle. Plan and predictions: bench/h100/README.md.
set -euo pipefail
LOGNAME_H100=time.log
source "${PSAMR_GPU_TREE:-$HOME/src/PSAMR-gh200}/Exec/CO2_PipeBreak/bench/h100/common.sh"
for e in def e0 e1 tab ni mti; do [ -x "$BIN/$e.ex" ] || { log "missing $BIN/$e.ex: run build.sbatch first"; exit 1; }; done
log "node $(hostname), $(nvidia-smi --query-gpu=name,memory.total --format=csv,noheader)"
R=$OUT/runs; mkdir -p "$R"
run() { # order, name, exe, steps, extra inputs...
  local o=$1 nm=$2 e=$3 n=$4; shift 4; setc "$o"
  local d=$R/${o}_$nm; rm -rf "$d"; mkdir -p "$d"; cd "$d"; cp "$B/inputs.satjet_demo3_3d" .
  set +e
  mpirun --bind-to none -np 1 "$BIN/$e.ex" inputs.satjet_demo3_3d "$GEOM" "geometry.prob_hi=4.0 1.0 1.0" amr.restart="$chk" \
    max_step=$((s0+n)) stop_time=0.1 $S amrex.the_arena_init_size=$ar amr.plot_file=plt amr.plot_int=$n amr.check_int=-1 \
    amrex.verbose=1 "$@" < /dev/null > run.log 2>&1
  local x=$?; set -e
  log "$o $nm ($e $*) exit $x, $(grep -a 'Run time w/o' run.log | tail -1)"
  rm -rf "$d"/chk*   # the deck's final checkpoint (as on peart, so the timings match); not needed afterwards
}
for o in o2 o4; do
  for r in "" _2; do
    run $o def$r   def 10
    run $o e0$r    e0  10
    run $o e1$r    e1  10
    run $o tab$r   tab 10
    run $o ni$r    ni  10
    run $o s4$r    def 10 amrex.max_gpu_streams=4
    [ $o = o4 ] && run $o ee1$r def 10 PSAMR.ps_wp_edge_eos=1
    run $o rg2m64$r   def 50 "amr.regrid_int=2 2 2 2" amr.max_grid_size=64  amr.blocking_factor=16
    run $o rg4m64$r   def 50 "amr.regrid_int=4 4 4 4" amr.max_grid_size=64  amr.blocking_factor=16
    run $o rg2m128$r  def 50 "amr.regrid_int=2 2 2 2" amr.max_grid_size=128 amr.blocking_factor=32
    run $o rg4m128$r  def 50 "amr.regrid_int=4 4 4 4" amr.max_grid_size=128 amr.blocking_factor=32
  done
done
for r in "" _2; do   # mass transfer: mode 2 (split finite-rate source, the only caller of the out-of-line functions)
  run o2 mtdef$r def 10 PSAMR.ps_relax_mode=2
  run o2 mtmti$r mti 10 PSAMR.ps_relax_mode=2
done
if [ -x "$FCOMPARE" ]; then
  last() { ls -d "$1"/plt* 2>/dev/null | tail -1; }
  for o in o2 o4; do
    for v in e0 e1 tab ni s4 ee1 def_2; do
      [ -d "$R/${o}_$v" ] || continue
      log "fcompare $o $v vs def: $("$FCOMPARE" "$(last "$R/${o}_def")" "$(last "$R/${o}_$v")" 2>&1 | tail -1 | tr -s ' ')"
    done
    log "fcompare $o def vs peart l2: $("$FCOMPARE" "$B/ref_$o" "$(last "$R/${o}_def")" 2>&1 | tail -1 | tr -s ' ')"
  done
  log "fcompare o2 mode2 mti vs def: $("$FCOMPARE" "$(last "$R/o2_mtdef")" "$(last "$R/o2_mtmti")" 2>&1 | tail -1 | tr -s ' ')"
fi
log DONE_TIME
