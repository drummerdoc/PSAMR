#!/usr/bin/env bash
#SBATCH --job-name=h100_build
#SBATCH --account=nn12019k
#SBATCH --partition=accel
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --gpus=1
#SBATCH --mem-per-gpu=180G
#SBATCH --time=04:00:00
#SBATCH --output=h100_build_%j.out
# H100 round, part A: six 3-D CUDA executables of the same commit, one at a time (clean object directory between),
# with build time and peak compile memory; resource usage (registers, stack) of def and ni; fcompare for aarch64.
# Needs: $T at 07ac49a1 or later, the bundle unpacked in $B (tables). Plan: bench/h100/README.md.
set -euo pipefail
LOGNAME_H100=build.log
source "${PSAMR_GPU_TREE:-$HOME/src/PSAMR-gh200}/Exec/CO2_PipeBreak/bench/h100/common.sh"
J=${J:-32}   # 32 compiles at once; the heaviest file alone needs ~62 GB (PS_MT_INLINE)
cd "$T"
git merge-base --is-ancestor 07ac49a1 HEAD || { log "tree $(git rev-parse --short HEAD) lacks 07ac49a1: git pull first"; exit 1; }
log "tree $(git rev-parse --short HEAD), node $(hostname), $(nvidia-smi --query-gpu=name --format=csv,noheader)"
cp "$B"/prtab_table_data.cpp "$B"/prtab_table_params.H "$T/Source/EOS/PRTab/"
cd "$T/Exec/CO2_PipeBreak"
one() { # name, make arguments...
  local nm=$1; shift
  rm -rf tmp_build_dir
  local t0=$(date +%s)
  /usr/bin/time -v make -j "$J" DIM=3 USE_MPI=TRUE USE_CUDA=TRUE CUDA_ARCH=90 "$@" > "$OUT/build_$nm.log" 2>&1 || { log "$nm BUILD FAILED, see build_$nm.log"; return 1; }
  local exe=$(ls -t PSAMR3d.gnu*MPI.CUDA.PS.*.ex | head -1)
  cp "$exe" "$BIN/$nm.ex"
  log "$nm: $(( $(date +%s) - t0 )) s, $(grep 'Maximum resident' "$OUT/build_$nm.log" | tr -s ' \t' ' '), from $exe"
}
one def
one e0 PS_EOS_NEWTON=0
one e1 PS_EOS_NEWTON=1
one ni PS_EOS_NOINLINE=TRUE
one tab Eos_Model=PRTab
one mti PS_MT_INLINE=TRUE
rm -rf tmp_build_dir
cuobjdump --dump-resource-usage "$BIN/def.ex" > "$OUT/res_def.txt" 2>&1 || true
cuobjdump --dump-resource-usage "$BIN/ni.ex"  > "$OUT/res_ni.txt"  2>&1 || true
( cd "$AMREX_HOME/Tools/Plotfile" && make -j 8 USE_MPI=FALSE USE_CUDA=FALSE > "$OUT/build_fcompare.log" 2>&1 ) && log "fcompare: $(ls "$FCOMPARE")" || log "fcompare build failed (comparisons will be skipped)"
log DONE_BUILD
