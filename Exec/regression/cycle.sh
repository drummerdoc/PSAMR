#!/bin/zsh
# One proof cycle: build the four Mac binaries (llvm), run the regression set as <tag>, compare it bitwise with <base>,
# and print the IMEX runs' difference level (their Newton tolerance moves them at about 4e-11 between some builds).
# Usage: cycle.sh tag [base]   Data in $PSAMR_REG (default ~/src/PSAMR-trial/regression).
H=${0:A:h:h:h}; REG=${PSAMR_REG:-$HOME/src/PSAMR-trial/regression}; HERE=${0:A:h}
TAG=$1; BASE=${2:-ref}
[ -n "$TAG" ] || { echo "usage: cycle.sh tag [base]"; exit 2; }
[ -d $REG/$BASE ] || { echo "no reference set $REG/$BASE"; exit 2; }
mkdir -p $REG/logs
( cd $H/Exec/CO2_RiemannSuite && make -j4 COMP=llvm USE_MPI=FALSE DIM=1 KEEP_BUILDINFO_CPP=TRUE > $REG/logs/build1d_$TAG.log 2>&1; echo "1d make exit $?" ) &
( cd $H/Exec/CO2_TBlowdown && make -j4 COMP=llvm USE_MPI=FALSE DIM=2 KEEP_BUILDINFO_CPP=TRUE > $REG/logs/buildtb_$TAG.log 2>&1; echo "tb make exit $?" ) &
( cd $H/Exec/CO2_XC2D && make -j4 COMP=llvm USE_MPI=TRUE DIM=2 KEEP_BUILDINFO_CPP=TRUE > $REG/logs/buildxc_$TAG.log 2>&1; echo "xc make exit $?" ) &
( cd $H/Exec/CO2_ADV2D && make -j4 COMP=llvm USE_MPI=FALSE DIM=2 KEEP_BUILDINFO_CPP=TRUE > $REG/logs/buildfb_$TAG.log 2>&1; echo "fb make exit $?" ) &
wait
nerr=$(cat $REG/logs/build{1d,tb,xc,fb}_$TAG.log | grep -c "error:")
if [ "$nerr" != "0" ]; then echo "BUILD FAILED ($nerr errors), cycle $TAG stopped"; grep -m3 -A2 "error:" $REG/logs/build*_$TAG.log; echo DONE_CYCLE_$TAG; exit 1; fi
$HERE/run_refs.sh $TAG
$HERE/check.sh $TAG $BASE
for n in tb_imex xc_imex; do echo "== $n $BASE vs $TAG"; a=$(ls -d $REG/$BASE/$n/plt* | tail -1); b=$(ls -d $REG/$TAG/$n/plt* | tail -1); python3 $HERE/pfdiff.py $a $b 2>&1 | grep -E "worst"; done
echo DONE_CYCLE_$TAG
