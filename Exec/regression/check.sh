#!/bin/zsh
# Compare every plotfile of $PSAMR_REG/<tag> with $PSAMR_REG/<base> (default ref), byte for byte, and the battery fingerprint.
# Usage: check.sh tag [base]
H=${0:A:h:h:h}; REG=${PSAMR_REG:-$HOME/src/PSAMR-trial/regression}
R=$REG; TAG=$1; BASE=${2:-ref}; fail=0
for d in $R/$BASE/*/; do n=$(basename $d); [ -d $R/$TAG/$n ] || { echo "MISSING $n"; fail=1; continue; }
  for p in $(ls -d $d/plt* | grep -v "\.old\."); do pn=$(basename $p); q=$R/$TAG/$n/$pn
    [ -d $q ] || { echo "MISSING $n/$pn"; fail=1; continue; }
    for c in $(cd $p && find . -name "Cell_D_*" | sort); do cmp -s $p/$c $q/$c || { echo "DIFF $n/$pn/$c"; fail=1; }; done
  done
done
cd $H/Exec/CO2_RiemannSuite && python3 characterize.py compare aud_$BASE aud_$TAG 2>&1 | tail -1
[ $fail = 0 ] && echo "BITWISE: every plotfile of $TAG identical to $BASE" || echo "BITWISE FAIL for $TAG against $BASE"
