#!/bin/bash
# Makes the H100 round's data bundle on peart: $D/h100_bundle.tgz (checkpoints, deck, PRTab tables, reference plotfiles).
set -euo pipefail
D=/media/datastore/marcusd/CO2_PipeBreak; W=$D/h100_bundle; rm -rf $W; mkdir -p $W
cp -r $D/j100/o2/chk_j00410 $W/chk_o2
cp -r $D/j100/o4/chk_j00150 $W/chk_o4
cp $D/demo3_3d_L4_m6_o2_same/inputs.satjet_demo3_3d $W/
cp ~/src/PSAMR-trace/Source/EOS/PRTab/prtab_table_data.cpp ~/src/PSAMR-trace/Source/EOS/PRTab/prtab_table_params.H $W/
cp -r $D/lc2/o2_m/plt00420 $W/ref_o2
cp -r $D/lc2/o4_m/plt00160 $W/ref_o4
tar czf $D/h100_bundle.tgz -C $W .
ls -l $D/h100_bundle.tgz
