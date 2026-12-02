#!/bin/bash
# Public runner: fits every model in the order used for the reported analysis.
# Requires the inputs described in README.md under ${ST_ROOT} (see "Folder layout").
# Every fit goes through _R3_prelude.R, which checks rows, variables and threads before each inla() call
# and stops on any failure. The beta-binomial likelihood comparison in 81R failed with an INLA program
# error in the reported run; if it fails again the chain stops at 81R (see README.md, "Known failure").
set -u
ST_ROOT="${ST_ROOT:?set ST_ROOT to the folder that holds 01_스크립트, 02_패널, 04_분석 and 00_shp}"
SC="$ST_ROOT/01_스크립트"; L="$ST_ROOT/04_분석/TBD"; G="$L/graph_593.graph"
export TAG=TBD ST_THREADS=1 R3_FIT_APPROVED=YES R3_FIT_OK=1 HW_RSLOT_CAP=1
unset ST_SHP ST_MV_RANGE ST_MV_N ST_MV_DEFER ST_MV_PARTS ST_SENS_LITE ST_RES_OUT ST_X_ONLY GUARD_EXPECT
mkdir -p "$L/logs"; cd "$SC" || exit 3
step(){ local n="$1"; shift; env "$@" > "$L/logs/$n.log" 2>&1 || { echo "step $n failed (see logs/$n.log)"; exit 1; }; echo "done $n"; }
python3 -B 80_R3_build_inputs.py || exit 1
python3 -B make_expected_rows_R3.py || exit 1
python3 -B 88g_R3_prep.py || exit 1
RS=(Rscript)
step 88F_first ST_VER=std3 ST_GRAPH="$G" "${RS[@]}" 88F_first_main.R
step 81_std3 ST_VER=std3 ST_GRAPH="$G" "${RS[@]}" 81_fit_inla_tbd.R TBD
step 81_s577 ST_VER=s577 ST_MV_N=2 ST_SENS_LITE=1 ST_MV_DEFER=1 ST_MV_PARTS=1 "${RS[@]}" 81_fit_inla_tbd.R TBD
for v in s2 sc sage sexE x2021 sbl sedu; do step 81_$v ST_VER=$v ST_GRAPH="$G" ST_MV_N=2 ST_SENS_LITE=1 ST_MV_DEFER=1 ST_MV_PARTS=1 "${RS[@]}" 81_fit_inla_tbd.R TBD; done
V=(ST_VER=std3 ST_GRAPH="$G")
step 81R "${V[@]}" "${RS[@]}" 81R_tbd_refit_lik.R TBD
step 85 "${V[@]}" "${RS[@]}" 85_window_maps.R TBD std3
step 88X "${V[@]}" EXG=A "${RS[@]}" 88X_tbd_extra.R
for g in nb struct kh; do step 88k_$g "${V[@]}" "${RS[@]}" 88k_struct_kh.R $g; done
for g in 1 2 3 5; do step 88g_$g "${V[@]}" GROUP=$g "${RS[@]}" 88g_sens_suite.R; done
step 88h "${V[@]}" "${RS[@]}" 88h_ppc_varpart.R
step 88k_review "${V[@]}" "${RS[@]}" 88k_struct_kh.R review
step 88T "${V[@]}" "${RS[@]}" 88T_R3_table_sens.R
python3 -B 90_R3_collect.py || exit 1
echo "all steps finished"
