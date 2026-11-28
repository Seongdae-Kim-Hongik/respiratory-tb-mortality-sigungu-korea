#!/bin/bash
# Part of the public analysis code for district-level respiratory tuberculosis mortality in Korea, 2011-2024 (MIT licence). Inputs are read from environment variables; see README.md.
source ${ST_PROJECT}/env.sh
T=TBD; M=std3; RS="$SC/rslot_wrapper.sh"; RCLOG="$L/run_tbd_rc.log"; LG="$L/logs"; mkdir -p "$LG"
rcl(){ echo "$(date '+%F %T') rc=$2 $1" >> "$RCLOG"; }
bash -n "$0" || { rcl precheck_bash 1; exit 1; }
F=$(python3 -c "import pandas as pd;J=pd.read_csv('$L/gate/tables/G02c_outcome_jump_verdict.csv');print(int(J.source_break.sum()))"); [ "$F" = 0 ] || { rcl B7_assert 1; exit 1; }; rcl B7_assert_source_break0 0
for f in 81_fit_inla_tbd.R 81R_tbd_refit_lik.R 85_window_maps.R 88g_sens_suite.R 88h_ppc_varpart.R 88k_struct_kh.R 88k_struct_kh_anem.R 88X_tbd_extra.R; do Rscript -e "invisible(parse('$SC/$f'))" || { rcl "precheck_parse_$f" 1; exit 1; }; done
[ -z "$(grep -L 'num.threads' $SC/81_fit_inla_tbd.R $SC/81R_tbd_refit_lik.R $SC/88X_tbd_extra.R $SC/88g_sens_suite.R $SC/88h_ppc_varpart.R $SC/88k_struct_kh.R)" ] || { rcl precheck_threads 1; exit 1; }
[ -x "$RS" ] || { rcl precheck_rslot_exec 1; exit 1; }
rcl "precheck M=$M" 0
export TAG=$T ST_VER=$M ST_THREADS=1 ST_GRAPH="$L/graph_593.graph" SK_RSLOTS=1 NCO=PERIO
cd "$SC"
ST_MV_DEFER=1 ST_MV_PARTS=1 $RS Rscript 81_fit_inla_tbd.R $T > "$LG/81_main_$M.log" 2>&1; r=$?; rcl "81_main_$M" $r; [ $r = 0 ] || exit 1
for V in s577 s2 sc sage sexE x2021 sbl sedu snotif; do ( if [ $V = s577 ]; then unset ST_GRAPH; fi; ST_VER=$V ST_MV_N=2 ST_SENS_LITE=1 ST_MV_DEFER=1 $RS Rscript 81_fit_inla_tbd.R $T ) > "$LG/81_$V.log" 2>&1; rcl "81_$V" $?; done
$RS Rscript 81R_tbd_refit_lik.R $T > "$LG/81R_$M.log" 2>&1; rcl 81R_refit_lik $?
(cd "$SK" && python3 01_스크립트/87_window_grid.py $T $M) > "$LG/87.log" 2>&1; rcl 87_window_grid $?
$RS Rscript 85_window_maps.R $T $M > "$LG/85.log" 2>&1; rcl 85_window_maps $?
(cd "$SK" && python3 01_스크립트/86_yearly_maps_ehsa.py $T $M) > "$LG/86.log" 2>&1; rcl 86_yearly_maps_ehsa $?
(cd "$SK" && ST_VER=$M python3 01_스크립트/86b_ehsa_modified_mk_tbd.py) > "$LG/86b.log" 2>&1; rcl 86b_ehsa_mk $?
(cd "$SK" && python3 01_스크립트/88g_sens_prep.py $T $M PERIO) > "$LG/88gprep.log" 2>&1; rcl 88g_sens_prep $?
EXG=A $RS Rscript 88X_tbd_extra.R > "$LG/88X_A.log" 2>&1; rcl 88X_A $?
for G in nb struct kh; do $RS Rscript 88k_struct_kh.R $G > "$LG/88k_$G.log" 2>&1; rcl "88k_$G" $?; done
if grep -q 'KH_typeII FAILED\|KH_typeIV FAILED' "$LG/88k_kh.log"; then KH_INIT=0 $RS Rscript 88k_struct_kh_anem.R kh > "$LG/88k_kh_init0.log" 2>&1; rcl 88k_kh_init0 $?; fi
ST_MV_RANGE=1-200 $RS Rscript 81_fit_inla_tbd.R $T > "$LG/81_mv_1-200.log" 2>&1; rcl 81_mv_1-200 $?
ST_MV_PARTS=1 $RS Rscript 81_fit_inla_tbd.R $T > "$LG/81_merge.log" 2>&1; rcl 81_S7_merge $?
test -s "$L/results_$M/S7_multiverse_summary.csv" || rcl S7_summary_missing 1
for G in 1 2 3 4 5 6; do GROUP=$G $RS Rscript 88g_sens_suite.R > "$LG/88g_$G.log" 2>&1; rcl "88g_$G" $?; done
$RS Rscript 88h_ppc_varpart.R > "$LG/88h.log" 2>&1; rcl 88h $?
$RS Rscript 88k_struct_kh.R review > "$LG/88k_review.log" 2>&1; rcl 88k_review $?
(cd "$SK" && TAG=$T ST_VER=$M python3 01_스크립트/89g_sens_combine.py $T $M) > "$LG/89g.log" 2>&1; rcl 89g_sens_combine $?
rcl ALL_DONE 0; echo ALL_DONE
