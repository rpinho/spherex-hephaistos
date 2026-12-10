#!/bin/sh
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 MAX_WORKERS=2
export MPLCONFIGDIR="$PWD/scratch/mpl"
run() { nice -n 15 .venv/bin/python "$@"; }
if [ "${1:-}" = '--archives' ]; then
    run 05c_archive_inventory.py
    run 05d_archive_images.py
fi
run 04_pipeline_worker.py A B C D E F G H I J NegCtrl_01 NegCtrl_02 NegCtrl_03 NegCtrl_04 NegCtrl_05 NegCtrl_06 NegCtrl_07 NegCtrl_08 NegCtrl_09 NegCtrl_10 PosCtrl_Debris_CH PosCtrl_PAH_W0735 PosCtrl_PAH_IRAS16329
run 06b_dipole_free_offset_check.py
run 06c_field_diagnostics.py
run 05_f_allwise_check.py
run 05b_wise_visual_and_psf_cal.py
run 05e_field_quality.py
run 08_compile_report_tables.py
run 07_make_figures.py
run 08b_write_stage1_report.py
run 09_verify_stage1.py
