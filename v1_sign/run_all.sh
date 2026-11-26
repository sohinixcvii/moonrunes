#!/bin/bash
# v1 SIGN (TYPO), DIAGNOSTIC ONLY, NOT FOR THE PAPER
set -u
V=/private/tmp/claude-502/-Users-user-Documents-Codes-project3-moonrunes/3248f05b-fe24-42c1-9c34-ccb06f632db3/scratchpad/v1_sign_run
PY=/Users/user/miniconda3/envs/limtod/bin/python
export PYTHONPATH=$V/patch
export V1SIGN_PATCH=1
export V1SIGN_LOG=$V/logs/patch_events.log
export JUPYTER_PATH=$V/jupyter
cd $V/repo || exit 1
T0=$(date +%s)
for s in ring_tods predict_408 rhino; do
  echo "=== step $s start $(date)"
  t=$(date +%s)
  $PY run_pipeline.py --step $s --no-report || { echo "STEP $s FAILED"; exit 1; }
  now=$(date +%s)
  echo "=== step $s done in $((now - t)) s"
done
$PY run_pipeline.py --step report && echo "=== report done"
echo "=== data-identity check $(date)"
$PY $V/check_step2.py || { echo "DATA CHECK FAILED"; exit 1; }
echo "=== notebooks start $(date)"
$PY $V/run_notebooks.py \
  notebooks/tests_analysis/Part_A_Beam_matched_ring_TODs.ipynb \
  notebooks/tests_analysis/Part_B_Spectral_fits_along_the_ring_and_the_408_MHz_sky_models.ipynb \
  notebooks/tests_analysis/Part_E_T_T_indices_and_the_sky_models_against_TRIS.ipynb \
  notebooks/tests_analysis/Part_F_Haslam_and_the_sky_models_against_the_power_law_prediction.ipynb \
  notebooks/tests_analysis/Part_G_Haslam_calibrated_with_one_gain_and_offset.ipynb \
  notebooks/10_paper_plots.ipynb
now=$(date +%s)
echo "=== all done in $((now - T0)) s $(date)"
