
#!/bin/bash

cd ~/Documents/MATLAB_Bleeding_Sim/run_himeno
cat > run_all.sh <<'EOF'

BASEDIR="$(pwd)"
echo ""
echo "CURRENT_DIR: ${BASEDIR}"

RUNDIR="$BASEDIR/matlab_scripts"
echo ""
echo "Matlab Scripts are Located in: $RUNDIR"

LOGDIR=$RUNDIR/logs

# N_patients for the first round of submissions -------
NPATIENTS=100
PERBATCH=20
CONCURRENCY=16
# STRATEGIES="WB CCT GDT PAMPer"

MATLAB_FILES=(
    "BldSim_20260905_Fig5_run1"
    "BldSim_20260905_Fig5_run2"
    "BldSim_20260905_FigS8_run3_hdbld_cl3"
    "BldSim_20260905_FigS8_run3b_hdbld_cl4"
    "BldSim_20260905_FigS8_run4_coag_cl3"
    "BldSim_20260905_FigS8_run4b_coag_cl4"
    "BldSim_20260905_FigS9_run5"
    "BldSim_20260905_FigS13_run6"
    "BldSim_20260905_FigS14_run7"
    "BldSim_20260905_Fig6_GDT_run8"
    "BldSim_20260905_Fig7_PAMPer_run9"
)

OUTPUT_DIRS=(
    "run1_F5_WB_vs_CCT_cls3"
    "run2_F5_WB_vs_CCT_cls4"
    "run3_FS8_HidBld_cls3"
    "run3b_FS8_HidBld_cls4"
    "run4_FS8_Coag_cls3"
    "run4b_FS8_Coag_cls4"
    "run5_FS9_purestoch"
    "run6_FS13_NoResus_NoBld"
    "run7_FS14_NoResus_WITHBld"
    "run8_F6_GDT"
    "run9_F7_PAMPer"
)


mkdir -p "$LOGDIR"

# ============================================================
# RUN EACH MATLAB FILE SEQUENTIALLY
# ============================================================


cd "$RUNDIR" || exit 1

echo "START $(date)"
echo "========================================"

for i in "${!MATLAB_FILES[@]}"; do

    MATLAB_FILE="${MATLAB_FILES[$i]}"
    OUTPUT_DIR="${OUTPUT_DIRS[$i]}"
    cd "$RUNDIR" || exit 1
    # Create output directory for THIS MATLAB file
    mkdir -p "$RUNDIR/$OUTPUT_DIR"

	echo ""
    echo "########################################"
    echo "STARTING $MATLAB_FILE"
    echo "OUTPUT DIR: $OUTPUT_DIR"
    echo "$(date)"
    echo "########################################"


    # --------------------------------------------------------
    # Run patients in batches
    # --------------------------------------------------------

  for b in $(seq 1 $(( NPATIENTS / PERBATCH )) ); do

    start=$(( (b-1)*PERBATCH + 1 ))
    end=$(( b*PERBATCH ))

    echo ""
    echo "--- $MATLAB_FILE batch $b: pt $start-$end  $(date +%T) ---"

    seq $start $end | xargs -P $CONCURRENCY -I@ sh -c \
      # "matlab -nojvm -singleCompThread -batch '${MATLAB_FILE}(@)' \
      # > '$LOGDIR/${MATLAB_FILE}_pt@.log' 2>&1; \
      "matlab -nojvm -singleCompThread -batch \"addpath('$MATLAB_SCRIPTS'); $MATLAB_FILE(@, '$BASE_DIR', '$OUTPUT_DIR')\" \
    > '$LOGDIR/${MATLAB_FILE}_pt@.log' 2>&1; \
      echo '$MATLAB_FILE pt @ rc=\$?'"

    echo "--- $MATLAB_FILE batch $batch done $(date +%T) | free $(free -g | awk 'NR==2{print $7}')G ---"
    echo "--- $OUTPUT_DIR has $(find "$RUNDIR/$OUTPUT_DIR" -maxdepth 1 -type f | wc -l) files ---"


  done

  echo ""
  echo "########################################"
  echo "FINISHED $MATLAB_FILE  $(date)"
  echo "########################################"

done


# ============================================================
# FINAL PAMPer RUN
# 250 patients
# ============================================================

echo ""
echo "########################################"
echo "########################################"
echo "Starting the Final Run of the PAMPer Module"
echo "########################################"
echo "########################################"


# Pamper run will require 250 patients, so just make a separete loop for Pamper script
# N_patients for the first round of submissions -------
NPATIENTS=250
PERBATCH=25


MATLAB_FILE="BldSim_20260905_Fig7_PAMPer_run9"
OUTPUT_DIR="run9_F7_PAMPer"
mkdir -p "$RUNDIR/$OUTPUT_DIR"
cd "$RUNDIR" || exit 1

echo ""
echo "########################################"
echo "STARTING $MATLAB_FILE"
echo "OUTPUT DIR: $OUTPUT_DIR"
echo "$(date)"
echo "########################################"


for i in "${!MATLAB_FILES[@]}"; do
    MATLAB_FILE="${MATLAB_FILES[$i]}"
    OUTPUT_DIR="${OUTPUT_DIRS[$i]}"
    mkdir -p "$RUNDIR/$OUTPUT_DIR"

  echo ""
  echo "########################################"
  echo "STARTING $MATLAB_FILE  $(date)"
  echo "########################################"

  for b in $(seq 1 $(( NPATIENTS / PERBATCH )) ); do

    start=$(( (b-1)*PERBATCH + 1 ))
    end=$(( b*PERBATCH ))

    echo ""
    echo "--- $MATLAB_FILE batch $b: pt $start-$end  $(date +%T) ---"

    seq $start $end | xargs -P $CONCURRENCY -I@ sh -c \
      "matlab -nojvm -singleCompThread -batch '${MATLAB_FILE}(@)' \
      > '$LOGDIR/${MATLAB_FILE}_pt@.log' 2>&1; \
      echo '$MATLAB_FILE pt @ rc=\$?'"

    echo "--- $MATLAB_FILE batch $batch done $(date +%T) | free $(free -g | awk 'NR==2{print $7}')G ---"
    echo "--- $OUTPUT_DIR has $(find "$RUNDIR/$OUTPUT_DIR" -maxdepth 1 -type f | wc -l) files ---"

  done

echo ""
echo "########################################"
echo "FINISHED $MATLAB_FILE"
echo "OUTPUT DIR: $OUTPUT_DIR"
echo "$(date)"
echo "########################################"


echo ""
echo "========================================"
echo "ALL MATLAB FILES DONE $(date)"
echo "========================================"


EOF
chmod +x run_all.sh
nohup ./run_all.sh > run_master.log 2>&1 &