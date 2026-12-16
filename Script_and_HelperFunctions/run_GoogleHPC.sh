#!/bin/bash

CURRENT_DIR="$(pwd)"
echo "CURRENT_DIR: ${CURRENT_DIR}"

source "$CURRENT_DIR/runner_lib.sh"
echo "Running: $CURRENT_DIR/runner_lib.sh"

MatlabScripts="$CURRENT_DIR/matlab_scripts"
echo "Matlab Scripts are Located in: $MatlabScripts"



# ============================================================
# Single-patient runs
# ===========================================================


SCRIPTS=(
    "Fig23_Deterministic"
    "FigS2_HidBldonoff"
    "FigS3_TIConoff"
    "FigS4_EoT"
    "FigS5_WB_CCT_1pt"
)

OUTPUT_DIRS=(
    "Fig23_Deterministic"
    "FigS2_hidbld_on"
    "FigS3_TIC_onoff"
    "FigS4_EoT"
    "FigS5_WB_CCT_1pt"
)


for i in "${!SCRIPTS[@]}"; do

    SCRIPT="${SCRIPTS[$i]}"
    OUTPUT_DIR="${OUTPUT_DIRS[$i]}"
    # SAVE_DIR="$CURRENT_DIR/$OUTPUT_DIR"

    echo ""
    echo "=============================="
    echo "Starting Run: $MatlabScripts/$SCRIPT"
    echo "Output Dir:   $OUTPUT_DIR"
    echo "=============================="
    
    run_script "$SCRIPT" "$OUTPUT_DIR" 1 1 "$CURRENT_DIR" "$OUTPUT_DIR" "$MatlabScripts"

    echo ""
    echo "=============================="
    echo "Completed Run: $SCRIPT"
    echo "=============================="

done

# ============================================================
# Multi-patient runs
# ===========================================================
SCRIPTS=(
    "Fig5_run1_coag_blding"
    "Fig5_run2_coag_blding_12u"
    "Fig5_run2_coag_blding_15u"
    "Fig5_run2_coag_blding_18u"
    "Fig6_GDT_run8"
    "FigS8_run3_hdbld_cl3"
    "FigS8_run3b_hdbld_cl4"
    "FigS8_run4_TIC_cl3"
    "FigS8_run4b_TIC_cl4"
    "FigS9_TrueStochastic"
    "FigS13_noresus_nobleed"
    "FigS14_noresus_bleed"
)

OUTPUT_DIRS=(
    "Fig5_run1_coag_blding"
    "Fig5_run2_coag_blding_12u"
    "Fig5_run2_coag_blding_15u"
    "Fig5_run2_coag_blding_18u"
    "Fig6_GDT_run8"
    "FigS8_run3_hdbld_cl3"
    "FigS8_run3b_hdbld_cl4"
    "FigS8_run4_TIC_cl3"
    "FigS8_run4b_TIC_cl4"
    "FigS9_TrueStochastic"
    "FigS13_noresus_nobleed"
    "FigS14_noresus_bleed"
)

for i in "${!SCRIPTS[@]}"; do

    SCRIPT="${SCRIPTS[$i]}"
    OUTPUT_DIR="${OUTPUT_DIRS[$i]}"
    # SAVE_DIR="$CURRENT_DIR/$OUTPUT_DIR"

    echo ""
    echo "=============================="
    echo "Starting Run: $MatlabScripts/$SCRIPT"
    echo "Output Dir:   $OUTPUT_DIR"
    echo "=============================="
    
    run_script "$SCRIPT" "$OUTPUT_DIR" 100 25 "$CURRENT_DIR" "$OUTPUT_DIR" "$MatlabScripts"

    echo ""
    echo "=============================="
    echo "Completed Run: $SCRIPT"
    echo "=============================="

done

# ============================================================
# PAMPer run uses 250 patients
# ===========================================================
SCRIPTS=(
    "Fig7_PAMPer_run9"
)

OUTPUT_DIRS=(
    "Fig7_PAMPer_run9"
)

for i in "${!SCRIPTS[@]}"; do

    SCRIPT="${SCRIPTS[$i]}"
    OUTPUT_DIR="${OUTPUT_DIRS[$i]}"
    # SAVE_DIR="$CURRENT_DIR/$OUTPUT_DIR"

    echo ""
    echo "=============================="
    echo "Starting Run: $MatlabScripts/$SCRIPT"
    echo "Output Dir:   $OUTPUT_DIR"
    echo "=============================="
    
    run_script "$SCRIPT" "$OUTPUT_DIR" 250 25 "$CURRENT_DIR" "$OUTPUT_DIR" "$MatlabScripts"

    echo ""
    echo "=============================="
    echo "Completed Run: $SCRIPT"
    echo "=============================="

done

#run_script BldSim_20260905_FigS13_run6  run6_FS13_NoResus_NoBld  100 10
echo "ALL DONE VM3 $(date)"
