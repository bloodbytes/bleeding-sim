RUNDIR="$(pwd)"
LOGDIR=$RUNDIR/logs


# CONCURRENCY=10
mkdir -p "$LOGDIR"
cd "$RUNDIR" || exit 1

run_script () {
  local MFILE=$1 ODIR=$2 NPAT=$3 PERB=$4
  
  # Take the base directory as an input ------
  local BASE_DIR=$5 SAVE_DIR=$6 MATLAB_SCRIPTS=$7
  # Take the base directory as an input ------
  local nbatch=$(( (NPAT + PERB - 1) / PERB ))

  # Timestamp for this run
  local TIMESTAMP=$(date '+%Y-%m-%d_%H')

  # make output directory if not present -----
  mkdir -p "$BASE_DIR/$SAVE_DIR"
  # -------------------------------------------

  cd "$RUNDIR" || exit 1
  echo ""
  echo "### $MFILE -> $ODIR ($NPAT patients)  $(date)"
  echo "### MATLAB scripts: $MATLAB_SCRIPTS"
  echo "### Base directory: $BASE_DIR"

  for b in $(seq 1 $nbatch); do
    local start=$(( (b-1)*PERB + 1 ))
    local end=$(( b*PERB )); [ $end -gt $NPAT ] && end=$NPAT
    echo "--- $MFILE batch $b/$nbatch: pt $start-$end  $(date +%T) ---"

    seq "$start" "$end" | xargs -P "$PERB" -I@ sh -c \
    "matlab -nojvm -singleCompThread -batch \"addpath('$MATLAB_SCRIPTS'); $MFILE(@, '$BASE_DIR', '$SAVE_DIR')\" > '$LOGDIR/${MFILE}_pt@_${TIMESTAMP}.log' 2>&1; echo '$MFILE pt @ rc='\$?"

    echo "--- done $(date +%T) | free $(free -g | awk 'NR==2{print $7}')G | $ODIR: $(find "$BASE_DIR/$SAVE_DIR" -maxdepth 1 -type f | wc -l) files ---"
  done
  echo "FINISHED $MFILE  $(date)"
}
