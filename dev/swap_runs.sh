#!/bin/sh
# =============================================================================
# swap_runs.sh  —  the blocked-design reruns on the level-balanced design
# (output/design_blocked_swap.rds, outputs tagged _swap), controlled without Claude.
# Run from Ch1_LatentClass/analysis:
#   sh dev/swap_runs.sh status   lanes alive, cells saved per run, memory pressure
#   sh dev/swap_runs.sh start    starts every lane that is not running; saved cells are skipped
#   sh dev/swap_runs.sh stop     ends every lane before its next cell; deletes nothing
# Four lanes: the mixed-logit benchmark on continuous (k1) and on discrete classes
# (discrete), and the package comparison in two shards (stress1, stress2). Each lane
# runs in its own session under caffeinate, so it outlives the terminal, VS Code and
# Claude; it saves after every cell and appends to its log in output/. When a run's
# last cell is saved it writes output/<run>_swap.{csv,rds} and prints its summary at
# the end of its log. A closed lid still sends the Mac to sleep; the lanes then
# pause and continue on wake. After a restart, run start again.
# =============================================================================
set -eu
cd "$(dirname "$0")/.."
PIDS=output/swap_runs; mkdir -p "$PIDS"
STOPF=output/blocked_swap.stop

# lane | script | shard | log
LANES="k1|dev/run_k1_mmnl_blocked.R|1/1|output/k1_mmnl_blocked_full_swap.log
discrete|dev/run_discrete_mmnl_blocked.R|1/1|output/discrete_mmnl_blocked_swap_part1.log
stress1|dev/stress_replicate_blocked.R|1/2|output/stress_replicate_blocked_swap_part1.log
stress2|dev/stress_replicate_blocked.R|2/2|output/stress_replicate_blocked_swap_part2.log"

alive() {  # alive <lane> <script>: the lane's recorded process runs that script
  [ -f "$PIDS/$1.pid" ] || return 1
  pid=$(cat "$PIDS/$1.pid")
  ps -p "$pid" -o command= 2>/dev/null | grep -q -- "$2"
}

case "${1:-status}" in
start)
  rm -f "$STOPF"
  echo "$LANES" | while IFS='|' read -r lane script shard log; do
    if alive "$lane" "$script"; then echo "$lane: running (pid $(cat "$PIDS/$lane.pid"))"; continue; fi
    env KLUE_DESIGN_FILE=output/design_blocked_swap.rds KLUE_OUT_TAG=swap KLUE_SHARD="$shard" \
        KLUE_SLEEP=0 KLUE_CORES=1 KLUE_MMNL_MEMORY_SAVER=TRUE \
        OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
        nohup python3 -c 'import os, sys; os.setsid(); os.execvp(sys.argv[1], sys.argv[1:])' \
        caffeinate -i Rscript "$script" >> "$log" 2>&1 &
    echo $! > "$PIDS/$lane.pid"
    echo "$lane: started (pid $!, log $log)"
  done ;;
stop)
  touch "$STOPF"
  echo "Stop file written: every lane ends before its next cell. Resume with: sh dev/swap_runs.sh start" ;;
status)
  echo "$LANES" | while IFS='|' read -r lane script shard log; do
    if alive "$lane" "$script"; then state="running"; else state="not running"; fi
    upd=$( [ -f "$log" ] && stat -f '%Sm' -t '%d %b %H:%M' "$log" || echo "no log")
    last=$(grep -E '^\[' "$log" 2>/dev/null | grep -v '\[klue' | tail -1 | cut -c1-100)
    echo "$lane ($state, log written $upd): $last"
  done
  Rscript -e '
    n_csv <- function(p) { f <- list.files("output", pattern = p, full.names = TRUE)
      if (!length(f)) 0L else nrow(unique(do.call(rbind, lapply(f, read.csv))[, 1:4])) }
    n_rds <- function(p) { f <- list.files("output", pattern = p, full.names = TRUE)
      if (!length(f)) 0L else length(unique(unlist(lapply(f, function(x) names(readRDS(x)))))) }
    cat(sprintf("cells saved: k1 %d of 80, discrete %d of 64, packages %d of 30\n",
      n_csv("^k1_mmnl_blocked_full_swap_part[0-9]+[.]csv$"), n_csv("^discrete_mmnl_blocked_swap_part[0-9]+[.]csv$"),
      n_rds("^stress_replicate_blocked_swap_part[0-9]+[.]rds$")))'
  [ -f "$STOPF" ] && echo "Stop file present: lanes end before their next cell."
  echo "memory pressure level: $(sysctl -n kern.memorystatus_vm_pressure_level) (1 normal, 2 warning, 4 critical)" ;;
*) echo "usage: sh dev/swap_runs.sh status|start|stop" >&2; exit 2 ;;
esac
