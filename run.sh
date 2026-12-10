#!/bin/sh

#PBS -N triangle-count
#PBS -o ./triangle-count.o
#PBS -j oe
#PBS -q shortCPUQ
#PBS -l walltime=04:00:00
#PBS -l select=1:ncpus=16:mem=8gb

# Emits raw data only; nothing is aggregated here. Medians, p90, speedup T1/Tp,
# efficiency and the break-even analysis are derived later from the CSVs.
#
#   results/samples.csv      one row per measured run (counting + preprocessing)
#   results/phases.csv       one row per measured run and preprocessing phase
#   results/meta.csv         structural statistics, once per configuration
#   results/environment.txt  machine, compiler, git commit, flags of each build
#   results/raw/             full output of every measured run
#
# Variants (one build each, schedule(runtime) everywhere):
#   omp-degree  OpenMP, edges oriented by ascending degree   (main method)
#   seq-degree  no OpenMP, oriented by degree                (speedup baseline)
#   omp-id      OpenMP, edges oriented by vertex id          (ordering baseline)
#   seq-id      no OpenMP, oriented by vertex id
# Sequential variants run once with threads=1 and schedule=none. The process is
# repeated in the shell (one process per sample), so p90 is a real order
# statistic.
#
# Every knob can be overridden from the environment, e.g.
#   qsub -v MEASURED_RUNS=10,VARIANTS=omp-id,RESULTS=results-id run.pbs
#   DATASETS="wiki-Talk.txt" MEASURED_RUNS=3 sh run.pbs
# Schedules are written kind[:chunk] (colon, so qsub -v and the CSVs stay safe):
#   SCHEDULES="static dynamic:1 dynamic:64 guided:64"
# EXPECTED optionally holds published triangle counts, "name=count ...".

set -eu
cd "${PBS_O_WORKDIR:-$PWD}"

DATASETS=${DATASETS:-"ca-AstroPh.txt  ca-CondMat.txt  ca-HepTh.txt  com-dblp.ungraph.txt  facebook_combined.txt  wiki-Talk.txt"}
THREAD_COUNTS=${THREAD_COUNTS:-"1 2 4 8 16"}
SCHEDULES=${SCHEDULES:-"static dynamic:64 guided:64"}
VARIANTS=${VARIANTS:-"omp-degree seq-degree omp-id seq-id omp-degree-desc seq-degree-desc"}
WARMUP_RUNS=${WARMUP_RUNS:-1}
MEASURED_RUNS=${MEASURED_RUNS:-20}
EXPECTED=${EXPECTED:-""}

APPEND=${APPEND:-0}

RESULTS=${RESULTS:-results}
RAW="$RESULTS/raw"
ENVFILE="$RESULTS/environment.txt"

mkdir -p "$RAW"
if [ "$APPEND" != 1 ]; then
  rm -rf "$RAW"
  mkdir -p "$RAW"

  printf 'dataset,variant,schedule,chunk,threads,run,count_ms,preprocess_ms,triangles\n' \
    > "$RESULTS/samples.csv"
  printf 'dataset,variant,schedule,chunk,threads,run,phase,ms\n' \
    > "$RESULTS/phases.csv"
  printf 'dataset,variant,schedule,chunk,threads,label,value\n' \
    > "$RESULTS/meta.csv"

  {
    echo "date:        $(date -u '+%Y-%m-%dT%H:%M:%SZ')"
    echo "host:        $(hostname)"
    echo "directory:   $(pwd)"
    echo "git commit:  $(git rev-parse HEAD 2>/dev/null || echo unknown)"
    echo "git dirty:   $(git status --porcelain 2>/dev/null | wc -l) modified files"
    echo "compiler:    $(gcc --version 2>&1 | head -n 1)"
    echo "OpenMP env:  OMP_PROC_BIND=close OMP_PLACES=cores (all variants)"
    echo
    lscpu 2>/dev/null || true
    echo
    taskset -cp $$ 2>/dev/null || true
    echo
    numactl -s 2>/dev/null || true
  } > "$ENVFILE"
fi

{
  echo
  echo "#### invocation $(date -u '+%Y-%m-%dT%H:%M:%SZ') on $(hostname)"
  echo "datasets:    $DATASETS"
  echo "threads:     $THREAD_COUNTS"
  echo "schedules:   $SCHEDULES"
  echo "variants:    $VARIANTS"
  echo "runs:        $WARMUP_RUNS warm-up + $MEASURED_RUNS measured"
} >> "$ENVFILE"

echo "Running in: $(pwd) on node $(hostname), $(nproc) cores"
echo "variants:   $VARIANTS"
echo "datasets:   $DATASETS"
echo "threads:    $THREAD_COUNTS"
echo "schedules:  $SCHEDULES"
echo "runs:       $WARMUP_RUNS warm-up + $MEASURED_RUNS measured"
echo

# build <variant> <openmp> <orient> <orient_descending>
# The Makefile tracks CPPFLAGS/CFLAGS/LDFLAGS, so switching variants triggers a
# full, correct rebuild.
build() {
  makeargs="ENABLE_OPENMP=$2 ORIENT_BY_DEGREE=$3 ORIENT_BY_DEGREE_DESCENDING=$4 COUNT_TRIANGLES_SCHED_TYPE_RUNTIME=true"
  log="$RAW/build.$1.log"
  echo "=== building $1 ($makeargs) ==="
  if ! make -j "$(nproc)" build-release $makeargs > "$log" 2>&1; then
    cat "$log" >&2
    exit 1
  fi
  {
    echo
    echo "== build: $1 =="
    echo "make build-release $makeargs"
    sed -n '/^Compiled with/,$p' "$log"
  } >> "$ENVFILE"
}

# stat_of <label> <output>: value of a `STAT,<label>,<value>` line.
stat_of() {
  printf '%s\n' "$2" | awk -F, -v l="$1" '$1 == "STAT" && $2 == l { print $3; exit }'
}

# The count must not depend on variant, schedule or thread count, and must match
# the published value when one is given.
check_triangles() {
  ref="$RAW/$1.triangles"
  if [ -f "$ref" ]; then
    if [ "$(cat "$ref")" != "$2" ]; then
      echo "ERROR: $1: T(G)=$2 but an earlier run gave $(cat "$ref") ($3)" >&2
      exit 1
    fi
  else
    for kv in $EXPECTED; do
      if [ "${kv%%=*}" = "$1" ] && [ "${kv#*=}" != "$2" ]; then
        echo "ERROR: $1: T(G)=$2 but the published count is ${kv#*=}" >&2
        exit 1
      fi
    done
    printf '%s\n' "$2" > "$ref"
  fi
}

# record <dataset> <variant> <kind> <chunk> <threads> <run> <output>
record() {
  key="$1,$2,$3,$4,$5"
  out=$7

  count=$(stat_of "timed count_triangles" "$out")
  prep=$(stat_of "timed preprocess" "$out")
  tri=$(stat_of "T(G)" "$out")
  if [ -z "$count" ] || [ -z "$prep" ] || [ -z "$tri" ]; then
    echo "ERROR: incomplete output for $key" >&2
    exit 1
  fi

  check_triangles "$1" "$tri" "$2, $3 $4, $5 threads"

  printf '%s,%s,%s,%s,%s\n' "$key" "$6" "$count" "$prep" "$tri" \
    >> "$RESULTS/samples.csv"

  # Every `timed <phase>` line of this run.
  printf '%s\n' "$out" | awk -F, -v k="$key,$6" 'BEGIN { OFS = "," }
    $1 == "STAT" && $2 ~ /^timed / { print k, substr($2, 7), $3 }' \
    >> "$RESULTS/phases.csv"

  # Structural statistics are identical across runs: keep the first run only.
  if [ "$6" -eq 1 ]; then
    printf '%s\n' "$out" | awk -F, -v k="$key" 'BEGIN { OFS = "," }
      $1 == "STAT" && $2 !~ /^timed / { print k, $2, $3 }' \
      >> "$RESULTS/meta.csv"
  fi

  echo "  run $6: count ${count} ms, preprocess ${prep} ms, T(G) ${tri}"
}

for variant in $VARIANTS; do
  case "$variant" in
    omp-degree)      openmp=true;  orient=true; orient_descending=false ;;
    seq-degree)      openmp=false; orient=true; orient_descending=false ;;
    omp-degree-desc) openmp=true;  orient=true; orient_descending=true ;;
    seq-degree-desc) openmp=false; orient=true; orient_descending=true ;;
    omp-id)          openmp=true;  orient=false; orient_descending=false ;;
    seq-id)          openmp=false; orient=false; orient_descending=false ;;
    *) echo "ERROR: unknown variant '$variant'" >&2; exit 1 ;;
  esac

  build "$variant" "$openmp" "$orient" "$orient_descending"

  if [ "$openmp" = true ]; then
    if [ ! -f "$RAW/.affinity" ]; then
      set -- $DATASETS
      {
        echo
        echo "== affinity probe: ${1:-?}, 16 threads, close/cores =="
        OMP_DISPLAY_AFFINITY=TRUE OMP_NUM_THREADS=16 OMP_PROC_BIND=close \
          OMP_PLACES=cores OMP_SCHEDULE=static \
          ./build/out "datasets/${1:-none}" 2>&1 || true
      } >> "$ENVFILE"
      : > "$RAW/.affinity"
    fi

    schedules=$SCHEDULES
    threads=$THREAD_COUNTS
  else
    schedules=none
    threads=1
  fi

  for d in $DATASETS; do
    if [ ! -f "datasets/$d" ]; then
      echo "skip: datasets/$d not found" >&2
      continue
    fi

    for s in $schedules; do
      case "$s" in
        *:*) kind=${s%%:*}; chunk=${s#*:} ;;
        *)   kind=$s;       chunk= ;;
      esac

      for t in $threads; do
        export OMP_NUM_THREADS="$t"
        export OMP_PROC_BIND=close
        export OMP_PLACES=cores
        if [ "$openmp" != true ]; then
          unset OMP_SCHEDULE
        elif [ -n "$chunk" ]; then
          export OMP_SCHEDULE="$kind,$chunk"
        else
          export OMP_SCHEDULE="$kind"
        fi

        log="$RAW/$d.$variant.$kind${chunk:+-$chunk}.$t.log"
        : > "$log"
        echo "=== $d | $variant | schedule=$kind${chunk:+,$chunk} | threads=$t ==="

        w=1
        while [ "$w" -le "$WARMUP_RUNS" ]; do
          ./build/out "datasets/$d" > /dev/null || {
            echo "ERROR: warm-up failed ($d, $variant)" >&2
            exit 1
          }
          w=$((w + 1))
        done

        i=1
        while [ "$i" -le "$MEASURED_RUNS" ]; do
          if ! out=$(./build/out "datasets/$d"); then
            echo "ERROR: run $i failed ($d, $variant, $t threads)" >&2
            exit 1
          fi
          printf 'RUN,%s\n%s\n' "$i" "$out" >> "$log"
          record "$d" "$variant" "$kind" "$chunk" "$t" "$i" "$out"
          i=$((i + 1))
        done
        echo
      done
    done
  done
done

echo "samples: $RESULTS/samples.csv ($(($(wc -l < "$RESULTS/samples.csv") - 1)) rows)"
echo "phases:  $RESULTS/phases.csv ($(($(wc -l < "$RESULTS/phases.csv") - 1)) rows)"
echo "meta:    $RESULTS/meta.csv ($(($(wc -l < "$RESULTS/meta.csv") - 1)) rows)"
echo "env:     $ENVFILE"
echo "logs:    $RAW/"