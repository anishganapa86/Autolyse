#!/usr/bin/env bash
set -u
if [ "$#" -ne 5 ]; then
  printf 'usage: n_cpptraj_replay.sh solvated_prmtop nc dcd echo_file out_dir\n'
  exit 2
fi
abs() {
  printf '%s/%s' "$(cd "$(dirname "$1")" && pwd)" "$(basename "$1")"
}
for f in "$1" "$2" "$3" "$4"; do
  if [ ! -f "$f" ]; then
    printf 'error missing_input %s\n' "$f"
    exit 2
  fi
done
CPPTRAJ=$(command -v cpptraj || true)
if [ -z "$CPPTRAJ" ]; then
  printf 'error cpptraj_not_found\n'
  exit 3
fi
if [ -e "$5" ]; then
  printf 'error out_dir_exists %s\n' "$5"
  exit 6
fi
PRMTOP=$(abs "$1")
NC=$(abs "$2")
DCD=$(abs "$3")
ECHO=$(abs "$4")
mkdir "$5"
OUT=$(cd "$5" && pwd)
LIMIT=120
STDBUF=$(command -v stdbuf || true)
PRE=""
if [ -n "$STDBUF" ]; then
  PRE="$STDBUF -o0 -e0"
fi
printf 'n_cpptraj_replay %s\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)"
printf 'cpptraj %s\n' "$CPPTRAJ"
"$CPPTRAJ" --version 2>&1 | head -n 3
printf 'stdbuf %s\n' "${STDBUF:-none}"
printf 'timeout_seconds %s\n' "$LIMIT"
printf 'ulimit_stack_kb %s\n' "$(ulimit -s)"
printf 'ulimit_virtual_kb %s\n' "$(ulimit -v)"
printf 'omp_num_threads %s\n' "${OMP_NUM_THREADS:-unset}"
printf 'solvated_prmtop %s\n' "$PRMTOP"
printf 'nc %s\n' "$NC"
printf 'dcd %s\n' "$DCD"
printf 'echo_file %s\n' "$ECHO"
printf 'echo_file_bytes %s\n' "$(wc -c < "$ECHO")"
CMDS="$OUT/commands_from_echo.txt"
grep -E '^[[:space:]]+\[.*\]$' "$ECHO" | sed -E 's/^[[:space:]]+\[(.*)\]$/\1/' > "$CMDS"
printf '\n[commands_extracted]\n'
nl -ba "$CMDS"
printf 'commands_extracted %s\n' "$(wc -l < "$CMDS")"
FIRST=$(head -n 1 "$CMDS")
LAST=$(tail -n 1 "$CMDS")
case "$FIRST" in
  trajin\ *) ;;
  *)
    printf 'error first_command_not_trajin %s\n' "$FIRST"
    exit 4
    ;;
esac
case "$LAST" in
  rmsd\ *) ;;
  *)
    printf 'error last_command_not_rmsd %s\n' "$LAST"
    exit 4
    ;;
esac
IN="$OUT/inputs"
mkdir "$IN"
sed -E "s#^(trajin )[^ ]+#\1${NC}#" "$CMDS" > "$IN/full.in"
if [ "$(grep -c '^trajin ' "$IN/full.in")" -ne 1 ]; then
  printf 'error trajin_count_not_one\n'
  exit 4
fi
grep -v -x 'autoimage' "$IN/full.in" > "$IN/no_autoimage.in"
grep -v -E '^rmsd ' "$IN/full.in" > "$IN/no_rmsd.in"
grep -v -x 'autoimage' "$IN/no_rmsd.in" > "$IN/neither.in"
{
  grep -E '^(trajin|noprogress)' "$IN/full.in"
  printf 'autoimage\n'
  printf 'outtraj probe.pdb onlyframes 1 nobox pdb\n'
} > "$IN/autoimage_only.in"
{
  grep -E '^(trajin|noprogress)' "$IN/full.in"
  printf 'outtraj probe.pdb onlyframes 1 nobox pdb\n'
} > "$IN/read_only.in"
sed -E "s#^(trajin )[^ ]+#\1${DCD}#" "$IN/full.in" > "$IN/dcd_full.in"
sed -E 's#^(trajin [^ ]+) .*$#\1 21 21 1#' "$IN/full.in" > "$IN/one_frame.in"
SUMMARY="$OUT/summary.txt"
: > "$SUMMARY"
run_variant() {
  name=$1
  input=$2
  mode=$3
  tail_lines=$4
  vdir="$OUT/$name"
  mkdir "$vdir"
  cp "$input" "$vdir/input.in"
  printf '\n[variant %s]\n' "$name"
  printf 'mode %s\n' "$mode"
  printf 'input_lines %s\n' "$(wc -l < "$vdir/input.in")"
  if [ "$mode" = faithful ]; then
    (
      cd "$vdir" || exit 9
      cat input.in | timeout "$LIMIT" "$CPPTRAJ" "$PRMTOP" > run.out
      exit "${PIPESTATUS[1]}"
    )
  else
    (
      cd "$vdir" || exit 9
      timeout "$LIMIT" $PRE "$CPPTRAJ" "$PRMTOP" < input.in > run.out 2>&1
    )
  fi
  rc=$?
  signal=0
  if [ "$rc" -gt 128 ]; then
    signal=$((rc - 128))
  fi
  made=$(find "$vdir" -maxdepth 1 -type f ! -name input.in ! -name run.out ! -name run.err | wc -l)
  printf 'exit_code %s\n' "$rc"
  printf 'signal %s\n' "$signal"
  if [ "$rc" -eq 124 ]; then
    printf 'timed_out_after_seconds %s\n' "$LIMIT"
  fi
  printf 'stdout_bytes %s\n' "$(wc -c < "$vdir/run.out")"
  printf 'output_files %s\n' "$made"
  ls -l "$vdir"
  printf '[last_lines %s %s]\n' "$name" "$tail_lines"
  tail -n "$tail_lines" "$vdir/run.out"
  printf '%s exit_code=%s signal=%s stdout_bytes=%s output_files=%s\n' "$name" "$rc" "$signal" "$(wc -c < "$vdir/run.out")" "$made" >> "$SUMMARY"
}
run_variant v01_faithful_pipe "$IN/full.in" faithful 12
run_variant v02_full_unbuffered "$IN/full.in" unbuffered 200
run_variant v03_no_autoimage "$IN/no_autoimage.in" unbuffered 12
run_variant v04_no_rmsd "$IN/no_rmsd.in" unbuffered 12
run_variant v05_no_autoimage_no_rmsd "$IN/neither.in" unbuffered 12
run_variant v06_autoimage_only "$IN/autoimage_only.in" unbuffered 12
run_variant v07_read_only "$IN/read_only.in" unbuffered 12
run_variant v08_dcd_full "$IN/dcd_full.in" unbuffered 12
run_variant v09_one_frame "$IN/one_frame.in" unbuffered 12
printf '\n[summary]\n'
cat "$SUMMARY"
exit 0
