#!/usr/bin/env bash
set -u
if [ "$#" -ne 6 ]; then
  printf 'usage: n_cpptraj_strip_probe.sh out_dir search_root primary_prmtop nc mdin_dir mods_dir\n'
  exit 2
fi
abs() {
  printf '%s/%s' "$(cd "$(dirname "$1")" && pwd)" "$(basename "$1")"
}
if [ ! -d "$1" ]; then
  printf 'error out_dir_missing %s\n' "$1"
  exit 2
fi
if [ -n "$(ls -A "$1" | grep -v -x 'n_cpptraj_strip.log')" ]; then
  printf 'error out_dir_not_empty %s\n' "$1"
  exit 6
fi
for d in "$2" "$5" "$6"; do
  if [ ! -d "$d" ]; then
    printf 'error missing_dir %s\n' "$d"
    exit 2
  fi
done
for f in "$3" "$4"; do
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
OUT=$(cd "$1" && pwd)
ROOT=$(cd "$2" && pwd)
PRIMARY=$(abs "$3")
NC=$(abs "$4")
MDIN=$(cd "$5" && pwd)
MODS=$(cd "$6" && pwd)
W="$OUT/work"
mkdir "$W"
RES="$OUT/results.tsv"
: > "$RES"
LIMIT=120
STDBUF=$(command -v stdbuf || true)
PRE=""
if [ -n "$STDBUF" ]; then
  PRE="$STDBUF -o0 -e0"
fi
GDB=$(command -v gdb || true)

pointer() {
  awk -v n="$2" '/^%FLAG /{f=($2=="POINTERS");next} f&&(/^%FORMAT/||/^%COMMENT/){next} f{for(i=1;i<=NF;i++){c++;if(c==n){print $i;exit}}}' "$1"
}
flag_names() {
  grep -E '^%FLAG ' "$1" | awk '{print $2}'
}
residue_labels() {
  awk '/^%FLAG /{f=($2=="RESIDUE_LABEL");next} f&&(/^%FORMAT/||/^%COMMENT/){next} f{for(i=0;i*4<length($0);i++){s=substr($0,i*4+1,4);gsub(/[[:space:]]/,"",s);if(s!="")c[s]++}} END{for(k in c)printf "%s:%d\n",k,c[k]}' "$1" | sort | paste -sd' ' -
}
drop_flag() {
  awk -v flag="$2" '/^%FLAG /{skip=($2==flag)} !skip{print}' "$1" > "$3"
}

LAST_CLASS=none
LAST_RC=0
run_case() {
  cname=$1
  prm=$2
  input=$3
  outfile=$4
  mode=$5
  keep=$6
  stage=$7
  desc=$8
  show=$9
  cdir="$W/$cname"
  mkdir "$cdir"
  printf '%b\n' "$input" > "$cdir/input.in"
  before=$(pointer "$prm" 1)
  case "$before" in
    ''|*[!0-9]*) before=NA ;;
  esac
  (
    cd "$cdir" || exit 9
    case "$mode" in
      stack)
        ulimit -s "$(ulimit -Hs)" || printf 'stack_limit_not_raised\n'
        ;;
      omp1)
        export OMP_NUM_THREADS=1
        ;;
    esac
    timeout "$LIMIT" $PRE "$CPPTRAJ" "$prm" < input.in > run.out 2>&1
  )
  rc=$?
  after=NA
  if [ -f "$cdir/$outfile" ]; then
    case "$outfile" in
      *.prmtop) after=$(pointer "$cdir/$outfile" 1) ;;
      *.pdb) after=$(grep -c -E '^(ATOM|HETATM)' "$cdir/$outfile") ;;
    esac
  fi
  case "$after" in
    ''|*[!0-9]*) after=NA ;;
  esac
  cls=no_output
  if [ "$rc" -eq 124 ]; then
    cls=timeout
  elif [ "$rc" -gt 128 ]; then
    cls="signal_$((rc - 128))"
  elif [ "$rc" -ne 0 ]; then
    cls="exit_$rc"
  elif [ "$after" != NA ] && [ "$before" != NA ]; then
    if [ "$after" -lt "$before" ]; then
      cls=stripped_ok
    else
      cls=written_not_smaller
    fi
  fi
  printf 'case %s %s mode=%s rc=%s class=%s natom_before=%s natom_after=%s\n' "$cname" "$desc" "$mode" "$rc" "$cls" "$before" "$after"
  if [ "$cls" != stripped_ok ]; then
    err=$(grep -m1 -i -E 'error|segmentation|core' "$cdir/run.out" | cut -c1-140)
    if [ -n "$err" ]; then
      printf 'first_error %s\n' "$err"
    fi
  fi
  if [ "$show" -gt 0 ]; then
    printf '[last_lines %s %s]\n' "$cname" "$show"
    tail -n "$show" "$cdir/run.out"
  fi
  printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$stage" "$cname" "$desc" "$mode" "$rc" "$cls" >> "$RES"
  if [ "$keep" -eq 0 ]; then
    rm -f "$cdir/stripped.prmtop" "$cdir/probe.pdb"
  fi
  LAST_CLASS=$cls
  LAST_RC=$rc
}

printf 'n_cpptraj_strip_probe %s\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)"
printf 'cpptraj %s\n' "$CPPTRAJ"
"$CPPTRAJ" --version 2>&1 | head -n 3
printf 'stdbuf %s\n' "${STDBUF:-none}"
printf 'gdb %s\n' "${GDB:-absent}"
printf 'valgrind %s\n' "$(command -v valgrind || printf absent)"
printf 'timeout_seconds %s\n' "$LIMIT"
printf 'ulimit_stack_soft_kb %s\n' "$(ulimit -s)"
printf 'ulimit_stack_hard_kb %s\n' "$(ulimit -Hs)"
printf 'omp_num_threads %s\n' "${OMP_NUM_THREADS:-unset}"
printf 'out_dir %s\n' "$OUT"
printf 'search_root %s\n' "$ROOT"
printf 'primary %s\n' "$PRIMARY"
printf 'nc %s\n' "$NC"

printf '\n[binary_strings]\n'
for prog in cpptraj mmpbsa_py_energy sander sander.APBS; do
  p=$(command -v "$prog" || true)
  if [ -z "$p" ]; then
    printf '%s absent\n' "$prog"
    continue
  fi
  hits=$(grep -a -o -i -E 'LENNARD_JONES_CCOEF|lj1264|12-6-4' "$p" | sort | uniq -c | tr '\n' ';')
  printf '%s path=%s bytes=%s matches=[%s]\n' "$prog" "$p" "$(wc -c < "$p")" "$hits"
done

printf '\n[mmpbsa_python_code]\n'
SCRIPTS="$(command -v MMPBSA.py || true) $(command -v ante-MMPBSA.py || true)"
CODE_HITS=$(grep -rn -i -E 'lj1264|12-6-4|ccoef' --include='*.py' "$MODS" $SCRIPTS 2>/dev/null)
printf 'mods_dir %s\n' "$MODS"
printf 'scripts_searched %s\n' "$SCRIPTS"
printf 'code_match_lines %s\n' "$(printf '%s' "$CODE_HITS" | grep -c .)"
if [ -n "$CODE_HITS" ]; then
  printf '%s\n' "$CODE_HITS" | cut -c1-200 | head -n 40
fi

printf '\n[mmpbsa_mdin_files]\n'
for f in "$MDIN"/_MMPBSA_*.mdin*; do
  if [ ! -f "$f" ]; then
    printf 'no_mdin_files\n'
    break
  fi
  printf '[%s bytes=%s]\n' "$(basename "$f")" "$(wc -c < "$f")"
  cat "$f"
done

printf '\n[topologies_found]\n'
mapfile -t FOUND < <(find "$ROOT" -type f \( -name '*.prmtop' -o -name '*.parm7' -o -name '*.parm' \) ! -path '*/n_cpptraj_strip_*' | sort)
printf 'topology_files_found %s\n' "${#FOUND[@]}"
declare -A SEEN
UNIQ=()
for f in "${FOUND[@]}"; do
  h=$(sha256sum "$f" | cut -d' ' -f1)
  if [ -z "${SEEN[$h]+x}" ]; then
    SEEN[$h]=$f
    UNIQ+=("$f")
    printf 'file %s bytes=%s sha256=%s\n' "$f" "$(wc -c < "$f")" "$h"
  else
    printf 'file %s bytes=%s sha256=%s duplicate_of=%s\n' "$f" "$(wc -c < "$f")" "$h" "${SEEN[$h]}"
  fi
done
PH=$(sha256sum "$PRIMARY" | cut -d' ' -f1)
if [ -z "${SEEN[$PH]+x}" ]; then
  printf 'primary_not_under_search_root added %s\n' "$PRIMARY"
  SEEN[$PH]=$PRIMARY
  UNIQ+=("$PRIMARY")
fi
printf 'unique_topologies %s\n' "${#UNIQ[@]}"

printf '\n[topology_survey]\n'
TLABEL=()
TLABELS=()
TC4=()
PRIMARY_INDEX=-1
for i in "${!UNIQ[@]}"; do
  prm=${UNIQ[$i]}
  lab=$(printf 't%02d' $((i + 1)))
  TLABEL+=("$lab")
  rl=$(residue_labels "$prm")
  TLABELS+=("$rl")
  c4=$(grep -c '^%FLAG LENNARD_JONES_CCOEF' "$prm")
  TC4+=("$c4")
  ph=$(sha256sum "$prm" | cut -d' ' -f1)
  is_primary=no
  if [ "$ph" = "$PH" ]; then
    is_primary=yes
    PRIMARY_INDEX=$i
  fi
  printf 'topology %s file=%s primary=%s\n' "$lab" "$prm" "$is_primary"
  printf 'natom %s ifbox %s nres %s ccoef_flag %s\n' "$(pointer "$prm" 1)" "$(pointer "$prm" 28)" "$(pointer "$prm" 12)" "$c4"
  printf 'flags %s\n' "$(flag_names "$prm" | paste -sd' ' -)"
  printf 'residue_labels %s\n' "$rl"
done

MASKS_BASE=('@1' '@H*')
declare -A PCLS
printf '\n[strip_matrix]\n'
for i in "${!UNIQ[@]}"; do
  prm=${UNIQ[$i]}
  lab=${TLABEL[$i]}
  masks=("${MASKS_BASE[@]}")
  case " ${TLABELS[$i]} " in
    *" WAT:"*) masks+=(':WAT') ;;
  esac
  case " ${TLABELS[$i]} " in
    *" ZN:"*) masks+=(':ZN') ;;
  esac
  n=0
  for m in "${masks[@]}"; do
    n=$((n + 1))
    run_case "m_${lab}_$n" "$prm" "parmstrip $m\nparmwrite out stripped.prmtop\nquit" stripped.prmtop plain 0 matrix "topology=$lab mask=$m" 0
    if [ "$i" -eq "$PRIMARY_INDEX" ]; then
      PCLS[$m]=$LAST_CLASS
    fi
  done
done

printf '\n[strip_matrix_without_ccoef]\n'
for i in "${!UNIQ[@]}"; do
  prm=${UNIQ[$i]}
  lab=${TLABEL[$i]}
  if [ "${TC4[$i]}" -eq 0 ]; then
    printf 'topology %s has_no_ccoef_flag skipped\n' "$lab"
    continue
  fi
  VAR="$W/${lab}_without_ccoef.prmtop"
  drop_flag "$prm" LENNARD_JONES_CCOEF "$VAR"
  printf 'topology %s without_ccoef_bytes=%s original_bytes=%s ccoef_flag_left=%s\n' "$lab" "$(wc -c < "$VAR")" "$(wc -c < "$prm")" "$(grep -c '^%FLAG LENNARD_JONES_CCOEF' "$VAR")"
  masks=("${MASKS_BASE[@]}")
  case " ${TLABELS[$i]} " in
    *" WAT:"*) masks+=(':WAT') ;;
  esac
  case " ${TLABELS[$i]} " in
    *" ZN:"*) masks+=(':ZN') ;;
  esac
  n=0
  for m in "${masks[@]}"; do
    n=$((n + 1))
    run_case "c_${lab}_$n" "$VAR" "parmstrip $m\nparmwrite out stripped.prmtop\nquit" stripped.prmtop plain 0 no_ccoef "topology=$lab mask=$m" 0
  done
  rm -f "$VAR"
done

printf '\n[primary_baseline]\n'
BIS_MASK=""
for m in '@1' '@H*' ':WAT'; do
  if [ -n "${PCLS[$m]+x}" ] && [ "${PCLS[$m]}" != stripped_ok ]; then
    BIS_MASK=$m
    break
  fi
done
BASE_MASK=${BIS_MASK:-:WAT}
printf 'baseline_mask %s\n' "$BASE_MASK"
BASE_IN="parmstrip $BASE_MASK\nparmwrite out stripped.prmtop\nquit"
run_case b1_plain "$PRIMARY" "$BASE_IN" stripped.prmtop plain 0 baseline "topology=primary mask=$BASE_MASK" 8
run_case b2_stack_raised "$PRIMARY" "$BASE_IN" stripped.prmtop stack 0 baseline "topology=primary mask=$BASE_MASK" 0
run_case b3_one_thread "$PRIMARY" "$BASE_IN" stripped.prmtop omp1 0 baseline "topology=primary mask=$BASE_MASK" 0
ACT_IN="trajin $NC 21 21 1\nnoprogress\nstrip :WAT\nouttraj probe.pdb onlyframes 1 nobox pdb\nrun\nquit"
run_case b4_strip_action "$PRIMARY" "$ACT_IN" probe.pdb plain 0 baseline "topology=primary action=strip:WAT" 8
ACT_CLASS=$LAST_CLASS

printf '\n[flag_bisect]\n'
BIS_IN=""
BIS_OUT=""
if [ -n "$BIS_MASK" ]; then
  BIS_IN=$BASE_IN
  BIS_OUT=stripped.prmtop
elif [ "$ACT_CLASS" != stripped_ok ]; then
  BIS_IN=$ACT_IN
  BIS_OUT=probe.pdb
fi
if [ -z "$BIS_IN" ]; then
  printf 'bisect_skipped no_crash_on_primary\n'
else
  VAR="$W/bisect_variant.prmtop"
  CURES=()
  UNREADABLE=()
  k=0
  while IFS= read -r fl; do
    k=$((k + 1))
    drop_flag "$PRIMARY" "$fl" "$VAR"
    run_case "f_$(printf '%02d' $k)_$fl" "$VAR" "$BIS_IN" "$BIS_OUT" plain 0 bisect "removed_flag=$fl" 0
    if [ "$LAST_CLASS" = stripped_ok ]; then
      CURES+=("$fl")
    fi
    case "$LAST_CLASS" in
      no_output|exit_*) UNREADABLE+=("$fl") ;;
    esac
  done < <(flag_names "$PRIMARY")
  rm -f "$VAR"
  printf 'flags_tested %s\n' "$k"
  printf 'removal_gives_stripped_ok [%s]\n' "${CURES[*]:-}"
  printf 'removal_gives_no_output_or_exit [%s]\n' "${UNREADABLE[*]:-}"
fi

printf '\n[gdb_backtrace]\n'
if [ -z "$GDB" ]; then
  printf 'gdb_absent\n'
elif [ -z "$BIS_IN" ]; then
  printf 'gdb_skipped no_crash_to_trace\n'
else
  gdir="$W/gdb"
  mkdir "$gdir"
  printf '%b\n' "$BIS_IN" > "$gdir/input.in"
  (
    cd "$gdir" || exit 9
    timeout 300 "$GDB" -batch -ex 'run < input.in' -ex 'bt 25' --args "$CPPTRAJ" "$PRIMARY" > gdb.out 2>&1
  )
  printf 'gdb_exit_code %s\n' "$?"
  tail -n 45 "$gdir/gdb.out"
fi

printf '\n[summary]\n'
printf 'stage\tcase\tdescription\tmode\trc\tclass\n'
cat "$RES"
printf 'cases_run %s\n' "$(wc -l < "$RES")"
printf 'cases_signal_or_timeout %s\n' "$(grep -c -E 'signal_|timeout' "$RES")"
printf 'cases_stripped_ok %s\n' "$(grep -c 'stripped_ok' "$RES")"
exit 0
