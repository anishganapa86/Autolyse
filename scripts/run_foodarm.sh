#!/usr/bin/env bash
set -e
cd "$(dirname "$0")/.."

SERIES="${*:-parts designs controls random}"
SEEDS="${SEEDS:-0 1 2 3 4}"
GNINA="${GNINA:-gnina}"
export GNINA

TAG=foodarm-protocol-v1-f1-f3
TAG_OBJECT=1c15fcd94e265dd422241c5f9dba65972209aee3
TAG_COMMIT=d5bff77744c1e564334f82b1ccde32aefe0dd890
PROTOCOL=docs/design_arm_protocol.md
PROTOCOL_SHA=0856e825c55343536b8f2bcd735634a68c5994eec5166ea2c6fcbed85504397d
REC=structures/rec_9dgx_nowat_h.pdb
REC_SHA=04926643793c331b5ff6d47fc82b654ec94b0675f335c19018bcf1ac0fa3156a
BOX=results/zn_term/box_mid18.txt
BOX_SHA=b79cc2ac1905bb2fdece3c54ec8abe35d59d29fed9509e3b1a148d91778415d9
SCORE=configs/score_zn_w050.txt
SCORE_SHA=39be5dadbb52196c81b1690f8324616f6976737ac201a1040990fc32066de42a
SERIES_DIR=library/foodarm_series
MANIFEST=$SERIES_DIR/manifest.csv
SUMS=$SERIES_DIR/series_sha256.txt

fail() {
  echo "ABORT: $1" >&2
  exit 1
}

sha_of() {
  sha256sum "$1" | cut -d' ' -f1
}

for f in "$REC" "$BOX" "$SCORE" "$PROTOCOL" "$MANIFEST" "$SUMS" scripts/dock_batch.py scripts/counterscreen_distances.py scripts/foodarm_provenance.py; do
  [ -f "$f" ] || { echo "missing: $f" >&2; echo "run: python scripts/prep_foodarm_neutral.py" >&2; exit 1; }
done

[ "$(sha_of "$PROTOCOL")" = "$PROTOCOL_SHA" ] || fail "$PROTOCOL does not match the registered hash $PROTOCOL_SHA"
[ "$(sha_of "$REC")" = "$REC_SHA" ] || fail "$REC does not match $REC_SHA"
[ "$(sha_of "$BOX")" = "$BOX_SHA" ] || fail "$BOX does not match $BOX_SHA"
[ "$(sha_of "$SCORE")" = "$SCORE_SHA" ] || fail "$SCORE does not match the D2 scoring file hash $SCORE_SHA"

[ "$(git rev-parse "$TAG")" = "$TAG_OBJECT" ] || fail "tag $TAG is not object $TAG_OBJECT"
[ "$(git rev-parse "$TAG^{commit}")" = "$TAG_COMMIT" ] || fail "tag $TAG does not point at commit $TAG_COMMIT"
git merge-base --is-ancestor "$TAG_COMMIT" HEAD || fail "HEAD does not contain commit $TAG_COMMIT"
git tag -v "$TAG" 2>&1 | grep -i "good signature" || echo "note: git could not confirm the tag signature here; run: git tag -v $TAG" >&2

"$GNINA" --version 2>&1 | grep -q "1.3.3" || { echo "ABORT: $GNINA is not v1.3.3." >&2; "$GNINA" --version >&2 || true; exit 1; }

sha256sum -c "$SUMS" --quiet || fail "a series file or a registered library file differs from $SUMS"

TOTAL=0
for s in $SERIES; do
  f="$SERIES_DIR/foodarm_${s}_3d.sdf"
  [ -f "$f" ] || fail "unknown series '$s' or missing $f (series: parts designs controls random)"
  n=$(grep -c '^\$\$\$\$' "$f")
  want=$(awk -F, -v s="$s" 'NR>1 && $2==s {c++} END {print c+0}' "$MANIFEST")
  [ "$n" = "$want" ] || fail "$f holds $n records, the manifest expects $want"
  TOTAL=$((TOTAL + n))
done

NSEEDS=$(echo $SEEDS | wc -w)
conflict=0
for s in $SERIES; do
  for k in $SEEDS; do
    d="results/foodarm_${s}_s$k/amiE"
    if [ -e "$d/provenance.json" ]; then
      echo "ABORT: $d/provenance.json exists. That seed is finished. A rerun goes under a new foodarm_ name." >&2
      conflict=1
    elif [ -s "$d/results.csv" ] && [ -z "${FORCE:-}" ]; then
      echo "ABORT: $d/results.csv exists." >&2
      echo "dock_batch.py would skip every ligand and print 'N already done', which looks like success." >&2
      echo "To resume an interrupted seed, rerun with FORCE=1; the 'already done' count is then expected." >&2
      conflict=1
    fi
  done
done
[ "$conflict" = 0 ] || exit 1

echo "protocol: $TAG  object $TAG_OBJECT  commit $TAG_COMMIT"
echo "          $PROTOCOL  $PROTOCOL_SHA"
echo "settings: canonical  $REC  $BOX  $SCORE  --cnn-scoring none  exhaustiveness 8  modes 9"
echo "series:   $SERIES    seeds: $SEEDS    molecules over all series: $TOTAL"
echo "estimate: about $(( TOTAL * NSEEDS * 4 / 3600 )) h at 4 s per ligand per seed on one machine"
echo

if [ -n "${DRY:-}" ]; then
  echo "DRY=1: every check passed, nothing was docked."
  exit 0
fi

T0=$(date +%s)
for s in $SERIES; do
  LIGANDS="$SERIES_DIR/foodarm_${s}_3d.sdf"
  for k in $SEEDS; do
    d="results/foodarm_${s}_s$k/amiE"
    t=$(date +%s)
    python scripts/dock_batch.py --receptor "$REC" \
      --ligands "$LIGANDS" --config "$BOX" --gnina "$GNINA" \
      --custom-scoring "$SCORE" --cnn-scoring none --exhaustiveness 8 --num-modes 9 \
      --seed "$k" --outdir "$d"
    echo "$SCORE" > "$d/custom_scoring.txt"
    echo "$SCORE_SHA" > "$d/custom_scoring.sha256"
    echo "$s seed $k docked in $(( $(date +%s) - t )) s"
    AMIE_RECEPTOR="$REC" python scripts/counterscreen_distances.py \
      --root "results/foodarm_${s}_s$k" --out "results/foodarm_${s}_s$k/distances.csv"
    python scripts/foodarm_provenance.py --outdir "$d" --series "$s" --seed "$k" \
      --receptor "$REC" --box "$BOX" --scoring "$SCORE" --ligands "$LIGANDS" --tag "$TAG"
  done
  echo "series $s done"
  echo "next: python scripts/gate_set.py --name foodarm_${s} --pose-root 'results/foodarm_${s}_s{seed}' --geometry $LIGANDS --out results/foodarm_d5/gate_${s}.csv"
done
echo
echo "all series: $(( $(date +%s) - T0 )) s"
