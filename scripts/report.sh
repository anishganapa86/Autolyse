set -u
OUT=results/REPORT.txt
: > "$OUT"
run() {
  echo "" >> "$OUT"
  echo "================================================================" >> "$OUT"
  echo "== $1" >> "$OUT"
  echo "================================================================" >> "$OUT"
  shift
  "$@" 2>&1 | grep -v "tagged as 2D" >> "$OUT"
}
echo "Autolyse report  $(date -Is)" >> "$OUT"
echo "gnina: $(gnina --version 2>&1 | head -1)" >> "$OUT"
echo "screening set: 46 hand-assembled compounds (38 purchasables, 8 gallates), not a selection from the 1,393-entry library." >> "$OUT"
echo "library screen: 1,392 distinct compounds, run under the October protocol and re-docked canonically (1,389 docked); two protocol versions of one screen." >> "$OUT"
run "zinc site correspondence 4knl vs 9dgx" python scripts/zn_site_check.py
run "2y2b product reference placement" python scripts/ampd_ref2.py
run "poses vs all references" python scripts/regate3.py
run "hydroxamate-anchored clustering, mid18" python scripts/hydrox_cluster.py
run "consensus pose contacts" python scripts/consensus_contacts.py
run "p2rank pockets" python scripts/p2rank_sites.py results/p2rank_9dgx
run "neutral vs deprotonated hydroxamate" python scripts/anion_compare.py
run "hydroxamate OH as a donor to active-site acids" python scripts/oh_donor.py
run "round 5 designs vs existing library" python scripts/r5_compare.py
echo "" >> "$OUT"
echo "end of report" >> "$OUT"
wc -l "$OUT"
cp "$OUT" /mnt/c/Users/anish/autolyse-reports/ 2>/dev/null && echo "copied to C:\\Users\\anish\\autolyse-reports"
