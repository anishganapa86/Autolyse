# Substrate mapping: P9 is the MurNAc subsite — 2026-10-27

## Summary

Superposing the E. coli AmiD substrate complex (PDB 3D2Y) onto AmiE by the
catalytic triad places the anhydro-N-acetylmuramic acid moiety directly in
pocket 9. P9 is therefore a substrate subsite, not an incidental cavity, and
specifically the sugar-binding one. Pocket 8 is the stem-peptide groove.

This gives the design arm a substrate-competitive rationale and a selectivity
argument: no human zinc metalloenzyme in the counter-screen panel binds
peptidoglycan sugars.

## Method

AmiD (E. coli, Amidase_2) is the closest structural relative of AmiE found by
`align_amidases.py` (2.30 A over 82 residues). PDB 3D2Y is AmiD in complex with
the substrate anhydro-MurNAc-L-Ala-D-gamma-Glu-L-Lys, modelled as AH0 + ALA +
FGA + LYS in a separate chain. The structure is metal-free.

Global structural superposition fails: `superimpose_structural_homologs`
(3Di alphabet) returns 14.1 A RMSD over 160 anchors. The two proteins share only
a conserved core, consistent with the 82-residue figure above, so a whole-fold
superposition is not meaningful.

Local superposition on the catalytic triad succeeds. Zinc-coordinating residues:

| | His | His | Asp |
|---|---|---|---|
| AmiE (3LAT numbering) | H60 ND1 | H165 ND1 | D179 OD2 |
| AmiD (2BH7 numbering) | H35 ND1 | H151 ND1 | D161 OD1 |

Superimposing 11 side-chain atoms across those three residues gives **RMSD
0.98 A**. Script: `scripts/substrate_superpose.py`.

### Internal validation

The superposition was anchored only on protein side chains; the substrate was
not used to fit. The scissile amide nonetheless lands on the metal:

| atom | distance to AmiE zinc |
|---|---|
| AH0 O (lactyl carbonyl) | 3.11 A |
| AH0 C | 3.16 A |
| ALA N | 3.69 A |

The bond AmiE cleaves is the amide between the MurNAc lactyl group and L-Ala.
Its carbonyl sitting 3.1 A from the zinc is the geometry catalysis requires, and
it was not fitted for.

## Result

Minimum distance from each substrate residue to each fpocket cavity, angstroms:

| substrate part | P17 (zinc) | P8 | P6 | P9 | P11 |
|---|---|---|---|---|---|
| AH0 (anhydroMurNAc sugar) | 0.55 | 2.77 | 4.01 | **0.55** | 0.55 |
| ALA | 3.19 | 3.19 | 6.66 | 3.38 | 5.42 |
| FGA (D-gamma-Glu) | 2.67 | 2.48 | 7.97 | 5.02 | 8.39 |
| LYS | 6.01 | **2.74** | 14.16 | 6.16 | 12.81 |

Pocket assignments:

- **P9's proximal zone is the sugar subsite.** The MurNAc ring overlaps it
  (0.55 A). The residues actually in contact are A63 (1.43 A from the sugar
  ring), E72 (2.78 A), the catalytic E119 (3.20 A) and T62 (4.39 A).
- **P9's distal zone is unexplained.** The aromatic cluster F75, F84, F88 and
  M76 lies 5.2-7.9 A beyond the MurNAc and is not contacted by this substrate.
  It is not a +1 glycan subsite either: projected onto the glycan exit vector
  from the sugar ring centroid, those residues sit 8-12 A off axis with
  projections of only 1-2 A. Most of P9's apolar character (apolar alpha-sphere
  proportion 0.774) comes from this zone, whose function is unknown.
- **P8 is the stem-peptide groove.** It is the only pocket contacting L-Lys
  (2.74 A) and the closest to D-gamma-Glu (2.48 A), consistent with Heinrich et
  al. placing W105 and N112 on the stem peptide.
- **P17 is the catalytic site**, contacted by the sugar and the first two
  peptide residues.
- P6 is not part of the substrate path (4.01 A minimum, one atom in contact).

## Consequences for the design arm

1. Occupying P9 is substrate-competitive, which is a stated mechanism rather
   than an inferred one.
2. P9's proximal zone offers a selectivity handle. HDAC8, ADAM17, ACE, ACE2 and
   QPCT do not recognise peptidoglycan carbohydrate, so a group occupying the
   MurNAc position has no counterpart in the counter-screen panel. Reaching the
   distal aromatic zone is a separate and weaker hypothesis, since nothing is
   known about what binds there.
   This is the subsite-exploitation route described for bacterial zinc
   metalloenzymes (Molecules 28:4378).
3. The design brief becomes: a zinc-binding group positioned like the scissile
   carbonyl, plus a ring occupying the MurNAc position. Measured geometry: the
   sugar ring centroid sits 7.5 A from the zinc, so roughly 5-6 A from the
   zinc-binding donor atom. Optionally extended toward P8. Long
   flexible lipophilic chains are explicitly out — they suit HDAC8's tunnel and
   drive the membrane activity documented for alkyl gallates.

## Cross-check with a sugar-free ligand

PDB 4M6G (M. tuberculosis Rv3717 with the peptide-only product
L-Ala-iso-D-Gln) was superposed onto AmiE by the same route. The superposition
is markedly worse — CE 5.28 A over 72 residues, expected since Rv3717 is a
different Pfam family from AmiE while AmiD is the same one — so it is
corroboration, not primary evidence.

Its ligand carries no sugar. It contacts P17 (1.09 A) and P8 (1.85 A) but not
P9 (3.56 A minimum, one atom within 4.5 A). A ligand lacking the sugar does not
reach the sugar subsite, which is the assignment 3D2Y gives independently.

Output: `results/4m6g_product_on_amiE.pdb`, script `scripts/superpose_4m6g.py`.

## Caveats

- The anchor is 11 atoms of the catalytic triad. Accuracy degrades with distance
  from it; the L-Lys position is the least reliable part of the transferred pose.
- 3D2Y is metal-free, so the substrate pose is a relaxed complex, not a true
  Michaelis complex.
- AmiD's substrate carries D-gamma-Glu where AmiE's carries D-iso-Gln.
- fpocket cavities were computed on the apo receptor; a bound ligand would
  reshape them.

## Correction to 2026-10-21

That document records H60 and H165 as absent from every fpocket pocket, listed
as unexplained. Two separate causes.

H165 was a script bug: protonated receptor files name histidines HIE, and
`scripts/pocket_sites.py` matched on HIS only. With HIE/HID/HIP accepted, H165
appears in P8. Fixed.

H60 is genuinely absent from every pocket's lining-atom set. It coordinates the
zinc from behind rather than facing a cavity, so fpocket does not list it as
lining. Not an error.

Both histidines coordinate normally. Zinc coordination is identical in
`rec_primary_nowat_h.pdb` and `amiE_receptor_chainA.pdb`:
H60 ND1 2.09 A, H165 ND1 2.09 A, D179 OD2 2.01 A.

`amiE_receptor_chainA.pdb` additionally retains the catalytic water (HOH 372,
2.02 A) completing the tetrahedral coordination; the `nowat` file does not. For
an inhibitor screen the vacant fourth position is defensible, but it should be
stated rather than left implicit.
