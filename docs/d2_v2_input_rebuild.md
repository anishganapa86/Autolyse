## D2 receptor input rebuild, 13 December 2026

### What was wrong

The AutoDock4Zn pre-flight on 13 December wrote no tetrahedral zinc pseudo atom for 3HS4. Tracing that back showed that the receptor files used for the GNINA arm of D2 (results/foodarm_d2/inputs, bundle SHA-256 6ac24d1db1a92098110d031b520b33cba1ce00b1300697fc61de84c0269ea3f1) did not keep the crystal zinc site. The cause was in scripts/d2_prepare.py: pdb2pqr ran with its default hydrogen optimization and debumping, and the script recorded the crystal first shell in the manifest without ever comparing it with the prepared receptor.

Each prepared receptor was compared with its crystal source file (structures/2y2b.pdb, results/gpdock_control_3hs4/3hs4.pdb and benchmark/hdac8/receptor_clean.pdb), taking the first altloc and matching heavy atoms by residue number and atom name. Carboxylate oxygen names were allowed to swap.

| Complex | Crystal, N/O/S within 2.5 A of zinc | Original prep | Rebuilt prep |
|---|---|---|---|
| 2Y2B | 1.96, 2.04, 2.05, 2.47 A | 1.96, 2.05, 2.23, 2.47 A (His34 ND1 shifted 0.20 A) | 1.96, 2.04, 2.05, 2.47 A |
| 3HS4 | 1.99, 1.99, 2.01 A (His94 NE2, His96 NE2, His119 ND1) | 1.99, 2.01 A only; His94 CE1 at 2.00 A, NE2 at 2.74 A | 1.99, 1.99, 2.01 A |
| HDAC8 | 2.04, 2.05, 2.08 A (Asp166 OD1, His168 ND1, Asp255 OD1) | same distances, but Asp255 OD1 and OD2 swapped and a proton (HD2) on the zinc-binding oxygen | 2.04, 2.05, 2.08 A, no proton on Asp255 |

Heavy atoms that moved by more than 0.05 A anywhere in the protein in the original prep, by residue:

- 2Y2B: His18, His34 (0.29 A), His75, Gln86
- 3HS4: His15, His94, His122
- HDAC8: His39, His59, Asn124, His322

Shifts of 2.3 to 5.4 A in ring or amide atoms fit side-chain flips. Only His94 in 3HS4 was checked against the expected swap of CE1 and NE2 positions. The rebuilt prep moves no heavy atom in any residue of any of the three receptors.

### The fix

scripts/d2_prepare_v2.py differs from d2_prepare.py in three ways. pdb2pqr now runs with --noopt and --nodebump, so no heavy atom is moved. Protons on carboxylate oxygens of Asp or Glu within 2.8 A of the zinc are removed, so zinc-binding carboxylates stay anionic. After pdb2pqr, the script compares every heavy atom of each zinc-shell residue with the crystal and compares the sorted first-shell distances, and it stops with an error if any shell atom moved by more than 0.05 A. The tolerance and the 2.8 A contact radius are set by this session, to be confirmed by Anish.

With --noopt, no hydrogen-bond optimization is done anywhere in the protein, so His, Asn and Gln side chains keep their crystal orientation and the modelled hydrogens follow from that orientation.

Run on the unchanged scripts/d2_prepare.py (SHA-256 e4896a19668fd91e049bb8a62e466561fc78a744c1c9d40b1470fb1e9d1ae27b), the cloud environment reproduced all twelve ligand, box and receptor files of the original inputs byte for byte. The rebuilt set differs from the original in the three receptor.pdb files and the manifest only. Ligand start conformers, crystal ligands, boxes and zinc positions are identical.

### Files

| File | SHA-256 |
|---|---|
| scripts/d2_prepare_v2.py | 95d1b6a410e56c1052f24f41e10d80c23c9007a3b5928f9e8706c452e932a728 |
| scripts/d2_run_gnina_v2.sh | 1fd10b8dd2ab63af4af323669eec1e82327dab7d3cc30e271cf922f18f6c847c |
| scripts/d2_run_ad4zn_v2.sh | 293aff4edad7adcf4e95a5a2c5d6fce566887d5420e0a0096c3c06ed32b03ed6 |
| scripts/d2_check_ad4zn_v2.sh | de3f81b0929f417c442253ec313b94e9a8a290182643e0787f8623275f81ce17 |
| d2_inputs_v2.tar.gz | c75a4304ce6312400ffa7a85a70227d62f14f5662456f46229e10a55328ba7bf |
| results/foodarm_d2_v2/inputs/SHA256SUMS | 9b01275bea347d55a181025cab0e7ab0331a60314dfb449e936b35c817b73338 |
| results/foodarm_d2_v2/inputs/d2_inputs_manifest.json | c7df2552e73d6cb1349b32b26619e45f378078139e84335d1118db70c43c1b82 |

The v2 run scripts write to results/foodarm_d2_v2_gnina and results/foodarm_d2_v2_ad4zn and read results/foodarm_d2_v2/inputs. Both accept CX to pick complexes. The AD4Zn run script and the v2 pre-flight stop when a complex does not end up with exactly two zinc or TZ lines in protein_tz.pdbqt, which the original pre-flight did not.

### Status

Neither GNINA nor AutoDock4Zn has been run on the rebuilt inputs. The GNINA results recorded in amendment A1 (0 of 3 complexes, 1 of 15 top-pose seed runs, 10 of 15 best-of-nine; pose archive SHA-256 3dbb232191d63368bfd05537dd9181d77262e6e24a4c8093ebdf8d1c9e65aeaa) came from the original inputs and carry the defects above. The A1 decision itself does not depend on them, because three complexes is fewer than the six that Section 9.1 of the protocol requires. A1 is not edited. Corrected results go into a new appended entry, A2, with its own signed tag.
