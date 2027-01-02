### NA1: persistence window, pose pooling, reference-negative qualification, MM/PBSA column

Append this entry below the Section 13 table of `docs/n_plan_protocol.md` and edit nothing above it. The sentence "Version 1 has no amendments." and the row "none" stay as registered, and this entry supersedes them. Slots written in square brackets are Anish Ganapa's to fill on the commit date.

| Entry | Date | What changed | SHA-256 before | Outputs that existed | Signed tag |
|---|---|---|---|---|---|
| NA1 | [DATE] | Replica length and persistence rule (NA1.1 to NA1.5), the four corrected cells of Section 10.1 (NA1.6), MM/PBSA window and column (NA1.7), the pose pooling rule (NA1.8), the qualification of reference negatives (NA1.9), the reading of Section 8.5 (NA1.10) | 558566f6b64f8116094352ead77d3329dd901e4fe92acdd09947f248c6b9b33c | NA1.11 | n-plan-protocol-v1-na1 |

NA1.0 Timing. This entry is written and tagged before any N control output exists. The only N output that exists is toolchain work: the throughput test, the MM/PBSA smoke test on bare protocatechuic acid, the probes behind them, and the scripts and logs listed in NA1.11. The 2Y2B product complex has not been run. Nothing in this entry was chosen with sight of control data. The replica length and the burn-in and replica rule are the amendment that Section 8.3 allows before N3. NA1.6 to NA1.10 are made under Section 13 before the first control output.

NA1.1 Section 8.2, second paragraph, replaced. A replica runs for 10 ns of production dynamics at a 2 fs step, giving 1,000 frames at 10 ps. The first 5 ns, 500 frames, are discarded as equilibration, which is D1's burn-in. The contact holds in a frame when the nearest ligand nitrogen, oxygen or sulfur atom is at most 2.5 Å from the zinc, which is D1's contact definition unchanged. A replica persists when the contact holds in at least 80% of the 500 retained frames, which is at least 400 frames and is D1's frame threshold unchanged. A ligand passes the persistence rule when at least 2 of its 3 replicas persist, which is D1's replica rule. Results are reported per replica and never as pooled frames. The record of the contact atom in the third paragraph of Section 8.2 is kept over the 500 retained frames.

NA1.2 Section 8.2, fourth paragraph, replaced. The one change from D1 is the window. The D1 column of Section 10.4, as `scripts/n_plan_power.py` labels it ("20 to 50 ns"), counts contact frames over 1,500 frames, which is D1's shortest replica: 20 ns less the 5 ns burn-in leaves 15 ns, and 15 ns at 10 ps is 1,500 frames. D1's longer replicas, up to 50 ns, left more frames. This arm counts over 500. The rule therefore does not reproduce D1's, and Section 10.4 as replaced below gives the numbers. No hydrogen mass repartitioning is used for any registered replica.

NA1.3 Section 9.5 table, row replaced. The row "Contact threshold of 2.5 Å, 80% of frames, 3 of 3 replicas | fixed here, Section 8.2" reads "Contact threshold of 2.5 Å, 80% of the 500 retained frames, 2 of 3 replicas | fixed here, Section 8.2 as replaced by NA1".

NA1.4 Section 10.4, table and the paragraphs under it, replaced. Heading: "10.4 The persistence rule at 10 ns". Contact is simulated as a two-state chain with a mean contact dwell of 100 frames, which is 1 ns at 10 ps frames. Probability that a ligand passes:

| True contact fraction | 10 ns, 80% of 500 frames, 2 of 3 | 10 ns, 80% of 500 frames, 3 of 3 | D1's shortest replica (20 ns, 1,500 frames after burn-in), 80% of frames, 2 of 3 |
|---|---|---|---|
| 0.30 | 0.001 | 0.000 | 0.000 |
| 0.50 | 0.022 | 0.000 | 0.000 |
| 0.70 | 0.193 | 0.022 | 0.048 |
| 0.80 | 0.567 | 0.163 | 0.542 |
| 0.85 | 0.846 | 0.418 | 0.935 |
| 0.90 | 0.990 | 0.832 | 1.000 |
| 0.95 | 1.000 | 1.000 | 1.000 |

The numbers come from `scripts/n_plan_power.py` (SHA-256 9c83f45a5d7af5d770b5138f6edb9ded0a387af9484cd71941630d8d87983363), seed 20261228, 20,000 draws per cell, run on 2026-12-30 on Anish's desktop, and are in `results/n_toolchain_r1/n_power_rerun.log` and `n_power_persistence.csv`. The registered rule is the 2 of 3 column. The 3 of 3 column is shown for comparison and is not used. The last column is D1's shortest replica only. D1's longer replicas had more frames, and this table does not cover them.

At 10 ns the 2 of 3 rule passes a contact held 70% of the time 19% of the time, against 5% for D1's shortest replica, so it is more permissive than D1's rule at that length for weak contacts. A contact held half the time passes 2% of the time. It passes a contact held 85% of the time 85% of the time, against about 94% for D1's shortest replica, so it misses real persistence somewhat more often than D1's rule does at that length. With a dwell near 1 ns the 500-frame window holds about five dwells, so each replica sees only a few switches of contact state. Every persistence result from this arm is read with that in mind. A persistence failure at 10 ns is never reported as evidence that a contact does not hold.

NA1.5 R9 and M10. R9 reads: "The replica length of 10 ns, the 500-frame window after a 5 ns burn-in, the 2 of 3 replica rule and the numbers of Section 10.4 as replaced by NA1, so a persistence result is read with the window in mind: it is a third as long as the window of D1's shortest replica, and shorter still against D1's longer replicas." Row M10 of Section 12.2 is superseded by this row, and the registered text of M10 stays as written.

| Tag | Section | Value | Basis | Status |
|---|---|---|---|---|
| M10a | 8.2 | 10 ns replicas at 2 fs, 5 ns discarded, 80% of 500 frames, 2 of 3 replicas | NA1.4; the burn-in and the 2 of 3 rule are D1's, and N2 measured throughput that makes 2,640 ns of production dynamics affordable (NF6) | Confirmed by Anish Ganapa, [DATE] |

NA1.6 Section 10.1, four cells corrected. The registered table was compared with the output of `scripts/n_plan_power.py` at seed 20261228 and B = 200,000, run on 2026-12-30 (`results/n_toolchain_r1/n_power_rerun.log`). Four cells of the printed table differ from that output by more than rounding, and every other cell it prints matches to three decimals. The script's value is the registered one.

| Row of Section 10.1 | Column | Printed | Script output |
|---|---|---|---|
| real effect, pass probability 0.25, rho 0.6 | at least 2 | 0.700 | 0.713 |
| real effect, pass probability 0.25, rho 0.6 | at least 5 | 0.105 | 0.107 |
| real effect, pass probability 0.50, rho 0.0 | at least 2 | 0.993 | 0.989 |
| real effect, pass probability 0.50, rho 0.0 | at least 5 | 0.605 | 0.625 |

None of the four cells is in the "at least 3" column that M14 and R7 read, and no threshold, chance bar or verdict wording changes.

NA1.7 MM/PBSA window and column. MM/PBSA is evaluated on frames 501 to 1000 of each replica, the 500 frames that the persistence rule retains, at an interval of 6 frames, which gives 84 frames per replica (frames 501, 507 and so on to 999), the interval frozen in NF6 section 3.3. In Sections 9.4, 9.5 and 11.1 and in every N3 freeze, "MM/PBSA value" means column 2 as defined in NF6 section 3.7.8: the MMPBSA.py value plus the sander C4 add-back on the same frames. Column 1, the MMPBSA.py value alone, is reported beside it for every molecule and enters no rule. A replica whose per-frame equality check fails (NF6 section 3.7.10) has no usable column 2 and is reported as failed.

NA1.8 Section 7, second paragraph, replaced. The molecular dynamics start for each molecule is chosen from the poses of all five docking seeds together. Seeds 0 to 4 with 9 modes each give 45 poses per molecule. They are ranked by GNINA's minimizedAffinity, lowest first, and ties go to the lower seed and then to the lower pose number. The start is the first pose in that ranking with a nitrogen, oxygen or sulfur atom within 2.5 Å of the zinc, which is D1's contact criterion. The clash test of Section 6.9 is run on that same pose, and there is no fallback to a later pose. A molecule with no such pose, or whose chosen pose fails the clash test, is dropped. The seed and pose number of the chosen pose are recorded. The chosen pose is a starting structure picked by contact, not a predicted binding mode. D1 judged the top-ranked pose of each seed separately and required contact in at least 3 of 5 seeds, so pooling is more permissive than D1 and is reported as such. The pool and its ranking come from `scripts/n_pose_pool.py` (SHA-256 11281373b070e98482e3671a8ba438b960e4a618bcbbd515919701d803e436b3), the contact selection from `scripts/n_pose_extract.py` (SHA-256 2fef97c5a6128ce29c3c9be9f2c30a567c43ac02a301db454f1d8077aa5c8d0e), and the clash test from `scripts/n_pose_clash.py` (SHA-256 0768cbc641221ab6ac6d4d9952d7e0a40c7c6e883126f3118796f61c2e938919), which `scripts/n_start_poses.py` (SHA-256 9b59f2ca89f50d2fac9bdb9d50bc257e8403d5b403840250983a3f40b14e2356) runs for each molecule from its registered SMILES and records in a manifest.

NA1.9 Section 9.2, qualification of the reference negatives. A decoy or the presumed non-binder qualifies only if it has a qualifying pose under Section 7 as replaced by NA1.8 and Section 6.9, which are the same criteria the control pool and the designs meet. A decoy with no qualifying pose is replaced by the next qualifying draw in the seeded order of Section 9.2, which NF2 records as a file. Each replacement is counted, and the ID it replaced, the reason and the seeded position of the replacement are reported with every number from that molecule. The presumed non-binder follows the same rule within the lowest band: if it has no qualifying pose among its 45 pooled poses, it is replaced by the next qualifying candidate in the seeded order of the lowest band, taking the HDAC8 set first and then the other four sets in the order Section 9.2 lists them. If no candidate in any of the five sets has a qualifying pose, the presumed non-binder is reported as not run, rung 1 of Section 11.1 reads the two decoys alone, and that is stated next to the verdict. The file holds the seeded order of candidates for each draw and its SHA-256 goes in NF2, so that "next in the seeded order" is a checkable list. The 2Y2B product complex is the positive reference. It starts from the deposited complex and is never docked, so it is not drawn or replaced, and neither this paragraph nor NA1.8 applies to it. Replacement keeps only negatives that can sit at the zinc, which makes a verdict of N0 more likely and never less.

NA1.10 Section 8.5. Section 8.5 is read as MMPBSA.py for the solvation terms plus sander for the C4 add-back, both from AmberTools 26.0. NF6 section 3.7 gives the tools, the topologies, the frame selection and the checks.

NA1.11 Outputs that existed on the commit date. The list is the output of the command below, run on the commit date from `~/Autolyse`, and the paragraph beneath it is corrected to match: anything the command prints that the paragraph lacks is added, and anything the paragraph names that the command does not print is removed, before the entry is committed.

find results/n_toolchain_r1 scripts docs configs -name 'n_*' | sort

On 2026-12-31 the N output known to this draft is: scripts `n_build_system.py`, `n_ligand_params.sh`, `n_md_probe.sh`, `n_md_run.py`, `n_zinc_check.py`, `n_zinc_sites.py`, `n_pose_extract.py`, `n_pose_geometry_check.py`, `n_nc_box.py`, `n_prmtop_c4.py`, `n_branch_test.py`, `n_mmpbsa_smoke.sh` with its two superseded copies, `n_cpptraj_strip_probe.sh`, `n_cpptraj_replay.sh`, `n_c4_energy_probe.sh` with its superseded copy, `n_c4_addback.py`, `n_c4_addback.sh`, `n_pb_c4_test.sh`, `n_pose_pool.py`, `n_pose_clash.py`, `n_start_poses.py`, `n_decoy_order.py`, `n_frcmod_check.py`, and `n_zinc_check.py` in its patched form with the superseded original kept as `n_zinc_check_superseded_01.py`; configs `n_mmpbsa_smoke.in` and `n_mmpbsa_smoke_20.in`; documents `docs/n_plan_toolchain.md`, `docs/n_plan_freeze_nf6.md`, `docs/n_nf6_section_3_7.md` and `docs/n_plan_na1.md`; and, under `results/n_toolchain_r1/`, the throughput, MM/PBSA smoke, cpptraj probe, C4 probe, PB and add-back test directories and logs, the power rerun files `n_power_*.csv` and `n_power_rerun.log`, and the failed and superseded attempts kept under their `_failed_` and `_superseded_` names. Registered files that predate N2 (`n_plan_power.py`, `n_join_filter.py`) are not N2 output and are not listed here.

NA1.12 Tag. The signed tag `n-plan-protocol-v1-na1` is made on the commit that adds this entry. Its message holds the SHA-256 of `docs/n_plan_protocol.md` after the entry, and that value is the "before" hash of the next entry.
