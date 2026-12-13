# Design arm: registration record

This record belongs to docs/design_arm_protocol.md, version 1. It holds the steps for registering the protocol, the commit and tag messages, the OSF text and the checks that show the protocol was fixed before any new design arm docking output existed. You run every command and file the OSF registration yourself. D2, D4 and D5 wait for this registration. D2's redocks are new docking output, so registration comes before them.

## What is registered

The file is docs/design_arm_protocol.md, version 1, with an empty amendment log. The three copies of its SHA-256 in this record (the commit message in step 7, the tag message in step 9 and the OSF text in step 11) are the hash of the file as delivered for sign-off.

Signing off means replacing the 21 status cells in Section 13.2 of the protocol. That changes the file and its hash, so step 5 refreshes the three copies and step 6 checks that they match the file as it stands.

In plain words: the hash is a fingerprint of the exact file. Changing one character gives a different fingerprint, so a registered fingerprint lets anyone check later that the protocol was not altered after the registration date.

## Before you start

Section 8.7 of the protocol is sized on the measured seed spread. You ran scripts/per_seed_gate_subsite.py on the poses, and freeze record F4 in Section 8.7 holds the SHA-256 of the three tables it wrote and of the script. Step 3 checks that the files on your machine match those hashes before you commit them.

SSH signing needs Git 2.34 or later (git --version). Do steps 1 to 10 on the machine that holds the pose directories, because the manifest in step 6 lists what that machine holds. The check sees only the machine it runs on. If another machine could hold design arm output, check there as well.

## Step 1: Check the repository

Define the hashing helper for the machine. Desktop (WSL2):

```
cd ~/Autolyse && hash256() { sha256sum "$@"; }
```

Mac:

```
cd ~/Autolyse-repo && hash256() { shasum -a 256 "$@"; }
```

The helper lives only in this terminal. Use the same terminal for steps 5 to 10 and define it again if you open a new one. Then look at the repository:

```
git fetch origin && git status -sb && git log --oneline -5 && git config user.email
```

The first line shows the branch and whether it is behind origin. If it is behind, run git pull --ff-only before step 7. Every commit below stages files by name, but a commit includes everything already staged. If the status lines show staged files that you do not mean to commit, unstage them first with git restore --staged followed by the path. The last line is the email that goes on the tag. If it prints nothing, set it with git config --local user.email and your address.

## Step 2: Install the files

| File | Goes to |
|---|---|
| design_arm_protocol.md | docs/ |
| design_arm_registration.md (this file) | docs/ |
| design_arm_power.py | scripts/ |
| fig_chance_baseline.py | scripts/ |
| design_arm_register_check.py | scripts/ |
| per_seed_gate_subsite.py (delivered earlier) | scripts/ |
| design_arm_power_outputs_perseed.zip | extracted into results/, which creates results/design_arm_power/ |

Extract the zip from the repository root, naming the zip and the folder results/. PATH_TO_ZIP is a placeholder: type the real path of the zip in its place, for example ~/Downloads/design_arm_power_outputs_perseed.zip on a Mac.

```
python3 -m zipfile -e PATH_TO_ZIP results/
```

Do not commit the zip. The repository's .gitignore excludes zip files, and only the extracted tables belong in the repository. Check the extraction:

```
ls results/design_arm_power | wc -l
```

It prints 13. Then draw the chance baseline figure on this machine, so the sidecar holds repository paths:

```
python3 scripts/fig_chance_baseline.py --results results --out results/fig_chance_baseline.png
```

Check that the sidecar carries the numbers that Section 8.6 of the protocol quotes for the 19 to 25 heavy atom band:

```
python3 -c "import json; b=json.load(open('results/fig_chance_baseline.json'))['numbers']['by_band']['library_band_2']; print(b['closest'], b['closest_heavy_atoms'], b['median_of_closest_n9'])"
```

It prints 0.736 21 1.193.

## Step 3: Check the per-seed tables

You already ran scripts/per_seed_gate_subsite.py. It wrote three tables and a run log into results/. They are made from existing poses and are not docking output. Section 8.7 of the protocol lists the SHA-256 of the three tables and of the script (freeze record F4). This command hashes each of the four files on your machine and counts how many times that hash appears in the protocol:

```
for f in results/subsite_per_seed_poses.csv results/subsite_per_seed_seeds.csv results/subsite_per_seed_ligands.csv scripts/per_seed_gate_subsite.py; do h=$(hash256 "$f" | cut -d' ' -f1); echo "$(grep -c "$h" docs/design_arm_protocol.md) $f"; done
```

Each of the four lines must start with 1. A line that starts with 0 means that file is not the one the protocol was sized on. Stop, and do not run the script again, because a second run would overwrite the tables.

In plain words: the protocol quotes fingerprints of the files its numbers came from. This step shows that your files carry the same fingerprints.

## Step 4: Read the protocol and confirm the numbers

Read docs/design_arm_protocol.md in full. Section 13.2 lists 21 numbers, N1 to N21, each with the status "set by this session, Anish to confirm". For each number you accept, replace that status cell with a confirmation of your own wording and the date. A number you want to change is a change to the protocol: stop, and have the sections and tables that depend on it re-issued before you continue.

Read the wording against the twelve statements in Section 12.8 and against docs/task7_claim_register.md. The protocol and the OSF text in step 11 use the wording that Section 11 fixes, and the words in Section 11.4 appear only in sentences that say what is not claimed.

Read the file for anything you do not want in a public registration. Step 11 covers embargo.

Save with LF line endings. The pre-flight check in step 6 reports carriage returns.

In plain words: the script cannot confirm a number for you. Confirming is your decision, made by editing the cell.

## Step 5: Refresh the hash in this record

```
hash256 docs/design_arm_protocol.md
```

Open docs/design_arm_registration.md, find the hash in the commit command of step 7, and replace it with the value just printed. The same hash appears in the tag command of step 9 and in the OSF text of step 11. Use replace all in your editor and expect 3 replacements. If the printed value already matches, skip this step.

## Step 6: Run the pre-flight check and write the manifest

```
python3 scripts/design_arm_register_check.py
```

The script prints what it found first. It reports the protocol's size and hash, the carriage returns, how many status cells still carry the marker phrase, the PROVISIONAL and "Not verified by this session" counts, how many copies of the protocol hash this record holds and any other 64 character hex string in it, which roots exist, every path whose name starts with foodarm, and the top level entries of results/ and docking_output/. Then it prints five lines that start with check. The two counts are information, not a test. The PROVISIONAL count is 0 in this version of the protocol.

This first run fails one check, manifest present, because the manifest does not exist yet. All four others pass. If status cells confirmed fails, a status cell still carries the marker phrase. If hash copies match fails, step 5 was skipped or a copy was mistyped. If no foodarm output fails, stop: the list shows paths that must be explained before registering.

The manifest is a list of the top level entries of results/ and docking_output/ at registration. Later runs compare against it. Write it and check again:

```
python3 scripts/design_arm_register_check.py --write-manifest && python3 scripts/design_arm_register_check.py
```

The second run must print pass on all five lines. The script refuses to overwrite an existing manifest. If you need to write it again, delete the file yourself first.

In plain words: the manifest says what was already in the folders on the registration day. A path that appears later and is not in the manifest is either new docking output or something to explain.

## Step 7: Commit

Three commits. The first holds the sizing scripts, tables and figure.

```
git add scripts/per_seed_gate_subsite.py scripts/design_arm_power.py scripts/fig_chance_baseline.py scripts/design_arm_register_check.py results/design_arm_power results/fig_chance_baseline.png results/fig_chance_baseline.json && git status --short && git commit -m "Add design arm sizing scripts, power tables and chance baseline figure" -m "Scripts: design_arm_power.py, fig_chance_baseline.py, design_arm_register_check.py and per_seed_gate_subsite.py. Tables and figure: results/design_arm_power and results/fig_chance_baseline.png with its sidecar."
```

The second holds the per-seed tables. The protocol cites them, so this commit is required. The .gitignore excludes results/**/*.log, so the log is added with -f.

```
git add results/subsite_per_seed_poses.csv results/subsite_per_seed_seeds.csv results/subsite_per_seed_ligands.csv && git add -f results/subsite_per_seed_run.log && git status --short && git commit -m "Add per-seed gate tables for the 55 subsite compounds" -m "results/subsite_per_seed_ligands.csv SHA-256 $(hash256 results/subsite_per_seed_ligands.csv | cut -d' ' -f1)" -m "results/subsite_per_seed_run.log SHA-256 $(hash256 results/subsite_per_seed_run.log | cut -d' ' -f1)"
```

The third is the registration commit. Its message carries the protocol hash.

```
git add docs/design_arm_protocol.md docs/design_arm_registration.md docs/design_arm_baseline_manifest.txt && git status --short && git commit -m "Freeze design arm docking protocol v1 before any new design arm docking output exists" -m "docs/design_arm_protocol.md version 1, SHA-256 51943a6b039a83502c8ae0fda4e88fc7771b7045379ae334543ca756f727e705." -m "The amendment log is empty. Selectivity is not assessed. The manifest of existing docking output is docs/design_arm_baseline_manifest.txt."
```

The commands are chained, so if git add reports an ignored path or a missing one, the commit does not run.

## Step 8: Set up signing

Do this once per machine. The key signs the tag.

```
git --version && mkdir -p "$HOME/.ssh" && ssh-keygen -t ed25519 -C "$(git config user.email)" -f "$HOME/.ssh/autolyse_signing"
```

ssh-keygen asks for a passphrase. Use one. Then start an agent in this terminal and load the key:

```
eval "$(ssh-agent -s)" && ssh-add "$HOME/.ssh/autolyse_signing"
```

Point this repository at the key and at a file that says whose key it is:

```
git config --local gpg.format ssh && git config --local user.signingkey "$HOME/.ssh/autolyse_signing.pub" && git config --local gpg.ssh.allowedSignersFile "$HOME/.ssh/autolyse_allowed_signers" && echo "$(git config user.email) $(cat "$HOME/.ssh/autolyse_signing.pub")" >> "$HOME/.ssh/autolyse_allowed_signers"
```

The agent lasts as long as this terminal. If you open a new one before step 9, run the eval and ssh-add line again.

If SSH signing is not available because Git is older than 2.34, GPG works instead. Create a key with gpg --quick-generate-key, giving your name and email, ed25519 and sign. List it with gpg --list-secret-keys --keyid-format long, then:

```
git config --local gpg.format openpgp && git config --local user.signingkey KEYID
```

where KEYID is the long key id from the listing.

These commands were run end to end in a throwaway repository with Git 2.43.0 and OpenSSH 9.6p1. They have not been run on your machines.

In plain words: the key is a pair of files. The private one never leaves your machine and makes the signature. The public one lets anyone check that the signature came from the private one.

## Step 9: Create and verify the signed tag

```
git tag -s foodarm-protocol-v1 -m "Design arm docking protocol v1, registered $(date -u +%Y-%m-%dT%H:%M:%SZ)" -m "docs/design_arm_protocol.md SHA-256 51943a6b039a83502c8ae0fda4e88fc7771b7045379ae334543ca756f727e705" -m "No new design arm docking output exists at this tag. Selectivity is not assessed."
```

Verify the signature:

```
git tag -v foodarm-protocol-v1
```

A good result prints a line that starts with Good "git" signature for your email address with ED25519 key SHA256, followed by the key fingerprint, and the command exits with status 0. If it prints error: no signature found, the tag exists without a signature. git can report an error from the signing program and still create the tag, so this check is part of the step. Do not push. Delete the local tag with git tag -d foodarm-protocol-v1, fix the cause with the list under Troubleshooting, and run the tag command again. Then verify that the tagged file is the file on disk and that both messages carry its hash:

```
H=$(hash256 docs/design_arm_protocol.md | cut -d' ' -f1) && [ "$(git show foodarm-protocol-v1:docs/design_arm_protocol.md | hash256 | cut -d' ' -f1)" = "$H" ] && echo "tagged file matches the file on disk" && git cat-file -p foodarm-protocol-v1 | grep -c "$H" && git log -1 --format=%B foodarm-protocol-v1 | grep -c "$H"
```

It prints the sentence and then 1 and 1. If the comparison fails, nothing after it prints. A mismatch usually comes from line endings changed by Git (check git config core.autocrlf) or from an edit after the commit. Stop, do not push, and resolve it first.

After tagging, do not amend, rebase or reset. The tag names one commit. A rebase makes new commits and the tag stays on the old one.

## Step 10: Push

```
git push origin HEAD && git push origin foodarm-protocol-v1 && git ls-remote --tags origin 'foodarm-protocol-v1*'
```

The last command prints two lines. The first is the tag object. The second ends in ^{} and gives the commit the tag points at, which must equal the commit that step 12 prints. If the push is rejected because the remote moved, fetch and merge. Do not rebase.

Optional: GitHub can mark a tag as verified if the public key is added to the account as a signing key. The key file is autolyse_signing.pub in your .ssh folder. The labels in GitHub's settings were not checked here.

## Step 11: File the OSF registration

The tag meets the requirement of a dated, signed registration. An OSF registration adds a date set by OSF's own servers and, unless embargoed, a public page. This step is your own action: your account, your consent and your submit.

OSF's help pages say the following. OSF itself was not opened for this record, so form labels may differ.

- A registration is a frozen version of a project. It cannot be edited or deleted. It can be withdrawn later, which leaves basic metadata.
- It is public immediately, or embargoed for up to four years.
- Documents submitted with it cannot be changed afterwards, and contributors cannot be edited after submission. Check both before you submit.
- Templates include OSF Preregistration (the default, thorough) and Open-Ended Registration (the most flexible). OSF does not recommend one. A form can point to an attached file, which is taken from the project's OSF Storage.

Sources: https://help.osf.io/category/549-registration-and-preregistration-faqs and https://help.osf.io/hc/en-us/articles/360019738794-Select-a-Registration-Template

Steps:

1. Sign in to OSF and create a project. Upload docs/design_arm_protocol.md to its OSF Storage. Step 9 showed that this file is the tagged one.
2. Start a registration from the project and pick a template. Field labels may differ from the headings in the text below, so paste each heading's text into the field that fits, or paste the whole text into the free text field of the Open-Ended template, if it has one.
3. Attach the protocol file from OSF Storage.
4. Check the contributors and choose public or embargo.
5. Review and submit.

The text below uses the protocol's phrase "Experiments A and B" without defining it. Add a line saying what they are if you want the public text to stand alone.

The text to paste:

```
Title
Design arm: frozen docking protocol, version 1 (position test against the S. epidermidis AmiE gate)

Summary
This registration fixes, before any new design arm docking output exists, how a set of designed molecules will be built, docked and judged. Each design joins a zinc-binding head to a hydrophobic tail through an ester link (the main set) or an amide link (a separate set, labelled weaker). Every part is listed by CAS number in the FDA inventory of substances added to food, or its status is resolved in a dated record, and every hydrolysis product of every link is itself an eligible listed part. The designs are docked into the zinc amidase domain of the Staphylococcus epidermidis autolysin AtlE (AmiE; receptor prepared from PDB entry 9DGX) with GNINA v1.3.3 under one fixed protocol, and compared with head-swap controls and size-matched random pairings. The measured quantity is the distance from the docked ring to the position where the sugar ring of the natural substrate sits (the gate). This is a computational position test. It does not show that any molecule binds, inhibits AmiE, reduces biofilm or is safe. No compound has been tested against AmiE. Selectivity is not assessed.

Hypotheses (one-sided, in the canonical docking model)
P1. Designs reach the gate position more closely than their head-swap controls. A head-swap control is the design with its zinc-binding head replaced by a part within 1 heavy atom in size that the frozen parts file does not class as a zinc binder. Met when the exact sign-flip test passes its Holm threshold and the Hodges-Lehmann estimate of the head-level paired difference is at least 0.5 Å.
P2. Designs reach the gate position more closely than size-matched random pairings of eligible parts (20 per design, total heavy atom count within 1 of the design). Met when the exact sign-flip test passes its Holm threshold and the median head-level probability of superiority is at least 0.70.
P3 (outside the primary family). Designs meet the zinc contact criterion more often than their controls. Met when the one-sided test at 0.05 passes and the mean head-level difference is at least 0.25. A third of random library compounds (33.5%) meet the criterion, so this result separates two verdicts and carries little weight alone.

Design plan
Computational study. Engine and settings: GNINA v1.3.3, receptor structures/rec_9dgx_nowat_h.pdb, box results/zn_term/box_mid18.txt, scoring file configs/score_zn_w050.txt, exhaustiveness 8, 9 modes per ligand, CNN scoring off, seeds 0 to 4, wrapper scripts/dock_batch.py. AutoDock4Zn replaces the custom scoring file only under the rule in Section 9.1 of the protocol, decided on known zinc complexes before any design is docked.

Existing data
Docking output that already exists is listed in Section 3 of the protocol and in docs/design_arm_baseline_manifest.txt: the 46 compound screening set (hand assembled, not screened from a library), the library screen of 1,389 states, the round 4 designs (109 states, docked under a different protocol), the round 5 and round 6 designs, and the seven-target panel. The gate tables for these sets were read to size the tests (Sections 8.6 and 8.7). No design built under this protocol has been docked. New output is written under names that start with foodarm_.

Sample
All eligible designs of 19 to 35 heavy atoms, at most 10 rotatable bonds and at least 1 ring. Maltol and ethyl maltol are standalone parts only. No head is a hydroxamate or a free thiol, except L-cysteine. At most 13 zinc-binder heads. 1 to 3 head-swap controls per design (median used), 20 size-matched random pairings per design (minimum 10), and every part docked alone. Seeds 0 to 4. Each test needs at least 6 heads. With fewer, the verdict is V0, not testable. The list of designs is fixed before any design is docked: it is written once as library/design_candidates.csv and its SHA-256 is recorded in freeze record F3 (Section 13.3 of the protocol).

Measures
Gate distance: the smallest distance from the centroid of any ring of a docked ligand to the centroid of the substrate sugar ring placed in the pocket (Section 7 of the protocol). Per ligand the primary value is all_best, the smallest gate distance over 45 poses (5 seeds, 9 poses). Within-gate threshold 2.5 Å. Zinc contact criterion: the nearest N, O or S atom of the top pose is at most 2.5 Å from the zinc in at least 3 of 5 seeds. Every distance is reported with the heavy atom count of the compound beside it, and every number names its pose set.

Analysis plan
Unit of analysis: the head. Designs that share a head are not independent. P1 and P2 use an exact one-sided sign-flip test on the head-level values, with the relevance thresholds above. P1 and P2 are tested together by the Holm procedure at a familywise error rate of 0.05 (the smaller p-value against 0.025, the larger against 0.05). The amide set is its own secondary family and cannot change the verdict for the ester set. Size-matched resampling (R2, B = 20,000, library screen_canon, 882 compounds with a ring, heavy atom bands of 12 or fewer, 13 to 18, 19 to 25 and 26 or more) decides every statement that designs are closer to the gate than chance. The sheet's 0.5 Å margin rule (R1) is reported and may not be used for that statement, because it is biased by comparison group size (Section 8.6). Exclusions: compounds without a ring have no gate distance and are listed and left out of gate numbers. A design without a valid head-swap control is left out of P1 and counted. A design with fewer than 10 random pairings is left out of P2 and counted. Reported without a test: each design against its own parts docked alone.

What the tests can detect
With 80% power, P1 detects a true paired effect of about 0.75 Å from 6 heads up at the measured seed spread. If the designs are as noisy as the 3 compounds with 26 or more heavy atoms, P1 needs 1.5 Å at 6 heads, 1.0 Å at 8 to 10 heads and 0.75 Å at 13 heads. P2 detects a true advantage of 1.25 Å at 6 heads, 1.0 Å at 8 to 10 heads and 0.75 Å at 13 heads. P3 reaches 80% power only for a difference in contact rate of 0.55 at 8 to 10 heads or 0.40 at 13 heads. The seed-to-seed spread behind the P1 figures was measured on 47 compounds with a ring: a mean SD of 0.339 Å for the 21 with 19 or more heavy atoms and 0.934 Å for the 3 with 26 or more. A null result is a realistic outcome: the nine existing round-6 designs are not closer to the gate than size-matched library draws (closest member p = 0.82, median p = 0.35).

Verdicts
The verdict is read for the ester set and the first line that applies decides. V0, not testable: fewer than 6 heads have valid controls, or fewer than 6 have at least 10 random pairings. V3, position evidence with a zinc contact link: P1 and P2 both met and P3 met. V2, position evidence only: P1 and P2 both met and P3 not met. Otherwise V1, null. Wording of a null result, verbatim: "Null result. The design arm did not meet the criteria fixed in advance in protocol version 1 (registered <date>, SHA-256 <hash>). P1, designs against head-swap controls: <met or not met> (<H1> heads, Hodges-Lehmann estimate <x> Å against a margin of 0.5 Å, exact one-sided p = <p>). P2, designs against size-matched random pairings: <met or not met> (<H2> heads, median probability of superiority <y> against 0.70, exact one-sided p = <p>). In the canonical docking model, designs built from components individually listed, expected to hydrolyse to listed components, therefore did not reach the AmiE gate position more closely than <the comparison or comparisons not met> by the margin set in advance. This does not show that the designs fail to bind AmiE, and it does not show that they bind it." Every report of a verdict also states that selectivity was not assessed, and that no compound has been tested against AmiE.

Rules for later steps, fixed here
D2, engine choice: AutoDock4Zn replaces the custom scoring file only if it succeeds (top pose heavy atom RMSD of at most 2 Å in at least 3 of 5 seeds) on at least 3 more zinc-coordinating complexes than the custom file and its PoseBusters pass rate is not lower. With fewer than 6 such complexes the custom file stays.
D6, ranking: finalists pass five design-level gates (all_best within 2.5 Å; zinc contact criterion met; at least 0.5 Å closer than the head-swap control; closer than its own parts docked alone; probability of superiority of at least 0.70 against random pairings), are ranked by the margin over the control, and are capped at 8. If fewer than 3 pass, the count is reported and D6 proceeds with those that do. With none, D6 and D7 do not run.
D7, persistence in molecular dynamics: the contact is non-bonded. A replica persists if a ligand N, O or S atom is within 2.5 Å of the zinc in at least 80% of production frames after the first 5 ns, and a ligand passes if at least 2 of 3 replicas persist. The 2Y2B product complex must persist, and the decoy and the negative control (the head-swap control of the best-ranked finalist) must each fail, before any result is read.

Not claimed
No result of this arm shows binding, inhibition, selectivity, reduced biofilm or safety. Only Experiments A and B could show activity. A designed ester is described as built from components individually listed, expected to hydrolyse to listed components. The amide set is labelled weaker, because the argument that an amide breaks down into the listed components is weaker than for an ester. Safety statements cover the individual parts only. Words not used for a result of this arm: "top hit", "optimal", "GRAS", "food safe" (for a designed ester), "selective", "inhibitor" or "inhibits", "validated", "confirmed mechanism".

Documents
Protocol: docs/design_arm_protocol.md, version 1, SHA-256 51943a6b039a83502c8ae0fda4e88fc7771b7045379ae334543ca756f727e705. Appendix A of the protocol is a docking checklist built from Bender and colleagues (2021), Nature Protocols 16:4799 to 4832, doi:10.1038/s41596-021-00597-z. Repository: https://github.com/anishganapa86/autolyse. Signed git tag: foodarm-protocol-v1. The registration date used in reports is the date in the tag message, and the date OSF records is reported next to it.
```

## Step 12: Record what was done

Print the values for the record:

```
git for-each-ref --format='%(refname:short) %(taggerdate:iso8601-strict)' refs/tags/foodarm-protocol-v1 && git rev-list -n 1 foodarm-protocol-v1 && ssh-keygen -lf "$HOME/.ssh/autolyse_signing.pub"
```

Fill in the lines below after step 11, then commit this file and push. None of these lines changes the protocol or its hash.

- Signed tag: foodarm-protocol-v1
- Tag date: 2026-12-12T18:48:13-08:00
- Tagged commit: 8563553a545137cbdabf97451aff468d1501c4f4
- Signing key fingerprint: SHA256:G4BjkS7UTEhHgIXuv0DKdqfesYewGNwERbwMt4FoJFg (ED25519)
- OSF registration URL: not filed
- OSF registration date: not filed

## Before the first new run

Run the check again immediately before the first design arm docking run, from the repository root:

```
python3 scripts/design_arm_register_check.py
```

Every check line must read pass. Anything printed under "present now and not in the manifest" is either new docking output or a path to explain, and is resolved before the run. After the first run starts the foodarm check fails, which is the intended signal that new output exists.

## Later records and amendments

Section 14 of the protocol sets the rules. The registered file is the one in the tag foodarm-protocol-v1. A later entry (a freeze record F1 to F6, amendment A1 or a step amendment) is appended to the Section 14 table and gets its own manifest, written with the check script under a dated name, for example --manifest docs/design_arm_manifest_2026-12-20.txt --write-manifest. It also gets a new commit and a signed tag, which can cover all the entries made on the same day. Give the tag a name that says what it records, for example foodarm-protocol-v1-f4. The tag message carries the SHA-256 of the file after the entry, because a file cannot hold its own hash. The row in the table holds the hash before the entry. After a later entry changes the protocol file, the hash copies check in the script fails by design, because the copies in this record are the hash of version 1.

## Troubleshooting

- git refuses the gpg.format ssh setting: Git is older than 2.34. Update Git or use the GPG route in step 8.
- Couldn't load public key: user.signingkey does not point at the .pub file. Print it with git config --local user.signingkey. git still creates the tag in this case, without a signature, so git tag -v is the check that catches it. Delete the tag with git tag -d foodarm-protocol-v1, correct the path and tag again.
- Could not open a connection to your authentication agent, or Couldn't find key in agent: the agent is not running in this terminal or the key is not loaded. Run the eval and ssh-add line from step 8 again.
- No principal matched after a Good "git" signature line: the allowed signers file has no line with this key. Print it with cat "$HOME/.ssh/autolyse_allowed_signers". It must hold one line made by the echo command in step 8, with the contents of autolyse_signing.pub after the email address.
- git tag -s fails although the key is loaded: a global gpg.ssh.program may point at something other than ssh-keygen. Print it with git config --get gpg.ssh.program. If it prints another program, run git config --local gpg.ssh.program ssh-keygen.
- error: no signature found from git tag -v: the tag was created without a signature, usually after one of the errors above. Before the push, delete it with git tag -d foodarm-protocol-v1 and tag again.
- incorrect signature from git tag -v: the tag object does not match its signature. Before the push, delete it with git tag -d foodarm-protocol-v1 and tag again. After the push, leave it, make a new tag under another name on the same commit and record why.

## What the tag shows and what it does not

A signed tag shows that the holder of the private key signed it. The tag names one commit, and step 9 checked that the protocol in that commit has the hash written in the tag message. The signature does not prove the date. The date in the tag comes from the clock of the machine that made it. Two other records carry dates set by other parties: the time at which the host recorded the push of the tag and commit, and the date OSF records at submission. Report every date that exists. The tag also cannot show that no docking was run earlier. The check and the manifest show what the registering machine held when they ran, and the record is as complete as that listing.
