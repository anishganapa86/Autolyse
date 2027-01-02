# N plan registration record

How `docs/n_plan_protocol.md` version 1 is registered. Anish runs every command here himself. Nothing in the N arm is generated, docked or simulated before the tag in step 6 exists and verifies.

The file registered is `docs/n_plan_protocol.md`, version 1, with an empty amendment log. Its SHA-256 as delivered for sign-off is:

```
558566f6b64f8116094352ead77d3329dd901e4fe92acdd09947f248c6b9b33c
```

Section 12.2 of the protocol asks you to confirm each row or ask for a change before you sign. If you edit the file, that hash changes. Every command below computes the hash from the file on disk rather than repeating the value, and step 3 tells you when the file no longer matches the value above.

Signing key, from the design arm registration: ED25519, fingerprint `SHA256:G4BjkS7UTEhHgIXuv0DKdqfesYewGNwERbwMt4FoJFg`.

## The scope statement

This is the text the N plan is registered with. It is Section 2 of the protocol, and it is quoted in the tag message and in any report that mentions the N arm.

> The design arm protocol (`docs/design_arm_protocol.md`, D1) is unchanged. D5 is unchanged. P1, P2 and P3 are unchanged, and the N arm sits outside that family, so no N result can move, soften, rescue or overturn the D5 verdict. D1's amendment log is not edited: Section 14 of D1 leaves open only freeze records, amendment A1 and a step amendment for D6 or D7 once the first `foodarm_` output exists, and a new exploratory arm is none of the three, so the N plan is registered as its own document under its own signed tag. On 2026-12-27 Anish stopped the design arm at D5, so D6 to D12 were not run and may be resumed later; the N arm's molecular dynamics rules are written in the N protocol rather than inherited from a D7 that never ran. The only N output that exists at this tag is two install smoke tests, both listed in the generator log as not used.

If you want a pointer row in D1's amendment log as well, say so first. It would be a record that changes no rule, and Section 14 of D1 does not list that kind of entry, so it is not written without you asking for it.

## Step 1. Put the files in place

Downloads land in `/mnt/c/Users/anish/Downloads` on the desktop and the repository is `~/Autolyse`.

```
cd ~/Autolyse && mkdir -p results/n_plan_power && mv /mnt/c/Users/anish/Downloads/n_plan_protocol.md docs/ && mv /mnt/c/Users/anish/Downloads/n_plan_registration.md docs/ && mv /mnt/c/Users/anish/Downloads/n_scaffolds.csv library/ && mv /mnt/c/Users/anish/Downloads/n_plan_power.py scripts/ && mv /mnt/c/Users/anish/Downloads/n_scaffolds_stereo.py scripts/ && mv /mnt/c/Users/anish/Downloads/n_join_filter.py scripts/ && mv /mnt/c/Users/anish/Downloads/n_power_designs.csv /mnt/c/Users/anish/Downloads/n_power_heads.csv /mnt/c/Users/anish/Downloads/n_power_rules.csv /mnt/c/Users/anish/Downloads/n_power_persistence.csv /mnt/c/Users/anish/Downloads/n_power_persistence_variants.csv results/n_plan_power/ && ls -l docs/n_plan_protocol.md docs/n_plan_registration.md library/n_scaffolds.csv scripts/n_plan_power.py scripts/n_scaffolds_stereo.py scripts/n_join_filter.py results/n_plan_power/
```

Check that the installed protocol is the one with the registered bar and the 1 ns persistence rule:

```
cd ~/Autolyse && grep -c 'at least 2 distinct heads' docs/n_plan_protocol.md && grep -c '3 of 3 replicas' docs/n_plan_protocol.md && grep -c 'e26cca3eb5468495bad7e1764350ffa252039b66720755acabccf8248894a169' docs/n_plan_protocol.md
```

Each count must be 1 or more. The third is the scaffold file hash recorded in Section 4.7.

## Step 2. Pre-flight: no N output exists

The protocol must be registered before any N output. The two install smoke tests live outside the repository under `~/autolyse_n/smoke/` and are kept.

```
cd ~/Autolyse && git status --short && git log --oneline -5 && ls -d results/n_* 2>/dev/null; ls -d ~/autolyse_n/smoke/smoke_repo_example ~/autolyse_n/smoke/smoke_autolyse_scaffolds
```

`ls -d results/n_*` must print nothing except `results/n_plan_power`, which holds the power tables and is not N arm docking, dynamics or generator output. The two smoke folders must both be there, because the generator log records them as kept and not used. If any other `results/n_*` path exists, stop: something ran before the tag, and that has to be resolved and recorded before you sign.

## Step 3. Check the scaffold file and the protocol hash

```
cd ~/Autolyse && hash256() { sha256sum "$@"; } && hash256 library/n_scaffolds.csv scripts/n_scaffolds_stereo.py scripts/n_plan_power.py scripts/n_join_filter.py docs/n_plan_protocol.md
```

Expected, as delivered:

| File | SHA-256 |
|---|---|
| `library/n_scaffolds.csv` | `e26cca3eb5468495bad7e1764350ffa252039b66720755acabccf8248894a169` |
| `scripts/n_scaffolds_stereo.py` | `184186fa2566136a1b6990871b1e390b1ef70829e461648f7bc0c83f69db709e` |
| `scripts/n_plan_power.py` | `9c83f45a5d7af5d770b5138f6edb9ded0a387af9484cd71941630d8d87983363` |
| `scripts/n_join_filter.py` | `af967807a51c597c98e449897dc3fbf1600e138464b506e00474275c3134bbbc` |
| `docs/n_plan_protocol.md` | `558566f6b64f8116094352ead77d3329dd901e4fe92acdd09947f248c6b9b33c` |

The scaffold file hash must match, because Section 4.7 of the protocol records it and the protocol cannot be registered against a different file. If `docs/n_plan_protocol.md` differs because you edited Section 12.2, that is expected: replace the value at the top of this record and in the table above with the hash the command prints, in the same commit, and carry on. The commands below take the hash from the file, so they stay correct either way.

You can rebuild the scaffold file and confirm it independently:

```
cd ~/Autolyse && conda run -n autolyse_md python scripts/n_scaffolds_stereo.py library/n_scaffolds_source.csv /tmp/n_scaffolds_check.csv && hash256 /tmp/n_scaffolds_check.csv
```

This needs the non-stereo source list (SHA-256 `18aca1ffde7f673c25437c12eccc344e76f800d0e19973eb4a879ee59825b4f5`) in the repository as `library/n_scaffolds_source.csv`. If you would rather not keep the source list, skip this check: the script prints the same verification table when it runs, and the 18 rows are reproduced in Section 4.7 of the protocol.

## Step 4. Run the join-filter self-test, and reproduce the power check

The join-type filter of Section 6.3 is the one registered filter with its own executable test. Its 15 cases must agree before any generation runs:

```
cd ~/Autolyse && conda run -n autolyse_md python scripts/n_join_filter.py --scaffolds library/n_scaffolds.csv --selftest; echo "exit $?"
```

It must print `self-test cases: 15  wrong: 0` and exit 0. If any case disagrees, stop and do not tag: the filter in the protocol and the filter in the script have come apart.

The power check is optional to reproduce.

```
cd ~/Autolyse && conda run -n autolyse_md python scripts/n_plan_power.py | tail -40
```

It takes about 10 seconds and writes the five CSVs into the working directory, so run it somewhere other than `results/n_plan_power` if you want to compare rather than overwrite. Seed 20261228, 200,000 repetitions for the pass counts and 20,000 for the persistence chains. It imports numpy, pandas and scipy and does not need RDKit. Whether `autolyse_md` already has all three was not checked here, so if an import fails, add the missing one to that environment or run the script in any environment that has them.

## Step 5. Commit

```
cd ~/Autolyse && hash256() { sha256sum "$@"; } && git add docs/n_plan_protocol.md docs/n_plan_registration.md library/n_scaffolds.csv scripts/n_plan_power.py scripts/n_scaffolds_stereo.py scripts/n_join_filter.py results/n_plan_power/ && git status --short && git commit -m "Register the N plan exploratory arm protocol v1 before any N output exists" -m "docs/n_plan_protocol.md version 1, SHA-256 $(hash256 docs/n_plan_protocol.md | cut -d' ' -f1)." -m "The amendment log is empty. library/n_scaffolds.csv SHA-256 $(hash256 library/n_scaffolds.csv | cut -d' ' -f1)." -m "D1, D5 and P1 to P3 are unchanged and D1's amendment log is not edited. The N arm sits outside the P1 to P3 family. Selectivity is not assessed. No compound has been tested against AmiE."
```

## Step 6. Signed tag

The tag name is new and says what it records. It does not reuse or extend the `foodarm-protocol-v1` family, because this is a separate arm and a separate document.

```
cd ~/Autolyse && hash256() { sha256sum "$@"; } && git tag -s n-plan-protocol-v1 -m "N plan exploratory arm protocol v1, registered $(date -u +%Y-%m-%dT%H:%M:%SZ)" -m "docs/n_plan_protocol.md SHA-256 $(hash256 docs/n_plan_protocol.md | cut -d' ' -f1)" -m "library/n_scaffolds.csv SHA-256 $(hash256 library/n_scaffolds.csv | cut -d' ' -f1)" -m "D1, D5 and P1 to P3 are unchanged. D1's amendment log is not edited. The N arm is outside the P1 to P3 family and no N result can change the D5 verdict. D6 to D12 were not run. No N generator, docking or molecular dynamics output exists at this tag, apart from two install smoke tests listed in the generator log as not used. Selectivity is not assessed."
```

## Step 7. Verify the tag before you push

```
cd ~/Autolyse && git tag -v n-plan-protocol-v1; echo "exit $?"
```

A good result prints a line starting with `Good "git" signature for` your email address `with ED25519 key SHA256:`, followed by the key fingerprint, and exits 0. If it prints `error: no signature found`, the tag exists without a signature: git can report an error from the signing program and still create the tag, so this check is part of the step. Do not push. Delete the local tag with `git tag -d n-plan-protocol-v1`, fix the cause using the troubleshooting list in `docs/design_arm_registration.md`, and run step 6 again.

Then confirm that the tagged file is the file on disk and that the tag message carries its hash:

```
cd ~/Autolyse && hash256() { sha256sum "$@"; } && git show n-plan-protocol-v1:docs/n_plan_protocol.md | sha256sum && hash256 docs/n_plan_protocol.md && git tag -l -n20 n-plan-protocol-v1 | grep -o '[0-9a-f]\{64\}'
```

The first two hashes must be the same, and the protocol's hash must appear among the hashes printed from the tag message. Only then push:

```
cd ~/Autolyse && git push origin HEAD && git push origin n-plan-protocol-v1
```

## What this registration records

| Item | Value |
|---|---|
| Protocol | `docs/n_plan_protocol.md`, version 1, empty amendment log |
| Scaffolds | `library/n_scaffolds.csv`, 18 scaffolds, 6 heads, SHA-256 `e26cca3e…` |
| Generator | REINVENT 4.9.34, commit `98816bf051eb76689692769ff432c7a07dc2aed7`, LibInvent, Apache 2.0 |
| Prior | `libinvent.prior`, Zenodo 20701824, MD5 `fea30c29…`, SHA-256 `03e6cbe8…`, ChEMBL 27 per its metadata |
| Sampling | `num_smiles` 500 per scaffold, seed 20261228, one run, no reinforcement learning |
| Decision bar | at least 3 of 10 designs pass, from at least 2 distinct heads |
| Join-type filter | `scripts/n_join_filter.py`, SHA-256 `af967807a51c597c98e449897dc3fbf1600e138464b506e00474275c3134bbbc`, 15-case self-test |
| Control pool | own sampling run, seed 20261229, at least 19 controls per band |
| Replicas | 3 per molecule, seeds 101, 102, 103, 1 ns each |
| Repository | https://github.com/anishganapa86/autolyse |
| Signed git tag | `n-plan-protocol-v1` |
| Design arm tags, unchanged | `foodarm-protocol-v1`, `foodarm-protocol-v1-a1`, `foodarm-protocol-v1-a2`, `foodarm-protocol-v1-f1-f3` |
| OSF identifier | none filed |

The registration date used in reports is the date in the tag message.

## What this registration does not do

- It does not change `docs/design_arm_protocol.md`, its amendment log, D5 or P1 to P3.
- It does not record the reference negatives, the non-binder scaffolds, the N2 toolchain decision or any numeric threshold that depends on control data. Those are freeze records NF2 to NF6 in Section 12.3 of the protocol, each with its own dated entry and tag, and NF4 is the N3 threshold freeze.
- It does not authorise any generation, docking or molecular dynamics. N2 runs the throughput and MM/PBSA tests, N3 runs the controls, and only N4 generates designs.

## Later entries

Section 13 of the protocol sets the rules. The registered file is the one in the tag `n-plan-protocol-v1`. A later entry gets its own commit and its own signed tag, named for what it records, for example `n-plan-protocol-v1-nf4`. The tag message carries the SHA-256 of the file after the entry, because a file cannot hold its own hash. The row in the Section 13 table holds the hash before the entry.
