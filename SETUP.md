# Autolyse — Computational Pipeline Setup

Two machines, two jobs. Don't try to make one machine do everything.

| Machine | Role |
|---|---|
| MacBook Air (M5, arm64) | Structure prep, GRAS library curation, filtering, result analysis, writing |
| Desktop (RTX 5060 Ti, via WSL2) | GNINA docking runs, GROMACS MD (Step 6 in the handoff doc) |

GNINA has no native macOS build and depends on CUDA for GPU scoring. Trying to build it
on Apple Silicon means fighting the toolchain for no payoff — there's no NVIDIA GPU to
use anyway. The desktop's RTX 5060 Ti under WSL2 is a fully supported GNINA target
(the GNINA README explicitly lists WSL2 as a supported environment for the prebuilt
binary), so heavy compute goes there.

---

## 1. MacBook Air setup

Install Miniforge (conda-forge-first, native arm64 — avoids the Anaconda/Rosetta trap):

```bash
brew install miniforge
conda init zsh
# restart terminal
```

Create the environment from `environment-mac.yml`:

```bash
cd autolyse
conda env create -f environment-mac.yml
conda activate autolyse
```

Sanity check:

```bash
python -c "from rdkit import Chem; print('RDKit OK')"
obabel -V
```

This machine handles:
- Downloading and preparing the 3LAT structure (protonation, hydrogens, verifying the
  zinc coordination geometry — Step 1 in the handoff doc)
- Building and filtering the GRAS/purchasable compound library (Step 3)
- Post-docking analysis: ranking, MM/PBSA-style scoring inspection, RMSD/RMSF plots
  once MD trajectories come back from the desktop (Step 6-7)
- Everything in `scripts/` and `results/` in this repo

## 2. Desktop setup (WSL2 + RTX 5060 Ti)

Inside WSL2 Ubuntu (install WSL2 first via `wsl --install` in PowerShell if not already
set up, then install the NVIDIA CUDA driver for WSL from NVIDIA's site — do this on the
Windows side, not inside WSL):

```bash
sudo apt-get update
sudo apt-get install build-essential git cmake wget libboost-all-dev libeigen3-dev \
  libgoogle-glog-dev libprotobuf-dev protobuf-compiler libhdf5-dev libatlas-base-dev \
  python3-dev librdkit-dev python3-numpy python3-pip python3-pytest libjsoncpp-dev
```

Confirm the GPU is visible inside WSL2:

```bash
nvidia-smi
```

If that fails, the CUDA-on-WSL driver setup on the Windows side didn't take — fix that
before touching GNINA.

Then either grab the prebuilt GNINA binary (recommended — building from source is only
worth it if you need something the binary doesn't give you) or build from source per
the GNINA README. GROMACS installs separately when you get to Step 6 (MD) — GPU-enabled
build via the same WSL2 environment, once docking is producing candidates worth
simulating.

This machine handles:
- All GNINA docking runs (Steps 2, 4, 8, 9 in the handoff doc — including the
  benchmark/positive-control step, which should run here first, before any novel
  candidate ranking is trusted)
- GROMACS MD on top candidates (Step 6)

## 3. Keeping the two machines in sync

- **Git repo** (this one) holds code, configs, small reference files (the 3LAT PDB,
  library CSVs, docking configs, analysis scripts). Push/pull between machines as usual.
- **Do NOT commit**: raw docking output (thousands of poses), MD trajectories, anything
  large or regenerable. `.gitignore` below covers this — regenerate them by rerunning
  the scripts, don't version them.
- Move large files (trajectory files, full docking result sets) between machines
  manually (AirDrop/USB/shared drive) only when you actually need to look at something
  specific on the Mac — don't try to sync everything.

## 4. Repo layout

```
autolyse/
├── structures/     3LAT.pdb and prepared receptor files
├── library/        GRAS/purchasable compound library, filtered subsets
├── scripts/        prep, filtering, docking-config generation, analysis
├── configs/        GNINA docking box/parameter configs
├── results/        docking output summaries, plots (small files only)
└── docs/           methods notes, citations, anything for the write-up
```

## Next steps once this is running

1. Retrieve and prepare 3LAT (Mac) — verify H60/H165/D179 + water tetrahedral geometry
   matches the deposited structure before anything else.
2. Build the GRAS-filtered library (Mac).
3. Run the Step 9 benchmark (known non-binders + positive control) on the desktop
   BEFORE docking any novel candidates — this is the step most entries skip, and it's
   what turns your ranking into a validated method instead of an unchecked guess.
