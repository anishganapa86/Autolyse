# D2: setting up the AutoDock4Zn arm on the WSL2 desktop

Status on 12 Dec 2026: the AutoDock4Zn arm has not been run. The GNINA arm is finished, and the registered rule (protocol Section 9.1) already keeps the custom scoring file because only 3 zinc-coordinating complexes could be redocked. That outcome is logged as amendment A1, so this arm adds a comparison and cannot change the engine decision. D2 is due 22 Dec 2026. If no AutoDock4Zn poses exist by then, the D2 report is the GNINA arm alone with AutoDock4Zn marked "not done".

You install the software and accept any licence yourself. Nothing here installs anything for you.

## What the arm needs

| Piece | Used for | Where it comes from |
|---|---|---|
| Meeko 0.8.0 and gemmi 0.7.5 | `mk_prepare_receptor.py`, `mk_prepare_ligand.py`, `mk_export.py` | pip, in a virtual environment. These are the versions behind the cloud tests of the Meeko steps. |
| ADFR suite | `pythonsh` and `autogrid4` | The Sanner lab download page. ccsb.scripps.edu/adfr/downloads/ redirects to sannerlab.github.io/software/adfr/download.html. The Linux 64-bit installer is `ADFRsuite_Linux-x86_64_1.0_install`. |
| Vina 1.2.x executable | `vina` with `--maps` and `--scoring ad4` | The releases page of ccsb-scripps/AutoDock-Vina. The pip package `vina` holds only the Python bindings, and Vina's installation page says it does not include the executable. |
| `AD4Zn.dat`, `zinc_pseudo.py`, `prepare_gpf4zn.py` | zinc atom parameters, tetrahedral zinc pseudo atoms, the grid parameter file | The AutoDock-Vina repository. The Vina zinc docs put the two scripts in `example/autodock_scripts` and `AD4Zn.dat` in `example/docking_with_zinc_metalloproteins/data`. |

## Steps

Steps 1 to 4 are done once. All commands run in WSL2.

### 1. Meeko and gemmi

```
python3 -m venv ~/ad4zn_env && ~/ad4zn_env/bin/pip install meeko==0.8.0 gemmi==0.7.5 && ~/ad4zn_env/bin/mk_prepare_receptor.py --help | head -3
```

If venv reports that ensurepip is not available, run `sudo apt install python3-venv` yourself and repeat the command.

### 2. ADFR suite

Download the Linux 64-bit installer from the Sanner lab page into Downloads. The page does not say whether the installer shows a licence, and a `LICENSE.md` ships with the suite. I have not read it. Read whatever the installer shows and accept it yourself, or stop here if you would rather not.

```
cp /mnt/c/Users/anish/Downloads/ADFRsuite_Linux-x86_64_1.0_install ~/ && chmod a+x ~/ADFRsuite_Linux-x86_64_1.0_install && ~/ADFRsuite_Linux-x86_64_1.0_install
```

The page gives `~/ADFRsuite-1.0` as the default location. If the installer asks for a folder and you pick another, use that folder in step 5. Check the install:

```
ls ~/ADFRsuite-1.0/bin | grep -c -e pythonsh -e autogrid4
```

It prints 2.

### 3. Vina executable

Download the Linux x86_64 file from the releases page into Downloads.

```
ls /mnt/c/Users/anish/Downloads/vina_* && mkdir -p ~/ad4zn_tools/bin && cp /mnt/c/Users/anish/Downloads/vina_*linux_x86_64 ~/ad4zn_tools/bin/vina && chmod +x ~/ad4zn_tools/bin/vina && ~/ad4zn_tools/bin/vina --version
```

The file name pattern comes from Vina's installation page (name, version, system, architecture). I have not seen the releases page. If the cp line fails, send me the output of the ls part. The version line should read 1.2.x.

### 4. The three helper files

```
git clone --depth 1 https://github.com/ccsb-scripps/AutoDock-Vina ~/ad4zn_tools/AutoDock-Vina && git -C ~/ad4zn_tools/AutoDock-Vina rev-parse HEAD && sha256sum ~/ad4zn_tools/AutoDock-Vina/example/autodock_scripts/zinc_pseudo.py ~/ad4zn_tools/AutoDock-Vina/example/autodock_scripts/prepare_gpf4zn.py ~/ad4zn_tools/AutoDock-Vina/example/docking_with_zinc_metalloproteins/data/AD4Zn.dat
```

Send me the output so the commit and the three hashes go into the D2 report. Read the two Python files before you run them. I could not: the repository page refused automated reading, and the cloud workspace blocks running downloaded scripts.

### 5. Set the environment and check it

Run this in every new terminal:

```
source ~/ad4zn_env/bin/activate && export PATH="$PATH:$HOME/ADFRsuite-1.0/bin:$HOME/ad4zn_tools/bin" && export AD4ZN_SCRIPTS="$HOME/ad4zn_tools/AutoDock-Vina/example/autodock_scripts" AD4ZN_DAT="$HOME/ad4zn_tools/AutoDock-Vina/example/docking_with_zinc_metalloproteins/data/AD4Zn.dat" && cd ~/Autolyse
```

Then:

```
bash scripts/d2_check_ad4zn.sh
```

The script checks the files, the tools on PATH and the input hashes. It then runs the whole chain once for 3HS4 in a temporary folder at exhaustiveness 1 and deletes the folder. That output is a smoke test and is not a result. The script prints the number of TZ or ZN lines after the zinc step. If that number is 0, `zinc_pseudo.py` found no zinc: stop and send me the output.

### 6. Run the arm

```
bash scripts/d2_run_ad4zn.sh
```

The script writes one `maps` directory and five seed directories (s0 to s4) under `results/foodarm_d2_ad4zn/2y2b`, `3hs4` and `hdac8`. It aborts if any of them exists, because each method and seed gets its own new directory. If a run stops partway, keep the folder, rename it with `mv results/foodarm_d2_ad4zn results/foodarm_d2_ad4zn_attempt1`, send me the error and run again. Exhaustiveness is 8 to match the GNINA arm. The Vina zinc example uses 32. Decide before the first real run; `EXH=32 bash scripts/d2_run_ad4zn.sh` changes it.

### 7. Pack and upload

```
cd ~/Autolyse && tar czf d2_poses_ad4zn.tgz -C results foodarm_d2_ad4zn && sha256sum d2_poses_ad4zn.tgz && tar tzf d2_poses_ad4zn.tgz | grep -c 'out.sdf$' && cp d2_poses_ad4zn.tgz /mnt/c/Users/anish/Downloads/
```

The count prints 15. Upload `d2_poses_ad4zn.tgz` here. The analysis then runs on both methods (the GNINA poses are already uploaded) and produces the paired table, the final figures and the final decision line.

## What I have not checked

- `zinc_pseudo.py`, `prepare_gpf4zn.py`, `autogrid4`, `vina` with `--maps` and `mk_export.py` on a Vina output have not run for this project, and I have not read the two Python scripts.
- The ADFR installer and its licence under WSL2, and the exact Vina release file name.
- Run time. The GNINA arm took 48 s in total. I have no figure for this arm.
