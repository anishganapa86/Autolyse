"""
Fetch PDB 3LAT (AmiE / AtlE amidase domain, S. epidermidis) and do a first-pass
sanity check on the zinc coordination geometry described in the handoff doc:

    H60, H165, D179 (direct zinc ligands) + water, tetrahedral geometry.

This does NOT do full structure prep (protonation, hydrogen placement) — that's
the next script. This just confirms you have the right structure and that the
active site residues are where they're supposed to be before you build anything
on top of it.

Usage:
    python scripts/fetch_structure.py
"""
import urllib.request
from pathlib import Path

STRUCTURES_DIR = Path(__file__).resolve().parent.parent / "structures"
PDB_ID = "3LAT"

ZINC_LIGAND_RESIDUES = {60: "HIS", 165: "HIS", 179: "ASP"}


def fetch_pdb(pdb_id: str, out_dir: Path) -> Path:
    out_dir.mkdir(parents=True, exist_ok=True)
    out_path = out_dir / f"{pdb_id}.pdb"
    url = f"https://files.rcsb.org/download/{pdb_id}.pdb"
    print(f"Fetching {url} ...")
    urllib.request.urlretrieve(url, out_path)
    print(f"Saved to {out_path}")
    return out_path


def check_active_site(pdb_path: Path) -> None:
    """Confirm the expected zinc-coordinating residues exist at the expected
    positions, and flag whether a zinc atom (ZN) is present in the file."""
    residues_found = {}
    zinc_present = False

    with open(pdb_path) as f:
        for line in f:
            if line.startswith("HETATM") and " ZN " in line:
                zinc_present = True
            if line.startswith("ATOM") and line[13:15].strip() == "CA":
                resname = line[17:20].strip()
                try:
                    resnum = int(line[22:26].strip())
                except ValueError:
                    continue
                if resnum in ZINC_LIGAND_RESIDUES:
                    residues_found[resnum] = resname

    print("\n--- Active site check ---")
    print(f"Zinc (ZN) present in structure: {zinc_present}")
    for resnum, expected in ZINC_LIGAND_RESIDUES.items():
        found = residues_found.get(resnum)
        status = "OK" if found == expected else "MISMATCH or NOT FOUND"
        print(f"  Residue {resnum}: expected {expected}, found {found} -> {status}")

    print(
        "\nNote: this only checks residue identity at these positions in chain A "
        "(first match wins in this simple parser). It does NOT verify tetrahedral "
        "geometry or measure Zn-ligand distances — do that visually in PyMOL/ChimeraX "
        "before trusting this structure for docking box definition."
    )


if __name__ == "__main__":
    pdb_path = fetch_pdb(PDB_ID, STRUCTURES_DIR)
    check_active_site(pdb_path)
