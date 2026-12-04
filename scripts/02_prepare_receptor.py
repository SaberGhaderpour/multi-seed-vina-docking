"""
Stage 2: Automated Receptor Preparation & Binding-Pocket Grid Generation
Downloads BSA (PDB: 4F5S), cleans Chain A, converts to PDBQT using Meeko's
built-in template padding (adds missing hydrogens cleanly per residue),
and generates Vina grid-box configs for Sudlow Sites I & II.
"""

from pathlib import Path
import shutil
import subprocess
import sys
import urllib.request
import numpy as np


PDB_ID = "4F5S"
PDB_URL = f"https://files.rcsb.org/download/{PDB_ID}.pdb"

# Canonical binding-pocket residues in BSA (4F5S, Chain A)
BINDING_SITES = {
    "site1": {
        "label": "Sudlow Site I (Subdomain IIA — Warfarin marker)",
        "residues": {213, 217, 237},            # Trp213, Arg217, Leu237
        "box_size": (22.0, 22.0, 22.0),
    },
    "site2": {
        "label": "Sudlow Site II (Subdomain IIIA — Ibuprofen marker)",
        "residues": {390, 409, 410, 413, 488},  # Asn390, Arg409, Tyr410, Lys413, Ser488
        "box_size": (22.0, 22.0, 22.0),
    },
}


def download_pdb(dest: Path) -> Path:
    """Download raw PDB structure from RCSB if not already cached."""
    if not dest.exists():
        print(f"Downloading {PDB_ID} from RCSB PDB...")
        urllib.request.urlretrieve(PDB_URL, dest)
    else:
        print(f"Using cached {dest.name}")
    return dest


def clean_chain_a(raw_pdb: Path, clean_pdb: Path) -> Path:
    """Keep only protein ATOM records from Chain A (altLoc ' ' or 'A')."""
    kept_lines = []
    with raw_pdb.open("r", encoding="utf-8") as fh:
        for line in fh:
            if not line.startswith("ATOM  "):
                continue
            chain_id = line[21]
            alt_loc = line[16]
            if chain_id == "A" and alt_loc in (" ", "A"):
                kept_lines.append(line[:16] + " " + line[17:])
    kept_lines.append("END\n")
    clean_pdb.write_text("".join(kept_lines), encoding="utf-8")
    print(f"[OK] Cleaned Chain A -> {clean_pdb.name} ({len(kept_lines) - 1} atoms)")
    return clean_pdb


def convert_to_pdbqt(clean_pdb: Path, out_prefix: Path) -> Path:
    """Invoke Meeko's mk_prepare_receptor.py CLI to protonate and write PDBQT."""
    mk_exe = shutil.which("mk_prepare_receptor.py") or shutil.which("mk_prepare_receptor")
    if mk_exe is None:
        scripts_dir = Path(sys.executable).parent / "Scripts"
        for candidate in ("mk_prepare_receptor.py", "mk_prepare_receptor.exe"):
            path = scripts_dir / candidate
            if path.exists():
                mk_exe = str(path)
                break

    if mk_exe is None:
        raise FileNotFoundError(
            "Could not find mk_prepare_receptor.py. Verify Meeko is installed."
        )

    cmd = (
        [sys.executable, mk_exe]
        if mk_exe.endswith(".py")
        else [mk_exe]
    ) + [
        "--read_pdb",
        str(clean_pdb),
        "-o",
        str(out_prefix),
        "-p",
        "--default_altloc",
        "A",
        "--allow_bad_res",
    ]

    result = subprocess.run(cmd, capture_output=True, text=True)
    if result.returncode != 0:
        raise RuntimeError(
            f"mk_prepare_receptor failed:\nSTDOUT:\n{result.stdout}\nSTDERR:\n{result.stderr}"
        )

    pdbqt_path = Path(f"{out_prefix}.pdbqt")
    print(f"[OK] Receptor PDBQT -> {pdbqt_path.name}")
    return pdbqt_path


def write_grid_configs(clean_pdb: Path, configs_dir: Path) -> None:
    """Compute geometric center of binding-site residues and save Vina configs."""
    coords_by_res: dict[int, list[list[float]]] = {}
    with clean_pdb.open("r", encoding="utf-8") as fh:
        for line in fh:
            if not line.startswith("ATOM  "):
                continue
            res_seq = int(line[22:26].strip())
            x = float(line[30:38])
            y = float(line[38:46])
            z = float(line[46:54])
            coords_by_res.setdefault(res_seq, []).append([x, y, z])

    for site_key, meta in BINDING_SITES.items():
        pts = []
        for res_id in meta["residues"]:
            pts.extend(coords_by_res.get(res_id, []))
        if not pts:
            raise ValueError(f"No atoms found for {site_key} residues {meta['residues']}")

        cx, cy, cz = np.mean(pts, axis=0)
        sx, sy, sz = meta["box_size"]

        cfg_path = configs_dir / f"bsa_4f5s_{site_key}.txt"
        cfg_text = (
            f"# {meta['label']}\n"
            f"# Centered on Chain A residues: {sorted(meta['residues'])}\n"
            f"center_x = {cx:.3f}\n"
            f"center_y = {cy:.3f}\n"
            f"center_z = {cz:.3f}\n"
            f"size_x = {sx:.1f}\n"
            f"size_y = {sy:.1f}\n"
            f"size_z = {sz:.1f}\n"
            f"exhaustiveness = 16\n"
            f"num_modes = 9\n"
        )
        cfg_path.write_text(cfg_text, encoding="utf-8")
        print(
            f"[OK] {cfg_path.name} -> center=({cx:.2f}, {cy:.2f}, {cz:.2f}), "
            f"size=({sx:.0f}, {sy:.0f}, {sz:.0f})"
        )


def main() -> None:
    repo_root = Path(__file__).resolve().parent.parent
    demo_dir = repo_root / "demo_data"
    configs_dir = repo_root / "configs"
    out_dir = repo_root / "results" / "prepared_receptors"
    out_dir.mkdir(parents=True, exist_ok=True)
    configs_dir.mkdir(parents=True, exist_ok=True)

    # Remove old UNL-containing intermediate file if present from previous run
    stale_h = out_dir / f"{PDB_ID}_chainA_H.pdb"
    if stale_h.exists():
        stale_h.unlink()

    raw_pdb = download_pdb(demo_dir / f"{PDB_ID}_raw.pdb")
    clean_pdb = clean_chain_a(raw_pdb, demo_dir / f"{PDB_ID}_chainA.pdb")
    convert_to_pdbqt(clean_pdb, out_dir / f"{PDB_ID}_chainA")
    write_grid_configs(clean_pdb, configs_dir)


if __name__ == "__main__":
    main()