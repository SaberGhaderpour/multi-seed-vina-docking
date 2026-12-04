"""
Stage 1: Automated 3D Ligand Preparation (SMILES -> PDBQT)
Uses RDKit (ETKDGv3 + MMFF94 minimization) and Meeko's current API.
"""

from pathlib import Path
import pandas as pd
from rdkit import Chem
from rdkit.Chem import AllChem
from meeko import MoleculePreparation, PDBQTWriterLegacy


def smiles_to_pdbqt(name: str, smiles: str, output_dir: Path, seed: int = 42) -> Path:
    """Convert a 1D SMILES string into a 3D energy-minimized PDBQT file."""
    # 1. Parse SMILES into a 2D molecular graph
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"Invalid SMILES string for {name}: {smiles}")

    # 2. Add explicit hydrogen atoms (essential for accurate 3D geometry & H-bonding)
    mol = Chem.AddHs(mol)

    # 3. Generate a realistic 3D conformer using a fixed random seed for reproducibility
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    status = AllChem.EmbedMolecule(mol, params)
    if status != 0:
        raise RuntimeError(f"3D embedding failed for {name}")

    # 4. Energy-minimize the 3D geometry with the MMFF94 force field
    if AllChem.MMFFHasAllMoleculeParams(mol):
        AllChem.MMFFOptimizeMolecule(mol, maxIters=500)
    else:
        AllChem.UFFOptimizeMolecule(mol, maxIters=500)

    # 5. Parameterize the ligand and write PDBQT via Meeko
    preparator = MoleculePreparation()
    mol_setups = preparator.prepare(mol)

    pdbqt_path = output_dir / f"{name}.pdbqt"
    for setup in mol_setups:
        pdbqt_string, is_ok, error_msg = PDBQTWriterLegacy.write_string(setup)
        if not is_ok:
            raise RuntimeError(f"Meeko failed for {name}: {error_msg}")
        pdbqt_path.write_text(pdbqt_string, encoding="utf-8")
        break  # Write primary setup

    return pdbqt_path


def main() -> None:
    repo_root = Path(__file__).resolve().parent.parent
    input_csv = repo_root / "demo_data" / "ligands.csv"
    output_dir = repo_root / "results" / "prepared_ligands"
    output_dir.mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(input_csv)
    print(f"Loaded {len(df)} ligands from {input_csv.name}\n")

    for _, row in df.iterrows():
        out_file = smiles_to_pdbqt(
            name=row["name"],
            smiles=row["smiles"],
            output_dir=output_dir,
            seed=42,
        )
        print(f"[OK] {row['name']} ({row['site_marker']}) -> {out_file.relative_to(repo_root)}")


if __name__ == "__main__":
    main()