# multi-seed-vina-docking
Reproducible multi-seed AutoDock Vina molecular docking pipeline using RDKit and Meeko

# Audited Multi-Seed AutoDock Vina Pipeline (`RDKit` + `Meeko`)

A reproducible, chemically audited Python workflow for **AutoDock Vina (v1.2.7)** designed to eliminate manual GUI preparation and single-seed stochastic artifacts. The pipeline enforces physiological protonation and stereochemical checks, disulfide-aware receptor parameterization, holo crystal redocking validation, and **in-place symmetry-corrected heavy-atom RMSD** pose-convergence auditing.

Using **holo Bovine Serum Albumin co-crystallized with *(S)*-naproxen (PDB: `4OR0`, 2.58 Å)** and physiological **pH 7.4 anionic stereoisomers**, this benchmark demonstrates why pairing multi-seed sampling with 3D pose-convergence checks is essential for trustworthy molecular docking.

---

## Methodological Controls

1. **`scripts/01_prepare_ligands.py` — Chemical & Stereochemical Audit:** Validates explicit CIP chirality (`R`/`S`, failing on unassigned stereocenters) and physiological pH 7.4 formal charge (`q = -1`) for *(S)*-naproxen, *(S)*-ibuprofen, *(S)*-warfarin, and *(R)*-warfarin before `ETKDGv3` 3D conformer embedding, `MMFF94s` energy minimization, and Meeko `.pdbqt` conversion. Logs an audit table to `results/ligand_prep_audit.csv`.
2. **`scripts/02_prepare_receptor.py` — Disulfide-Aware Holo Receptor Prep:** Downloads `4OR0`, isolates clean Chain A, geometrically detects all **17 structural disulfide bridges (34 `CYX` residues)** plus the single free cysteine (`Cys34`), extracts co-crystallized *(S)*-naproxen (`NPS A:601`) as the ground-truth Sudlow Site II reference, and runs `mk_prepare_receptor.py` in **strict mode (0 dropped residues)** with full diagnostic logging (`results/receptor_prep_audit.log`).
3. **`scripts/03_run_multiseed.py` — Multi-Seed Cross-Docking & In-Place RMSD Audit:** Cross-docks all 4 stereoisomers across Sudlow Site I (Subdomain IIA: `Tyr149, Arg194, Arg198, Trp213, Arg217, His241, Arg256, Ala290`) and Sudlow Site II (centered on crystal `NPS A:601`) across 5 independent random seeds (`42, 101, 202, 303, 404`; exhaustiveness = 16; 40 runs total). Reconstructs Mode 1 poses via Meeko (`PDBQTMolecule` / `RDKitMolCreate`) and computes **in-place** (no superposition) symmetry-corrected heavy-atom RMSD (`rdMolAlign.CalcRMS`) for both **holo crystal redocking** and **pairwise cross-seed pose convergence**.
4. **`scripts/04_plot_benchmark.py` — Publication-Ready 2-Panel Visualization:** Generates a Times New Roman 300 DPI PNG (`figures/validation_benchmark.png`) and an editable vector PDF (`figures/validation_benchmark.pdf`, TrueType `fonttype=42`) displaying multi-seed binding affinities, non-converged seed callouts, cross-seed pose RMSD, and holo redocking validation against the 2.0 Å threshold.

---

## Repository Structure

```text
multi-seed-vina-docking/
├── README.md
├── requirements.txt
├── configs/
│   ├── bsa_4or0_site1.txt          # Subdomain IIA grid box (full canonical pocket)
│   └── bsa_4or0_site2.txt          # Subdomain IIIA grid box (centered on crystal NPS)
├── demo_data/
│   ├── ligands.csv                 # Verified isomeric pH 7.4 SMILES
│   ├── 4OR0_chainA.pdb             # Cleaned Chain A receptor
│   └── 4OR0_site2_naproxen_ref.pdb # Ground-truth co-crystallized (S)-naproxen
├── scripts/
│   ├── 01_prepare_ligands.py
│   ├── 02_prepare_receptor.py
│   ├── 03_run_multiseed.py
│   └── 04_plot_benchmark.py
├── results/
│   ├── ligand_prep_audit.csv
│   ├── receptor_prep_audit.log
│   ├── multiseed_raw_runs.csv
│   └── demo_summary.csv
└── figures/
    ├── validation_benchmark.png    # 300 DPI publication figure
    └── validation_benchmark.pdf    # Editable vector PDF



Quick Start1.
Install DependenciesBashpip install -r requirements.txt
Ensure AutoDock Vina v1.2.x is installed locally (either on your system PATH, via the VINA_EXE environment variable, or passed explicitly with --vina).

2. Run the Full Audited Pipeline
python scripts/01_prepare_ligands.py
python scripts/02_prepare_receptor.py
python scripts/03_run_multiseed.py --vina "path/to/vina_1.2.7_win.exe"
python scripts/04_plot_benchmark.py

Audited Benchmark Results (4OR0 Chain A, pH 7.4 Anions, Exhaustiveness = 16, n = 5 Seeds)Ligand (pH 7.4, q = −1)Binding SiteSeeds (n)Mean Affinity (kcal/mol)SD (kcal/mol)Mean Pairwise RMSD (Å)Max Pairwise RMSD (Å)Pose ConvergedHolo Crystal RMSD (Å)(S)-Naproxen (Holo Control)Sudlow Site I (IIA)5−9.0800.0180.0770.115YES—(S)-Naproxen (Holo Control)Sudlow Site II (IIIA)5−9.0620.0170.0600.111YES2.169(S)-Ibuprofen (Site II Ref)Sudlow Site I (IIA)5−7.9400.0200.0640.110YES—(S)-Ibuprofen (Site II Ref)Sudlow Site II (IIIA)5−8.1060.0090.0660.086YES—(S)-Warfarin (Site I Ref)Sudlow Site I (IIA)5 (4 conv.)−10.171 (−10.563)0.876 (0.018)5.82914.549NO (>2 Å)—(S)-Warfarin (Site I Ref)Sudlow Site II (IIIA)5−8.1880.0480.0780.114YES—(R)-Warfarin (Enantiomer)Sudlow Site I (IIA)5−9.5060.0110.0500.073YES—(R)-Warfarin (Enantiomer)Sudlow Site II (IIIA)5−8.2400.0150.0530.097YES—Key Scientific TakeawaysStochastic Search Traps Flagged Automatically: For (S)-warfarin in Sudlow Site I, 4 of 5 seeds converged tightly (−10.563 ± 0.018 kcal/mol), whereas seed 202 became trapped in a false local minimum (−8.604 kcal/mol) displaced by 14.55 Å. Automated pairwise heavy-atom RMSD checking exposes non-converged ensembles that single-seed docking would miss.Canonical Site & Stereochemical Selectivity: Enforcing physiological pH 7.4 ionization (q = −1) and explicit CIP chirality recovers known albumin pharmacology: (S)-warfarin favors Sudlow Site I over Site II by 2.38 kcal/mol (converged cluster) and exhibits 1.06 kcal/mol enantiomeric preference over (R)-warfarin, while (S)-ibuprofen favors its canonical Sudlow Site II (−8.11 vs. −7.94 kcal/mol).Transparent Holo Redocking Assessment: (S)-Naproxen redocked into 4OR0 Sudlow Site II with tight cross-seed reproducibility (0.060 Å pairwise RMSD) at a mean heavy-atom RMSD of 2.17 Å relative to the crystal pose—just above the strict 2.0 Å cutoff, illustrating known rigid-receptor and implicit-solvent limitations of AutoDock Vina (absence of ordered water bridges and minor side-chain relaxation in Subdomain IIIA).

Author & License
Saber Ghaderpour — Ph.D. Candidate in Neuroscience, Tehran University of Medical SciencesORCID: 0000-0001-5661-1650 | License: MIT
---

## 3. Suggested Commit Message (GitHub Desktop)

```text
Publish audited v2 pipeline, Times New Roman validation figures, and full README
