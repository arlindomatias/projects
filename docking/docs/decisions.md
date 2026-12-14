# Decision log

One line per protocol choice that could reasonably have gone the other way.

| Date | Decision | Rationale |
|---|---|---|
| 2026-11-13 | Primary receptor is 6QEX (ABCB1 + taxol) | Only deposited structure with a taxane bound; lets the protocol be validated by redocking the actual chemotype under study |
| 2026-11-13 | Only inward-facing structures are docked; 6C0V (outward-facing) is used for discussion | The outward-facing cavity is collapsed and is not a meaningful docking site |
| 2026-11-13 | Cholesterol (CLR) excluded from the receptor by default | Keeps the cavity definition simple; a `keep_cholesterol: true` run is the planned sensitivity check |
| 2026-11-13 | Three docking regimes (taxane site, modulator site, whole cavity) | P-gp is polyspecific with a ~6000 A^3 cavity; a single small box would prejudge where the taxanes bind |
| 2026-11-13 | Ranking reported as raw score + ligand efficiency + contact fingerprint | Vina scores scale with ligand size; the set spans 230-920 Da, so raw dG is not comparable across chemotypes |
| 2026-11-13 | Environment pinned to Python 3.10, not 3.11 | 3.10 is what vina + pymol-open-source + snakemake actually co-resolve to on conda-forge/bioconda; `envs/docking.lock.yml` records the exact working set |
| 2026-11-13 | Receptor identity verified from the file, not the config | `00_fetch_receptors.py` compares the mmCIF resolution and chemical components against `config.yaml` and fails the step on a mismatch, so a wrong PDB ID or ligand code cannot propagate |
| 2026-11-13 | Keep chain A, delete chains B and C, in every receptor | Resolved from the deposited entity descriptions (not assumed): ABCB1 is entity 1 / chain A and the Fab light and heavy chains are B and C in all six nanodisc structures |
| 2026-11-13 | 3D conformers generated locally for the 5 large ligands | PubChem has no 3D record for paclitaxel, docetaxel, cabazitaxel, vincristine or digoxin (too large/flexible), so step 10 must build them with RDKit ETKDG from the stored isomeric SMILES and verify stereochemistry against crystallographic TA1 |
| 2026-11-13 | Undefined stereocentres triaged by nature, not counted | Of three ligands with an unassigned centre, vincristine's is a freely inverting ring nitrogen (ignore), zosuquidar's is a real ring carbon (resolve against deposited ZQU) and verapamil's is the clinical racemate (explicit choice required) — see docs/ligand_prep.md |
| 2026-12-11 | Superpose all dockable receptors onto 6QEX TMD C-alpha atoms (`40-370`, `700-1010`) | 6QEX and the 7A6x cryo-EM depositions sit in different coordinate frames; aligning onto 6QEX puts all receptors, reference ligands, and site boxes in a single frame (TMD RMSD 1.00-1.20 A) |
| 2026-12-11 | Center `modulator_site` box on combined centroid of 7A6F `ZQU` 1301 + 1302 | 7A6F binds two ZQU molecules ~4.5 A apart in the modulator pocket; the combined centroid `[173.883, 167.005, 163.473]` keeps both copies inside the 26x26x26 A box |
| 2026-12-11 | Dock both `(R)` and `(S)` enantiomers for verapamil | Verapamil is used clinically as a racemate; preparing both `verapamil_R` and `verapamil_S` avoids arbitrary enantiomer bias |
| 2026-12-11 | Repair only missing sidechain/terminal heavy atoms with PDBFixer; keep cryo-EM loops unmodeled | `fixer.missingResidues = {}` avoids fabricating the 63-aa linker (`630-694`) and 18-aa ECL1 (`85-104`) gaps without experimental density |
| 2026-12-13 | Use `pymol-open-source=3.0.0`; do not install the `schrodinger`/`pymol` bundle | The bundle installed a second PyMOL into the same prefix, clobbered `bin/pymol` with the 2.5.0 entrypoint and broke the Qt GUI (`QtWidgets` missing under PyQt5); 3.0.0 is what a clean conda-forge/bioconda solve gives and its GUI imports correctly |
| 2026-12-13 | Replace RDKit-based RMSD with direct coordinate parsing + Kabsch algorithm (numpy) | RDKit `MolFromPDBFile` raises a C++ exception on Vina PDBQT output (non-standard atom types like `CG0` beyond col 80). Direct parsing avoids the dependency on a conformer-loading path not designed for PDBQT. Element determination uses the atom-name column [12:16] as a fallback when the PDB element column [76:78] carries an AutoDock type (`A`, `OA`, `G0`) instead of a chemical symbol. |
| 2026-12-13 | `validation_exhaustiveness: 32` separate from full-matrix `exhaustiveness: 8` | TA1 self-docking RMSD was 4.313 Å with exh=8 (> 2.5 Å gate). Validation only runs 3 pairs with num_modes=1, so exh=32 (~20 min/pair) is affordable. Full matrix stays at exh=8/16 for wall-clock reasons. |
