# Receptor preparation record

For each receptor, record: chain IDs kept vs. deleted (Fab fragments), heteroatoms removed,
missing residues/side chains and whether they were rebuilt, protonation tool and pH, and the
resulting PDBQT path.

## Step 00 — download and verification (2026-11-13)

`scripts/00_fetch_receptors.py` downloaded all seven structures from RCSB (mmCIF + legacy PDB,
both formats available for every entry) and checked each file against `config.yaml`
rather than trusting the config. **All seven passed**: the resolution in
`_em_3d_reconstruction.resolution` matched the configured value exactly, and every declared
reference ligand was found among the file's chemical components.

| PDB | Resolution (Å, from file) | Deposited title | Ref. ligand | Present |
|---|---|---|---|---|
| 6QEX | 3.60 | Nanodisc reconstituted human ABCB1 in complex with UIC2 fab and taxol | TA1 | yes |
| 7A6F | 3.50 | Nanodisc reconstituted human ABCB1 in complex with MRK16 Fab and zosuquidar | ZQU | yes |
| 7A69 | 3.20 | Nanodisc reconstituted human ABCB1 in complex with MRK16 Fab and vincristine | R1Q | yes |
| 7A65 | 3.90 | Nanodisc reconstituted, drug-free human ABCB1 in complex with MRK16 Fab | — | n/a (apo) |
| 7A6C | 3.60 | Nanodisc reconstituted human ABCB1 in complex with MRK16 Fab and elacridar | R0Z | yes |
| 7A6E | 3.60 | Nanodisc reconstituted human ABCB1 in complex with MRK16 Fab and tariquidar | R1H | yes |
| 6C0V | 3.40 | Molecular structure of human P-glycoprotein in the ATP-bound, outward-facing conformation | — | n/a |

### Chain assignment (resolved, no longer a guess)

Taken from the entity table the step writes to `data/raw/pdb/entities.csv`:

| PDB | Entity 1 (keep) | Entity 2 (delete) | Entity 3 (delete) |
|---|---|---|---|
| 6QEX | Multidrug resistance protein 1 — chain **A** | UIC2 Fab light chain — chain B | UIC2 Fab heavy chain — chain C |
| 7A6F | ABCB1 — chain **A** | MRK16 Fab light chain — B | MRK16 Fab heavy chain — C |
| 7A69 | ABCB1 — chain **A** | MRK16 Fab light chain — B | MRK16 Fab heavy chain — C |
| 7A65 | ABCB1 — chain **A** | MRK16 Fab light chain — B | MRK16 Fab heavy chain — C |
| 7A6C | ABCB1 — chain **A** | "If kappa light chain" — B | MRK16 Fab heavy chain — C |
| 7A6E | ABCB1 — chain **A** | MRK16 Fab light chain — B | MRK16 Fab heavy chain — C |
| 6C0V | ABCB1 — chain **A** | — (no Fab in this deposition) | — |

So the rule is uniform: **keep chain A, delete chains B and C.** This is now recorded as
`keep_chains` / `fab_chains` in `config.yaml`.

### Heteroatom inventory (observed, per structure)

- `CLR` (cholesterol) is present in **all six nanodisc structures** — it is the one heteroatom
  whose in/out status actually changes the cavity, which is why it has a dedicated flag.
- `NAG` (glycan) and `3PE` (nanodisc phospholipid) occur **only in 6QEX**.
- `ATP` + `MG` occur **only in 6C0V**, which is not docked.
- No crystallographic waters are deposited in any of these cryo-EM models.

## Step 10 — receptor cleaning, alignment, protonation, and PDBQT (2026-12-11)

`scripts/10_prepare_receptors.py` prepared all six dockable receptors (`6QEX`, `7A6F`, `7A69`, `7A65`, `7A6C`, `7A6E`; `6C0V` skipped as `dock: false`):

- **Chain selection & heteroatoms:** Kept only chain `A`; dropped Fab chains `B`/`C`, `NAG`, `3PE`, and `CLR` (also generated `<PDB>_with_clr.pdbqt` sensitivity variants via `--with-cholesterol`).
- **Structural alignment:** Non-primary structures were superposed onto `6QEX` chain `A` over 624 shared TMD Cα atoms (`40–370`, `700–1010`), giving TMD Cα RMSDs of `1.198 Å` (`7A6F`), `1.025 Å` (`7A69`), `1.159 Å` (`7A65`), `1.148 Å` (`7A6C`), and `0.995 Å` (`7A6E`).
- **Missing residues & heavy atoms:** Cryo-EM gaps were left unmodeled (`fixer.missingResidues = {}`): `630–694` (63-aa linker) in all six structures, plus `85–104` (18-aa ECL1 gap) in `7A6F`/`7A69`/`7A65`/`7A6C`/`7A6E`. `PDBFixer` found `0` missing sidechain heavy atoms and added `1` missing terminal (`OXT`) per chain.
- **Protonation & PDBQT:** OpenMM `Modeller.addHydrogens` (`amber14-all.xml`, pH `7.4`) followed by rigid AD4/Vina PDBQT conversion produced `18,587` total atoms / `2,040` polar `HD` atoms for `6QEX` and `18,319` total atoms / `2,006–2,007` polar `HD` atoms for the `7A6x` structures (`data/prepared/receptor/receptor_prep_summary.csv`).
- **Docking boxes (`data/prepared/receptor/boxes.yaml`):**
  - `taxane_site`: centered on `6QEX:TA1:1320` `[173.330, 166.743, 161.482]`, size `[26, 26, 26]` Å.
  - `modulator_site`: centered on the combined centroid of `7A6F:ZQU:1301+1302` `[173.883, 167.005, 163.473]`, size `[26, 26, 26]` Å.
  - `whole_cavity`: bounding box of the 18 cavity residues (`Leu65..Gln990`) in `6QEX` + `4.0 Å` padding per side: center `[172.681, 167.828, 158.372]`, size `[28.36, 33.54, 32.12]` Å.
