# Taxanes vs. P-glycoprotein — structural bioinformatics and molecular docking

Structure-based docking study of the three clinical taxanes (paclitaxel, docetaxel, cabazitaxel)
against human P-glycoprotein (P-gp / MDR1, `ABCB1`, UniProt P08183), the efflux transporter that
limits exposure of exogenous compounds in the central nervous system at the blood–brain barrier.

The taxanes are compared against two pharmacological anchors with co-structures in the PDB:
a third-generation **inhibitor** (zosuquidar) and a well-characterized **substrate** (vincristine),
plus additional substrate anchors (verapamil, digoxin) and a CNS-penetrant non-substrate negative
control (diazepam).

## Why these structures

| PDB | Bound drug | Role here |
|---|---|---|
| 6QEX | taxol (`TA1`) | primary receptor; the taxane reference pose |
| 7A6F | zosuquidar (`ZQU`) | inhibitor reference / modulator site |
| 7A69 | vincristine (`R1Q`) | substrate reference |
| 7A65 | — | apo control |
| 7A6C / 7A6E | elacridar / tariquidar | optional inhibitors |
| 6C0V | ATP (outward-facing) | conformational discussion only |

Having a deposited **taxol–ABCB1** complex is what makes the question tractable: the docking protocol
is validated by reproducing that pose before any taxane is ranked against another.

## Scope and limits

Docking estimates binding affinity and pose, not transport. It cannot by itself separate a substrate
from an inhibitor, and it does not model the ATP-driven transport cycle. Results are reported as
affinity/pose hypotheses to be read against published transport data.

## Layout

```
Snakefile      Snakemake workflow orchestrating all pipeline steps
config.yaml    all parameters (targets, docking boxes, protocol settings)
envs/          conda environment files (docking.yaml, docking.lock.yml)
scripts/       numbered CLI steps: 00_fetch, 10_prepare, 20_dock, 30_analyze
data/          ligand table (ligands.csv), raw downloads, prepared inputs, and docking poses
results/       final result tables only (.csv / .tsv)
plots/         all figures (.png / .pdf / .svg)
reports/       self-contained HTML report (report.html) and session/tool versions
cache/         cached external downloads and intermediate annotations
logs/          per-rule and per-step run logs
docs/          receptor preparation, validation, decision log
```

## Setup

```bash
conda env create -f envs/docking.yaml     # or envs/docking.lock.yml for exact resolved versions
conda activate docking
```

## Running

```bash
snakemake -n --use-conda
snakemake --use-conda --cores 2
```

Or run step 00 directly:

```bash
python scripts/00_fetch_receptors.py    # downloads and verifies the 7 structures
python scripts/00_fetch_ligands.py      # resolves the 8 ligands against PubChem
```

Both steps verify rather than trust: the receptor step fails if a file's resolution or reference
ligand disagrees with `config.yaml`, and the ligand step writes the resolved CIDs and
InChIKeys back into `data/ligands.csv` so no identifier is ever taken from memory.

## Status

Protocol defined (see `CLAUDE.md`), **step 00 complete**, and **step 10 complete**:
- All 6 dockable ABCB1 receptors (`6QEX`, `7A6F`, `7A69`, `7A65`, `7A6C`, `7A6E`) cleaned (chain A only, Fab chains dropped), aligned to `6QEX`, protonated at pH 7.4, and converted to `.pdbqt` (`data/prepared/receptor/receptor_prep_summary.csv`, `boxes.yaml`).
- All 8 ligands (13 protonation/enantiomer variants + 4 crystal reference poses) embedded/checked in 3D, protonated at pH 7.4, and converted to `.pdbqt` (`data/prepared/ligands/manifest.csv`).

See `docs/receptor_prep.md` and `docs/ligand_prep.md` for the verification records.

Next: **step 20** — self-docking validation gate (`TA1` in `6QEX`, `ZQU` in `7A6F`, `R1Q` in `7A69`, RMSD ≤ 2.5 Å) before launching the full docking matrix.
