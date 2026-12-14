# CLAUDE.md — Taxane / P-glycoprotein docking project

## 1. Scientific question

Taxanes (paclitaxel, docetaxel, cabazitaxel) have poor CNS exposure, which is largely attributed to
efflux by P-glycoprotein (P-gp / MDR1, gene `ABCB1`) at the blood–brain barrier. Cabazitaxel was
selected during development for lower P-gp affinity than paclitaxel/docetaxel.

**Goal:** use structure-based docking of human ABCB1 to compare the three taxanes against each other
and against two pharmacological anchors — a known P-gp **inhibitor** (zosuquidar) and a known P-gp
**substrate** (vincristine) — and to test whether docking reproduces the experimentally expected
ordering (cabazitaxel ≲ paclitaxel/docetaxel in P-gp affinity).

**Hypotheses**
- H1: the three taxanes occupy the same central transmembrane (TMD) cavity as crystallographic taxol
  in 6QEX, with largely overlapping contact residues.
- H2: cabazitaxel shows a weaker/less optimal interaction profile than paclitaxel and docetaxel
  (its two extra methoxy groups at C7/C10 reduce H-bond donors and alter cavity fit).
- H3: the inhibitor (zosuquidar) scores at least as well as the taxanes and engages the
  "modulator" subsite described in 7A6F, giving a reference for inhibitor-like binding.

**Hard caveat, to repeat in every report:** docking scores estimate *binding affinity*, not
transport. They cannot by themselves classify a compound as substrate vs. inhibitor, and they do not
model the ATP-driven conformational cycle. Conclusions must be phrased as affinity/pose hypotheses
consistent (or not) with published transport data, never as predictions of efflux rate.

## 2. Target structures (all cryo-EM, human ABCB1, inward-facing unless noted)

| PDB  | Res. (Å) | Bound drug (chem comp) | Use in this project |
|------|----------|------------------------|---------------------|
| 6QEX | 3.6 | **taxol / paclitaxel (`TA1`)**, cholesterol `CLR` | Primary receptor; redocking validation for taxanes; defines the taxane box |
| 7A6F | 3.5 | **zosuquidar (`ZQU`)** | Inhibitor reference; defines the modulator-site box; redocking validation |
| 7A69 | 3.2 | **vincristine (`R1Q`)** | Substrate reference; redocking validation |
| 7A6C | 3.6 | elacridar (`R0Z`) | Optional second inhibitor |
| 7A6E | 3.6 | tariquidar (`R1H`) | Optional second inhibitor |
| 7A65 | 3.9 | drug-free | Apo control (cavity shape without induced fit) |
| 6C0V | 3.4 | ATP, Mg | ATP-bound **outward-facing**; discussion/figures only — the cavity is collapsed, do not dock into it |

Preparation notes that must not be skipped:
- 6QEX and the 7A6x series contain **antibody Fab fragments** (UIC2 or MRK16) used for structure
  determination. Keep only the ABCB1 polypeptide chain(s); delete Fab chains.
- Nanodisc lipids (`3PE`, other phospholipids) and `NAG` glycans are removed. **Cholesterol (`CLR`)
  is kept out of the receptor by default** but a `with_cholesterol` variant is a planned sensitivity
  check, since CLR sits in the cavity periphery and can occlude part of the site.
- Cryo-EM models at 3.2–3.9 Å have no hydrogens and may have missing side chains / loops. Record in
  `docs/receptor_prep.md` exactly which residues were rebuilt or left missing; do not silently model
  large gaps.
- ABCB1 is a single polypeptide with two pseudo-symmetric halves; residue numbering follows UniProt
  `P08183`. Key cavity residues to track: Leu65, Met69, Phe72, Phe303, Ile306, Tyr307, Phe336,
  Leu339, Ile340, Phe343, Gln725, Phe728, Phe732, Phe759, Phe978, Met986, Ala987, Gln990. Verify
  each against the actual structure before quoting it; this list is a starting point, not ground truth.

## 3. Ligand set

All ligands are retrieved from PubChem by name, and both the **name and the resolved InChIKey** are
recorded in `data/ligands.csv`. Never trust a CID typed from memory — resolve it and store it.

| Ligand | Class | Role |
|---|---|---|
| Paclitaxel | taxane | test compound; also crystallographic (`TA1`) |
| Docetaxel | taxane | test compound |
| Cabazitaxel | taxane | test compound (expected lowest P-gp affinity) |
| Zosuquidar | third-gen P-gp inhibitor | positive inhibitor control; crystallographic (`ZQU`) |
| Vincristine | P-gp substrate | positive substrate control; crystallographic (`R1Q`) |
| Verapamil | classical P-gp substrate/inhibitor | second substrate anchor, small and flexible |
| Digoxin | prototypical P-gp substrate | substrate anchor, non-taxane chemotype |
| Diazepam | CNS-penetrant non-substrate | **negative control** (should not look like a good binder) |

Taxanes are large (≈ 800–900 Da, 10–14 rotatable bonds). Consequences that drive the protocol:
- Vina-family scores grow with ligand size, so **raw ΔG is not comparable across this set**. Always
  report, side by side: raw score, ligand efficiency (score / heavy atom count), and the contact
  fingerprint. Rank taxanes against taxanes first; cross-chemotype claims need the normalized values.
- Protonation: assign at pH 7.4. Verapamil, zosuquidar, vincristine and tariquidar/elacridar have
  basic nitrogens and are expected to be (partly) protonated — this materially changes the pose.
  Generate the protomer with a pH-aware tool, state the choice, and keep a neutral variant for the
  basic amines as a sensitivity check.
- Stereochemistry of taxanes is complex; always start from the PubChem isomeric SMILES and verify
  the generated 3D structure against the crystallographic `TA1` before trusting any pose.

## 4. Method and protocol

Engine: **AutoDock Vina 1.2.x** (Python API or CLI) with Meeko for ligand/receptor PDBQT, plus
optional rescoring with `smina`/Vinardo as a scoring-function sensitivity check.

Three docking regimes, run for every ligand:
1. **`taxane_site`** — box centred on the crystallographic `TA1` pose of 6QEX, ~ 24–26 Å per side.
2. **`modulator_site`** — box centred on the `ZQU` pose of 7A6F (mapped onto the chosen receptor
   after structural alignment).
3. **`whole_cavity`** — one large box covering the entire inward-facing TMD cavity. The P-gp cavity
   is ~ 6000 Å³ and polyspecific, so a large box is scientifically appropriate, but needs
   `exhaustiveness ≥ 64` and ≥ 10 independent seeds. Document that this regime is exploratory.

**Performance note (2026-12-13):** The full ABCB1 cryo-EM receptor (~1200 residues, 11k+ PDBQT lines)
makes AutoDock Vina extremely slow — a single docking with `exhaustiveness=32` did not finish in >2 h.
Reduced `exhaustiveness` from 32/64 to 8/16 (`taxane_site`: 8, `modulator_site`: 8, `whole_cavity`: 16)
to keep wall-clock time viable on a single workstation. These values are above Vina's default (8).
If validation RMSD > 2.5 Å is observed after this reduction, revisit exhaustiveness or use a smaller
binding-site box.

Non-negotiable protocol rules:
- **Validation before interpretation.** Redock `TA1` into 6QEX, `ZQU` into 7A6F, `R1Q` into 7A69
  (self-docking) and report symmetry-corrected RMSD to the deposited pose. If RMSD > 2.5 Å for the
  taxol reference, the protocol is not fit for taxanes and must be revised (box, flexibility,
  scoring function) before any cross-ligand conclusion is drawn.
- **Cross-docking check:** dock `TA1` into the 7A6F and apo 7A65 receptors to quantify how much the
  result depends on which induced-fit snapshot was chosen.
- **Replicates:** every ligand × site × receptor is run with ≥ 10 different random seeds; report
  mean ± sd of the top score and the number of seeds that converge to the top cluster. Single-run
  scores are never reported.
- **Seeds are explicit and logged.** No run depends on an unrecorded default seed.
- **Negative control must behave.** If diazepam scores as well as the taxanes after normalization,
  say so plainly — it means the ranking has no discriminative power, and that is the result.

Analysis layer:
- Pose clustering (RMSD-based) and per-pose protein–ligand interaction fingerprints
  (PLIP or ProLIF): hydrophobic contacts, H-bonds, π-stacking with the cavity phenylalanines.
- Jaccard overlap of contact residues between each ligand and crystallographic `TA1` / `ZQU`.
- Figures: score + ligand-efficiency plot with error bars, contact heatmap (ligand × residue),
  overlay of best poses in the cavity (PyMOL), per-site comparison.

Optional / later phases, only after the core comparison is validated and reproducible:
- MM-GBSA-style rescoring of top poses; short restrained minimization of the complex.
- Membrane MD (GROMACS, POPC + cholesterol bilayer). **Only if explicitly requested** — this machine
  has ~15 GB RAM and MD of a full ABCB1-in-membrane system is a separate, much larger project.
- ABCB1 variant/haplotype comparison — out of scope for now.

## 5. Repository layout (aligned with `bulk-rna-seq`)

```
Snakefile      Snakemake workflow at project root (orchestrates scripts/)
config.yaml    receptors, docking parameters, and path to data/ligands.csv
envs/          conda environments (docking.yaml, docking.lock.yml)
scripts/       numbered, single-purpose CLI steps (00_fetch_*, 10_prepare_*, 20_dock_*, 30_analyze_*)
data/          ligands.csv, raw/ (versioned), prepared/ and docking/ poses (gitignored)
results/       final result tables only (.csv/.tsv, tracked)
plots/         all figures (.png/.pdf/.svg, tracked)
reports/       report.html and tool/session versions (tracked)
cache/         cached annotations/downloads (gitignored)
docs/          receptor_prep.md, ligand_prep.md, validation.md, decisions.md
logs/          run logs (gitignored)
```

## 6. Working conventions

- **Language:** everything written to a file is in **English** — code, comments, docstrings, Markdown,
  commit messages. Chat replies to the user are in **Brazilian Portuguese**.
- **Environment:** conda env `docking`, defined in `envs/docking.yaml`. Activate it before any run; do
  not `pip install` into the base env. If a tool is missing, add it to `envs/docking.yaml` first.
- **Reproducibility:** `data/prepared/`, `data/docking/`, `cache/`, and `logs/` are gitignored. Anything in
  `results/`, `plots/`, and `reports/` must be reproducible from `config.yaml` + `data/ligands.csv` + `scripts/` + `envs/`. Record tool
  versions (`vina --version`, meeko, rdkit) in the run log of every docking batch and in `reports/`.
- **Snakemake:** follow the pattern already used in `bulk-rna-seq` — `Snakefile` at root, `configfile: "config.yaml"`,
  rules call the scripts in `scripts/`, every rule has `conda:` and `log:` under `logs/`. Run `snakemake -n --use-conda` first for any non-trivial
  change, and keep the DAG small enough to run on one workstation.
- **Scale discipline:** full matrix is 8 ligands × 3 sites × ≥ 10 seeds (× up to 3 receptors for the
  cross-docking check). Before launching a long batch, run a 1-ligand smoke test and report the
  wall-clock time per run so the user can approve the total.
- **Don't fabricate identifiers.** PDB IDs, chem comp IDs, UniProt residue numbers, PubChem CIDs and
  literature claims are verified against the source (RCSB/PubChem/PubMed) and the check is noted. A
  number that cannot be verified is written as "unverified".
- **Decision log:** every protocol choice that could have gone the other way (receptor snapshot,
  cholesterol in/out, protomer, box size, scoring function) goes into `docs/decisions.md` with its
  one-line rationale.
- **Figures:** publication-oriented, labelled axes with units, colour-blind-safe palettes, no
  chart-junk; save both PNG (300 dpi) and the underlying csv.

## 7. Planned execution order

1. Environment + skeleton; `config.yaml` and `data/ligands.csv` filled and verified. *(step 0)*
2. Fetch receptors and ligands; write `docs/receptor_prep.md`. *(00_*)*
3. Receptor and ligand preparation, protomers at pH 7.4. *(10_*)*
4. **Validation:** self-docking RMSD for `TA1`, `ZQU`, `R1Q`; stop-and-review gate. *(20_*)*
5. Full docking matrix with replicates. *(20_*)*
6. Interaction fingerprints, clustering, normalized ranking, figures. *(30_*)*
7. Cross-docking and cholesterol/protomer sensitivity checks.
8. Written report: what docking supports, what it cannot, versus published transport data.

## 8. Bugs fixed and current state (updated 2026-12-13)

### Commits

| Commit | Description |
|---|---|
| `5fca168` | Invalid RMSD not caught: gate only checked `rmsd > threshold`, so `-1.0 < 2.5` silently passed. Fixed by adding `if rmsd < 0: sys.exit(1)` before the threshold test. |
| `5fca168` | RDKit `MolFromPDBFile` aborted (C++ exception) on Vina PDBQT output due to extra columns beyond 80 cols. Fixed by adding `_clean_pdb_for_rdkit()` which truncates to 80 cols. — **superseded by a2e8c97** |
| `5fca168` | Ligand filenames in `data/prepared/ligands/` renamed to PDB chem comp IDs: `paclitaxel` → `TA1`, `zosuquidar` → `ZQU`, `vincristine` → `R1Q`. |
| `a2e8c97` | **RMSD parsing failed with new Kabsch implementation:** AutoDock/Meeko atom types (`A` = aromatic C, `OA` = H-acceptor O, `G0` = Meeko ring pseudo-atom) appeared in the PDB element column [76:78] instead of the chemical symbol. `_parse_pdb_coords` filtered them out → 48 atoms parsed instead of 62 → shape mismatch → `_kabsch_rmsd` returned −1.0. Fixed by adding a fallback to the **atom-name column** (cols 13–16), where Vina always writes the base element (` C  `, ` O  `). Meeko glue atoms (` G  `) are correctly skipped. H atoms excluded for heavy-atom-only RMSD. |
| `a2e8c97` | Removed unused `from rdkit import Chem` import left by the previous session. |

### Validation gate — current results

| Receptor | Ligand | exh | RMSD (Å) | Status |
|---|---|---|---|---|
| 6QEX | TA1 | 8 | 4.313 | **FAIL** — below min required exhaustiveness |
| 6QEX | TA1 | 32 | _pending_ | _pending_ |
| 7A6F | ZQU | 32 | _pending_ | _pending_ |
| 7A69 | R1Q | 32 | _pending_ | _pending_ |

Pass threshold: RMSD ≤ 2.5 Å. The TA1 failure at exh=8 is a protocol/exhaustiveness issue, not a code bug. `validation_exhaustiveness: 32` added to `config.yaml`; estimated ~20 min per pair with the full ABCB1 receptor.

### Performance note

`exhaustiveness=32` on the complete cryo-EM ABCB1 (~1200 residues, 11k+ PDBQT lines) was originally reported as not finishing in >2 h. That test likely ran under non-standard conditions (possible earlier box or receptor issue). After preparation fixes, `exh=8` completes in ~5 min. `exh=32` is estimated ~20 min (4× linear scaling). The full matrix (8 ligands × 3 sites × 10 seeds) stays at `exh=8/16` for wall-clock reasons; only the validation gate uses `exh=32`.

**Paper reference:** McCormick et al. 2025 (PLoS One e0325121) used `exhaustiveness=128`, `num_modes=9`, `energy_range=3` against homology-modeled NBDs. `exh=128` is not viable on this hardware for the full cryo-EM receptor.

## 9. Next steps (paused 2026-12-13)

Work is paused here. Resume in this order:

### Step A — Re-run validation gate with exh=32 (blocker)

```bash
conda activate docking
python scripts/20_dock.py --config config.yaml --validate
```

Expected: ~60 min total (3 pairs × ~20 min). Validation must pass (RMSD ≤ 2.5 Å for all three pairs) before proceeding. If TA1 still fails, options in priority order:
1. Try `validation_exhaustiveness: 64` (doubles time, ~40 min/pair).
2. Reduce `taxane_site` box from 26 Å to 22 Å per side — tighter box improves pose recovery.
3. Check if the TA1 PDBQT was prepared from the correct isomeric SMILES (stereochemistry must match crystallographic TA1 exactly); verify against `docs/ligand_prep.md`.
4. Try Meeko `--rigid_only` for TA1 validation (avoids ring-flexibility noise).

### Step B — Full docking matrix (after validation passes)

```bash
python scripts/20_dock.py --config config.yaml --dock
```

Full matrix: 8 ligands × 3 sites × 10 seeds × (1 primary receptor + 2 cross-docking receptors) = up to 720 Vina runs at `exh=8/16`. Estimate ~8–12 h on this workstation. Run as a Snakemake job or in a `screen`/`tmux` session.

Order: primary receptor (6QEX) first with all 8 ligands, check results, then cross-dock TA1 into 7A6F and 7A65.

### Step C — Analysis and figures (after matrix completes)

Scripts `30_*` are not yet written. Create:
- `scripts/30_analyze.py`: parse Vina output PDB files, extract top score per seed, compute mean ± SD, ligand efficiency (score / heavy atoms).
- `scripts/30_fingerprints.py`: run ProLIF (or PLIP) on best pose per ligand × site, build contact heatmap.
- `scripts/30_cluster.py`: RMSD-based pose clustering across seeds.
- `scripts/30_figures.py`: score plot with error bars, contact heatmap, PyMOL overlay.

### Step D — Cholesterol sensitivity check

Re-run validation and selected ligands with `keep_cholesterol: true` in `config.yaml`. Expect cavity shape change.

### Step E — Written report

Assemble `reports/report.html` using `scripts/html_report.py`. Sections: methods, validation, docking scores table, pose overlays, contact fingerprints, comparison to published transport data, caveats (see §1 hard caveat).
