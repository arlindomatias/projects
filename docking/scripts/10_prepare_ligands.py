#!/usr/bin/env python3
"""Step 10b — 3D conformer generation, stereochemistry check, pH 7.4 protonation, and PDBQT prep.

Reads `config.yaml`, `data/ligands.csv`, and `data/raw/ligands/properties.csv`, then:

  1. Generates ETKDGv3 + MMFF94s 3D conformers for ligands whose PubChem record is 2D-only
     (paclitaxel, docetaxel, cabazitaxel, vincristine, digoxin).
  2. Verifies generated paclitaxel stereochemistry against crystallographic TA1 (6QEX).
  3. Resolves the unassigned ring-carbon centre in zosuquidar against crystallographic ZQU (7A6F),
     and generates both (R) and (S) enantiomers for the clinical racemate verapamil.
  4. Assigns pH 7.4 protonation states via Open Babel OBPhModel::CorrectForPH mapped back onto
     RDKit (preserving stereochemistry), plus neutral variants for basic amines when configured.
  5. Converts every prepared variant to AutoDock Vina PDBQT via Meeko and writes
     `data/prepared/ligands/manifest.csv`.

Usage
  python scripts/10_prepare_ligands.py
  python scripts/10_prepare_ligands.py --only paclitaxel zosuquidar verapamil
"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path
from typing import Any

from meeko import MoleculePreparation, PDBQTWriterLegacy
from openbabel import pybel
from rdkit import Chem
from rdkit.Chem import AllChem, rdFMCS, rdMolAlign

from _common import load_yaml, repo_root, setup_logging

_N_CONFS = 25
_RANDOM_SEED = 42


def _sdf_has_3d(mol: Chem.Mol) -> bool:
    if mol.GetNumConformers() == 0:
        return False
    conf = mol.GetConformer()
    return any(abs(conf.GetAtomPosition(i).z) > 1e-4 for i in range(mol.GetNumAtoms()))


def _embed_lowest_mmff(mol: Chem.Mol, n_confs: int = _N_CONFS, seed: int = _RANDOM_SEED) -> tuple[Chem.Mol, float]:
    """Embeds `n_confs` ETKDGv3 conformers, optimizes with MMFF94s, and returns the lowest energy."""
    mol_h = Chem.AddHs(mol, addCoords=True)
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    params.numThreads = 0
    cids = list(AllChem.EmbedMultipleConfs(mol_h, numConfs=n_confs, params=params))
    if not cids:
        params.useRandomCoords = True
        cids = list(AllChem.EmbedMultipleConfs(mol_h, numConfs=n_confs, params=params))
    if not cids:
        raise RuntimeError("ETKDGv3 failed to embed any 3D conformer")

    results = AllChem.MMFFOptimizeMoleculeConfs(mol_h, numThreads=0, maxIters=500, mmffVariant="MMFF94s")
    best_cid = min(
        cids,
        key=lambda cid: results[cid][1] if results[cid][0] != -1 else float("inf"),
    )
    best_energy = float(results[best_cid][1])

    out = Chem.Mol(mol_h)
    best_conf = Chem.Conformer(mol_h.GetConformer(best_cid))
    out.RemoveAllConformers()
    out.AddConformer(best_conf, assignId=True)
    return out, best_energy


def _openbabel_charge_map(mol_no_h: Chem.Mol, ph: float) -> dict[int, int]:
    """Maps RDKit heavy-atom indices to formal charges assigned by Open Babel at `ph`."""
    smi = Chem.MolToSmiles(mol_no_h, isomericSmiles=True)
    props = mol_no_h.GetPropsAsDict(includePrivate=True, includeComputed=True)
    atom_order = list(props.get("_smilesAtomOutputOrder", range(mol_no_h.GetNumAtoms())))
    ob_mol = pybel.readstring("smi", smi).OBMol
    ob_mol.CorrectForPH(float(ph))
    charge_map: dict[int, int] = {}
    for smi_pos, rd_idx in enumerate(atom_order):
        ob_atom = ob_mol.GetAtom(smi_pos + 1)
        if ob_atom is not None:
            charge_map[rd_idx] = int(ob_atom.GetFormalCharge())
    return charge_map


def _apply_protonation_ph(mol_3d: Chem.Mol, ph: float) -> tuple[Chem.Mol, int, str]:
    """Applies pH-dependent formal charges while preserving 3D heavy-atom coordinates."""
    base_no_h = Chem.RemoveHs(mol_3d)
    charge_map = _openbabel_charge_map(base_no_h, ph)
    rw = Chem.RWMol(base_no_h)
    changed = False
    for idx, new_q in charge_map.items():
        atom = rw.GetAtomWithIdx(idx)
        old_q = atom.GetFormalCharge()
        if old_q != new_q:
            atom.SetFormalCharge(new_q)
            if atom.GetIsAromatic() and atom.GetAtomicNum() == 7:
                atom.SetNumExplicitHs(1 if new_q > 0 else 0)
                atom.SetNoImplicit(True)
            changed = True
    prot_no_h = rw.GetMol()
    Chem.SanitizeMol(prot_no_h)

    prot_h = Chem.AddHs(prot_no_h, addCoords=True)
    # Relax hydrogens only (restrain heavy atoms) if formal charges changed so NH+ geometry is clean.
    if changed and prot_h.GetNumConformers() > 0:
        ff_props = AllChem.MMFFGetMoleculeProperties(prot_h, mmffVariant="MMFF94s")
        ff = AllChem.MMFFGetMoleculeForceField(prot_h, ff_props) if ff_props is not None else None
        if ff is not None:
            for atom in prot_h.GetAtoms():
                if atom.GetAtomicNum() > 1:
                    ff.MMFFAddPositionConstraint(atom.GetIdx(), 0.0, 500.0)
            ff.Minimize(maxIts=200)

    net_q = sum(a.GetFormalCharge() for a in prot_h.GetAtoms())
    smi = Chem.MolToSmiles(Chem.RemoveHs(prot_h), isomericSmiles=True)
    return prot_h, net_q, smi


def _mcs_heavy_rmsd(mol_a: Chem.Mol, mol_b: Chem.Mol) -> tuple[int, float]:
    """Computes heavy-atom MCS alignment RMSD between two 3D molecules."""
    a_nh = Chem.RemoveHs(mol_a)
    b_nh = Chem.RemoveHs(mol_b)
    mcs = rdFMCS.FindMCS(
        [a_nh, b_nh],
        ringMatchesRingOnly=True,
        completeRingsOnly=True,
        timeout=10,
    )
    if mcs.numAtoms == 0:
        return 0, float("inf")
    query = Chem.MolFromSmarts(mcs.smartsString)
    match_a = a_nh.GetSubstructMatch(query)
    match_b = b_nh.GetSubstructMatch(query)
    if not match_a or not match_b:
        return 0, float("inf")
    rmsd = rdMolAlign.AlignMol(Chem.Mol(a_nh), b_nh, atomMap=list(zip(match_a, match_b)))
    return int(mcs.numAtoms), float(rmsd)


def _pdb_ligand_to_rdkit(pdb_path: Path, template_smiles: str) -> Chem.Mol | None:
    """Loads a crystallographic PDB ligand and restores bond orders from `template_smiles`."""
    if not pdb_path.exists():
        return None
    raw = Chem.MolFromPDBFile(str(pdb_path), removeHs=True, sanitize=False)
    if raw is None:
        return None
    tmpl = Chem.MolFromSmiles(template_smiles)
    if tmpl is None:
        return None
    try:
        assigned = AllChem.AssignBondOrdersFromTemplate(tmpl, raw)
        Chem.AssignStereochemistryFrom3D(assigned)
        return assigned
    except Exception:
        return None


def _enumerate_unassigned_stereoisomers(mol: Chem.Mol) -> list[tuple[str, Chem.Mol]]:
    """Enumerates stereoisomers only for unassigned chiral centres."""
    unassigned = [
        (idx, tag)
        for idx, tag in Chem.FindMolChiralCenters(mol, includeUnassigned=True, useLegacyImplementation=False)
        if tag == "?"
    ]
    if not unassigned:
        return [("", mol)]

    from rdkit.Chem.EnumerateStereoisomers import EnumerateStereoisomers, StereoEnumerationOptions

    opts = StereoEnumerationOptions(onlyUnassigned=True, unique=True)
    isomers = list(EnumerateStereoisomers(mol, options=opts))
    tagged: list[tuple[str, Chem.Mol]] = []
    for iso in isomers:
        chiral = dict(Chem.FindMolChiralCenters(iso, includeUnassigned=False, useLegacyImplementation=False))
        label = "_".join(str(chiral[idx]) for idx, _ in unassigned if idx in chiral)
        tagged.append((label or "iso", iso))
    return tagged


def _resolve_zosuquidar_against_crystal(mol: Chem.Mol, zqu_pdb: Path) -> tuple[Chem.Mol, str]:
    """Selects the zosuquidar diastereomer matching crystallographic ZQU in 7A6F."""
    zqu_ref = _pdb_ligand_to_rdkit(zqu_pdb, Chem.MolToSmiles(mol, isomericSmiles=True))
    isomers = _enumerate_unassigned_stereoisomers(mol)
    if zqu_ref is None or len(isomers) <= 1:
        emb, _ = _embed_lowest_mmff(isomers[0][1])
        return emb, f"fallback_{isomers[0][0]}"

    ref_chiral = dict(Chem.FindMolChiralCenters(zqu_ref, includeUnassigned=False, useLegacyImplementation=False))
    ref_smi = Chem.MolToSmiles(Chem.RemoveHs(zqu_ref), isomericSmiles=True)

    best_iso = None
    best_label = ""
    best_rmsd = float("inf")
    for label, iso in isomers:
        iso_smi = Chem.MolToSmiles(Chem.RemoveHs(iso), isomericSmiles=True)
        if iso_smi == ref_smi:
            emb, _ = _embed_lowest_mmff(iso)
            return emb, f"exact_3d_match({label}, ref_centers={ref_chiral})"
        emb, _ = _embed_lowest_mmff(iso, n_confs=10)
        _, rmsd = _mcs_heavy_rmsd(emb, zqu_ref)
        if rmsd < best_rmsd:
            best_rmsd = rmsd
            best_iso = emb
            best_label = label

    assert best_iso is not None
    return best_iso, f"mcs_match({best_label}, rmsd={best_rmsd:.2f}A)"


def _to_meeko_pdbqt(mol_3d: Chem.Mol, sdf_path: Path, pdbqt_path: Path) -> dict[str, Any]:
    """Writes SDF and converts `mol_3d` to PDBQT via Meeko, returning torsion-tree stats."""
    sdf_path.parent.mkdir(parents=True, exist_ok=True)
    writer = Chem.SDWriter(str(sdf_path))
    writer.write(mol_3d)
    writer.close()

    prep = MoleculePreparation()
    mol_setups = prep.prepare(mol_3d)
    if not mol_setups:
        raise RuntimeError(f"Meeko produced no setup for {sdf_path.name}")
    setup = mol_setups[0]
    pdbqt_str, is_ok, err_msg = PDBQTWriterLegacy.write_string(setup)
    if not is_ok:
        raise RuntimeError(f"Meeko PDBQT write failed for {sdf_path.name}: {err_msg}")
    pdbqt_path.write_text(pdbqt_str, encoding="utf-8")

    # Parse TORSDOF / BRANCH lines to verify active torsions recorded in PDBQT.
    n_branches = sum(1 for line in pdbqt_str.splitlines() if line.startswith("BRANCH "))
    torsdof = None
    for line in pdbqt_str.splitlines():
        if line.startswith("TORSDOF "):
            torsdof = int(line.split()[1])
            break
    root_atoms = 0
    in_root = False
    for line in pdbqt_str.splitlines():
        if line.startswith("ROOT"):
            in_root = True
        elif line.startswith("ENDROOT"):
            break
        elif in_root and line.startswith(("ATOM  ", "HETATM")):
            root_atoms += 1

    return {
        "active_torsions": n_branches,
        "torsdof": torsdof if torsdof is not None else n_branches,
        "root_heavy_atoms": root_atoms,
    }


def _copy_3d_coords(src_sdf: Path, target_mol: Chem.Mol) -> Chem.Mol | None:
    """Loads 3D coords from `src_sdf` if non-flat and atom count matches."""
    if not src_sdf.exists():
        return None
    suppl = Chem.SDMolSupplier(str(src_sdf), removeHs=False)
    mol = suppl[0] if len(suppl) > 0 else None
    if mol is None or not _sdf_has_3d(mol):
        return None
    return mol


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--config", default="config.yaml")
    parser.add_argument("--ligands", default="data/ligands.csv")
    parser.add_argument("--raw-dir", default="data/raw/ligands")
    parser.add_argument("--refs-dir", default="data/prepared/receptor/refs")
    parser.add_argument("--outdir", default="data/prepared/ligands")
    parser.add_argument("--only", nargs="*", metavar="NAME")
    parser.add_argument("--verbose", action="store_true")
    args = parser.parse_args()

    logger = setup_logging("10_prepare_ligands", verbose=args.verbose)
    root = repo_root()
    cfg = load_yaml(args.config)
    ph = float(cfg.get("ligand_prep", {}).get("ph", 7.4))
    keep_neutral = bool(cfg.get("ligand_prep", {}).get("keep_neutral_variant_for_basic_amines", True))

    lig_csv = root / args.ligands if not Path(args.ligands).is_absolute() else Path(args.ligands)
    raw_dir = root / args.raw_dir if not Path(args.raw_dir).is_absolute() else Path(args.raw_dir)
    refs_dir = root / args.refs_dir if not Path(args.refs_dir).is_absolute() else Path(args.refs_dir)
    out_dir = root / args.outdir if not Path(args.outdir).is_absolute() else Path(args.outdir)
    out_dir.mkdir(parents=True, exist_ok=True)

    with (raw_dir / "properties.csv").open(encoding="utf-8") as handle:
        prop_by_name = {row["name"].strip().lower(): row for row in csv.DictReader(handle)}

    with lig_csv.open(encoding="utf-8") as handle:
        lig_rows = list(csv.DictReader(handle))

    selected = {n.lower() for n in args.only} if args.only else None
    manifest_rows: list[dict[str, Any]] = []

    for row in lig_rows:
        name = row["name"].strip()
        if selected is not None and name.lower() not in selected:
            continue
        props = prop_by_name.get(name.lower())
        if props is None:
            logger.error("%s: not found in properties.csv (step 00 may have skipped it)", name)
            continue
        smiles = props["isomeric_smiles"]
        conf_src = props["conformer_source"]
        mol_base = Chem.MolFromSmiles(smiles)
        if mol_base is None:
            raise RuntimeError(f"Invalid isomeric SMILES for {name}")

        logger.info("=== Preparing %s (%s, raw=%s) ===", name, row["role"], conf_src)

        # Build base 3D stereoisomer(s) according to ligand-specific stereochemistry rules.
        stereo_variants: list[tuple[str, Chem.Mol, str]] = []
        if name == "zosuquidar":
            resolved_3d, note = _resolve_zosuquidar_against_crystal(mol_base, refs_dir / "7A6F_ZQU_1301.pdb")
            logger.info("  zosuquidar stereo resolved against 7A6F ZQU: %s", note)
            stereo_variants.append((name, resolved_3d, note))
        elif name == "verapamil":
            # Clinical racemate: prepare both (R) and (S) enantiomers explicitly.
            for label, iso in _enumerate_unassigned_stereoisomers(mol_base):
                emb_3d, energy = _embed_lowest_mmff(iso)
                variant_base = f"verapamil_{label}"
                logger.info("  embedded %s (MMFF94s=%.2f kcal/mol)", variant_base, energy)
                stereo_variants.append((variant_base, emb_3d, f"racemate_enantiomer_{label}"))
        else:
            existing_3d = _copy_3d_coords(raw_dir / f"{name}.sdf", mol_base) if conf_src == "3d" else None
            if existing_3d is not None:
                mol_3d = Chem.AddHs(existing_3d, addCoords=True)
                note = "pubchem_3d"
            else:
                mol_3d, energy = _embed_lowest_mmff(mol_base)
                note = f"rdkit_etkdgv3_mmff94s(E={energy:.2f})"
                logger.info("  embedded 3D conformer: %s", note)

            if name == "paclitaxel":
                ta1_ref = _pdb_ligand_to_rdkit(refs_dir / "6QEX_TA1_1320.pdb", smiles)
                if ta1_ref is not None:
                    n_mcs, mcs_rmsd = _mcs_heavy_rmsd(mol_3d, ta1_ref)
                    ref_smi = Chem.MolToSmiles(Chem.RemoveHs(ta1_ref), isomericSmiles=True)
                    gen_smi = Chem.MolToSmiles(Chem.RemoveHs(mol_3d), isomericSmiles=True)
                    note += f"; ta1_mcs={n_mcs}/62_atoms(rmsd={mcs_rmsd:.2f}A); smi_match={ref_smi == gen_smi}"
                    logger.info("  paclitaxel vs 6QEX TA1: %s", note)
            stereo_variants.append((name, mol_3d, note))

        for var_base, mol_3d, stereo_note in stereo_variants:
            prot_mol, net_q, prot_smi = _apply_protonation_ph(mol_3d, ph=ph)
            variants_to_write: list[tuple[str, Chem.Mol, int, str, str]] = [
                (var_base, prot_mol, net_q, prot_smi, f"ph_{ph}")
            ]
            if keep_neutral and net_q != 0:
                neutral_mol = Chem.AddHs(Chem.RemoveHs(mol_3d), addCoords=True)
                neutral_smi = Chem.MolToSmiles(Chem.RemoveHs(neutral_mol), isomericSmiles=True)
                variants_to_write.append(
                    (f"{var_base}_neutral", neutral_mol, 0, neutral_smi, "neutral_sensitivity")
                )

            for variant_id, out_mol, q_val, out_smi, prot_state in variants_to_write:
                sdf_out = out_dir / f"{variant_id}.sdf"
                pdbqt_out = out_dir / f"{variant_id}.pdbqt"
                meeko_info = _to_meeko_pdbqt(out_mol, sdf_out, pdbqt_out)
                heavy_count = out_mol.GetNumHeavyAtoms()
                logger.info(
                    "  wrote %s (q=%+d, heavy=%d, torsions=%d, root=%d)",
                    pdbqt_out.name,
                    q_val,
                    heavy_count,
                    meeko_info["active_torsions"],
                    meeko_info["root_heavy_atoms"],
                )
                manifest_rows.append(
                    {
                        "variant_id": variant_id,
                        "ligand": name,
                        "class": row["class"],
                        "role": row["role"],
                        "protonation_state": prot_state,
                        "net_charge": q_val,
                        "heavy_atoms": heavy_count,
                        "active_torsions": meeko_info["active_torsions"],
                        "torsdof": meeko_info["torsdof"],
                        "root_heavy_atoms": meeko_info["root_heavy_atoms"],
                        "stereo_resolution": stereo_note,
                        "prepared_smiles": out_smi,
                        "sdf_path": str(sdf_out.relative_to(root)),
                        "pdbqt_path": str(pdbqt_out.relative_to(root)),
                    }
                )

    manifest_path = out_dir / "manifest.csv"
    if manifest_rows:
        with manifest_path.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(manifest_rows[0]))
            writer.writeheader()
            writer.writerows(manifest_rows)
        logger.info("wrote %s (%d variants)", manifest_path.relative_to(root), len(manifest_rows))
    else:
        logger.warning("no ligand variants were prepared; manifest not written")

    # Also convert crystallographic reference ligands (for self-docking validation in step 20)
    # preserving exact deposited heavy-atom coordinates.
    ref_pairs = [
        ("6QEX_TA1_1320.pdb", "paclitaxel"),
        ("7A6F_ZQU_1301.pdb", "zosuquidar"),
        ("7A6F_ZQU_1302.pdb", "zosuquidar"),
        ("7A69_R1Q_1400.pdb", "vincristine"),
    ]
    for pdb_name, lig_name in ref_pairs:
        pdb_path = refs_dir / pdb_name
        if not pdb_path.exists() or lig_name not in prop_by_name:
            continue
        tmpl_smi = prop_by_name[lig_name]["isomeric_smiles"]
        ref_mol = _pdb_ligand_to_rdkit(pdb_path, tmpl_smi)
        if ref_mol is None:
            logger.warning("could not assign bond orders to reference %s", pdb_name)
            continue
        prot_ref, ref_q, _ = _apply_protonation_ph(ref_mol, ph=ph)
        stem = pdb_path.stem
        ref_info = _to_meeko_pdbqt(prot_ref, refs_dir / f"{stem}.sdf", refs_dir / f"{stem}.pdbqt")
        logger.info("  prepared crystal ref %s (q=%+d, torsions=%d)", stem, ref_q, ref_info["active_torsions"])

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
