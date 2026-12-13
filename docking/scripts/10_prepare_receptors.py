#!/usr/bin/env python3
"""Step 10a — clean, align, protonate, and convert ABCB1 receptors to PDBQT.

Reads `config.yaml` and the raw mmCIF structures in `data/raw/pdb/`, then for each
dockable receptor (`dock: true`, i.e. 6QEX, 7A6F, 7A69, 7A65, 7A6C, 7A6E):

  1. Keeps only the declared ABCB1 chain(s) (`keep_chains: [A]`), removing Fab chains.
  2. Aligns every non-primary structure onto 6QEX chain A using shared TMD C-alpha atoms
     (residues 40-370 and 700-1010) so all receptors and ligands share one coordinate frame.
  3. Extracts crystallographic reference ligands (TA1, ZQU, R1Q, R0Z, R1H) in the aligned
     frame for box centering and self-docking RMSD validation.
  4. Assesses residue gaps and missing heavy atoms without fabricating missing loops
     (`fixer.missingResidues = {}`), repairs missing sidechain heavy atoms with PDBFixer,
     and protonates at `ligand_prep.ph` (7.4) with OpenMM `Modeller.addHydrogens`.
  5. Writes cleaned/protonated `.pdb` and AutoDock Vina `.pdbqt` files under
     `data/prepared/receptor/`, plus `boxes.yaml` and `receptor_prep_summary.csv`.

Usage
  python scripts/10_prepare_receptors.py
  python scripts/10_prepare_receptors.py --only 6QEX 7A6F --with-cholesterol
"""

from __future__ import annotations

import argparse
import csv
import io
import re
from pathlib import Path
from typing import Any

import numpy as np
import pdbfixer
import yaml
from Bio.PDB import MMCIFParser, PDBIO, Select, Superimposer
from openmm import app
from scipy.spatial import cKDTree

from _common import load_yaml, repo_root, setup_logging

# Transmembrane domain residue ranges (UniProt P08183) used for rigid superposition.
_TMD_RANGES = ((40, 370), (700, 1010))

# Key ABCB1 cavity residues listed in CLAUDE.md (used to define the whole_cavity box).
_CAVITY_RESIDUES = (
    65, 69, 72, 303, 306, 307, 336, 339, 340, 343,
    725, 728, 732, 759, 978, 986, 987, 990,
)
_WHOLE_CAVITY_PADDING = 4.0  # Angstrom padding added on each side of the cavity bounds

_AROMATIC_RES_ATOMS = {
    "PHE": {"CG", "CD1", "CD2", "CE1", "CE2", "CZ"},
    "TYR": {"CG", "CD1", "CD2", "CE1", "CE2", "CZ"},
    "TRP": {"CG", "CD1", "CD2", "CE2", "CE3", "CZ2", "CZ3", "CH2"},
    "HIS": {"CG", "CD2", "CE1"},
    "HID": {"CG", "CD2", "CE1"},
    "HIE": {"CG", "CD2", "CE1"},
    "HIP": {"CG", "CD2", "CE1"},
}


class _ChainResidueSelect(Select):
    """Selects polymer residues on allowed chains and optional hetero residues."""

    def __init__(self, keep_chains: set[str], keep_het_resnames: set[str] | None = None) -> None:
        self.keep_chains = keep_chains
        self.keep_het_resnames = {r.upper() for r in (keep_het_resnames or set())}

    def accept_chain(self, chain) -> bool:
        return chain.id in self.keep_chains

    def accept_residue(self, residue) -> bool:
        hetflag = residue.id[0]
        if hetflag == " ":
            return True
        return residue.resname.strip().upper() in self.keep_het_resnames


class _SingleHetSelect(Select):
    """Selects a single heteroatom residue by chain, resname, and sequence number."""

    def __init__(self, chain_id: str, resname: str, resseq: int) -> None:
        self.chain_id = chain_id
        self.resname = resname.upper()
        self.resseq = resseq

    def accept_chain(self, chain) -> bool:
        return chain.id == self.chain_id

    def accept_residue(self, residue) -> bool:
        return (
            residue.id[0] != " "
            and residue.resname.strip().upper() == self.resname
            and residue.id[1] == self.resseq
        )


def _is_tmd_residue(resnum: int) -> bool:
    return any(lo <= resnum <= hi for lo, hi in _TMD_RANGES)


def _find_chain_gaps(chain) -> list[tuple[int, int, int]]:
    """Returns (prev_res, next_res, n_missing) for breaks in polymer residue numbering."""
    resnums = [res.id[1] for res in chain if res.id[0] == " "]
    gaps = []
    for i in range(len(resnums) - 1):
        diff = resnums[i + 1] - resnums[i]
        if diff > 1:
            gaps.append((resnums[i], resnums[i + 1], diff - 1))
    return gaps


def _align_to_reference(ref_model, mobile_model, keep_chain: str = "A") -> tuple[int, float]:
    """Superposes `mobile_model` onto `ref_model` using shared TMD C-alpha atoms."""
    ref_ca = {
        res.id[1]: res["CA"]
        for res in ref_model[keep_chain]
        if res.id[0] == " " and "CA" in res and _is_tmd_residue(res.id[1])
    }
    mob_ca = {
        res.id[1]: res["CA"]
        for res in mobile_model[keep_chain]
        if res.id[0] == " " and "CA" in res and _is_tmd_residue(res.id[1])
    }
    common = sorted(set(ref_ca) & set(mob_ca))
    if len(common) < 50:
        raise RuntimeError(f"Only {len(common)} shared TMD C-alpha atoms for superposition")

    sup = Superimposer()
    sup.set_atoms([ref_ca[i] for i in common], [mob_ca[i] for i in common])
    sup.apply(list(mobile_model.get_atoms()))
    return len(common), float(sup.rms)


def _residue_centroid(residue) -> list[float]:
    coords = np.array([atom.coord for atom in residue], dtype=float)
    return [round(float(v), 3) for v in coords.mean(axis=0)]


def _extract_reference_ligands(
    pdb_id: str,
    model,
    ref_resname: str,
    refs_dir: Path,
    keep_chain: str = "A",
) -> list[dict[str, Any]]:
    """Writes each copy of `ref_resname` to `refs_dir` and returns centroid metadata."""
    io_writer = PDBIO()
    io_writer.set_structure(model)
    extracted: list[dict[str, Any]] = []
    matches = [
        res
        for res in model[keep_chain]
        if res.id[0] != " " and res.resname.strip().upper() == ref_resname.upper()
    ]
    for idx, res in enumerate(matches):
        resseq = int(res.id[1])
        out_path = refs_dir / f"{pdb_id}_{ref_resname}_{resseq}.pdb"
        io_writer.save(str(out_path), _SingleHetSelect(keep_chain, ref_resname, resseq))
        if idx == 0:
            alias_path = refs_dir / f"{pdb_id}_{ref_resname}.pdb"
            io_writer.save(str(alias_path), _SingleHetSelect(keep_chain, ref_resname, resseq))
        extracted.append(
            {
                "pdb_id": pdb_id,
                "resname": ref_resname,
                "resseq": resseq,
                "n_atoms": len(list(res)),
                "centroid": _residue_centroid(res),
                "pdb_path": str(out_path),
            }
        )
    return extracted


def _repair_and_protonate_protein(raw_pdb_text: str, ph: float) -> tuple[str, dict[str, Any]]:
    """Repairs missing sidechain heavy atoms (no loop fabrication) and protonates at `ph`."""
    fixer = pdbfixer.PDBFixer(pdbfile=io.StringIO(raw_pdb_text))
    fixer.findMissingResidues()
    unmodeled_loops = {str(k): len(v) for k, v in fixer.missingResidues.items()}
    fixer.missingResidues = {}  # Never fabricate large unmodeled cryo-EM loops

    fixer.findNonstandardResidues()
    nonstandard = [f"{r.name}:{r.id}" for r, _ in fixer.nonstandardResidues]
    fixer.replaceNonstandardResidues()

    fixer.findMissingAtoms()
    rebuilt_atoms = {
        f"{res.name}{res.id}": [atom.name for atom in atoms]
        for res, atoms in fixer.missingAtoms.items()
    }
    rebuilt_terminals = [f"{res.name}{res.id}" for res in fixer.missingTerminals]
    fixer.addMissingAtoms()

    modeller = app.Modeller(fixer.topology, fixer.positions)
    forcefield = app.ForceField("amber14-all.xml", "amber14/tip3pfb.xml")
    variants = modeller.addHydrogens(forcefield, pH=ph)

    titratable_counts: dict[str, int] = {}
    for res, var in zip(modeller.topology.residues(), variants):
        label = var if var else res.name
        if res.name in ("HIS", "HID", "HIE", "HIP", "ASP", "ASH", "GLU", "GLH", "LYS", "LYN", "CYS", "CYM"):
            titratable_counts[label] = titratable_counts.get(label, 0) + 1

    out_buf = io.StringIO()
    app.PDBFile.writeFile(modeller.topology, modeller.positions, out_buf, keepIds=True)
    metadata = {
        "n_rebuilt_residues": len(rebuilt_atoms),
        "n_rebuilt_heavy_atoms": sum(len(v) for v in rebuilt_atoms.values()),
        "n_rebuilt_terminals": len(rebuilt_terminals),
        "nonstandard_replaced": nonstandard,
        "unmodeled_loops_kept_missing": unmodeled_loops,
        "titratable_states": titratable_counts,
        "n_total_atoms": modeller.topology.getNumAtoms(),
    }
    return out_buf.getvalue(), metadata


def _pdb_to_receptor_pdbqt(pdb_path: Path, pdbqt_path: Path) -> int:
    """Converts a protonated PDB receptor into a rigid AutoDock Vina PDBQT file."""
    raw_records: list[tuple[str, str, str, float, float, float, str]] = []
    heavy_coords: list[list[float]] = []
    heavy_elems: list[str] = []

    with pdb_path.open("r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if not (line.startswith("ATOM  ") or line.startswith("HETATM")):
                continue
            atom_name = line[12:16].strip()
            res_name = line[17:20].strip().upper()
            try:
                x = float(line[30:38])
                y = float(line[38:46])
                z = float(line[46:54])
            except ValueError:
                continue
            elem = line[76:78].strip().upper() if len(line) >= 78 else ""
            if not elem:
                elem = re.sub(r"[^A-Za-z]", "", atom_name)[:1].upper()
            raw_records.append((line, atom_name, res_name, x, y, z, elem))
            if elem != "H":
                heavy_coords.append([x, y, z])
                heavy_elems.append(elem)

    heavy_tree = cKDTree(np.asarray(heavy_coords, dtype=float)) if heavy_coords else None
    out_lines: list[str] = []
    serial = 0
    polar_hd_count = 0

    for line, atom_name, res_name, x, y, z, elem in raw_records:
        if elem == "H":
            nearest_elem = ""
            if heavy_tree is not None:
                dist, idx = heavy_tree.query([x, y, z], distance_upper_bound=1.35)
                if dist < 1.35 and idx < len(heavy_elems):
                    nearest_elem = heavy_elems[idx]
            if nearest_elem in ("N", "O", "S"):
                ad4_type = "HD"
                polar_hd_count += 1
            else:
                continue  # Nonpolar hydrogens are united-atom in AD4/Vina PDBQT
        elif elem == "C":
            ad4_type = "A" if atom_name in _AROMATIC_RES_ATOMS.get(res_name, set()) else "C"
        elif elem == "O":
            ad4_type = "OA"
        elif elem == "N":
            ad4_type = "NA" if (res_name in ("HIS", "HID", "HIE") and atom_name in ("ND1", "NE2")) else "N"
        elif elem == "S":
            ad4_type = "SA"
        elif elem == "P":
            ad4_type = "P"
        elif elem in ("F", "CL", "BR", "I", "MG", "ZN", "FE", "CA", "MN"):
            ad4_type = elem.capitalize()
        else:
            ad4_type = "C"

        serial += 1
        prefix = f"{line[:6]}{serial:5d}{line[11:54]}"
        out_lines.append(f"{prefix}  1.00  0.00     0.000 {ad4_type:<2s}\n")

    pdbqt_path.parent.mkdir(parents=True, exist_ok=True)
    pdbqt_path.write_text("".join(out_lines), encoding="utf-8")
    return polar_hd_count


def _compute_whole_cavity_box(model, chain_id: str = "A") -> dict[str, list[float]]:
    """Computes center and size covering the key TMD cavity residues with padding."""
    chain = model[chain_id]
    coords = np.array(
        [atom.coord for resnum in _CAVITY_RESIDUES for atom in chain[resnum]],
        dtype=float,
    )
    mn = coords.min(axis=0)
    mx = coords.max(axis=0)
    center = [round(float(v), 3) for v in ((mn + mx) / 2.0)]
    size = [round(float(v), 2) for v in ((mx - mn) + 2.0 * _WHOLE_CAVITY_PADDING)]
    return {"center": center, "size": size}


def _append_cholesterol_lines(protein_pdb: str, clr_pdb: str) -> str:
    """Appends cholesterol (CLR) heavy+polar lines before END for sensitivity checks."""
    clr_lines = [
        line for line in clr_pdb.splitlines(keepends=True)
        if line.startswith(("ATOM  ", "HETATM"))
    ]
    prot_lines = [
        line for line in protein_pdb.splitlines(keepends=True)
        if not line.startswith("END")
    ]
    return "".join(prot_lines + clr_lines + ["END\n"])


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--config", default="config.yaml")
    parser.add_argument("--raw-dir", default="data/raw/pdb")
    parser.add_argument("--outdir", default="data/prepared/receptor")
    parser.add_argument("--only", nargs="*", metavar="PDB", help="restrict to these dockable PDB IDs")
    parser.add_argument("--with-cholesterol", action="store_true", help="also build CLR-retained variants")
    parser.add_argument("--verbose", action="store_true")
    args = parser.parse_args()

    logger = setup_logging("10_prepare_receptors", verbose=args.verbose)
    root = repo_root()
    cfg = load_yaml(args.config)
    raw_dir = root / args.raw_dir if not Path(args.raw_dir).is_absolute() else Path(args.raw_dir)
    out_dir = root / args.outdir if not Path(args.outdir).is_absolute() else Path(args.outdir)
    refs_dir = out_dir / "refs"
    out_dir.mkdir(parents=True, exist_ok=True)
    refs_dir.mkdir(parents=True, exist_ok=True)

    receptors_cfg: dict[str, dict] = cfg.get("receptors", {})
    dockable = [pdb for pdb, spec in receptors_cfg.items() if spec.get("dock", True)]
    wanted = [p.upper() for p in args.only] if args.only else dockable
    invalid = [p for p in wanted if p not in dockable]
    if invalid:
        logger.error("not dockable or unknown in %s: %s", args.config, ", ".join(invalid))
        return 2

    ph = float(cfg.get("ligand_prep", {}).get("ph", 7.4))
    keep_clr_default = bool(cfg.get("keep_cholesterol", False))
    build_clr_variant = args.with_cholesterol or keep_clr_default

    mmcif_parser = MMCIFParser(QUIET=True)
    primary_pdb = "6QEX"
    primary_struct = mmcif_parser.get_structure(primary_pdb, str(raw_dir / f"{primary_pdb}.cif"))
    primary_model = primary_struct[0]

    summary_rows: list[dict[str, Any]] = []
    ref_records: list[dict[str, Any]] = []

    for pdb_id in wanted:
        spec = receptors_cfg[pdb_id]
        keep_chains = set(spec.get("keep_chains", ["A"]))
        main_chain = sorted(keep_chains)[0]
        logger.info("=== Preparing %s (%s) ===", pdb_id, spec.get("role", ""))

        if pdb_id == primary_pdb:
            struct = primary_struct
            model = primary_model
            n_tmd_ca, align_rmsd = 0, 0.0
        else:
            struct = mmcif_parser.get_structure(pdb_id, str(raw_dir / f"{pdb_id}.cif"))
            model = struct[0]
            n_tmd_ca, align_rmsd = _align_to_reference(primary_model, model, keep_chain=main_chain)
            logger.info("  aligned onto %s (%d TMD CA atoms, RMSD %.2f A)", primary_pdb, n_tmd_ca, align_rmsd)

        gaps = _find_chain_gaps(model[main_chain])
        logger.info("  chain %s gaps: %s", main_chain, gaps)

        ref_lig = spec.get("reference_ligand")
        if ref_lig:
            extracted = _extract_reference_ligands(pdb_id, model, str(ref_lig), refs_dir, keep_chain=main_chain)
            ref_records.extend(extracted)
            for item in extracted:
                logger.info(
                    "  extracted ref %s %d (%d atoms, center %s)",
                    item["resname"], item["resseq"], item["n_atoms"], item["centroid"],
                )

        # Export protein-only chain A for PDBFixer + OpenMM protonation.
        io_writer = PDBIO()
        io_writer.set_structure(model)
        raw_prot_buf = io.StringIO()
        io_writer.save(raw_prot_buf, _ChainResidueSelect(keep_chains, keep_het_resnames=set()))
        protonated_pdb_text, prep_meta = _repair_and_protonate_protein(raw_prot_buf.getvalue(), ph=ph)

        pdb_out = out_dir / f"{pdb_id}.pdb"
        pdbqt_out = out_dir / f"{pdb_id}.pdbqt"
        pdb_out.write_text(protonated_pdb_text, encoding="utf-8")
        polar_hd = _pdb_to_receptor_pdbqt(pdb_out, pdbqt_out)
        logger.info(
            "  rebuilt %d heavy atoms across %d residues; %d total atoms; %d polar HD in %s",
            prep_meta["n_rebuilt_heavy_atoms"],
            prep_meta["n_rebuilt_residues"],
            prep_meta["n_total_atoms"],
            polar_hd,
            pdbqt_out.name,
        )

        if build_clr_variant:
            clr_buf = io.StringIO()
            io_writer.save(clr_buf, _ChainResidueSelect(keep_chains, keep_het_resnames={"CLR"}))
            clr_only_lines = [
                line for line in clr_buf.getvalue().splitlines(keepends=True)
                if line.startswith("HETATM") and line[17:20].strip() == "CLR"
            ]
            clr_pdb_text = _append_cholesterol_lines(protonated_pdb_text, "".join(clr_only_lines))
            clr_pdb_out = out_dir / f"{pdb_id}_with_clr.pdb"
            clr_pdbqt_out = out_dir / f"{pdb_id}_with_clr.pdbqt"
            clr_pdb_out.write_text(clr_pdb_text, encoding="utf-8")
            clr_polar_hd = _pdb_to_receptor_pdbqt(clr_pdb_out, clr_pdbqt_out)
            logger.info("  wrote cholesterol sensitivity variant %s (%d polar HD)", clr_pdbqt_out.name, clr_polar_hd)

        summary_rows.append(
            {
                "pdb_id": pdb_id,
                "role": spec.get("role", ""),
                "kept_chains": ",".join(sorted(keep_chains)),
                "dropped_chains": ",".join(spec.get("fab_chains", [])),
                "aligned_to": primary_pdb if pdb_id != primary_pdb else "reference",
                "tmd_ca_atoms": n_tmd_ca,
                "alignment_rmsd_A": round(align_rmsd, 3),
                "gaps": "; ".join(f"{a}-{b}({n})" for a, b, n in gaps),
                "rebuilt_residues": prep_meta["n_rebuilt_residues"],
                "rebuilt_heavy_atoms": prep_meta["n_rebuilt_heavy_atoms"],
                "rebuilt_terminals": prep_meta["n_rebuilt_terminals"],
                "ph": ph,
                "total_atoms": prep_meta["n_total_atoms"],
                "polar_hd_atoms": polar_hd,
                "titratable_states": "; ".join(f"{k}={v}" for k, v in sorted(prep_meta["titratable_states"].items())),
                "pdb_path": str(pdb_out.relative_to(root)),
                "pdbqt_path": str(pdbqt_out.relative_to(root)),
            }
        )

    summary_path = out_dir / "receptor_prep_summary.csv"
    if summary_rows:
        with summary_path.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(summary_rows[0]))
            writer.writeheader()
            writer.writerows(summary_rows)
        logger.info("wrote %s", summary_path.relative_to(root))
    else:
        logger.warning("no receptors were prepared; summary not written")

    # Build docking boxes using aligned reference ligand centroids and 6QEX cavity bounds.
    sites_cfg = cfg.get("sites", {})
    boxes: dict[str, Any] = {}

    ta1_refs = [r for r in ref_records if r["pdb_id"] == "6QEX" and r["resname"] == "TA1"]
    if ta1_refs:
        boxes["taxane_site"] = {
            "anchor": "6QEX:TA1:1320",
            "center": list(ta1_refs[0]["centroid"]),
            "size": list(sites_cfg.get("taxane_site", {}).get("size", [26, 26, 26])),
        }

    zqu_refs = [r for r in ref_records if r["pdb_id"] == "7A6F" and r["resname"] == "ZQU"]
    if zqu_refs:
        # 7A6F binds two ZQU molecules in the modulator/vestibule pocket (1301 and 1302);
        # use their combined centroid so the 26 A box encloses both crystallographic copies.
        combined = np.mean([r["centroid"] for r in zqu_refs], axis=0)
        boxes["modulator_site"] = {
            "anchor": "7A6F:ZQU:1301+1302",
            "center": [round(float(v), 3) for v in combined],
            "size": list(sites_cfg.get("modulator_site", {}).get("size", [26, 26, 26])),
            "individual_centroids": {str(r["resseq"]): list(r["centroid"]) for r in zqu_refs},
        }

    whole_box = _compute_whole_cavity_box(primary_model, chain_id="A")
    boxes["whole_cavity"] = {
        "anchor": "6QEX_18_cavity_residues",
        "center": whole_box["center"],
        "size": whole_box["size"],
        "padding_A": _WHOLE_CAVITY_PADDING,
    }

    boxes_path = out_dir / "boxes.yaml"
    boxes_data = {"sites": boxes, "reference_ligands": ref_records}
    boxes_path.write_text(yaml.safe_dump(boxes_data, sort_keys=False), encoding="utf-8")
    logger.info("wrote docking boxes to %s", boxes_path.relative_to(root))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
