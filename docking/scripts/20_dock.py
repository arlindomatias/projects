"""
Step 20 - Molecular Docking.
Runs AutoDock Vina for the specified ligand-site-receptor matrix.
Includes a validation gate for crystallographic poses.
"""
from __future__ import annotations

import argparse
import logging
import subprocess
import sys
from pathlib import Path
from typing import List

from rdkit import Chem
import rdkit.Chem.rdmolops as rdMolOps

from _common import load_yaml, repo_root, setup_logging

ROOT = repo_root()


def _clean_pdb_for_rdkit(pdb_path: Path) -> Path:
    """Truncate ATOM/HETATM lines to standard PDB width (80 cols) so RDKit can parse
    Vina's PDBQT-style output (which has extra atom-type columns beyond col 80).

    Returns the path to a cleaned temporary PDB file.
    """
    import tempfile
    cleaned = []
    with open(pdb_path, "r") as f:
        for line in f:
            if line.startswith(("ATOM", "HETATM")):
                cleaned.append(line[:80])
            else:
                cleaned.append(line.rstrip("\n"))
    tmp = Path(tempfile.mkstemp(suffix=".pdb")[1])
    tmp.write_text("\n".join(cleaned))
    return tmp


def calculate_rmsd(ref_pdb: Path, docked_pdb: Path) -> float:
    """Calculates RMSD between a reference pose and a docked pose.

    Uses RDKit to align and calculate RMSD. Assumes both are the same ligand.
    Returns -1.0 if either file cannot be loaded or compared.
    """
    try:
        ref_mol = Chem.MolFromPDBFile(str(ref_pdb), removeHs=True, sanitize=False)
    except Exception:
        return -1.0

    docked_pdb_clean = _clean_pdb_for_rdkit(docked_pdb)
    try:
        docked_mol = Chem.MolFromPDBFile(str(docked_pdb_clean), removeHs=True, sanitize=False)
    except Exception:
        return -1.0
    finally:
        docked_pdb_clean.unlink(missing_ok=True)

    if not ref_mol or not docked_mol:
        return -1.0

    try:
        Chem.SanitizeMol(ref_mol)
        Chem.SanitizeMol(docked_mol)
    except Exception:
        return -1.0

    ref_mol = Chem.AddHs(ref_mol, addCoords=True)
    docked_mol = Chem.AddHs(docked_mol, addCoords=True)

    try:
        ref_conf = ref_mol.GetConformer()
        docked_conf = docked_mol.GetConformer()
    except Exception:
        return -1.0

    # Best-effort atom-count alignment: only compare if counts match.
    if ref_mol.GetNumAtoms() != docked_mol.GetNumAtoms():
        return -1.0

    rmsd = rdMolOps.RMSD(ref_conf, docked_conf)
    return float(rmsd)


def run_vina(
    receptor_pdbqt: Path,
    ligand_pdbqt: Path,
    center: List[float],
    size: List[float],
    exhaustiveness: int,
    seed: int,
    output_prefix: Path,
    num_modes: int = 20,
    energy_range: float = 4.0,
) -> float:
    """Runs AutoDock Vina and returns the best score."""

    output_prefix = Path(output_prefix)
    out_path = output_prefix.with_suffix(".pdb")

    cmd = [
        "vina",
        "--receptor", str(receptor_pdbqt),
        "--ligand", str(ligand_pdbqt),
        "--center_x", str(center[0]),
        "--center_y", str(center[1]),
        "--center_z", str(center[2]),
        "--size_x", str(size[0]),
        "--size_y", str(size[1]),
        "--size_z", str(size[2]),
        "--exhaustiveness", str(exhaustiveness),
        "--num_modes", str(num_modes),
        "--energy_range", str(energy_range),
        "--out", str(out_path),
        "--seed", str(seed),
    ]

    try:
        subprocess.run(cmd, check=True, capture_output=True, text=True)

        # Parse the score from the pdb file.
        with open(out_path, "r") as f:
            for line in f:
                if "SCORE:" in line:
                    return float(line.split("SCORE:")[1].strip())
            return 0.0
    except subprocess.CalledProcessError as exc:
        logger = logging.getLogger("20_dock")
        logger.error("Vina failed: %s", exc.stderr)
        return float("inf")


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", required=True, help="Path to config.yaml")
    parser.add_argument("--ligand", help="Specific ligand to dock (optional for smoke test)")
    parser.add_argument("--receptor", help="Specific receptor to use (optional for smoke test)")
    parser.add_argument("--site", help="Specific site to use (optional for smoke test)")
    parser.add_argument("--validate", action="store_true", help="Run only validation gate")
    parser.add_argument("--dock", action="store_true", help="Run only full docking matrix")
    args = parser.parse_args()

    logger = setup_logging("20_dock", verbose=True)

    config = load_yaml(args.config)
    boxes_path = ROOT / "data" / "prepared" / "receptor" / "boxes.yaml"
    boxes_config = load_yaml(boxes_path)

    receptors_dir = ROOT / "data" / "prepared" / "receptor"
    ligands_dir = ROOT / "data" / "prepared" / "ligands"
    docking_dir = ROOT / "data" / "docking"
    docking_dir.mkdir(parents=True, exist_ok=True)

    if args.validate:
        logger.info("Running validation gate...")
        for pair in config["validation"]["redock_pairs"]:
            pdb_id = pair["pdb"]
            ligand_id = pair["ligand"]

            if pdb_id == "6QEX":
                site_key = "taxane_site"
            elif pdb_id == "7A6F":
                site_key = "modulator_site"
            elif pdb_id == "7A69":
                site_key = "whole_cavity"
            else:
                site_key = "taxane_site"

            sites = boxes_config.get("sites", {})
            if site_key not in sites:
                logger.error("site %s not found in boxes.yaml", site_key)
                return 1

            box = sites[site_key]
            center = box["center"]
            size = box["size"]

            rec_path = receptors_dir / f"{pdb_id}.pdbqt"
            lig_path = ligands_dir / f"{ligand_id}.pdbqt"
            ref_path = receptors_dir / "refs" / f"{pdb_id}_{ligand_id}.pdb"

            out_path = docking_dir / f"validation_{pdb_id}_{ligand_id}.pdb"

            exhaustiveness_map = config.get("exhaustiveness", {})
            exh = exhaustiveness_map.get(site_key, config.get("exhaustiveness", {}).get("taxane_site", 32))

            score = run_vina(
                rec_path, lig_path, center, size,
                exh, 42,
                out_path, num_modes=1,
            )

            rmsd = calculate_rmsd(ref_path, out_path)
            logger.info("Validating %s with %s (RMSD: %.3f A, Score: %s)", pdb_id, ligand_id, rmsd, score)

            threshold = config["validation"]["rmsd_pass_threshold"]
            if rmsd < 0:
                logger.error(
                    "Validation failed for %s with %s! RMSD calculation failed (returned %.3f)",
                    pdb_id, ligand_id, rmsd,
                )
                sys.exit(1)
            if rmsd > threshold:
                logger.error(
                    "Validation failed for %s with %s! RMSD %.3f A > %s A",
                    pdb_id, ligand_id, rmsd, threshold,
                )
                sys.exit(1)

        pass_file = ROOT / "data" / "prepared" / "validation_passed.txt"
        pass_file.parent.mkdir(parents=True, exist_ok=True)
        with open(pass_file, "w") as f:
            f.write("passed")
        logger.info("Validation gate passed!")
        return 0

    if args.dock:
        logger.info("Running full docking matrix...")

        receptor_ids = [args.receptor] if args.receptor else [
            p for p, spec in config["receptors"].items() if spec.get("dock", True)
        ]
        ligand_ids = [args.ligand] if args.ligand else [
            f.stem for f in ligands_dir.glob("*.pdbqt")
        ]
        site_keys = [args.site] if args.site else ["taxane_site", "modulator_site", "whole_cavity"]

        exhaustiveness_map = config.get("exhaustiveness", {})
        seeds = config.get("seeds", [1])
        num_modes = config.get("num_modes", 20)

        for receptor_id in receptor_ids:
            for ligand_id in ligand_ids:
                for site_key in site_keys:
                    sites = boxes_config.get("sites", {})
                    if site_key not in sites:
                        logger.error("site %s not found in boxes.yaml", site_key)
                        return 1

                    box = sites[site_key]
                    center = box["center"]
                    size = box["size"]

                    rec_path = receptors_dir / f"{receptor_id}.pdbqt"
                    lig_path = ligands_dir / f"{ligand_id}.pdbqt"

                    out_base = docking_dir / f"{receptor_id}_{ligand_id}_{site_key}"

                    best_score = float("inf")
                    for seed in seeds:
                        seed_out_path = out_base.with_name(f"{out_base.name}_{seed}")
                        score = run_vina(
                            rec_path, lig_path, center, size,
                            exhaustiveness_map.get(site_key, 32), seed,
                            seed_out_path, num_modes=num_modes,
                        )
                        if score < best_score:
                            best_score = score

                    logger.info("Done %s_%s_%s (Best Score: %s)", receptor_id, ligand_id, site_key, best_score)
        return 0

    # Smoke test mode
    if args.ligand or args.receptor or args.site:
        logger.info("Running smoke test for %s | %s | %s", args.ligand, args.receptor, args.site)
        # (Implement smoke test logic if needed)
    else:
        logger.info("No arguments provided. Please run via Snakemake.")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
