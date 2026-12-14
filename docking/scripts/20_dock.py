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

import numpy as np

from rdkit import Chem

from _common import load_yaml, repo_root, setup_logging

ROOT = repo_root()


def _parse_pdb_coords(pdb_path: Path) -> tuple[np.ndarray, list[str]] | None:
    """Extract heavy-atom ATOM/HETATM coordinates from a PDB or Vina PDBQT file.

    Returns (coords Nx3 array, element symbols list) or None on failure.

    Element determination strategy:
    1. Try the standard PDB element column (cols 77-78, 1-based = line[76:78]).
       Works for reference PDB files and Vina atom types that happen to be valid
       elements (e.g. "C", "N", "O", "S").
    2. Fall back to the atom-name column (cols 13-16, 1-based = line[12:16]).
       Vina PDBQT always puts the base element letter here (" C  ", " O  ", " N  "),
       even when the AutoDock atom type in the last column is "A" (aromatic C),
       "OA" (H-acceptor O), "NA" (H-acceptor N), etc.
    3. Meeko glue atoms (pseudo-atoms for ring flexibility) have name " G  " and
       atom type "G0". Since "G" is not a chemical element, they are skipped.

    H atoms (types H, HD, HS) are excluded; RMSD is computed on heavy atoms only.
    """
    REAL_ELEMENTS = {
        "HE", "LI", "BE", "B", "C", "N", "O", "F", "NE", "MG", "AL",
        "SI", "P", "S", "CL", "AR", "K", "CA", "SC", "TI", "V", "CR", "MN", "FE",
        "CO", "NI", "CU", "ZN", "GA", "GE", "AS", "SE", "BR", "KR", "RB", "SR",
        "Y", "ZR", "NB", "MO", "TC", "RU", "RH", "PD", "AG", "CD", "IN", "SN",
        "SB", "TE", "I", "XE", "NA",
    }
    # Single-letter heavy-atom elements (avoid false-positive check for "H")
    REAL_ELEMENTS_1 = {"B", "C", "N", "O", "F", "P", "S", "K", "V", "Y", "I"}

    coords = []
    elements = []
    try:
        with open(pdb_path, "r") as f:
            for line in f:
                if not line.startswith(("ATOM", "HETATM")):
                    continue
                # PDB standard columns X=31-38, Y=39-46, Z=47-54 (1-based).
                try:
                    x = float(line[30:38])
                    y = float(line[38:46])
                    z = float(line[46:54])
                except (ValueError, IndexError):
                    continue

                # --- element determination ---
                # Primary: standard PDB element column (cols 77-78)
                raw = line[76:78].strip().upper() if len(line) >= 78 else ""
                alpha = "".join(c for c in raw if c.isalpha())[:2]
                elem = alpha if (alpha in REAL_ELEMENTS or alpha in REAL_ELEMENTS_1) else ""

                # Fallback: atom-name column (cols 13-16) when primary fails.
                # Covers AutoDock/Meeko types like "A"→C, "OA"→O, "NA"→N.
                if not elem:
                    name_field = line[12:16] if len(line) >= 16 else ""
                    for ch in name_field:
                        if ch.isalpha():
                            elem = ch.upper()
                            break
                    if elem not in REAL_ELEMENTS and elem not in REAL_ELEMENTS_1:
                        continue  # unknown or Meeko glue atom ("G")

                # Skip hydrogen atoms (types H, HD, HS in PDBQT).
                if elem == "H":
                    continue

                coords.append([x, y, z])
                elements.append(elem)
    except Exception:
        return None

    if not coords:
        return None

    return np.array(coords, dtype=float), elements


def _kabsch_rmsd(P: np.ndarray, Q: np.ndarray) -> float:
    """Calculate RMSD between two Nx3 coordinate arrays using the Kabsch algorithm.

    Assumes P and Q are already atom-aligned (same ordering).
    """
    if P.shape != Q.shape:
        return -1.0

    # Centroids
    Pc = P.mean(axis=0)
    Qc = Q.mean(axis=0)
    Pc_c = P - Pc
    Qc_c = Q - Qc

    # Covariance matrix
    H = Pc_c.T @ Qc_c

    # SVD
    U, S, Vt = np.linalg.svd(H)

    # Rotation matrix (with reflection correction)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    D = np.diag([1.0, 1.0, d])
    R = U @ D @ Vt

    # Rotate P and compute RMSD
    P_rot = Pc_c @ R
    diff = P_rot - Qc_c
    rmsd = np.sqrt(np.mean(np.sum(diff ** 2, axis=1)))
    return float(rmsd)


def calculate_rmsd(ref_pdb: Path, docked_pdb: Path) -> float:
    """Calculates RMSD between a reference pose and a docked pose.

    Parses PDB coordinates directly and uses the Kabsch algorithm for optimal
    superposition. Avoids RDKit's MolFromPDBFile which crashes (C++ abort) on
    Vina's PDBQT-style output (extra columns, non-standard atom types).
    Returns -1.0 if either file cannot be parsed or compared.
    """
    ref_result = _parse_pdb_coords(ref_pdb)
    dock_result = _parse_pdb_coords(docked_pdb)

    if ref_result is None or dock_result is None:
        return -1.0

    ref_coords, ref_elems = ref_result
    dock_coords, dock_elems = dock_result

    # Atom-count must match for a valid comparison.
    if ref_coords.shape[0] != dock_coords.shape[0]:
        return -1.0

    return _kabsch_rmsd(ref_coords, dock_coords)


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
