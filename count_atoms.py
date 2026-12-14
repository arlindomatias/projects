import sys
from pathlib import Path

REAL_ELEMENTS = {
    "HE", "LI", "BE", "B", "C", "N", "O", "F", "NE", "MG", "AL",
    "SI", "P", "S", "CL", "AR", "K", "CA", "SC", "TI", "V", "CR", "MN", "FE",
    "CO", "NI", "CU", "ZN", "GA", "GE", "AS", "SE", "BR", "KR", "RB", "SR",
    "Y", "ZR", "NB", "MO", "TC", "RU", "RH", "PD", "AG", "CD", "IN", "SN",
    "SB", "TE", "I", "XE", "NA",
}
REAL_ELEMENTS_1 = {"B", "C", "N", "O", "F", "P", "S", "K", "V", "Y", "I"}

def count_atoms(pdb_path: Path):
    count = 0
    with open(pdb_path, "r") as f:
        for line in f:
            if not line.startswith(("ATOM", "HETATM")):
                continue
            
            # Primary: standard PDB element column (cols 77-78)
            raw = line[76:78].strip().upper() if len(line) >= 78 else ""
            alpha = "".join(c for c in raw if c.isalpha())[:2]
            elem = alpha if (alpha in REAL_ELEMENTS or alpha in REAL_ELEMENTS_1) else ""
            
            if not elem:
                name_field = line[12:16] if len(line) >= 16 else ""
                for ch in name_field:
                    if ch.isalpha():
                        elem = ch.upper()
                        break
                    
            if elem not in REAL_ELEMENTS and elem not in REAL_ELEMENTS_1:
                continue
            
            if elem == "H":
                continue
                
            count += 1
    return count

if __name__ == "__main__":
    path1 = Path("docking/data/prepared/receptor/refs/6QEX_TA1.pdb")
    path2 = Path("docking/data/docking/validation_6QEX_TA1.pdb")
    
    print(f"6QEX_TA1.pdb: {count_atoms(path1)}")
    print(f"validation_6QEX_TA1.pdb: {count_atoms(path2)}")
