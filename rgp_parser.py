"""Parse an MDL RGfile into core + {R-group number: [substituent records]}.

Usage: python -I rgp_parser.py <file.rgf> [grid.png]
"""
import re
import sys
from pathlib import Path
from dataclasses import dataclass, field

from rdkit import Chem
from rdkit.Chem import Draw, rdDepictor


@dataclass
class Sub:
    rgroup: int
    index: int            # 1-based position inside the R-group block
    mol: Chem.Mol         # fragment, dummy atom already removed
    attach_idx: int       # 0-based atom index in `mol` where the core bonds
    smiles: str           # canonical SMILES with attachment atom marked by isotope 99
    raw_smiles: str       # canonical SMILES, no attachment mark


@dataclass
class RGFile:
    header: list
    core_block: str
    core_mol: Chem.Mol
    core_rgroups: dict = field(default_factory=dict)   # core atom idx -> R-group number
    groups: dict = field(default_factory=dict)         # R-group number -> list[Sub]


def _ctab_to_mol(block, title="Structure"):
    mol = Chem.MolFromMolBlock(f"{title}\n  RDKit\n\n{block}",
                               sanitize=False, removeHs=False, strictParsing=False)
    if mol is None:
        return None, None
    try:
        Chem.SanitizeMol(mol)
    except Exception:
        mol.UpdatePropertyCache(strict=False)
    # MDL format: M  APO  <n_entries>  <atom_number>  <attachment_value>
    m = re.search(r"^M  APO\s+\d+\s+(\d+)\s+(\d+)", block, flags=re.MULTILINE)
    attach = int(m.group(1)) - 1 if m else None
    return mol, attach


def _split_blocks(text):
    return re.findall(r"^\$CTAB[^\n]*\r?\n(.*?)^\$END CTAB", text,
                      flags=re.DOTALL | re.MULTILINE)


def _parse_core_rgroups(core_block):
    """Map core atom index -> R-group number from `M  RGP nn a1 r1 a2 r2 ...`."""
    out = {}
    for m in re.finditer(r"^M  RGP\s+\d+\s+(.*)$", core_block, flags=re.MULTILINE):
        nums = [int(x) for x in m.group(1).split()]
        for atom, rnum in zip(nums[0::2], nums[1::2]):
            out[atom - 1] = rnum
    return out


def read_rgfile(path):
    text = Path(path).read_text(encoding="utf-8", errors="replace")

    # Everything before the first top-level "$RGP" is molecule header + core CTAB.
    parts = re.split(r"^\$RGP[^\n]*\r?\n", text, flags=re.MULTILINE)
    head = parts[0]
    hdr = re.search(r"^\$HDR\r?\n(.*?)^\$END HDR", head, flags=re.DOTALL | re.MULTILINE)
    header = hdr.group(1).splitlines() if hdr else []
    core_blocks = _split_blocks(head)
    core_block = core_blocks[0] if core_blocks else ""
    core_mol, _ = _ctab_to_mol(core_block, "Core")
    if core_mol is not None:
        rdDepictor.Compute2DCoords(core_mol)
    core_rgroups = _parse_core_rgroups(core_block)

    groups = {}
    for part in parts[1:]:
        m = re.match(r"\s*(\d+)\s*\r?\n(.*?)^\$END RGP", part, flags=re.DOTALL | re.MULTILINE)
        if not m:
            continue
        num, body = int(m.group(1)), m.group(2)
        subs = []
        for i, block in enumerate(_split_blocks(body), 1):
            mol, attach = _ctab_to_mol(block, f"R{num}-{i}")
            if mol is None:
                continue
            rdDepictor.Compute2DCoords(mol)
            if attach is None or not (0 <= attach < mol.GetNumAtoms()):
                continue
            raw = Chem.MolToSmiles(Chem.RemoveHs(mol))
            marked = Chem.Mol(mol)
            marked.GetAtomWithIdx(attach).SetIsotope(99)
            subs.append(Sub(num, i, mol, attach, Chem.MolToSmiles(marked), raw))
        if subs:
            groups[num] = subs
    return RGFile(header, core_block, core_mol, core_rgroups, groups)


if __name__ == "__main__":
    rg = read_rgfile(sys.argv[1])
    print("header:", rg.header)
    print("core atoms:", rg.core_mol.GetNumAtoms() if rg.core_mol else None)
    print("core R-group atoms:", dict(sorted(rg.core_rgroups.items())))
    for num in sorted(rg.groups):
        subs = rg.groups[num]
        keys = [s.smiles for s in subs]
        print(f"R{num:<3d} blocks={len(subs):2d} unique={len(set(keys)):2d} "
              f"attach_atoms={sorted({s.attach_idx for s in subs})}")
    if len(sys.argv) > 2:
        mols, legends = [rg.core_mol], ["Core"]
        for num in sorted(rg.groups):
            for s in rg.groups[num]:
                mols.append(s.mol)
                legends.append(f"R{num}-{s.index}")
        img = Draw.MolsToGridImage(mols, molsPerRow=8, subImgSize=(200, 170),
                                   legends=legends, useSVG=False)
        img.save(sys.argv[2], dpi=(150, 150))
        print("wrote", sys.argv[2])
