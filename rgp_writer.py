"""Write an MDL RGfile from a core molecule + {rgroup: [Sub, ...]}.

Each `sub` needs two attributes:
    sub.mol         RDKit Mol for the substituent, attachment dummy already removed
    sub.attach_idx  0-based index of the atom in sub.mol that bonds to the core
"""
import re
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import rdDepictor


def _molblock_body(mol):
    """Molblock lines starting at the counts line (title header stripped)."""
    mol = Chem.Mol(mol)
    if mol.GetNumConformers() == 0:
        rdDepictor.Compute2DCoords(mol)
    return Chem.MolToMolBlock(mol, forceV3000=False).splitlines()[3:]


def _sub_block(sub):
    mol = sub.mol
    attach = sub.attach_idx
    if not (0 <= attach < mol.GetNumAtoms()):
        raise ValueError(
            f"attach_idx {attach} is out of range for a molecule with "
            f"{mol.GetNumAtoms()} atoms"
        )

    lines = [ln for ln in _molblock_body(mol) if not ln.startswith("M  APO")]
    end = lines.index("M  END")
    # MDL APO fields: number of entries, 1-based attachment atom, attachment value
    lines.insert(end, f"M  APO  1 {attach + 1:3d}   1")
    return "\n".join(lines)


def rgfile_text(core_mol, groups, title="RGFile"):
    # RDKit adds `V` query lines for R# atoms; the original files do not use them.
    core_lines = [
        ln for ln in _molblock_body(core_mol)
        if not re.match(r"^V\s", ln)
    ]
    if not any(ln.startswith("M  RGP") for ln in core_lines):
        raise ValueError("Core molblock has no M  RGP line; core is not an R-group scaffold")

    out = [
        "$MDL REV  1",
        "$MOL",
        "$HDR",
        title,
        "  RDKit",
        "",
        "$END HDR",
        "$CTAB",
        *core_lines,
        "$END CTAB",
    ]

    for num in sorted(groups, key=int):
        subs = groups[num]
        if not subs:
            continue
        out += ["$RGP", f"{int(num):4d}"]
        for sub in subs:
            out += ["$CTAB", _sub_block(sub), "$END CTAB"]
        out.append("$END RGP")

    out.append("$END MOL")
    return "\n".join(out) + "\n"


def write_rgfile(path, core_mol, groups, title="RGFile"):
    text = rgfile_text(core_mol, groups, title=title)
    Path(path).write_text(text, encoding="utf8", newline="\n")
    return text
