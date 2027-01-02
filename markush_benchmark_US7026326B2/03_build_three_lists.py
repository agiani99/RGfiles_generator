"""Build the three Markush lists from outputs/ of 02_parse_patent.py.

List 1 = general description definitions (+ embodiment restrictions), with variable cross-references.
List 2 = claim limitations: claim 1 variable definitions, dependent-claim restrictions, claim 5 species.
List 3 = substituents of the exemplified compounds: name -> SMILES (OPSIN), then the substituents
         on the central 6-membered ring (aryl = R3 candidate, pyridyl = R4 candidate, rest = R1/R2 region).
         Assignments are heuristic; every row is flagged for review against the structure drawings.
"""
from pathlib import Path
import re
import sys
import pandas as pd
from py2opsin import py2opsin
from rdkit import Chem

PATENT_ID = sys.argv[1] if len(sys.argv) > 1 else "US7026326B2"
OUT = Path("outputs") / PATENT_ID
claims = pd.read_csv(OUT / "claims_raw.csv", dtype=str).fillna("")
defs = pd.read_csv(OUT / "markush_definition_candidates.csv", dtype=str).fillna("")
examples = pd.read_csv(OUT / "example_headings.csv", dtype=str).fillna("")

# ---- List 1
l1 = defs.rename(columns={"definition": "raw_definition"})
l1["is_nested_definition"] = l1["references"].ne("")
l1["reviewer_status"] = "needs_review"
l1.to_csv(OUT / "list1_general_markush.csv", index=False, encoding="utf-8-sig")

# ---- List 2
VAR = re.compile(r"\b(R[0-9a-z]|V|W|X|n)\s+is\s+(.*?)(?=(?:;\s*(?:and\s+)?|,\s+)(?:R[0-9a-z]|V|W|X|n)\s+is\b|$)")
rows = []
for _, c in claims.iterrows():
    num, text = c["claim_number"], c["claim_text"].replace("\r", "")
    sp = re.split(r"(?:selected from|compounds? is|compounds? are):", text)
    if len(sp) > 1:  # species claim: "... selected from: A; B; C." / "... the compound is: A; B; and C."
        names = [re.sub(r"^and\s+", "", n.strip(" .")) for n in sp[1].split(";") if n.strip(" .")]
        rows += [{"claim_number": num, "depends_on_claim": c["depends_on_claim"], "variable": "species",
                  "claim_limited_alternatives": n, "reviewer_status": "needs_review"} for n in names]
    else:
        for m in VAR.finditer(re.sub(r"\s+", " ", text)):
            rows.append({"claim_number": num, "depends_on_claim": c["depends_on_claim"], "variable": m.group(1),
                         "claim_limited_alternatives": m.group(2).strip(" ."), "reviewer_status": "needs_review"})
pd.DataFrame(rows).to_csv(OUT / "list2_claim_markush.csv", index=False, encoding="utf-8-sig")

# ---- List 3
# drop trailing characterisation text ("... quinolinecarbonitrile mp 148-151° C.") and stray spaces around hyphens
clean = examples["compound_name"].str.replace(r"\s+(mp|m\.p\.|MS)\b.*$", "", regex=True).str.replace(r"\s+-", "-", regex=True)
names = clean.str.replace("′", "'").str.replace("″", "''").str.rstrip(".")  # primes -> OPSIN ticks
# Fix typos in the patent names that OPSIN rejects (unbalanced bracket; "hydropyridin-2-one" = pyridin-2(1H)-one).
names = names.str.replace("2-(R)-isopropylamino-methyl)", "2-((R)-isopropylamino-methyl)", regex=False) \
             .str.replace("2-(S)-isopropylamino-methyl)", "2-((S)-isopropylamino-methyl)", regex=False) \
             .str.replace("hydropyridin-2-one", "pyridin-2(1H)-one", regex=False)
examples["name_used_for_opsin"] = names
examples["smiles"] = py2opsin(list(names), output_format="SMILES")
# Fallback for names whose stereo descriptors OPSIN can't place: retry without them and say so.
STEREO = r"\(\d*[RS]\)-?"
examples["name_note"] = ""
for i in examples.index[examples["smiles"] == ""]:
    examples.at[i, "smiles"] = py2opsin(re.sub(STEREO, "", names[i]), output_format="SMILES")
    examples.at[i, "name_note"] = "stereo descriptors dropped to parse" if examples.at[i, "smiles"] else ""

# Heuristic R3/R4 split (aryl + pyridyl on one 6-ring) only makes sense for the US7026326B2 scaffold;
# other patents are decomposed onto their own core in 04_rgfile_and_tmap.py.
res = [{} for _ in examples.index]
if PATENT_ID == "US7026326B2":
    def frag(mol, ring, bond_idx):
        """SMILES of the substituent hanging off `ring` through bond `bond_idx`."""
        b = mol.GetBondWithIdx(bond_idx)
        cut = Chem.FragmentOnBonds(mol, [bond_idx], addDummies=True)
        frags = Chem.GetMolFrags(cut, asMols=False, sanitizeFrags=False)
        out_atom = b.GetBeginAtomIdx() if b.GetEndAtomIdx() in ring else b.GetEndAtomIdx()
        idx = next(f for f in frags if out_atom in f)
        return re.sub(r"\[\d+\*\]", "*", Chem.MolFragmentToSmiles(cut, atomsToUse=list(idx)))

    def classify(mol, atom_idx):
        a = mol.GetAtomWithIdx(atom_idx)
        if not a.GetIsAromatic():
            return "other"
        ring = min((r for r in mol.GetRingInfo().AtomRings() if atom_idx in r), key=len)
        hetero = sum(mol.GetAtomWithIdx(i).GetSymbol() != "C" for i in ring)
        return "aryl" if hetero == 0 else ("pyridyl" if len(ring) == 6 and hetero == 1 else "other")

    res = []
    for smi in examples["smiles"]:
        r = {"R3_candidate_aryl": "", "R4_candidate_pyridyl": "", "R1_R2_and_other_substituents": "", "note": ""}
        mol = Chem.MolFromSmiles(smi) if smi else None
        if mol is None:
            r["note"] = "OPSIN could not parse name"; res.append(r); continue
        best = None
        for ring in mol.GetRingInfo().AtomRings():
            if len(ring) != 6:
                continue
            subs = []
            for bond in mol.GetBonds():
                i, j = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
                if (i in ring) != (j in ring) and not bond.IsInRing():
                    out = j if i in ring else i
                    subs.append((classify(mol, out), frag(mol, ring, bond.GetIdx())))
            kinds = {k for k, _ in subs}
            if {"aryl", "pyridyl"} <= kinds:
                best = subs; break
        if best is None:
            r["note"] = "central ring with aryl+pyridyl not found"
        else:
            r["R3_candidate_aryl"] = " | ".join(s for k, s in best if k == "aryl")
            r["R4_candidate_pyridyl"] = " | ".join(s for k, s in best if k == "pyridyl")
            r["R1_R2_and_other_substituents"] = " | ".join(s for k, s in best if k == "other")
        res.append(r)

l3 = pd.concat([examples, pd.DataFrame(res)], axis=1)
l3["reviewer_status"] = "needs_review"
l3.to_csv(OUT / "list3_examples.csv", index=False, encoding="utf-8-sig")

for n, d in [("list1", l1), ("list2", pd.DataFrame(rows)), ("list3", l3)]:
    print(n, len(d))
assert len(l1) and rows and (l3["smiles"] != "").sum() > 20, "list build produced too little"
