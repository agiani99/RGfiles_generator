"""ChEMBL target -> congeneric series -> MCS scaffold -> R-group table -> RG file.

No Streamlit in here so it can be tested from a script.
"""
import base64
import os
import re
import sqlite3
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from functools import lru_cache
from pathlib import Path

import pandas as pd
from rdkit import Chem
from rdkit.Geometry import Point2D
from rdkit.Chem import rdDepictor
from rdkit.Chem.Draw import rdMolDraw2D
from rdkit.Chem import rdRGroupDecomposition as rdRGD

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))  # prep_updated.py lives one level up
import prep_updated  # noqa: E402
from prep_updated import DEFAULT_DB, find_mcs_scaffold  # noqa: E402
from rgp_parser import Sub  # noqa: E402
from rgp_writer import rgfile_text  # noqa: E402

MCS_SAMPLE = 120
UNIPROT = re.compile(r"[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2}")


def _query(sql, params=()):
    # read-only so the app can never modify the ChEMBL file
    with sqlite3.connect(f"file:{DEFAULT_DB}?mode=ro", uri=True) as con:
        return pd.read_sql_query(sql, con, params=params)


def resolve_targets(text):
    """UniProt accession, ChEMBL target id, or (part of) a protein name -> candidate targets."""
    q = text.strip()
    base = ("SELECT DISTINCT td.tid, td.chembl_id, td.pref_name, td.organism, td.target_type "
            "FROM target_dictionary td ")
    if re.fullmatch(r"CHEMBL\d+", q, re.I):
        return _query(base + "WHERE td.chembl_id = ?", (q.upper(),))
    if UNIPROT.fullmatch(q.upper()):
        return _query(base + "JOIN target_components tc ON tc.tid = td.tid "
                      "JOIN component_sequences cs ON cs.component_id = tc.component_id "
                      "WHERE cs.accession = ?", (q.upper(),))
    return _query(base + "WHERE td.pref_name LIKE ? ORDER BY td.target_type DESC, td.pref_name LIMIT 50",
                  (f"%{q}%",))


def fetch_activities(tid, include_functional=False, confidence=(8, 9)):
    """pChEMBL activities of one target; B assays (plus F when asked), confidence 8/9."""
    types = ("B", "F") if include_functional else ("B",)
    sql = f"""
    SELECT md.molregno, md.chembl_id AS compound_chembl_id, cs.canonical_smiles,
           d.chembl_id AS doc_chembl_id, d.year, d.journal, d.title,
           s.assay_type, act.pchembl_value
    FROM activities act
    JOIN assays s ON s.assay_id = act.assay_id
    JOIN molecule_dictionary md ON md.molregno = act.molregno
    JOIN compound_structures cs ON cs.molregno = act.molregno
    JOIN docs d ON d.doc_id = act.doc_id
    WHERE s.tid = ? AND act.pchembl_value IS NOT NULL AND cs.canonical_smiles IS NOT NULL
      AND s.assay_type IN ({",".join("?" * len(types))})
      AND s.confidence_score IN ({",".join("?" * len(confidence))})
    """
    return _query(sql, (tid, *types, *confidence))


def list_series(df, min_size):
    """One candidate series per publication x assay type."""
    g = df.groupby(["doc_chembl_id", "assay_type"])
    out = g.agg(n_compounds=("molregno", "nunique"), year=("year", "first"),
                journal=("journal", "first"), title=("title", "first")).reset_index()
    return out[out.n_compounds >= min_size].sort_values("n_compounds", ascending=False).reset_index(drop=True)


QUICK_SAMPLE, QUICK_TIMEOUT = 15, 5  # compounds per series / seconds per MCS attempt in the pre-check


def _init_worker():
    prep_updated.MCS_TIMEOUT = QUICK_TIMEOUT  # find_mcs_scaffold reads this global at call time


def _quick_one(job):
    key, smiles = job
    mols = [m for m in map(Chem.MolFromSmiles, smiles) if m is not None]
    mols = mols[::max(1, len(mols) // QUICK_SAMPLE)][:QUICK_SAMPLE]
    try:
        r = find_mcs_scaffold(mols)
    except Exception:
        r = None
    if not r:
        return key, "no", 0.0
    if r["mcs_canceled"]:
        return key, "unknown", r["scaffold_fraction"]  # timed out: neither confirmed nor ruled out
    ok = r["num_atoms"] >= 7 and r["scaffold_fraction"] >= 0.60  # same QC as build_series
    return key, "yes" if ok else "no", r["scaffold_fraction"]


def quick_scan(df, series, progress=None):
    """Cheap pre-check: MCS on a small sample of every candidate series, in parallel.

    Adds a `scaffold` column (yes / unknown / no) and `fraction`. A 'yes' is a good sign, not a guarantee:
    the full MCS in build_series may still fail. 'no' on a sample can in rare cases hide a scaffold
    that only the whole set shows; tick 'show all series' to try those anyway.
    """
    jobs = [((r.doc_chembl_id, r.assay_type),
             sorted(df[(df.doc_chembl_id == r.doc_chembl_id) & (df.assay_type == r.assay_type)]
                    .canonical_smiles.unique())) for r in series.itertuples()]
    out = {}
    with ProcessPoolExecutor(max_workers=min(8, os.cpu_count() or 2), initializer=_init_worker) as ex:
        for i, f in enumerate(as_completed([ex.submit(_quick_one, j) for j in jobs]), 1):
            key, verdict, frac = f.result()
            out[key] = (verdict, frac)
            if progress:
                progress(i, len(jobs))
    res = series.copy()
    keys = list(zip(res.doc_chembl_id, res.assay_type))
    res["scaffold"] = [out[k][0] for k in keys]
    res["fraction"] = [out[k][1] for k in keys]
    return res


def _frag_to_sub(frag, num):
    """RGD fragment ([*:n] dummy) -> Sub with the dummy removed; None for H or multi-attachment."""
    dummies = [a.GetIdx() for a in frag.GetAtoms() if a.GetAtomicNum() == 0]
    if len(dummies) != 1:
        return None
    d = dummies[0]
    nbrs = frag.GetAtomWithIdx(d).GetNeighbors()
    if len(nbrs) != 1 or (nbrs[0].GetAtomicNum() == 1 and frag.GetNumAtoms() == 2):
        return None
    att = nbrs[0].GetIdx()
    rw = Chem.RWMol(frag)
    rw.RemoveAtom(d)
    att -= att > d
    mol = rw.GetMol()
    Chem.SanitizeMol(mol)
    rdDepictor.Compute2DCoords(mol)
    smi = Chem.MolToSmiles(mol)
    marked = Chem.Mol(mol)
    marked.GetAtomWithIdx(att).SetIsotope(99)
    return Sub(num, 0, mol, att, Chem.MolToSmiles(marked), smi)


def build_series(df, doc, assay_type):
    """MCS + R-group decomposition for one series. Returns a dict, or raises ValueError."""
    sub = df[(df.doc_chembl_id == doc) & (df.assay_type == assay_type)]
    # median pChEMBL per compound across duplicate measurements
    comps = (sub.groupby(["molregno", "compound_chembl_id", "canonical_smiles"])
             .pchembl_value.median().rename("pchembl").reset_index()
             .sort_values("compound_chembl_id").reset_index(drop=True))
    mols = [Chem.MolFromSmiles(s) for s in comps.canonical_smiles]
    keep = [i for i, m in enumerate(mols) if m is not None]
    comps, mols = comps.iloc[keep].reset_index(drop=True), [mols[i] for i in keep]
    # shortcut: MCS on an evenly spaced sample of <=MCS_SAMPLE compounds (a 600-compound MCS can take minutes);
    # the decomposition below still uses every compound. Raise MCS_SAMPLE if scaffolds look too small.
    step = max(1, len(mols) // MCS_SAMPLE)
    mcs = find_mcs_scaffold(mols[::step])  # 90% -> 80% -> 70% coverage fallback, >=60% of mean atoms
    if not mcs or mcs["mcs_canceled"] or mcs["scaffold_fraction"] < 0.60:
        raise ValueError("No acceptable MCS scaffold (needs >=7 atoms and >=60% of the mean molecule).")
    core = Chem.MolFromSmarts(mcs["smarts"])
    rows, unmatched = rdRGD.RGroupDecompose([core], mols, asSmiles=False, asRows=True,
                                            options=rdRGD.RGroupDecompositionParameters())
    if not rows:
        raise ValueError("R-group decomposition matched no compounds.")
    matched = comps.drop(index=list(unmatched or [])).reset_index(drop=True)
    labels = sorted({k for r in rows for k in r if re.fullmatch(r"R\d+", k)}, key=lambda k: int(k[1:]))
    groups = {}
    for lab in labels:
        seen = {}
        for r in rows:
            s = _frag_to_sub(r[lab], int(lab[1:])) if r.get(lab) is not None else None
            if s and s.smiles not in seen:
                seen[s.smiles] = s
        if seen:
            groups[int(lab[1:])] = [Sub(s.rgroup, i, s.mol, s.attach_idx, s.smiles, s.raw_smiles)
                                    for i, s in enumerate(seen.values(), 1)]
    return {"mcs": mcs, "core": rows[0]["Core"], "rows": rows, "labels": labels, "compounds": matched,
            "groups": groups, "n_unmatched": len(comps) - len(matched), "doc": doc, "assay_type": assay_type}


def rgfile(res, title):
    return rgfile_text(res["core"], res["groups"], title=title)


def _svg(mol, w, h, highlight=()):
    d = rdMolDraw2D.MolDraw2DSVG(w, h)
    d.drawOptions().padding = 0.08
    d.DrawMolecule(mol, highlightAtoms=list(highlight))
    d.FinishDrawing()
    return "data:image/svg+xml;base64," + base64.b64encode(d.GetDrawingText().encode()).decode()


@lru_cache(maxsize=64)
def _query_core(smarts):
    q = Chem.MolFromSmarts(smarts)
    q.UpdatePropertyCache(strict=False)
    Chem.GetSymmSSSR(q)  # SMARTS mols have no ring info; the depiction matcher needs it
    rdDepictor.Compute2DCoords(q)
    return q


def scaffold_uri(core, smarts, w=420, h=320):
    """Labelled core (R1..Rn) drawn in the same orientation as the aligned grid structures."""
    q = _query_core(smarts)
    m = Chem.Mol(core)
    # RGD keeps the query atoms first and appends the R-label dummies, so coordinates can be copied across
    n = q.GetNumAtoms()
    if all(m.GetAtomWithIdx(i).GetAtomicNum() == q.GetAtomWithIdx(i).GetAtomicNum() for i in range(n)):
        pos = q.GetConformer().GetPositions()
        rdDepictor.Compute2DCoords(m, coordMap={i: Point2D(pos[i][0], pos[i][1]) for i in range(n)})
    else:  # order assumption broken: draw independently rather than mislabel
        rdDepictor.Compute2DCoords(m)
    for a in m.GetAtoms():
        if a.GetAtomicNum() == 0 and a.GetAtomMapNum():
            a.SetProp("atomLabel", f"R{a.GetAtomMapNum()}")
            a.SetAtomMapNum(0)
    return _svg(m, w, h)


def aligned_mol(smiles, smarts):
    """Compound with 2D coordinates that put its scaffold atoms on the scaffold's layout; (mol, match)."""
    m = Chem.MolFromSmiles(smiles)
    q = _query_core(smarts)
    match = m.GetSubstructMatch(q)
    if match:
        rdDepictor.GenerateDepictionMatching2DStructure(m, q, refPatt=q)
    else:
        rdDepictor.Compute2DCoords(m)
    return m, match


@lru_cache(maxsize=4096)
def aligned_uri(smiles, smarts, w=200, h=140):
    m, match = aligned_mol(smiles, smarts)
    return _svg(m, w, h, highlight=match)


@lru_cache(maxsize=4096)
def frag_uri(smiles, w=150, h=110):
    """Substituent image; the R-group fragment SMILES carries its [*:n] attachment dummy."""
    m = Chem.MolFromSmiles(smiles)
    if m is None:
        return ""
    for a in m.GetAtoms():
        a.SetAtomMapNum(0)
    rdDepictor.Compute2DCoords(m)
    return _svg(m, w, h)


def table_html(res, max_rows=100):
    """Scaffold-aligned grid: compound id, pChEMBL, structure, one column per non-H R-group."""
    comps, smarts = res["compounds"], res["mcs"]["smarts"]
    order = comps.pchembl.sort_values(ascending=False).index[:max_rows]
    cols = [lab for lab in res["labels"] if int(lab[1:]) in res["groups"]]
    th = "".join(f"<th>{c}</th>" for c in ["Compound", "pChEMBL", "Structure", *cols])
    body = []
    for i in order:
        c, r = comps.iloc[i], res["rows"][i]
        cells = [f'<td><a href="https://www.ebi.ac.uk/chembl/compound_report_card/{c.compound_chembl_id}/" '
                 f'target="_blank">{c.compound_chembl_id}</a></td>', f"<td><b>{c.pchembl:.2f}</b></td>",
                 f'<td><img width="200" height="140" src="{aligned_uri(c.canonical_smiles, smarts)}"/></td>']
        for lab in cols:
            frag = r.get(lab)
            smi = Chem.MolToSmiles(frag) if frag is not None else ""
            is_h = smi.startswith("[H]") and frag.GetNumAtoms() == 2
            cells.append("<td>H</td>" if is_h or not smi else f'<td><img width="150" height="110" src="{frag_uri(smi)}"/></td>')
        body.append(f"<tr>{''.join(cells)}</tr>")
    return ("<style>table.rg{border-collapse:collapse;font-size:13px}table.rg img{max-width:none;background:#fff}table.rg td,table.rg th{border:1px solid #ccc;"
            "padding:2px 6px;text-align:center}table.rg th{position:sticky;top:0;background:#f3f3f3;color:#222}</style>"
            f'<div style="overflow:auto;max-height:700px"><table class="rg"><tr>{th}</tr>{"".join(body)}</table></div>')
