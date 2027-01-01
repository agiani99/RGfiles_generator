#!/usr/bin/env python
"""TMAP map of the ChEMBL congeneric-series scaffolds stored in the RG files, coloured by protein target.

Reads <rgdir>/progress.csv (series with status 'ok'), takes each series' scaffold from its
<rgdir>/rgfiles/<series>.rgf core (R-group positions kept as '*' attachment atoms, stereo removed),
merges identical scaffolds, fingerprints them, fits a TMAP (Jaccard) and writes an HTML map plus a CSV.
Target names and protein families come from the local ChEMBL SQLite file.

Colour layers: protein family (2 levels), main target, median pChEMBL, #targets, #series, scaffold size.
Examples:
  python tmap_scaffolds.py --limit 3000 --out scaffold_map_test.html        # quick test on a random sample
  python tmap_scaffolds.py --out scaffold_map.html                          # everything
"""
import argparse
import re
import sqlite3
import sys
import time
from pathlib import Path

import matplotlib as mpl
import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from tqdm import tqdm

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE)]  # explicit so it also works under python -I
from prep_updated import DEFAULT_DB  # noqa: E402

GRAY = {"Other", "Unclassified", "No class"}
CORE = re.compile(r"\$CTAB\r?\n(.*?)\$END CTAB", re.S)


# Always-visible legend: TMAP keeps its own legend inside a closed side panel, so mirror it into a floating box.
# The copy follows every colour-layer switch (MutationObserver) and scrolls when there are many categories.
LEGEND = """
<style>
#rg-legend{position:fixed;left:16px;bottom:76px;max-width:270px;max-height:46vh;overflow:auto;padding:8px 12px;
  border-radius:10px;font:12px/1.4 system-ui,sans-serif;background:rgba(255,255,255,.93);color:#1d1d1f;
  box-shadow:0 2px 12px rgba(0,0,0,.25);z-index:50;display:none}
[data-theme="dark"] #rg-legend{background:rgba(28,28,32,.93);color:#eee}
#rg-legend-title{font-weight:600;margin-bottom:6px}
#rg-legend .legend-item{display:flex;align-items:center;gap:8px;margin:2px 0}
#rg-legend .legend-swatch{width:12px;height:12px;border-radius:3px;flex:none;border:1px solid rgba(128,128,128,.5)}
#rg-legend .legend-gradient{height:10px;border-radius:4px}
#rg-legend .legend-range{display:flex;justify-content:space-between;margin-top:4px}
</style>
<div id="rg-legend"><div id="rg-legend-title"></div><div id="rg-legend-body"></div></div>
<script>
(function () {
  var st = document.getElementById('legend-title'), sc = document.getElementById('legend-content'),
      box = document.getElementById('rg-legend'), bt = document.getElementById('rg-legend-title'),
      bb = document.getElementById('rg-legend-body');
  if (!st || !sc) return;
  function sync() {
    bt.textContent = st.textContent;
    bb.replaceChildren.apply(bb, Array.prototype.map.call(sc.childNodes, function (n) { return n.cloneNode(true); }));
    box.style.display = bb.childNodes.length ? 'block' : 'none';
  }
  var o = {childList: true, subtree: true, characterData: true};
  new MutationObserver(sync).observe(sc, o);
  new MutationObserver(sync).observe(st, o);
  sync();
})();
</script>
"""


def scaffold_smiles(rgf_path):
    """Core of an RG file as a stereo-free SMILES; attachment points become plain '*'."""
    m = Chem.MolFromMolBlock("x\n\n\n" + CORE.search(Path(rgf_path).read_text(encoding="utf8")).group(1),
                             removeHs=False)
    if m is None:
        return None
    for a in m.GetAtoms():
        a.SetIsotope(0)
        a.SetAtomMapNum(0)
    Chem.RemoveStereochemistry(m)
    return Chem.MolToSmiles(m)


def load_series(rgdir, limit, seed):
    prog = pd.read_csv(rgdir / "progress.csv", dtype=str, keep_default_na=False)
    ok = prog[prog.status == "ok"].drop_duplicates("series_id")
    if limit and limit < len(ok):
        ok = ok.sample(limit, random_state=seed)
    rows, bad = [], 0
    for r in tqdm(ok.itertuples(), total=len(ok), desc="reading RG files", unit="file"):
        try:
            smi = scaffold_smiles(rgdir / "rgfiles" / f"{r.series_id}.rgf")
            pchembl = pd.read_csv(rgdir / "tables" / f"{r.series_id}.csv", usecols=["pchembl"]).pchembl.median()
        except (OSError, AttributeError, ValueError, KeyError):
            smi = None
        if not smi:
            bad += 1
            continue
        rows.append((r.series_id, r.target_chembl_id, smi, pchembl, int(r.n_compounds)))
    if bad:
        print(f"skipped {bad} series whose RG file or table could not be read")
    return pd.DataFrame(rows, columns=["series_id", "target_chembl_id", "scaffold", "pchembl", "n_compounds"])


def target_info(db, ids):
    """Name, organism and two protein-family levels for each target (ChEMBL protein classification)."""
    with sqlite3.connect(f"file:{db}?mode=ro", uri=True) as con:
        con.execute("create temp table t(chembl_id text primary key)")
        con.executemany("insert into t values(?)", [(i,) for i in ids])
        td = pd.read_sql_query(
            "select td.tid, td.chembl_id target_chembl_id, td.pref_name target_name, td.organism "
            "from t join target_dictionary td on td.chembl_id = t.chembl_id", con)
        leaf = pd.read_sql_query(
            "select tc.tid, min(cc.protein_class_id) cid from target_components tc "
            "join component_class cc on cc.component_id = tc.component_id "
            "where tc.tid in (select td.tid from t join target_dictionary td on td.chembl_id = t.chembl_id) "
            "group by tc.tid", con)
        pc = pd.read_sql_query("select protein_class_id, parent_id, pref_name, class_level from protein_classification", con)
    tree = {r.protein_class_id: (r.parent_id, r.pref_name, r.class_level) for r in pc.itertuples()}

    def levels(cid):
        names = {}
        while cid in tree:  # walk up to the root, remembering the name at each level
            cid, name, lvl = tree[cid][0], tree[cid][1], tree[cid][2]
            names[lvl] = name
        return names

    lv = {r.tid: levels(r.cid) for r in leaf.itertuples()}
    td["class_l1"] = [lv.get(t, {}).get(1, "No class") for t in td.tid]
    td["class_l2"] = [lv.get(t, {}).get(2) or lv.get(t, {}).get(1, "No class") for t in td.tid]
    return td.drop(columns="tid")


def mode(s):
    return s.value_counts().index[0]


def palette(cats):
    base = [mpl.colors.to_hex(c) for cm in ("tab20", "tab20b", "tab20c") for c in mpl.colormaps[cm].colors]
    return {c: "#b0b0b0" if c in GRAY else base[i % len(base)] for i, c in enumerate(cats)}


def by_frequency(values):
    return pd.Series(values).value_counts().index.tolist()


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--rgdir", default="CHEMBL_B_RGFILES", help="Output folder of prep_resumable.py")
    ap.add_argument("--db", default=DEFAULT_DB, help="ChEMBL SQLite file")
    ap.add_argument("--out", default="scaffold_map.html")
    ap.add_argument("--limit", type=int, default=0, help="Random sample of this many series (0 = all)")
    ap.add_argument("--fp", default="morgan", help="Fingerprint type of tmap.utils.fingerprints_from_smiles "
                    "(morgan, mhfp, map4, ...)")
    ap.add_argument("--top-targets", type=int, default=25, help="Targets with their own colour in 'Main target'")
    ap.add_argument("--seed", type=int, default=42)
    args = ap.parse_args()

    from tmap import TMAP  # imported here so the helper processes of fingerprints_from_smiles stay light
    from tmap.utils import fingerprints_from_smiles
    RDLogger.DisableLog("rdApp.*")
    t0 = time.time()

    ser = load_series(Path(args.rgdir), args.limit, args.seed)
    ser = ser.merge(target_info(args.db, ser.target_chembl_id.unique()), on="target_chembl_id", how="left")
    ser[["target_name", "class_l1", "class_l2"]] = ser[["target_name", "class_l1", "class_l2"]].fillna("No class")
    print(f"{len(ser)} series, {ser.scaffold.nunique()} distinct scaffolds, {ser.target_chembl_id.nunique()} targets")

    # one point per distinct scaffold; the same scaffold is often profiled on several targets
    g = ser.groupby("scaffold", sort=False)
    sc = pd.DataFrame({
        "n_series": g.size(), "n_targets": g.target_chembl_id.nunique(),
        "main_target": g.target_name.agg(mode), "class_l1": g.class_l1.agg(mode), "class_l2": g.class_l2.agg(mode),
        "targets": g.target_name.agg(lambda s: "; ".join(by_frequency(s)[:5]) + (f" (+{s.nunique() - 5})" if s.nunique() > 5 else "")),
        "series": g.series_id.agg(lambda s: ", ".join(s.iloc[:3])),
        "pchembl_median": g.pchembl.median(), "max_compounds": g.n_compounds.max(),
    }).reset_index()

    fps, valid = fingerprints_from_smiles(sc.scaffold.tolist(), fp_type=args.fp, return_valid=True)
    sc = sc[valid].reset_index(drop=True)
    sc["heavy_atoms"] = [Chem.MolFromSmiles(s).GetNumAtoms() for s in sc.scaffold]  # '*' counts as an atom
    print(f"fitting TMAP on {len(sc)} scaffolds ...")
    model = TMAP(metric="jaccard", n_neighbors=20, seed=args.seed).fit(fps)

    top = by_frequency(ser.target_name)[:args.top_targets]
    sc["main_target_top"] = np.where(sc.main_target.isin(top), sc.main_target, "Other")
    viz = model.to_tmapviz()
    viz.title = "ChEMBL congeneric-series scaffolds"
    viz.add_smiles(sc.scaffold.tolist())
    for name, col in (("Protein family (level 2)", "class_l2"), ("Protein family (level 1)", "class_l1"),
                      ("Main target", "main_target_top")):
        cats = by_frequency(sc[col])
        viz.add_color_layout(name, sc[col].tolist(), categorical=True, color=palette(cats))
    viz.add_color_layout("Median pChEMBL", sc.pchembl_median.tolist(), color="viridis")
    viz.add_color_layout("Number of targets", sc.n_targets.tolist(), color="plasma")
    viz.add_color_layout("Number of series", sc.n_series.tolist(), color="magma")
    viz.add_color_layout("Scaffold atoms", sc.heavy_atoms.tolist(), color="cividis")
    viz.add_label("Targets", sc.targets.tolist())
    viz.add_label("Series", sc.series.tolist())
    out = viz.write_html(args.out)
    html = Path(out).read_text(encoding="utf8")
    assert "</body>" in html, "unexpected TMAP page: cannot add the legend"
    Path(out).write_text(html.replace("</body>", LEGEND + "</body>", 1), encoding="utf8")
    sc.drop(columns="main_target_top").to_csv(Path(out).with_suffix(".csv"), index=False)
    print(f"wrote {out} and {Path(out).with_suffix('.csv')} in {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
