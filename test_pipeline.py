"""Smoke test on the real local ChEMBL: python -I test_pipeline.py  (needs the SQLite file)."""
import sys, tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pipeline as pl
from rgp_parser import read_rgfile

def main():
    # all three kinds of target input must resolve to JAK2
    for q in ("CHEMBL2971", "O60674", "Tyrosine-protein kinase JAK2"):
        assert "CHEMBL2971" in set(pl.resolve_targets(q).chembl_id), q

    acts = pl.fetch_activities(10938)
    assert set(acts.assay_type) == {"B"} and len(acts) > 100
    series = pl.list_series(acts, 8)
    assert len(series), "no series"
    res = None
    for r in series.head(10).itertuples():  # first series that yields an acceptable scaffold
        try:
            res = pl.build_series(acts, r.doc_chembl_id, r.assay_type)
            break
        except ValueError as e:
            print("skip", r.doc_chembl_id, e)
    assert res, "no series gave a scaffold"

    text = pl.rgfile(res, "TEST")
    p = Path(tempfile.mkdtemp()) / "t.rgf"
    p.write_text(text, encoding="utf8")
    rg = read_rgfile(p)  # round trip through the project's own parser
    assert rg.core_mol is not None
    assert {k: len(v) for k, v in rg.groups.items()} == {k: len(v) for k, v in res["groups"].items()}
    assert "<table" in pl.table_html(res, 5) and True

    # alignment: scaffold atoms of any compound sit rigidly on the scaffold layout
    import numpy as np
    smarts = res["mcs"]["smarts"]
    q = pl._query_core(smarts)
    qp = q.GetConformer().GetPositions()
    for smi in res["compounds"].canonical_smiles.head(20):
        m, match = pl.aligned_mol(smi, smarts)
        assert match, smi
        mp = m.GetConformer().GetPositions()[list(match)]
        assert np.allclose(np.linalg.norm(mp[:, None] - mp[None], axis=-1),
                           np.linalg.norm(qp[:, None] - qp[None], axis=-1), atol=0.05), smi
    assert pl.scaffold_uri(res["core"], smarts).startswith("data:image/svg")

    # pre-check agrees with the full run on two known series (one with, one without a scaffold)
    sub = series[series.doc_chembl_id.isin([res["doc"], "CHEMBL3886705"])]
    scan = pl.quick_scan(acts, sub).set_index("doc_chembl_id").scaffold
    print("quick scan:", scan.to_dict())
    assert scan[res["doc"]] == "yes" and scan["CHEMBL3886705"] in ("no", "unknown")
    print("OK", res["doc"], len(res["compounds"]), "compounds,", len(res["groups"]), "R-groups,", res["mcs"]["smarts"])


if __name__ == "__main__":
    main()
