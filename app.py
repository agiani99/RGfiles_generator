"""Streamlit app: ChEMBL target -> congeneric series (MCS) -> R-group grid -> RG file.

Run: streamlit run app.py
"""
from pathlib import Path

import streamlit as st

import pipeline as pl

OUT = Path(__file__).resolve().parent / "output"

@st.cache_data(show_spinner="Searching targets…")
def targets(q):
    return pl.resolve_targets(q)


@st.cache_data(show_spinner="Reading ChEMBL activities…")
def activities(tid, f):
    return pl.fetch_activities(tid, include_functional=f)



def main():
    st.set_page_config(page_title="ChEMBL congeneric RG files", layout="wide")
    st.title("ChEMBL target → congeneric series → RG file")

    with st.sidebar:
        query = st.text_input("UniProt ID, ChEMBL target ID or protein name", "CHEMBL2971",
                              help="e.g. O60674, CHEMBL2971, JAK2")
        include_f = st.checkbox("Also include functional (F) assays", value=False)
        min_size = st.slider("Minimum compounds per series", 3, 30, 8)
        max_rows = st.slider("Rows shown in the table", 20, 300, 100, step=20)
        st.caption("Filters: pChEMBL present, assay confidence score 8 or 9, MCS coverage 90→80→70%.")


    if not query.strip():
        st.stop()
    tdf = targets(query)
    if tdf.empty:
        st.warning("No target found.")
        st.stop()
    tdf["label"] = tdf.chembl_id + " · " + tdf.pref_name + " · " + tdf.organism.fillna("?") + " · " + tdf.target_type
    target = tdf.iloc[st.selectbox("Target", range(len(tdf)), format_func=lambda i: tdf.label[i])]

    acts = activities(int(target.tid), include_f)
    if acts.empty:
        st.warning("No qualifying activities for this target (B assays, confidence 8/9, pChEMBL).")
        st.stop()
    series = pl.list_series(acts, min_size)
    st.write(f"**{acts.molregno.nunique()}** compounds, **{len(series)}** candidate series (≥ {min_size} compounds).")
    if series.empty:
        st.stop()

    # --- pre-check: which series can have a scaffold at all (sampled MCS, parallel)
    scan_key = (int(target.tid), include_f, min_size)
    if st.button("Check which series have a scaffold (fast pre-check)"):
        bar = st.progress(0.0, text="Sampled MCS on every series…")
        st.session_state["scan"] = (scan_key, pl.quick_scan(
            acts, series, progress=lambda i, n: bar.progress(i / n, text=f"Sampled MCS {i}/{n} series")))
        bar.empty()
    scanned = "scan" in st.session_state and st.session_state["scan"][0] == scan_key
    if scanned:
        series = st.session_state["scan"][1]
        show_all = st.checkbox("Show all series, including those without a detected scaffold", value=False)
        counts = series.scaffold.value_counts().to_dict()
        st.write(f"Pre-check: **{counts.get('yes', 0)}** with scaffold, {counts.get('unknown', 0)} undecided (timeout), "
                 f"{counts.get('no', 0)} without.")
        if not show_all:
            series = series[series.scaffold != "no"]
        series = series.sort_values(["scaffold", "n_compounds"], ascending=[False, False]).reset_index(drop=True)
        if series.empty:
            st.warning("No series with a scaffold. Lower the minimum size or tick 'show all series'.")
            st.stop()
    mark = {"yes": "✓ ", "unknown": "? ", "no": "✗ "}
    series["label"] = (series.scaffold.map(mark).fillna("") if scanned else "") + (
        series.doc_chembl_id + " / " + series.assay_type + " · " + series.n_compounds.astype(str)
        + " cpds · " + series.year.fillna(0).astype(int).astype(str) + " · " + series.title.fillna("").str.slice(0, 80))
    row = series.iloc[st.selectbox("Series (publication × assay type)", range(len(series)),
                                   format_func=lambda i: series.label[i])]

    key = (int(target.tid), row.doc_chembl_id, row.assay_type, include_f)
    if st.button("Find scaffold and R-groups", type="primary"):
        with st.spinner("MCS and R-group decomposition (can take a minute)…"):
            try:
                st.session_state["res"] = (key, pl.build_series(acts, row.doc_chembl_id, row.assay_type))
            except ValueError as e:
                st.session_state.pop("res", None)
                st.error(str(e))

    if "res" in st.session_state and st.session_state["res"][0] == key:
        res = st.session_state["res"][1]
        m = res["mcs"]
        left, right = st.columns([1, 1])
        left.image(pl.scaffold_uri(res["core"], m["smarts"], 520, 400), caption="Scaffold", use_container_width=True)
        right.write(f"**{len(res['compounds'])}** compounds matched"
                    + (f" ({res['n_unmatched']} did not fit the scaffold)" if res["n_unmatched"] else ""))
        right.write(f"Scaffold: {m['num_atoms']} atoms, {m['scaffold_fraction']:.0%} of the mean molecule, "
                    f"MCS coverage {m['mcs_threshold']:.0%}")
        right.code(m["smarts"], language=None)
        st.markdown(pl.table_html(res, max_rows), unsafe_allow_html=True)

        title = f"{target.chembl_id}_{res['doc']}_{res['assay_type']}"
        text = pl.rgfile(res, title)
        OUT.mkdir(exist_ok=True)
        (OUT / f"{title}.rgf").write_text(text, encoding="utf8", newline="\n")
        st.download_button("Download RG file (.rgf)", text, file_name=f"{title}.rgf", type="primary")
        st.caption(f"Also saved to {OUT / (title + '.rgf')}. Multi-attachment (ring-closing) substituents "
                   "are shown in the table but not written to the RG file.")


if __name__ == "__main__":  # worker processes of quick_scan re-import this file as __mp_main__; skip the UI there
    main()
