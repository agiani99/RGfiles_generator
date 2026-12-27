#!/usr/bin/env python
"""Extract ChEMBL lead-optimization congeneric series using RDKit MCS scaffolds.

The pipeline follows Greg Landrum's 2026 lead-scaffold approach:
  * identify publication documents with lead-optimization-like assay coverage;
  * remove reference compounds found in >=10 ChEMBL documents;
  * calculate element-specific MCS scaffolds per document/target/assay type;
  * use 90%, then 80% and 70% coverage fallbacks when the MCS is too small;
  * retain cores covering >=60% of the mean molecule atom count;
  * perform R-group decomposition and export compound/activity data.

The ChEMBL-specific adaptation keeps the user's B/F pChEMBL scope and splits
series by target and assay type inside each qualifying publication document.
"""

import argparse
import logging
import sqlite3
import time
from pathlib import Path

import pandas as pd
from rdkit import Chem
from rdkit.Chem import rdFMCS, rdDepictor
from rdkit.Chem import rdRGroupDecomposition as rdRGD

DEFAULT_DB = (
    r"C:\Users\andrea.DESKTOP-26V6UN4\Documents\NEMO_AI\act_cliff\SQLITE"
    r"\chembl_37_sqlite\chembl_37.db"
)
ASSAY_TYPES = ("B", "F")    # only consider binding and functional assays for lead-optimization series
REFERENCE_DOC_LIMIT = 20       # compounds in >=10 docs are references
MCS_THRESHOLDS = (0.90, 0.80, 0.70)
MIN_SCAFFOLD_FRACTION = 0.60
MIN_SCAFFOLD_ATOMS = 7
MCS_TIMEOUT = 120

logging.basicConfig(level=logging.INFO,
                    format="%(asctime)s [%(levelname)s] %(message)s")


def locate_database(path):
    path = Path(path)
    if path.is_file():
        return path
    if path.is_dir():
        candidates = sorted(path.glob("*.db")) + sorted(path.glob("*.sqlite")) + sorted(path.glob("*.sqlite3"))
        if len(candidates) == 1:
            return candidates[0]
        if not candidates:
            raise FileNotFoundError(f"No SQLite database found in {path}")
        raise RuntimeError(f"Multiple databases found: {candidates}; specify one file")
    raise FileNotFoundError(path)


def table_columns(con, table):
    return {r[1] for r in con.execute(f"PRAGMA table_info({table})")}


def check_schema(db_path):
    required = {
        "activities": {"activity_id", "assay_id", "molregno", "doc_id", "pchembl_value"},
        "assays": {"assay_id", "assay_type", "tid"},
        "docs": {"doc_id", "chembl_id", "doc_type", "doi", "title"},
        "molecule_dictionary": {"molregno", "chembl_id"},
        "compound_structures": {"molregno", "canonical_smiles"},
        "target_dictionary": {"tid", "chembl_id", "pref_name", "organism", "target_type"},
    }
    with sqlite3.connect(db_path) as con:
        for table, columns in required.items():
            present = table_columns(con, table)
            missing = columns - present
            if missing:
                raise RuntimeError(f"ChEMBL table {table} is missing columns: {sorted(missing)}")


def extract_qualifying_documents(db_path, min_doc_assays=10,
                                 min_compound_assays=10,
                                 min_each_bat=3):
    """Reproduce the blog's publication/lead-compound document filter.

    A lead compound is local (present in <10 documents), has >10 assays,
    and has >2 assays each of B, A and T types. A qualifying document must
    contain at least one such compound and have >10 distinct assays.
    """
    sql = """
    WITH compound_doc_count AS (
        SELECT molregno, COUNT(DISTINCT doc_id) AS doc_count
        FROM activities
        WHERE doc_id IS NOT NULL
        GROUP BY molregno
    ),
    doc_assays AS (
        SELECT doc_id, COUNT(DISTINCT assay_id) AS n_assays
        FROM activities
        WHERE doc_id IS NOT NULL
        GROUP BY doc_id
    ),
    compound_assays AS (
        SELECT a.doc_id, a.molregno,
               COUNT(DISTINCT a.assay_id) AS n_total,
               COUNT(DISTINCT CASE WHEN s.assay_type='B' THEN a.assay_id END) AS n_b,
               COUNT(DISTINCT CASE WHEN s.assay_type='A' THEN a.assay_id END) AS n_a,
               COUNT(DISTINCT CASE WHEN s.assay_type='T' THEN a.assay_id END) AS n_t
        FROM activities a
        JOIN assays s ON s.assay_id=a.assay_id
        WHERE a.doc_id IS NOT NULL
        GROUP BY a.doc_id, a.molregno
    ),
    lead_compounds AS (
        SELECT ca.doc_id, ca.molregno
        FROM compound_assays ca
        JOIN compound_doc_count cdc ON cdc.molregno=ca.molregno
        WHERE cdc.doc_count < :reference_limit
          AND ca.n_total > :min_compound_assays
          AND ca.n_b >= :min_each_bat
          AND ca.n_a >= :min_each_bat
          AND ca.n_t >= :min_each_bat
    )
    SELECT d.doc_id, d.chembl_id AS doc_chembl_id, d.title, d.doi,
           da.n_assays, COUNT(DISTINCT lc.molregno) AS n_lead_compounds
    FROM docs d
    JOIN doc_assays da ON da.doc_id=d.doc_id
    JOIN lead_compounds lc ON lc.doc_id=d.doc_id
    WHERE d.doc_type='PUBLICATION' AND d.doi IS NOT NULL
      AND da.n_assays > :min_doc_assays
    GROUP BY d.doc_id, d.chembl_id, d.title, d.doi, da.n_assays
    ORDER BY d.chembl_id
    """
    params = {
        "reference_limit": REFERENCE_DOC_LIMIT,
        "min_doc_assays": min_doc_assays,
        "min_compound_assays": min_compound_assays,
        "min_each_bat": min_each_bat,
    }
    with sqlite3.connect(db_path) as con:
        docs = pd.read_sql_query(sql, con, params=params)
    logging.info("Qualifying lead-optimization publication documents: %d", len(docs))
    return docs


def extract_activities(db_path, qualifying_doc_ids=None, all_publications=False):
    sql = """
    WITH compound_doc_count AS (
        SELECT molregno, COUNT(DISTINCT doc_id) AS compound_doc_count
        FROM activities
        WHERE doc_id IS NOT NULL
        GROUP BY molregno
    )
    SELECT
        md.molregno,
        md.chembl_id AS compound_chembl_id,
        cs.canonical_smiles,
        a.assay_id,
        a.chembl_id AS assay_chembl_id,
        a.assay_type,
        a.description AS assay_description,
        a.confidence_score,
        td.chembl_id AS target_chembl_id,
        td.pref_name AS target_name,
        td.organism,
        td.target_type,
        act.doc_id,
        d.chembl_id AS doc_chembl_id,
        d.title AS document_title,
        d.doi,
        act.activity_id,
        act.standard_type,
        act.standard_relation,
        act.standard_value,
        act.standard_units,
        act.pchembl_value,
        act.data_validity_comment,
        act.activity_comment,
        cdc.compound_doc_count
    FROM activities act
    JOIN assays a ON act.assay_id=a.assay_id
    JOIN molecule_dictionary md ON act.molregno=md.molregno
    JOIN compound_structures cs ON md.molregno=cs.molregno
    LEFT JOIN target_dictionary td ON a.tid=td.tid
    LEFT JOIN docs d ON act.doc_id=d.doc_id
    LEFT JOIN compound_doc_count cdc ON cdc.molregno=act.molregno
    WHERE a.assay_type IN ('B','F')
      AND act.pchembl_value IS NOT NULL
      AND cs.canonical_smiles IS NOT NULL
      AND act.doc_id IS NOT NULL
      AND d.doc_type='PUBLICATION' AND d.doi IS NOT NULL
      AND COALESCE(cdc.compound_doc_count, 999999) < :reference_limit
    """
    params = {"reference_limit": REFERENCE_DOC_LIMIT}
    if qualifying_doc_ids is not None:
        ids = [int(x) for x in qualifying_doc_ids]
        if not ids:
            return pd.DataFrame()
        # SQLite has a bound-variable limit on older builds; use a temp table.
        with sqlite3.connect(db_path) as con:
            con.execute("CREATE TEMP TABLE selected_doc_ids (doc_id INTEGER PRIMARY KEY)")
            con.executemany("INSERT INTO selected_doc_ids VALUES (?)", [(x,) for x in ids])
            sql = sql.replace("WHERE a.assay_type", "JOIN selected_doc_ids sd ON sd.doc_id=act.doc_id\n    WHERE a.assay_type")
            df = pd.read_sql_query(sql, con, params=params)
    else:
        with sqlite3.connect(db_path) as con:
            df = pd.read_sql_query(sql, con, params=params)
    logging.info("Retrieved %d B/F pChEMBL activity records", len(df))
    return df


def prepare_molecules(df):
    """Parse structures once per molregno; retain invalid structures for audit."""
    structures = {}
    valid = []
    for row in df[["molregno", "canonical_smiles"]].drop_duplicates("molregno").itertuples(index=False):
        mol = Chem.MolFromSmiles(row.canonical_smiles)
        if mol is not None:
            mol = Chem.RemoveHs(mol)
        structures[row.molregno] = mol
    for molregno, mol in structures.items():
        if mol is None:
            continue
        valid.append(molregno)
    out = df[df.molregno.isin(valid)].copy()
    logging.info("Valid structures: %d / %d unique compounds", len(valid), len(structures))
    return out, structures


def find_mcs_scaffold(mols, thresholds=MCS_THRESHOLDS):
    """Find an element-specific MCS, relaxing coverage only as needed."""
    if len(mols) < 2:
        return None
    mean_atoms = sum(m.GetNumAtoms() for m in mols) / len(mols)
    attempts = []
    for threshold in thresholds:
        t0 = time.time()
        result = rdFMCS.FindMCS(
            mols,
            atomCompare=rdFMCS.AtomCompare.CompareElements,
            bondCompare=rdFMCS.BondCompare.CompareAny,
            ringMatchesRingOnly=True,
            completeRingsOnly=True,
            matchValences=False,
            matchChiralTag=False,
            maximizeBonds=True,
            threshold=threshold,
            timeout=MCS_TIMEOUT,
        )
        elapsed = time.time() - t0
        attempts.append((threshold, result, elapsed))
        if result.canceled:
            logging.warning("MCS timed out at coverage %.2f", threshold)
            continue
        if not result.smartsString or result.numAtoms == 0:
            continue
        fraction = result.numAtoms / mean_atoms if mean_atoms else 0.0
        if result.numAtoms >= MIN_SCAFFOLD_ATOMS and fraction >= MIN_SCAFFOLD_FRACTION:
            return {
                "smarts": result.smartsString,
                "num_atoms": result.numAtoms,
                "mean_molecule_atoms": mean_atoms,
                "scaffold_fraction": fraction,
                "mcs_threshold": threshold,
                "mcs_time_s": elapsed,
                "mcs_canceled": False,
            }
    # Return the most permissive attempt for diagnostics, even if it fails QC.
    for threshold, result, elapsed in reversed(attempts):
        if result.smartsString and result.numAtoms:
            return {
                "smarts": result.smartsString,
                "num_atoms": result.numAtoms,
                "mean_molecule_atoms": mean_atoms,
                "scaffold_fraction": result.numAtoms / mean_atoms if mean_atoms else 0.0,
                "mcs_threshold": threshold,
                "mcs_time_s": elapsed,
                "mcs_canceled": bool(result.canceled),
            }
    return None


def make_series(df, structures, min_series_size):
    """One MCS scaffold per document/target/assay-type chemical series."""
    keys = ["doc_id", "doc_chembl_id", "target_chembl_id", "assay_type"]
    series = []
    for key, group in df.groupby(keys, dropna=False, sort=True):
        compounds = group.drop_duplicates("molregno").sort_values("compound_chembl_id")
        mols, rows = [], []
        for row in compounds.itertuples(index=False):
            mol = structures.get(row.molregno)
            if mol is not None:
                mols.append(mol)
                rows.append(row)
        if len(mols) < min_series_size:
            continue
        mcs = find_mcs_scaffold(mols)
        if not mcs:
            continue
        # Keep rejected candidates in diagnostics, but do not call them lead scaffolds.
        accepted = (not mcs["mcs_canceled"]
                    and mcs["num_atoms"] >= MIN_SCAFFOLD_ATOMS
                    and mcs["scaffold_fraction"] >= MIN_SCAFFOLD_FRACTION)
        if not accepted:
            logging.info("Rejected MCS %s / %s / %s: %d atoms, size fraction %.2f",
                         key[1], key[2], key[3], mcs["num_atoms"], mcs["scaffold_fraction"])
            continue
        series.append((key, group.copy(), compounds, mols, rows, mcs))
    logging.info("Accepted MCS-based congeneric series: %d", len(series))
    return series



def _molblock_ctab(mol, title):
    """Return a V2000 CTAB body (counts through M END) for an RDKit molecule."""
    work = Chem.Mol(mol)
    work.SetProp("_Name", title)
    if work.GetNumConformers() == 0:
        rdDepictor.Compute2DCoords(work)
    block = Chem.MolToMolBlock(work, forceV3000=False)
    lines = block.rstrip().splitlines()
    # MolBlock consists of three header lines followed by the CTAB.
    return "\n".join(lines[3:])


def _rgfile_member(fragment, title):
    """Convert an RDKit R-group fragment (with mapped dummy atom(s)) to CTAB.

    RGD represents attachment sites as mapped dummy atoms. RGfiles represent
    the corresponding real atom(s) using M APO attachment-point properties.
    """
    if fragment is None:
        return None
    rw = Chem.RWMol(Chem.Mol(fragment))
    attachment_atoms = []
    dummy_indices = [a.GetIdx() for a in rw.GetAtoms() if a.GetAtomicNum() == 0]
    if not dummy_indices:
        # A substituent without a dummy attachment marker cannot be connected
        # unambiguously in an RGfile; do not emit a misleading member.
        return None
    # Order attachment points by atom-map number, falling back to atom index.
    dummy_indices.sort(key=lambda i: (rw.GetAtomWithIdx(i).GetAtomMapNum() or 10**6, i))
    for dummy_idx in dummy_indices:
        dummy = rw.GetAtomWithIdx(dummy_idx)
        neighbors = list(dummy.GetNeighbors())
        if len(neighbors) != 1:
            return None
        attachment_atoms.append(neighbors[0].GetIdx())
    for idx in sorted(dummy_indices, reverse=True):
        rw.RemoveAtom(idx)
    # Recalculate indices after dummy removal.
    kept = [i for i in range(fragment.GetNumAtoms()) if i not in set(dummy_indices)]
    old_to_new = {old: new for new, old in enumerate(kept)}
    attachment_atoms = [old_to_new[i] for i in attachment_atoms]
    member = rw.GetMol()
    Chem.SanitizeMol(member)
    if member.GetNumAtoms() == 0:
        return None
    if member.GetNumConformers() == 0:
        rdDepictor.Compute2DCoords(member)
    ctab = _molblock_ctab(member, title)
    # Insert M APO immediately before M END. Format: count, atom index, point no.
    apo = [f"M  APO{len(attachment_atoms):3d}" + "".join(f"{a + 1:4d}{n:4d}" for n, a in enumerate(attachment_atoms, 1))]
    lines = ctab.splitlines()
    try:
        mend = lines.index("M  END")
    except ValueError:
        return None
    lines[mend:mend] = apo
    return "\n".join(lines)


def write_rgfile(core, rg_rows, output_path, series_id):
    """Write a traditional MDL RGfile (.rg) from RDKit R-group decomposition.

    The root is the labelled RGD core. Each distinct R-group substituent found
    in the series is written as a member CTAB in its corresponding $RGP block.
    """
    if not rg_rows:
        return False
    root = Chem.Mol(rg_rows[0].get("Core") or core)
    if root is None:
        return False
    if root.GetNumConformers() == 0:
        rdDepictor.Compute2DCoords(root)
    root_ctab = _molblock_ctab(root, series_id)

    labels = sorted({key for row in rg_rows for key in row if key.startswith("R") and key[1:].isdigit()},
                    key=lambda x: int(x[1:]))
    if not labels:
        logging.warning("%s: no R-group labels found; RGfile not written", series_id)
        return False

    parts = ["$MDL  REV  1", "$MOL", "$HDR", series_id, "$END HDR", "$CTAB",
             root_ctab, "$END CTAB"]
    for label in labels:
        number = int(label[1:])
        members = {}
        for row_idx, row in enumerate(rg_rows, 1):
            frag = row.get(label)
            if frag is None:
                continue
            smiles = Chem.MolToSmiles(frag, isomericSmiles=True)
            if smiles in members:
                continue
            member_ctab = _rgfile_member(frag, f"{label}_member_{len(members)+1}")
            if member_ctab:
                members[smiles] = member_ctab
        if not members:
            continue
        parts.extend(["$RGP", f"{number:4d}"])
        for member_ctab in members.values():
            parts.extend(["$CTAB", member_ctab, "$END CTAB"])
        parts.append("$END RGP")
    parts.append("$END MOL")
    Path(output_path).write_text("\n".join(parts) + "\n", encoding="utf-8")
    return True

def write_series(series, structures, outdir, min_series_size):
    summary = []
    for idx, (key, group, compounds, mols, rows, mcs) in enumerate(series, 1):
        doc_id, doc_chembl_id, target_id, assay_type = key
        series_id = f"SER_{idx:06d}"
        folder = outdir / series_id
        folder.mkdir(parents=True, exist_ok=True)
        core = Chem.MolFromSmarts(mcs["smarts"])
        if core is None:
            logging.warning("%s: could not parse MCS SMARTS", series_id)
            continue

        try:
            rg_rows, unmatched = rdRGD.RGroupDecompose(
                [core], mols, asSmiles=False, asRows=True,
                options=rdRGD.RGroupDecompositionParameters()
            )
        except Exception as exc:
            logging.warning("%s: R-group decomposition failed: %s", series_id, exc)
            continue

        # RDKit reports unmatched input indices separately; preserve the
        # original molecule/metadata correspondence when some structures fail.
        unmatched_set = set(unmatched or [])
        matched_indices = [i for i in range(len(mols)) if i not in unmatched_set]
        matched = [(rows[i], mols[i], rg_rows[j])
                   for j, i in enumerate(matched_indices) if j < len(rg_rows)]
        if len(matched) < min_series_size:
            logging.warning("%s: only %d compounds matched RGD", series_id, len(matched))
            continue

        # Aggregate pChEMBL values per compound within this series.
        activity_agg = (group.groupby("molregno").pchembl_value
                        .agg(pchembl_median="median", pchembl_mean="mean",
                             pchembl_min="min", pchembl_max="max",
                             pchembl_n="count").reset_index())
        rg_records = []
        sdf = Chem.SDWriter(str(folder / "compounds.sdf"))
        for row, mol, rg in matched:
            record = {
                "compound_chembl_id": row.compound_chembl_id,
                "molregno": row.molregno,
                "canonical_smiles": Chem.MolToSmiles(mol, isomericSmiles=True),
                "scaffold_smarts": mcs["smarts"],
            }
            for label, fragment in rg.items():
                record[label] = Chem.MolToSmiles(fragment, isomericSmiles=True) if fragment else ""
            rg_records.append(record)

            mol_out = Chem.Mol(mol)
            mol_out.SetProp("_Name", str(row.compound_chembl_id))
            mol_out.SetProp("CHEMBL_ID", str(row.compound_chembl_id))
            mol_out.SetProp("SERIES_ID", series_id)
            mol_out.SetProp("DOCUMENT_ID", str(doc_chembl_id))
            mol_out.SetProp("TARGET_ID", str(target_id))
            mol_out.SetProp("ASSAY_TYPE", str(assay_type))
            mol_out.SetProp("SCAFFOLD_SMARTS", mcs["smarts"])
            for label, fragment in rg.items():
                mol_out.SetProp(label, Chem.MolToSmiles(fragment, isomericSmiles=True) if fragment else "")
            sdf.write(mol_out)
        sdf.close()

        rg_df = pd.DataFrame(rg_records).merge(activity_agg, on="molregno", how="left")
        rg_df.to_csv(folder / "rgroup_decomposition.csv", index=False)
        group.to_csv(folder / "activities.csv", index=False)

        # Store a query-core MOL/SDF with atom labels supplied by RGD.
        labelled_core = rg_rows[0].get("Core") if rg_rows else None
        if labelled_core is not None:
            labelled_core.SetProp("_Name", series_id)
            Chem.MolToMolFile(labelled_core, str(folder / "core_RGroups.mol"))
            sw = Chem.SDWriter(str(folder / "core_RGroups.sdf"))
            sw.write(labelled_core)
            sw.close()
        else:
            # The SMARTS core is still useful if RGD did not return a labelled core.
            Chem.MolToMolFile(Chem.MolFromSmarts(mcs["smarts"]), str(folder / "core_MCS.mol"))

        # Traditional MDL RGfile: labelled root plus unique R-group members.
        if not write_rgfile(core, [item[2] for item in matched],
                            folder / "RGroupQuery.rg", series_id):
            logging.warning("%s: RGfile export was not possible", series_id)

        first = group.iloc[0]
        summary.append({
            "series_id": series_id,
            "doc_id": doc_id,
            "doc_chembl_id": doc_chembl_id,
            "document_title": first.document_title,
            "doi": first.doi,
            "target_chembl_id": target_id,
            "target_name": first.target_name,
            "organism": first.organism,
            "assay_type": assay_type,
            "n_compounds": len(mols),
            "n_rgd_matched": len(matched),
            "n_activity_records": len(group),
            "median_pchembl": group.pchembl_value.median(),
            "mcs_smarts": mcs["smarts"],
            "mcs_num_atoms": mcs["num_atoms"],
            "mean_molecule_atoms": mcs["mean_molecule_atoms"],
            "scaffold_fraction": mcs["scaffold_fraction"],
            "mcs_coverage_threshold": mcs["mcs_threshold"],
            "mcs_time_s": mcs["mcs_time_s"],
        })
        logging.info("%s: %d compounds; RGD matched %d", series_id, len(mols), len(matched))
    return pd.DataFrame(summary)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--db", default=DEFAULT_DB, help="ChEMBL SQLite file or directory")
    parser.add_argument("--out", default="CHEMBL_LEAD_SCAFFOLDS", help="Output directory")
    parser.add_argument("--min-series", type=int, default=5,
                        help="Minimum unique compounds per document/target/assay series")
    parser.add_argument("--min-doc-assays", type=int, default=10,
                        help="Document must have more than this many distinct assays")
    parser.add_argument("--min-compound-assays", type=int, default=10,
                        help="Lead compound must have more than this many assays")
    parser.add_argument("--min-each-bat", type=int, default=3,
                        help="Lead compound must have at least this many B, A and T assays")
    parser.add_argument("--skip-lead-doc-filter", action="store_true",
                        help="Use all DOI publications with local B/F pChEMBL data; skip strict lead-opt doc qualification")
    args = parser.parse_args()

    db_path = locate_database(args.db)
    check_schema(db_path)
    outdir = Path(args.out)
    outdir.mkdir(parents=True, exist_ok=True)
    logging.info("Database: %s", db_path)

    qualifying_docs = None
    if not args.skip_lead_doc_filter:
        docs = extract_qualifying_documents(
            db_path, args.min_doc_assays, args.min_compound_assays, args.min_each_bat
        )
        docs.to_csv(outdir / "qualifying_lead_opt_documents.csv", index=False)
        qualifying_docs = docs.doc_id.tolist()
        if not qualifying_docs:
            logging.warning("No documents passed the strict lead-opt filter; stopping. "
                            "Try --skip-lead-doc-filter to run the broader document-based analysis.")
            return

    df = extract_activities(db_path, qualifying_docs)
    if df.empty:
        logging.warning("No B/F pChEMBL records found after filtering")
        return
    df, structures = prepare_molecules(df)
    df.to_csv(outdir / "filtered_local_BF_activities.csv", index=False)

    series = make_series(df, structures, args.min_series)
    summary = write_series(series, structures, outdir, args.min_series)
    summary.to_csv(outdir / "series_summary.csv", index=False)
    logging.info("Completed: %d accepted series", len(summary))


if __name__ == "__main__":
    main()
