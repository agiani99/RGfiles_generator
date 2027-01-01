# ChEMBL target → congeneric series → RG file

A Streamlit app that takes a protein target, finds congeneric series in a local ChEMBL 37 SQLite
database, extracts the maximum common substructure (MCS) scaffold of a series, shows the scaffold with
a grid of the compounds and their R-groups, and saves the series as an MDL **RG file** (`.rgf`).
If you wanted rgf files from ChEMBL37 see them [here:](https://zenodo.org/records/25826346).Thesee files can be further analyzed using [TMAP2](https://github.com/afloresep/tmap2) algorithm. 
Be aware to see the tmap2 requirements and dependencies as they are different from RGFiles_generator.
Scaffolds found in ChEMBL can be then visualized through scaffold_map2.html

## Quick start

```powershell

streamlit run app.py
```

1. Enter a **UniProt ID** (`O60674`), a **ChEMBL target ID** (`CHEMBL2971`) or a **protein name** (`JAK2`),
   then pick the target from the list.
2. *(Optional)* click **Check which series have a scaffold (fast pre-check)**. It marks each series
   ✓ / ? / ✗ and hides the ✗ ones.
3. Pick a series (one publication × assay type) and click **Find scaffold and R-groups**.
4. Look at the scaffold and the grid, then **Download RG file (.rgf)**. A copy is also written to `output/`.

![App_screenshot](https://github.com/agiani99/RGfiles_generator/blob/main/Screenshot.png)

## Requirements

- Python 3 with `streamlit` (tested 1.40.1), `rdkit` (tested 2026.09.3) and `pandas`.
- The [ChEMBL 37 SQLite file](https://chembl.gitbook.io/chembl-interface-documentation/downloads). Its path is `DEFAULT_DB` in `../prep_updated.py`; change it there if the
  file moves. The app opens it read-only.
- `../prep_updated.py` must stay one folder up. The app imports `find_mcs_scaffold` and `DEFAULT_DB` from it.

There is no `requirements.txt`. NumPy 2 warning at start-up is noise from the Anaconda
install and does not stop the app.

## What the pipeline does

| Step | Detail |
|---|---|
| Target lookup | ChEMBL ID, UniProt accession (via `component_sequences`) or name (`LIKE`, max 50 hits) |
| Activities | Assay type **B** (tick the box to add **F**), assay confidence score **8 or 9**, pChEMBL present |
| Series | One series per publication (`doc_chembl_id`) × assay type. Minimum size is set in the sidebar |
| pChEMBL | Median per compound across repeated measurements |
| Scaffold | `find_mcs_scaffold`: MCS at 90%, then 80%, then 70% coverage. Accepted if it has ≥ 7 atoms and covers ≥ 60% of the mean molecule |
| R-groups | RDKit `RGroupDecompose` on the MCS scaffold |
| Grid | Scaffold with R1…Rn labels, then a table sorted by pChEMBL: ChEMBL link, structure aligned to the scaffold (scaffold atoms highlighted), one image per R-group |
| Output | `output/<TARGET>_<DOC>_<ASSAY>.rgf` and a download button |

### Fast pre-check

For every candidate series it runs the same MCS on a sample of **15 compounds** with a **5 s** timeout, in
parallel. For JAK2 (241 series) it takes about 1.5–2 minutes.

- ✓ scaffold found, ? timed out (undecided), ✗ no scaffold.
- It is a filter, not a guarantee. The full run can still fail on a ✓ series, and a ✗ can occasionally hide a
  scaffold that only the whole set shows (tick *Show all series* to try those).
- Results live in the browser session only; a new target or a changed minimum size means scanning again.
- if you don't want to run only one target but all CHEMBL DB use command line script "prep_resumable.py". CLI is self exaplnatory for filtering.

## The RG file

An MDL Rgfile with one `$MOL` block:

- the core CTAB with `R#` atoms and an `M  RGP` line mapping each to R1…Rn
- one `$RGP` block per R-group number, holding one `$CTAB` per unique substituent
- each substituent's attachment atom marked with `M  APO`

Hydrogens are left out. **Substituents that bond to the scaffold at two points (ring closures) appear in the
grid but are not written to the file.** The files have no `M  LOG` occurrence rules.

## Files

| File | Role |
|---|---|
| `app.py` | Streamlit UI (everything is in `main()` so worker processes don't re-run it) |
| `pipeline.py` | All logic, no Streamlit: target lookup, SQL, MCS, R-group decomposition, drawing, pre-check |
| `rgp_writer.py` | Writes an RG file from a core molecule and its substituents |
| `rgp_parser.py` | Reads an RG file back (also `python -I rgp_parser.py file.rgf grid.png` to draw it) |
| `test_pipeline.py` | Smoke test against the real database |

## Tests

```powershell
python -I test_pipeline.py
```

It takes about a minute and needs the ChEMBL database. It checks that all three target inputs resolve to JAK2,
builds a series, saves and re-reads the RG file with `rgp_parser`, checks the 2D alignment, and checks the
pre-check against one series that has a scaffold and one that does not.

## Known limits

- **MCS on a sample:** the full MCS runs on at most **120** evenly spaced compounds (`MCS_SAMPLE` in
  `pipeline.py`). The decomposition still uses every compound. Raise it if scaffolds look too small.
- **Unmatched compounds:** some compounds may not fit the scaffold. The app reports how many.
- **Large or diverse series** can take a minute or more and may end with "No acceptable MCS scaffold".
- **Tested on JAK2 only.** The F-assay option and other targets are not tested.
- The RG file was checked by reading it back with RDKit and `rgp_parser`, not with BIOVIA, Marvin or Pipeline Pilot.

