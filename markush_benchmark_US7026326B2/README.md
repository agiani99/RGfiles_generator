# Markush extraction benchmark — US7026326B2

## Scope
Patent: US7026326B2, Amgen, *Substituted heterocyclic compounds and methods of use*.

This is a reproducible **first-pass extraction scaffold**, not a legally or chemically
validated Markush parser. The patent uses nested variables (for example Ra–Rk,
Rc and Rd) and the Google Patents text is OCR/HTML-derived. Every candidate must
be checked against the original patent PDF.

## Run
```bash
python -m venv .venv
# Windows:
.venv\\Scripts\\activate
# macOS/Linux:
source .venv/bin/activate

pip install -r requirements.txt
python 01_download_patent.py
python 02_parse_patent.py
python 03_build_three_lists.py
```

## Outputs
- `outputs/description.txt`, `claims.txt`, `abstract.txt`: cleaned source text (subscripts joined, `[CHEM n]` marks structure images).
- `outputs/claims_raw.csv`: the 8 claims, one row each.
- `outputs/markush_definition_candidates.csv`: description lines that define a variable (general or embodiment).
- `outputs/example_headings.csv`: Example 1-31 with compound names.
- `outputs/list1_general_markush.csv`: List 1, general definitions with variable cross-references.
- `outputs/list2_claim_markush.csv`: List 2, claim 1 definitions, dependent-claim restrictions, claim 5 species.
- `outputs/list3_examples.csv`: List 3, example name, OPSIN SMILES, heuristic R3/R4/other substituents.
- `outputs/parse_report.json`: extraction counts.

## Interpretation rules
1. Do not equate every "embodiment" in the description with a claim limitation.
2. Keep the granted claims separate from the published application claims.
3. Preserve nested references and exclusions (e.g. `Rd`, `Rc`, provisos) as a dependency graph.
4. Distinguish a Markush class (`aryl`) from enumerated species (`phenyl`, `naphthyl`) and from actual example substituents (`3-bromophenyl`).
5. Only assign an example substituent to R1/R2/R3/R4 when the patent structure or an unambiguous textual mapping supports it.
6. Retain the source location for every normalized alternative.

## Known limitation
The initial parser is deliberately conservative. It downloads the current Google Patents HTML and
extracts candidate text blocks. It does not yet resolve chemical grammar, parse structure images,
or generate SMILES from patent drawings. Those are the next benchmark milestones.

## Step 4: RG files + TMAP (three levels of identity)
`04_rgfile_and_tmap.py` treats the Markush formula as a congeneric core (pyrimidin-4-one, ring atom 1 = `[n,c]`
so the pyridone examples fit; R1 = the whole R1-R2 amine unit) and writes `outputs/markush_L1_description.rgf`,
`markush_L2_claims.rgf`, `markush_L3_examples.rgf`, `markush_library.csv` and `markush_tmap.html`.
Run it with the tmap2 environment (the Anaconda base has NumPy 2.5, which numba rejects):
`C:\Users\andrea.DESKTOP-26V6UN4\Documents\tmap2\.venv\Scripts\python.exe -X utf8 04_rgfile_and_tmap.py`
The level 1/2 R-group vocabularies are hand-curated from the patent text and must be reviewed.
