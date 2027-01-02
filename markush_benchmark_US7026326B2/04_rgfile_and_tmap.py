"""Treat the US7026326B2 Markush formula as a congeneric scaffold and write, at three levels of identity:
  level 1 = general description  (broadest R-group vocabulary, list 1)
  level 2 = claims               (claim-limited vocabulary, list 2; contains level 3)
  level 3 = exemplified compounds (list 3, decomposed onto the core)
one MDL RG file per level (same layout as RGfiles/make_rgfiles.py) plus a TMAP of the enumerated library.

The R-group vocabularies below are hand-curated readings of the patent text (see the
comments), NOT an exhaustive enumeration of the Markush claim. Review them before use.
Core: 2-(R1)-3-(R5)-5-(R3)-6-(R4)-pyrimidin-4-one; ring atom 1 is [n,c] so the pyridone examples fit too.
R1 here is the whole R1-R2 unit (ring + its R2 substituent), attached to the core through R1.
"""
import importlib.util, itertools, math, random, re, sys
from pathlib import Path
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import rdDepictor, rdRGroupDecomposition as rgd

RGDIR = Path(r"C:\Users\andrea.DESKTOP-26V6UN4\Documents\NEMO_AI\act_cliff\RGfiles")
sys.path[:0] = [str(RGDIR)]  # for tmap_scaffolds (legend, palette)


def sub_ctab(smiles):
    """Substituent '[*:n]...' -> ctab with M  APO. Same as make_rgfiles.sub_ctab, but an aromatic N that
    loses its dummy neighbour (imidazol-1-yl, pyrazol-1-yl) keeps an explicit H so it can be kekulized."""
    m = Chem.MolFromSmiles(smiles)
    dummies = [a.GetIdx() for a in m.GetAtoms() if a.GetAtomicNum() == 0]
    if len(dummies) != 1 or len(m.GetAtomWithIdx(dummies[0]).GetNeighbors()) != 1:
        return None
    d = dummies[0]
    att = m.GetAtomWithIdx(d).GetNeighbors()[0].GetIdx()
    rw = Chem.RWMol(m)
    rw.RemoveAtom(d)
    att -= att > d
    if rw.GetAtomWithIdx(att).GetIsAromatic() and rw.GetAtomWithIdx(att).GetSymbol() == "N":
        rw.GetAtomWithIdx(att).SetNumExplicitHs(1)
    mol = rw.GetMol()
    Chem.SanitizeMol(mol)
    rdDepictor.Compute2DCoords(mol)
    lines = Chem.MolToMolBlock(mol).splitlines()[3:]
    lines.insert(lines.index("M  END"), f"M  APO  1 {att + 1:3d}   1")
    return "\n".join(lines)


PATENT_ID = sys.argv[1] if len(sys.argv) > 1 else "US7026326B2"
OUT = Path("outputs") / PATENT_ID; OUT.mkdir(parents=True, exist_ok=True)
_spec_path = Path(__file__).resolve().parent / "specs" / f"{PATENT_ID}.py"
assert _spec_path.exists(), f"no Markush spec for {PATENT_ID}: write {_spec_path}"
_sp = importlib.util.spec_from_file_location("markush_spec", _spec_path)
SPEC = importlib.util.module_from_spec(_sp); _sp.loader.exec_module(SPEC)
CORE_SMARTS, TEMPLATE, POSITIONS = SPEC.CORE_SMARTS, SPEC.TEMPLATE, SPEC.POSITIONS
V2, V1_EXTRA, LAYER_NAMES = SPEC.V2, SPEC.V1_EXTRA, SPEC.LAYER_NAMES
NEST_EXAMPLES = getattr(SPEC, "NEST_EXAMPLES_IN_LEVEL2", True)  # False: level-2 vocabulary is the claim vocabulary only
variant_from_core = getattr(SPEC, "variant_from_core", lambda core_smiles: {})
POS = tuple(POSITIONS)
RDLogger.DisableLog("rdApp.*")
random.seed(42)
BASE_SIZE, EXAMPLE_SIZE = 4, 14  # TMAP point sizes: library vs level-3 example compounds
N_PER_LEVEL = 3000  # sampled compounds for level 1-only and level 2-only (level 3 = all examples)



def canon(pos, frag):
    """Canonical '[*:label]<fragment>' string; H stays 'H'; variant positions stay as given."""
    if frag == "":
        return "H"
    if POSITIONS[pos] is None:
        return frag
    return Chem.MolToSmiles(Chem.MolFromSmiles(f"[*:{POSITIONS[pos]}]{frag}"))


def main():
    # ---- level 3: decompose the exemplified compounds (list 3) onto the core
    core_q = Chem.MolFromSmarts(CORE_SMARTS)
    ex = pd.read_csv(OUT / "list3_examples.csv", dtype=str).fillna("")
    ex = ex[ex.smiles != ""]
    p = rgd.RGroupDecompositionParameters(); p.onlyMatchAtRGroups = True
    dec = rgd.RGroupDecomposition([core_q], p)
    on_core = []
    for r in ex.itertuples():
        if dec.Add(Chem.MolFromSmiles(r.smiles)) >= 0:
            on_core.append(r)
    dec.Process()
    rows3 = dec.GetRGroupsAsRows(asSmiles=True)
    off = sorted(set(ex.example_heading) - {r.example_heading for r in on_core})
    print(f"level 3: {len(on_core)} examples on core; off-core/unparsed: {off}")

    vocab3 = {k: {} for k in POS}   # canonical R-group smiles -> name (= smiles)
    ex_rows = []
    for r, d in zip(on_core, rows3):
        groups = {k: (Chem.MolToSmiles(Chem.MolFromSmiles(d[f"R{lab}"])) if f"R{lab}" in d else "H")
                  for k, lab in POSITIONS.items() if lab is not None}
        groups.update(variant_from_core(d["Core"]))
        for k, s in groups.items():
            vocab3[k][s] = s
        ex_rows.append({"example": r.example_heading, "smiles": Chem.MolToSmiles(Chem.MolFromSmiles(r.smiles)), **groups})

    # ---- enumerate the library (name / canonical-smiles bookkeeping per R-group)
    def lvl_vocab(extra):
        """{position: {canonical R-group: (display name, fragment)}}"""
        out = {}
        for pos in POS:
            out[pos] = {}
            for name, frag in {**V2[pos], **(extra.get(pos, {}))}.items():
                out[pos][canon(pos, frag)] = (name, frag)
        return out

    v2 = lvl_vocab({})
    v1 = lvl_vocab(V1_EXTRA)
    for pos in v2:                       # level 2 contains level 3: add example groups missing from the claim vocabulary
        for s in vocab3[pos]:
            if NEST_EXAMPLES:
                v2[pos].setdefault(s, (s, None))
            v1[pos].setdefault(s, (s, None))

    def frag_of(pos, s, table):
        name, frag = table[pos][s]
        if frag is not None:
            return frag
        if s == "H":
            return ""
        if POSITIONS[pos] is None:
            return s
        m = Chem.MolFromSmiles(s)            # example group: drop the labelled dummy, keep the attachment atom first
        rw = Chem.RWMol(m)
        d = next(a.GetIdx() for a in rw.GetAtoms() if a.GetAtomicNum() == 0)
        att = rw.GetAtomWithIdx(d).GetNeighbors()[0].GetIdx()
        rw.RemoveAtom(d); att -= att > d
        return Chem.MolToSmiles(rw.GetMol(), rootedAtAtom=att)

    def build_smiles(combo, table):
        return TEMPLATE.format(**{p: frag_of(p, c, table) for p, c in zip(POS, combo)}).replace("()", "")

    example_smiles = {e["smiles"] for e in ex_rows}
    positions = POS
    lib = {}                       # canonical smiles -> row
    def add(combo, level):
        smi = build_smiles(combo, v1)
        m = Chem.MolFromSmiles(smi)
        if m is None:
            return
        can = Chem.MolToSmiles(m)
        lib.setdefault(can, {"smiles": can, "level": level, **dict(zip(positions, combo))})

    for e in ex_rows:
        lib[e["smiles"]] = {"smiles": e["smiles"], "level": 3, **{p: e[p] for p in positions}, "example": e["example"]}

    def sample_combos(tables, must_differ_from=None, n=N_PER_LEVEL):
        keys = [list(tables[p]) for p in positions]
        total = math.prod(len(k) for k in keys)
        if total <= 20000:  # small space: enumerate everything, no sampling
            combos = [c for c in itertools.product(*keys)
                      if not (must_differ_from and all(c[i] in must_differ_from[i] for i in range(len(positions))))]
            random.shuffle(combos)
            return combos[:n], total
        seen, out = set(), []
        for _ in range(n * 30):
            c = tuple(random.choice(k) for k in keys)
            if c in seen or (must_differ_from and all(c[i] in must_differ_from[i] for i in range(len(positions)))):
                continue
            seen.add(c); out.append(c)
            if len(out) >= n: break
        return out, total

    c2, tot2 = sample_combos(v2)
    for c in c2:
        if all(c[i] in v2[p] for i, p in enumerate(positions)):
            add(c, 2)
    c1, tot1 = sample_combos(v1, must_differ_from=[set(v2[p]) for p in positions])  # at least one level-1-only group
    for c in c1:
        add(c, 1)
    print(f"virtual space: level-2 vocabulary {tot2:,} combinations, level-1 vocabulary {tot1:,}; sampled library {len(lib)}")

    table = pd.DataFrame(lib.values())
    for p in positions:
        table[p + "_name"] = [v1[p].get(s, (s,))[0] for s in table[p]]
    table = table.sort_values(["level", "smiles"], ascending=[True, True]).reset_index(drop=True)  # level 3 last -> drawn on top
    table.insert(0, "compound_id", [f"MK{i:05d}" for i in range(len(table))])
    table.to_csv(OUT / "markush_library.csv", index=False, encoding="utf-8-sig")
    print(table.level.value_counts().sort_index().to_dict())

    # ---- RG files: one per level, same core, R-group blocks = vocabulary of that level
    core_m = Chem.MolFromSmarts(CORE_SMARTS)
    for a in core_m.GetAtoms():
        if a.GetAtomicNum() == 0 and a.GetAtomMapNum():
            a.SetIntProp("_MolFileRLabel", a.GetAtomMapNum()); a.SetAtomMapNum(0)
    rdDepictor.Compute2DCoords(core_m)
    core_lines = Chem.MolToMolBlock(core_m).splitlines()[3:]

    def write_rgf(path, title, vocab):
        out = ["$MDL REV  1", "$MOL", "$HDR", title, "  RDKit", "", "$END HDR", "$CTAB", *core_lines, "$END CTAB"]
        skipped = 0
        for pos in sorted((p for p in POS if POSITIONS[p] is not None), key=POSITIONS.get):
            blocks = []
            for s, (name, frag) in vocab[pos].items():
                if s == "H":
                    continue
                c = sub_ctab(s)
                blocks.append(c) if c else None
                skipped += c is None
            out += ["$RGP", f"{POSITIONS[pos]:4d}"]
            for b in blocks:
                out += ["$CTAB", b, "$END CTAB"]
            out.append("$END RGP")
        out.append("$END MOL")
        path.write_text("\n".join(out) + "\n", encoding="utf8", newline="\n")
        print(path.name, {p: len(vocab[p]) for p in vocab}, "skipped", skipped)

    v3 = {p: {s: (s, None) for s in vocab3[p]} for p in positions}
    write_rgf(OUT / "markush_L1_description.rgf", f"{PATENT_ID} level 1 general description", v1)
    write_rgf(OUT / "markush_L2_claims.rgf", f"{PATENT_ID} level 2 claims", v2)
    write_rgf(OUT / "markush_L3_examples.rgf", f"{PATENT_ID} level 3 examples", v3)

    # ---- TMAP of the library, coloured by identity level and R-groups (same layout as tmap_scaffolds.py)
    from tmap import TMAP
    from tmap.utils import fingerprints_from_smiles
    from tmap_scaffolds import LEGEND, palette, by_frequency  # noqa: E402

    fps, valid = fingerprints_from_smiles(table.smiles.tolist(), fp_type="morgan", return_valid=True)
    t = table[valid].reset_index(drop=True)
    print(f"fitting TMAP on {len(t)} compounds ...")
    model = TMAP(metric="jaccard", n_neighbors=20, seed=42).fit(fps)
    viz = model.to_tmapviz()
    viz.title = f"{PATENT_ID} Markush library: description / claims / examples"
    viz.add_smiles(t.smiles.tolist())
    LEVEL = {1: "1 description", 2: "2 claims", 3: "3 examples"}
    t["identity_level"] = t.level.map(LEVEL)
    viz.add_color_layout("Identity level", t.identity_level.tolist(), categorical=True,
                         color={"1 description": "#4e79a7", "2 claims": "#f28e2b", "3 examples": "#2ca02c"})
    for label, col in ((LAYER_NAMES[p], p + "_name") for p in positions):
        top = by_frequency(t[col])[:25]
        vals = t[col].where(t[col].isin(top), "Other")
        viz.add_color_layout(label, vals.tolist(), categorical=True, color=palette(by_frequency(vals)))
    t["heavy_atoms"] = [Chem.MolFromSmiles(s).GetNumHeavyAtoms() for s in t.smiles]
    viz.add_color_layout("Heavy atoms", t.heavy_atoms.tolist(), color="viridis")
    viz.add_label("ID", t.compound_id.tolist())
    viz.add_label("Example", t.get("example", pd.Series([""] * len(t))).fillna("").tolist())
    out = Path(viz.write_html(str(OUT / "markush_tmap.html")))
    html = out.read_text(encoding="utf8")
    assert "</body>" in html, "unexpected TMAP page: cannot add the legend"
    # TMAP has no per-point size, so patch its draw calls: the free value channel (w for categorical colour layers,
    # z for continuous ones) carries a 0/1 "level 3" flag that regl-scatterplot maps to a larger point size.
    flag = ",".join("1" if v == 3 else "0" for v in t.level)
    patches = [
        ("const zeroArray = new Float32Array(n);",
         f"const zeroArray = new Float32Array(n);\nconst exFlag = new Float32Array([{flag}]);"),
        ("scatterplot.set({ colorBy: 'valueA', pointColor: cmap });",
         f"scatterplot.set({{ colorBy: 'valueA', pointColor: cmap, sizeBy: 'valueB', pointSize: [{BASE_SIZE}, {EXAMPLE_SIZE}] }});"),
        ("draw({ x, y, z, w: zeroArray }", "draw({ x, y, z, w: exFlag }"),
        ("scatterplot.set({ colorBy: 'valueB', pointColor: mapping.cmap });",
         f"scatterplot.set({{ colorBy: 'valueB', pointColor: mapping.cmap, sizeBy: 'valueA', pointSize: [{BASE_SIZE}, {EXAMPLE_SIZE}] }});"),
        ("draw({ x, y, z: zeroArray, w: mapping.w }", "draw({ x, y, z: exFlag, w: mapping.w }"),
    ]
    for a, b in patches:
        assert a in html, f"TMAP template changed, cannot patch: {a}"
        html = html.replace(a, b, 1)
    out.write_text(html.replace("</body>", LEGEND + "</body>", 1), encoding="utf8")
    print("wrote", out)



if __name__ == "__main__":  # guard: TMAP fingerprinting spawns worker processes that re-import this file
    main()
