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
import itertools, random, re, sys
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


OUT = Path("outputs"); OUT.mkdir(exist_ok=True)
RDLogger.DisableLog("rdApp.*")
random.seed(42)
BASE_SIZE, EXAMPLE_SIZE = 4, 14  # TMAP point sizes: library vs level-3 example compounds
N_PER_LEVEL = 3000  # sampled compounds for level 1-only and level 2-only (level 3 = all examples)

CORE_SMARTS = "O=c%99c([#0:3])c([#0:4])[n,c]c([#0:1])n%99[#0:5]"
TEMPLATE = "O=c%99c({R3})c({R4}){V}c({R1})n%99{R5}"

# ---- curated vocabularies: name -> SMILES fragment whose first atom attaches to the core
# Level 2 (claims): R3 aryl (Rf/Rd substituents), R4 pyridine/pyrimidine, R1 N-ring with R2 = C1-6 alkyl-Rd, R5 H/alkyl.
# Level 1 only (description): Rc heterocycles on R3/R4, carbocycle/benzo/oxo/S rings for R1, more R5 alkyl-Rd.
V2 = {
    "R3": {"phenyl": "c1ccccc1", "4-chlorophenyl": "c1ccc(Cl)cc1", "3-chlorophenyl": "c1cccc(Cl)c1",
           "3-bromophenyl": "c1cccc(Br)c1", "4-fluorophenyl": "c1ccc(F)cc1", "3-fluorophenyl": "c1cccc(F)c1",
           "3-CF3-phenyl": "c1cccc(C(F)(F)F)c1", "m-tolyl": "c1cccc(C)c1", "p-tolyl": "c1ccc(C)cc1",
           "3-cyclopropylphenyl": "c1cccc(C2CC2)c1", "3-vinylphenyl": "c1cccc(C=C)c1",
           "3,4-dichlorophenyl": "c1ccc(Cl)c(Cl)c1", "4-methoxyphenyl": "c1ccc(OC)cc1",
           "3-cyanophenyl": "c1cccc(C#N)c1", "naphth-2-yl": "c1ccc2ccccc2c1", "naphth-1-yl": "c1cccc2ccccc12"},
    "R4": {"pyridin-4-yl": "c1ccncc1", "pyridin-3-yl": "c1cccnc1", "pyridin-2-yl": "c1ccccn1",
           "pyrimidin-4-yl": "c1ccncn1", "pyrimidin-5-yl": "c1cncnc1", "pyrimidin-2-yl": "c1ncccn1",
           "2-chloropyridin-4-yl": "c1ccnc(Cl)c1", "2-aminopyridin-4-yl": "c1ccnc(N)c1",
           "2-methylpyridin-4-yl": "c1ccnc(C)c1", "2-methoxypyridin-4-yl": "c1ccnc(OC)c1",
           "2-(1-phenylethylamino)pyridin-4-yl": "c1ccnc(NC(C)c2ccccc2)c1"},
    "R1": {"2-(methoxymethyl)pyrrolidin-1-yl": "N1CCCC1COC", "2-(hydroxymethyl)pyrrolidin-1-yl": "N1CCCC1CO",
           "2-(isopropylaminomethyl)pyrrolidin-1-yl": "N1CCCC1CNC(C)C", "2-(aminomethyl)pyrrolidin-1-yl": "N1CCCC1CN",
           "2-(dimethylaminomethyl)pyrrolidin-1-yl": "N1CCCC1CN(C)C", "3-(hydroxymethyl)pyrrolidin-1-yl": "N1CCC(CO)C1",
           "2-(2-hydroxyethyl)pyrrolidin-1-yl": "N1CCCC1CCO", "2-(hydroxymethyl)piperidin-1-yl": "N1CCCCC1CO",
           "3-(hydroxymethyl)piperidin-1-yl": "N1CCCC(CO)C1", "4-(hydroxymethyl)piperidin-1-yl": "N1CCC(CO)CC1",
           "4-(2-hydroxyethyl)piperidin-1-yl": "N1CCC(CCO)CC1", "2-(isopropylaminomethyl)piperidin-1-yl": "N1CCCCC1CNC(C)C",
           "4-(aminomethyl)piperidin-1-yl": "N1CCC(CN)CC1", "2-(methoxymethyl)piperidin-1-yl": "N1CCCCC1COC",
           "2-(hydroxymethyl)azepan-1-yl": "N1CCCCCC1CO", "2-(hydroxymethyl)morpholin-4-yl": "N1CCOC(CO)C1",
           "3-(hydroxymethyl)morpholin-4-yl": "N1CCOCC1CO", "4-(2-hydroxyethyl)piperazin-1-yl": "N1CCN(CCO)CC1",
           "2-(hydroxymethyl)piperazin-1-yl": "N1CCNCC1CO", "4-(2-methoxyethyl)piperazin-1-yl": "N1CCN(CCOC)CC1",
           "1-(2-hydroxypropyl)pyrrolidin-3-yl": "C1CCN(CC(C)O)C1", "1-(2-hydroxy-2-methylpropyl)pyrrolidin-3-yl": "C1CCN(CC(C)(C)O)C1",
           "1-(2-aminoethyl)pyrrolidin-3-yl": "C1CCN(CCN)C1", "1-(2-aminoethyl)pyrrolidin-2-yl": "C1CCCN1CCN",
           "5-(hydroxymethyl)pyrrolidin-3-yl": "C1CNC(CO)C1"},
    "R5": {"H": "", "methyl": "C", "ethyl": "CC", "isopropyl": "C(C)C", "2-hydroxyethyl": "CCO", "benzyl": "Cc1ccccc1"},
    "V": {"N (pyrimidinone)": "n", "CH (pyridone)": "c"},
}
V1_EXTRA = {
    "R3": {"thiophen-2-yl": "c1cccs1", "thiophen-3-yl": "c1ccsc1", "furan-2-yl": "c1ccco1", "pyridin-3-yl (R3)": "c1cccnc1",
           "benzothiophen-2-yl": "c1cc2ccccc2s1", "indol-5-yl": "c1ccc2[nH]ccc2c1", "quinolin-3-yl": "c1cnc2ccccc2c1",
           "3-(pyridin-3-yl)phenyl": "c1cccc(c1)-c1cccnc1", "3-nitrophenyl": "c1cccc([N+](=O)[O-])c1",
           "3-aminophenyl": "c1cccc(N)c1", "4-(dimethylamino)phenyl": "c1ccc(N(C)C)cc1"},
    "R4": {"thiazol-2-yl": "c1nccs1", "pyrazin-2-yl": "c1cnccn1", "thiophen-2-yl (R4)": "c1cccs1", "furan-2-yl (R4)": "c1ccco1",
           "imidazol-1-yl": "n1ccnc1", "pyrazol-4-yl": "c1cn[nH]c1", "quinolin-4-yl": "c1ccnc2ccccc12",
           "pyridazin-4-yl": "c1ccnnc1", "pyrazol-1-yl": "n1cccn1", "oxazol-2-yl": "c1ncco1"},
    "R1": {"2-(hydroxymethyl)cyclohexyl": "C1CCCCC1CO", "2-(aminomethyl)cyclopentyl": "C1CCCC1CN",
           "3-(hydroxymethyl)tetrahydroisoquinolin-2-yl": "N1Cc2ccccc2CC1CO", "5-(hydroxymethyl)pyrrolidin-2-on-1-yl": "N1C(=O)CCC1CO",
           "3-(hydroxymethyl)piperazin-2-on-4-yl": "N1CCNC(=O)C1CO", "2-benzylpyrrolidin-1-yl": "N1CCCC1Cc1ccccc1",
           "4-(2-hydroxyethyl)-1,4-diazepan-1-yl": "N1CCCN(CCO)CC1", "2-(hydroxymethyl)thiomorpholin-4-yl": "N1CCSC(CO)C1",
           "2-(cyanomethyl)pyrrolidin-1-yl": "N1CCCC1CC#N", "2-(carboxymethyl)pyrrolidin-1-yl": "N1CCCC1CC(=O)O",
           "2-(acetamidomethyl)pyrrolidin-1-yl": "N1CCCC1CNC(C)=O", "2-(hydroxymethyl)thiazolidin-3-yl": "N1CCSC1CO"},
    "R5": {"cyclopropylmethyl": "CC1CC1", "2-methoxyethyl": "CCOC", "2-aminoethyl": "CCN", "propargyl": "CC#C"},
}


def canon(n, frag):
    """Canonical '[*:n]<fragment>' string; H stays 'H'."""
    if frag == "":
        return "H"
    if n == "V":
        return frag
    return Chem.MolToSmiles(Chem.MolFromSmiles(f"[*:{n[1:]}]{frag}"))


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

    vocab3 = {k: {} for k in ("R1", "R3", "R4", "R5", "V")}   # canonical R-group smiles -> name (= smiles)
    ex_rows = []
    for r, d in zip(on_core, rows3):
        core_smi = d["Core"]
        v = "n" if "c([*:4])nc" in core_smi else "c"
        groups = {k: Chem.MolToSmiles(Chem.MolFromSmiles(d[k])) if k in d else "H" for k in ("R1", "R3", "R4", "R5")}
        for k, s in groups.items():
            vocab3[k][s] = s
        vocab3["V"][v] = v
        ex_rows.append({"example": r.example_heading, "smiles": Chem.MolToSmiles(Chem.MolFromSmiles(r.smiles)), **groups, "V": v})

    # ---- enumerate the library (name / canonical-smiles bookkeeping per R-group)
    def lvl_vocab(extra):
        """{position: {canonical R-group: (display name, fragment)}}"""
        out = {}
        for pos in ("R1", "R3", "R4", "R5", "V"):
            out[pos] = {}
            for name, frag in {**V2[pos], **(extra.get(pos, {}))}.items():
                out[pos][canon(pos, frag)] = (name, frag)
        return out

    v2 = lvl_vocab({})
    v1 = lvl_vocab(V1_EXTRA)
    for pos in v2:                       # level 2 contains level 3: add example groups missing from the claim vocabulary
        for s in vocab3[pos]:
            v2[pos].setdefault(s, (s, None))
            v1[pos].setdefault(s, (s, None))

    def frag_of(pos, s, table):
        name, frag = table[pos][s]
        if frag is not None:
            return frag
        if s == "H":
            return ""
        if pos == "V":
            return s
        m = Chem.MolFromSmiles(s)            # example group: drop the labelled dummy, keep the attachment atom first
        rw = Chem.RWMol(m)
        d = next(a.GetIdx() for a in rw.GetAtoms() if a.GetAtomicNum() == 0)
        att = rw.GetAtomWithIdx(d).GetNeighbors()[0].GetIdx()
        rw.RemoveAtom(d); att -= att > d
        return Chem.MolToSmiles(rw.GetMol(), rootedAtAtom=att)

    def build_smiles(combo, table):
        return TEMPLATE.format(R1=frag_of("R1", combo[0], table), R3=frag_of("R3", combo[1], table),
                               R4=frag_of("R4", combo[2], table), R5=frag_of("R5", combo[3], table),
                               V=frag_of("V", combo[4], table)).replace("()", "")

    example_smiles = {e["smiles"] for e in ex_rows}
    positions = ("R1", "R3", "R4", "R5", "V")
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
        total = 1
        for k in keys: total *= len(k)
        seen, out = set(), []
        for _ in range(n * 30):
            c = tuple(random.choice(k) for k in keys)
            if c in seen or (must_differ_from and all(c[i] in must_differ_from[i] for i in range(5))):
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
        for pos in ("R1", "R3", "R4", "R5"):
            blocks = []
            for s, (name, frag) in vocab[pos].items():
                if s == "H":
                    continue
                c = sub_ctab(s)
                blocks.append(c) if c else None
                skipped += c is None
            out += ["$RGP", f"{int(pos[1:]):4d}"]
            for b in blocks:
                out += ["$CTAB", b, "$END CTAB"]
            out.append("$END RGP")
        out.append("$END MOL")
        path.write_text("\n".join(out) + "\n", encoding="utf8", newline="\n")
        print(path.name, {p: len(vocab[p]) for p in vocab}, "skipped", skipped)

    v3 = {p: {s: (s, None) for s in vocab3[p]} for p in positions}
    write_rgf(OUT / "markush_L1_description.rgf", "US7026326B2 level 1 general description", v1)
    write_rgf(OUT / "markush_L2_claims.rgf", "US7026326B2 level 2 claims", v2)
    write_rgf(OUT / "markush_L3_examples.rgf", "US7026326B2 level 3 examples", v3)

    # ---- TMAP of the library, coloured by identity level and R-groups (same layout as tmap_scaffolds.py)
    from tmap import TMAP
    from tmap.utils import fingerprints_from_smiles
    from tmap_scaffolds import LEGEND, palette, by_frequency  # noqa: E402

    fps, valid = fingerprints_from_smiles(table.smiles.tolist(), fp_type="morgan", return_valid=True)
    t = table[valid].reset_index(drop=True)
    print(f"fitting TMAP on {len(t)} compounds ...")
    model = TMAP(metric="jaccard", n_neighbors=20, seed=42).fit(fps)
    viz = model.to_tmapviz()
    viz.title = "US7026326B2 Markush library: description / claims / examples"
    viz.add_smiles(t.smiles.tolist())
    LEVEL = {1: "1 description", 2: "2 claims", 3: "3 examples"}
    t["identity_level"] = t.level.map(LEVEL)
    viz.add_color_layout("Identity level", t.identity_level.tolist(), categorical=True,
                         color={"1 description": "#4e79a7", "2 claims": "#f28e2b", "3 examples": "#2ca02c"})
    for label, col in (("R3 group", "R3_name"), ("R4 group", "R4_name"), ("R1-R2 group", "R1_name"),
                       ("R5 group", "R5_name"), ("Ring atom V", "V_name")):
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
