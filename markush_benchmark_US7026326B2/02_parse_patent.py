"""Extract clean text, claims, and example blocks from the saved Google Patents HTML."""
from pathlib import Path
import csv, json, re, sys
from bs4 import BeautifulSoup

PATENT_ID = sys.argv[1] if len(sys.argv) > 1 else "US7026326B2"
OUT = Path("outputs") / PATENT_ID; OUT.mkdir(parents=True, exist_ok=True)
soup = BeautifulSoup(Path("data", f"{PATENT_ID}.html").read_text(encoding="utf-8"), "lxml")

# Join subscripts/superscripts inline (R<sup>1</sup> -> R1) and mark structure images.
for t in soup.select("sub, sup"):
    t.replace_with(t.get_text(""))
for t in soup.select("chemistry"):
    t.replace_with(f" [CHEM {t.get('num')}] ")
soup.smooth()

def text(node):
    return re.sub(r"[ \t]+", " ", node.get_text("\n", strip=True)) if node else ""

def clean_inline(s):
    return re.sub(r"\s+", " ", s).strip()

description = text(soup.find("section", itemprop="description"))
abstract = text(soup.find("section", itemprop="abstract"))
claims_sec = soup.find("section", itemprop="claims")
claims = text(claims_sec)
for name, s in [("description", description), ("claims", claims), ("abstract", abstract)]:
    (OUT / f"{name}.txt").write_text(s, encoding="utf-8")

# Claims: the numbered top-level divs (id=CLM-xxxxx); sub-paragraphs stay inside their claim.
claim_rows = []
for node in claims_sec.select("div.claim[id^=CLM-]"):
    body = clean_inline(node.get_text(" ", strip=True))
    m = re.match(r"(\d+)\.\s*(.*)", body)
    dep = re.search(r"claims?\s+(\d+)", body, re.I)
    claim_rows.append({"patent_id": PATENT_ID, "claim_number": int(m.group(1)) if m else node["num"],
                       "depends_on_claim": dep.group(1) if dep else "",
                       "claim_text": m.group(2) if m else body})

# Examples: each <heading>Example N</heading> up to the next heading of that kind.
body = soup.find("section", itemprop="description")
heads = [h for h in body.find_all("heading") if re.fullmatch(r"Example\s+\d+[A-Z]?", h.get_text(strip=True), re.I)]
example_rows = []
for h in heads:
    name_el = h.find_next(string=lambda s: s.strip())
    # first non-empty text after the heading is the compound name
    nxt = h.find_next_sibling()
    compound = ""
    for sib in h.next_siblings:
        t = clean_inline(sib.get_text(" ") if hasattr(sib, "get_text") else str(sib))
        if t and not t.startswith("[CHEM"):
            compound = t; break
    example_rows.append({"patent_id": PATENT_ID, "example_heading": h.get_text(strip=True),
                         "compound_name": compound})

# List 1 source rows: one per description line that defines a variable, either the base
# definition ("R1 is ...") or an embodiment restricting it ("Sub-embodiment C: ... R1 is ...").
line_re = re.compile(r"^(?:(Sub-embodiment\s+\w+):\s*)?(?:In another embodiment, in conjunction with any of the above or below embodiments,\s*)?(R[0-9a-z]|V|W|X|n)\s+is\b")
definitions = []
for no, line in enumerate(description.split("\n"), 1):
    m = line_re.match(line)
    if m:
        var = m.group(2)
        refs = sorted(set(re.findall(r"\bR[a-k]\b|\bR[1-7]\b", line)) - {var})
        definitions.append({"patent_id": PATENT_ID, "variable": var,
                            "source": m.group(1) or ("embodiment" if line.startswith("In another") else "general"),
                            "definition": line, "references": " ".join(refs), "source_line": no})

def write_csv(name, rows):
    if rows:
        with (OUT / name).open("w", newline="", encoding="utf-8-sig") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)

write_csv("claims_raw.csv", claim_rows)
write_csv("markush_definition_candidates.csv", definitions)
write_csv("example_headings.csv", example_rows)

report = {"patent_id": PATENT_ID, "description_chars": len(description), "claims_chars": len(claims),
          "claims_found": len(claim_rows), "examples_found": len(example_rows),
          "definition_candidates": len(definitions)}
(OUT / "parse_report.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
print(report)
# Fail loudly instead of silently writing empty lists (the original bug).
assert report["claims_found"] > 0 and report["examples_found"] > 0 and definitions, report
