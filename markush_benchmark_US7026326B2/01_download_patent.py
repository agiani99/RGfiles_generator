from pathlib import Path
import requests

PATENT_ID = "US7026326B2"
URL = f"https://patents.google.com/patent/{PATENT_ID}/en"
OUT = Path("data")
OUT.mkdir(exist_ok=True)

headers = {"User-Agent": "Mozilla/5.0 (compatible; MarkushBenchmark/0.1; research)"}
response = requests.get(URL, headers=headers, timeout=60)
response.raise_for_status()
(OUT / f"{PATENT_ID}.html").write_text(response.content.decode("utf-8"), encoding="utf-8")
print(f"Saved {URL} -> {OUT / f'{PATENT_ID}.html'}")
