"""Download the public PBMC data used in this course (GEO series GSE100866).

Two small files, about 10 MB in total, from NCBI's GEO file server.
Run from the repository root:  python scripts/download_data.py
"""
from pathlib import Path
from urllib.request import urlretrieve
import time

BASE = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE100nnn/GSE100866/suppl/"
FILES = [
    "GSE100866_PBMC_vs_flow_10X-RNA_umi.csv.gz",
    "GSE100866_PBMC_vs_flow_10X-ADT_umi.csv.gz",
]

out = Path(__file__).resolve().parent.parent / "data"
out.mkdir(exist_ok=True)
for name in FILES:
    target = out / name
    if target.exists():
        print("already here:", target.name)
        continue
    print("downloading", name)
    urlretrieve(BASE + name, target)
    time.sleep(1)  # be gentle with NCBI
print("done, files are in", out)
