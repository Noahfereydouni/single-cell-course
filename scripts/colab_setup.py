"""Prepare everything a lesson needs when it runs on its own, for example in Google Colab.

Each lesson starts from the file the previous lesson saved in data/processed/.
In Colab every notebook runs in a fresh machine, so this script downloads the
data and quietly runs the earlier lessons (as plain scripts) to recreate those files.

Usage, from the python/ folder:  python ../scripts/colab_setup.py 4
(the number is the lesson you are about to start)
"""
from pathlib import Path
import os
import subprocess
import sys

ROOT = Path(__file__).resolve().parent.parent
PY = ROOT / "python"
PROCESSED = ROOT / "data" / "processed"

# the file each lesson saves, which the next lesson reads
SAVES = {
    1: "01_loaded.h5ad",
    2: "02_qc.h5ad",
    3: "03_normalised.h5ad",
    4: "04_pca.h5ad",
    5: "05_clustered.h5ad",
    6: "06_annotated.h5ad",
}

lesson = int(sys.argv[1]) if len(sys.argv) > 1 else 1

subprocess.run([sys.executable, str(ROOT / "scripts" / "download_data.py")], check=True)

env = dict(os.environ, MPLBACKEND="Agg")
for earlier in range(1, lesson):
    if (PROCESSED / SAVES[earlier]).exists():
        continue
    script = next(PY.glob(f"{earlier:02d}_*.py"))
    print(f"preparing: running lesson {earlier} ({script.name}) to recreate its result")
    subprocess.run(
        [sys.executable, script.name],
        cwd=PY, env=env, check=True,
        stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
    )

print(f"ready for lesson {lesson}")
