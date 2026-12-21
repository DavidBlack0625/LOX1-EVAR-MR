"""Test the archived extract workflow without overwriting its inputs or outputs."""
from pathlib import Path
from tempfile import TemporaryDirectory
import csv, math, shutil, subprocess, sys
from PIL import Image

root = Path(__file__).resolve().parent
rel = Path("v11_data/processed")
summary = rel / "v11_MR_summary.csv"
def read(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))

inputs = Path(sys.argv[1]) if len(sys.argv) > 1 else root / rel
needed = (root / "required-inputs.txt").read_text().splitlines()
missing = [name for name in needed if not (inputs/name).is_file()]
if missing:
    sys.exit("Local input extracts required. See README.md. Missing: " + ", ".join(missing))
with TemporaryDirectory() as td:
    temp = Path(td)
    shutil.copytree(root / "v11_data", temp / "v11_data")
    shutil.copy2(root / "figures.py", temp)
    for name in needed:
        shutil.copy2(inputs / name, temp / rel / name)
    (temp / summary).unlink()
    for script in [rel / "reproduce_from_extracts_v11.py", rel / "generate_data_audit.py", Path("figures.py")]:
        subprocess.run([sys.executable, str(script)], cwd=temp, check=True)
    actual, reference = read(temp / summary), read(root / summary)
    if len(actual) != 37 or len(reference) != 37:
        raise ValueError("Unexpected row count")
    for i, (a,b) in enumerate(zip(actual,reference),1):
        for key in ("analysis","outcome","method","n"):
            if a[key] != b[key]:
                raise ValueError((i,key))
        for key in ("beta","se","OR","CI_low","CI_high","p"):
            if not math.isclose(float(a[key]),float(b[key]),rel_tol=1e-8,abs_tol=1e-12):
                raise ValueError((i,key))
    figs = list(temp.glob("*.tiff"))
    if len(figs) != 4:
        raise ValueError("Expected four TIFFs")
    for path in figs:
        with Image.open(path) as im:
            im.load()
            if min(im.info["dpi"]) < 299.9 or im.width < 900:
                raise ValueError(path.name)
print("PASS: 37 MR rows and 4 TIFFs")
