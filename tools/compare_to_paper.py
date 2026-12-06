"""Compare results/figures/paper/<name> with the manuscript's img/<name>, ignoring PDF timestamps.
Usage: python3 tools/compare_to_paper.py <paper_img_dir> [name ...]"""
import sys, subprocess, tempfile
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import export_paper_figures as E
img = Path(sys.argv[1]); names = sys.argv[2:] or sorted(p.name for p in Path("results/figures/paper").glob("*.pdf"))
def raster_diff(a, b):
    with tempfile.TemporaryDirectory() as d:
        out = []
        for i, f in enumerate((a, b)):
            subprocess.run(["sips", "-s", "format", "png", str(f), "--out", f"{d}/{i}.png"], capture_output=True)
            out.append(f"{d}/{i}.png")
        try:
            from PIL import Image, ImageChops
            x, y = (Image.open(p).convert("RGB") for p in out)
            if x.size != y.size: return f"size {x.size} vs {y.size}"
            bb = ImageChops.difference(x, y).getbbox()
            return "pixel-identical" if bb is None else f"pixels differ in box {bb}"
        except Exception as e:
            return f"raster check failed: {e}"
for n in names:
    a, b = Path("results/figures/paper") / n, img / n
    if not b.exists(): print(f"{n:40s} not in paper"); continue
    same = E.digest(a) == E.digest(b)
    print(f"{n:40s} {'IDENTICAL' if same else 'differs: ' + raster_diff(a, b)}")
