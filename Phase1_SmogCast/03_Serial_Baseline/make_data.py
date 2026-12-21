"""make_data.py - make the input data with the instructor's generator (seed 42).

    python make_data.py        makes data/ref64 (64 x 64) and data/S (120 x 120)
    python make_data.py M      also makes data/M (480 x 480, about 450 MB, takes a few minutes)

Only ROWS, COLS and OUTPUT_DIR are changed, as the dataset guide says.
The instructor's file generate_smogcast_dataset.py itself is never edited.
"""
import re, subprocess, sys

tiers = {"ref64": 64, "S": 120}
if "M" in sys.argv[1:]:
    tiers["M"] = 480
src = open("generate_smogcast_dataset.py").read()
for name, n in tiers.items():
    code = re.sub(r"(?m)^ROWS = .*", f"ROWS = {n}", src)
    code = re.sub(r"(?m)^COLS = .*", f"COLS = {n}", code)
    code = re.sub(r"(?m)^OUTPUT_DIR = .*", f'OUTPUT_DIR = "data/{name}"', code)
    print(f"making data/{name} ({n} x {n}) ...")
    subprocess.run([sys.executable, "-c", code], check=True)
print("done")
