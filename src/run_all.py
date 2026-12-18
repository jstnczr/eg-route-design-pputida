#!/usr/bin/env python3
"""
Runs the whole analysis in the order the manuscript presents it.

    python src/run_all.py

Each script writes its own CSV into results/ and prints what it found.
Scripts are independent: you can run any one on its own.

The glob accepts two leading digits, so 10 and beyond are picked up. The
previous pattern, 0[1-9]*_*.py, silently skipped anything numbered 10 or
higher, which would have left 10_enzyme_inventory.py out of the run without
saying so.
"""
import subprocess, sys, os, glob, re
HERE = os.path.dirname(os.path.abspath(__file__))
os.makedirs(os.path.join(os.path.dirname(HERE), "results"), exist_ok=True)


def order(path):
    """Sort 01, 04, 04b, 09, 10 in the order a reader expects."""
    m = re.match(r"(\d+)([a-z]?)_", os.path.basename(path))
    return (int(m.group(1)), m.group(2)) if m else (999, "")


scripts = sorted(glob.glob(os.path.join(HERE, "[0-9][0-9]*_*.py")), key=order)
if not scripts:
    sys.exit("no numbered scripts found next to run_all.py")

fails, failed_names = 0, []
for s in scripts:
    name = os.path.basename(s)
    print(f"\n{'#'*78}\n#  {name}\n{'#'*78}")
    rc = subprocess.call([sys.executable, s])
    if rc:
        fails += 1
        failed_names.append(name)

print(f"\n{'='*78}")
print(f"{len(scripts)} steps run, {fails} reported a problem.")
for n in failed_names:
    print(f"    FAILED: {n}")
print("Outputs in results/.  00_checks.csv holds every computed-against-claimed row.")
sys.exit(1 if fails else 0)
