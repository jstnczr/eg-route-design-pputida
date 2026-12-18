import csv, glob, os, pandas as pd

files  = ["data/kinetics.csv"] + sorted(glob.glob("results/*.csv"))
ragged = []

def load(path):
    try:
        return pd.read_csv(path)
    except pd.errors.ParserError:
        ragged.append(path)
        with open(path, newline="", encoding="utf-8-sig") as fh:
            rows = list(csv.reader(fh))
        width = max(len(r) for r in rows)
        head  = rows[0] + [f"extra_{i}" for i in range(1, width - len(rows[0]) + 1)]
        body  = [r + [""] * (width - len(r)) for r in rows[1:]]
        return pd.DataFrame(body, columns=head)

frames = [(os.path.splitext(os.path.basename(f))[0][:31], f, load(f)) for f in files]
index  = pd.DataFrame([{"sheet": n, "source_file": f, "rows": len(d), "cols": d.shape[1]}
                       for n, f, d in frames])

out = "IJSBP-2026-BIOL349-TEMPORADA_SupplementaryData.xlsx"
with pd.ExcelWriter(out, engine="openpyxl") as w:
    index.to_excel(w, sheet_name="INDEX", index=False)
    for n, f, d in frames:
        d.to_excel(w, sheet_name=n, index=False)
print("wrote", out, "with", len(frames), "data sheets")
if ragged:
    print("RAGGED, check by hand:", ragged)
