#!/usr/bin/env python3
"""
10 - Which enzymes does KT2440 already have?

Reviewer A, major comment 4:

  "The one-against-three comparison is the only criterion separating the three
  routes that tie on yield... Wagner et al. found that besides the heterologous
  phosphoketolase, every native enzyme in the sequence except the epimerase
  needed overexpressing. Taken together, this suggests that in E. coli only one
  of the four was heterologous, and the report does not show which of the four
  are absent from KT2440... If two or one of these is native, the R2 gap
  narrows or disappears, and this is the criterion the recommendation leans on."

That is the right objection to make, because R2 is the criterion the whole
recommendation rests on and its counts were taken from the source papers
rather than derived for this host.

The test here: is the reaction present in stock iJN1463, and does it carry a
gene? iJN1463 is the KT2440 reconstruction, so a reaction present with a
PP_ locus tag attached is an activity KT2440 is annotated to have, and one
absent is an activity it is not annotated to have.

Two limits on that test, both of which belong in the manuscript next to the
table it writes:

  1. Absent from the reconstruction is not the same as absent from the genome.
     A reconstruction can miss an activity that the organism has, so a count
     derived this way is an upper bound on the number of enzymes to add.
  2. Present does not mean sufficient. An enzyme annotated for one substrate
     may carry a different one slowly or not at all, and Wagner et al. found
     native enzymes that were present but needed overexpressing. Present here
     means "the gene is there", not "the flux will carry".

Neither limit is a reason to skip the count. The manuscript currently reports
R2 with no derivation at all.
"""
import sys, os, csv
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from collections import OrderedDict
from putida import load_model
from routes import ROUTES as ROUTE_SPECS
from ecm import KIN
from report import banner, check, write_csv, finish

# R2 as the manuscript reports it, for comparison.
CLAIMED_NEW = {name: spec["new_enzymes"] for name, spec in ROUTE_SPECS.items()}
CLAIMED_NEW["Native glycerate"] = 0


banner("10", "Heterologous enzyme count, derived from the KT2440 reconstruction")
model = load_model()
print(f"    stock iJN1463: {len(model.reactions)} reactions, {len(model.genes)} genes")
print(f"    a reaction present WITH a PP_ locus tag is counted as native\n")

rows = []
per_route = OrderedDict()

for r in csv.DictReader(open(KIN)):
    route, step = r["route"], r["step"]
    rxn = model.reactions.get_by_id(step) if model.reactions.has_id(step) else None
    if rxn is None:
        status, genes = "absent", ""
    else:
        gl = sorted(g.id for g in rxn.genes)
        status = "native" if gl else "present, no gene"
        genes = ";".join(gl)
    per_route.setdefault(route, []).append((step, status, genes))
    rows.append([route, step, r["enzyme"], r["ec_number"], status, genes,
                 r["organism"]])

for route, entries in per_route.items():
    absent = [s for s, st, _ in entries if st == "absent"]
    native = [s for s, st, _ in entries if st == "native"]
    orphan = [s for s, st, _ in entries if st == "present, no gene"]
    claimed = CLAIMED_NEW.get(route)
    print(f"  {route}")
    for step, status, genes in entries:
        tag = genes[:46] if genes else ""
        print(f"      {step:10s} {status:18s} {tag}")
    print(f"      derived count of absent enzymes: {len(absent)}"
          f"   (manuscript R2 reports {claimed})")
    if orphan:
        print(f"      note: {', '.join(orphan)} present but with no gene assigned")
    print()
    check(f"  {route[:20]}: enzymes absent from KT2440", len(absent),
          float(claimed) if claimed is not None else None, tol=0.5)

write_csv("10_enzyme_inventory.csv",
          ["route", "reaction_id", "enzyme", "ec_number", "status_in_iJN1463",
           "kt2440_genes", "kinetics_source_organism"], rows)

print("    Where the derived count differs from the manuscript's R2, the")
print("    manuscript must be corrected or the difference explained. A route")
print("    whose count falls has a stronger claim than the paper currently")
print("    gives it, and R2 is the criterion that selects SACA.")
sys.exit(finish("10"))
