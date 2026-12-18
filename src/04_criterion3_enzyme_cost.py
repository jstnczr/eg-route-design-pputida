#!/usr/bin/env python3
"""
04 - Criterion 3: enzyme cost minimisation (ECM).

The cost model itself lives in ecm.py, shared with 04b. See that file for the
method and its sources (Noor et al. 2016, PLoS Comput Biol 12:e1005167).

Relative flux accounts for stoichiometry: the native route and BHAC both
condense two glyoxylate, so their upstream oxidations run twice per turn.

This criterion returns two results and they are not equally reliable. The
RANKING depends on every parameter and is not robust; the rank probabilities
written below quantify exactly how unreliable. The DECOMPOSITION, which
reaction carries most of a route's cost, depends mostly on that one reaction
and survives the sampling.

CLAIM_SHARE was updated on 2026-12-11. The previous values (native GLYCTO1
98.8%, SACA ACPS 97.0%, SAGA PTAr 72.6%, BHAC GLYCTO1 94.8%) were computed
before the GLYCTO1 turnover number of 0.08 /s was withdrawn. That value was
traced to SABIO-RK entry 63994, E. coli YgaF acting on (S)-2-hydroxyglutarate
rather than glycolate, and removed from data/kinetics.csv. With it gone
GLYCTO1 falls back to the 10 /s default and no longer dominates any route;
GCALDD takes over for the two routes that run it twice per turn. The
manuscript still carries the withdrawn numbers in Table 2 and in the
discussion, and must be updated against this script's output.
"""
import sys, os, csv
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from thermo import ROUTES, FIXED, dg0, mdf, load_cc, R, T
from ecm import load_kinetics, route_cost, optimise, KM_DEFAULT, KCAT_DEFAULT
from report import banner, check, write_csv, finish

N_DRAWS = 1000
SEED = 0

# Current output of this script, re-derived 2026-12-11. See the module
# docstring for why these differ from the values in the manuscript.
CLAIM_SHARE = {"Native glycerate": ("GCALDD", 61.5), "SACA": ("ACPS", 100.0),
               "SAGA (Ara5P)": ("PKET", 45.5), "BHAC": ("GCALDD", 57.4)}


def draw_factors(rng, measured):
    """One Monte Carlo draw for a single enzyme.

    Measured values are varied 0.5x to 2x. Defaulted values are varied across
    one order of magnitude (lognormal, sigma = 0.5 in log10), because a slot
    with no measurement is not known to within a factor of two. Reviewer A
    minor 6 asked for this to be stated rather than left implicit.
    """
    if measured:
        return rng.uniform(0.5, 2.0), rng.uniform(0.5, 2.0)
    return 10 ** rng.normal(0, 0.5), 10 ** rng.normal(0, 0.5)


banner("04", "Criterion 3: enzyme cost")
kin, missing = load_kinetics()
print(f"    kinetic table: data/kinetics.csv")
print(f"    {17 - len(missing)} of 17 reaction slots carry measured kinetics\n")
if missing:
    print(f"    {len(missing)} slots fall back to Km = {KM_DEFAULT} mM, kcat = {KCAT_DEFAULT} /s:")
    for i in range(0, len(missing), 3):
        print("        " + ", ".join(missing[i:i+3]))
    print("    Totals and the RANKING are sensitive to these. The dominance")
    print("    shares are not, because they are set by the one dominant enzyme.\n")

cc = load_cc()
rows, share_rows = [], []
solved = {}          # route -> everything the Monte Carlo needs

for route, steps in ROUTES.items():
    dgs = [dg0(cc, s) for _, s in steps]
    var = sorted({m for _, s in steps for m in s if m not in FIXED})
    var_idx = {m: i for i, m in enumerate(var)}

    # Warm start from the MDF solution, as the method specifies. MDF guarantees
    # every step has driving force of at least B, so no step starts at the
    # feasibility floor where eta_thermo -> 0 and that step's cost diverges.
    B, per_dg, _lim, lnc_mdf, var_mdf = mdf(steps, dgs)
    assert var_mdf == var
    lnc = optimise(steps, dgs, kin, route, np.array(lnc_mdf), var, var_idx)

    total, per = route_cost(steps, dgs, kin, route, lnc, var_idx)
    solved[route] = dict(steps=steps, dgs=dgs, lnc=lnc, var_idx=var_idx, total=total, per=per)

# ---------------------------------------------------------------- Monte Carlo
# Paired draws. A given enzyme gets ONE sample per draw and that sample is used
# wherever it appears, so PTAr is not independently lucky in SACA and unlucky in
# SAGA. Without this, rank probabilities are biased towards the route with more
# steps. Identity is (step id, kcat, Km): two rows describing the same enzyme
# with the same numbers are the same enzyme.
rng = np.random.default_rng(SEED)
mc_totals = {r: [] for r in ROUTES}
mc_shares = {r: [] for r in ROUTES}
rank_counts = {r: 0 for r in ROUTES}

for _ in range(N_DRAWS):
    shared = {}
    for route, steps in ROUTES.items():
        for label, _s in steps:
            sid = label.split()[0]
            k = kin[(route, sid)]
            ident = (sid, k["kcat"], k["km"])
            if ident not in shared:
                f1, f2 = draw_factors(rng, k["measured"])
                shared[ident] = dict(kcat=k["kcat"] * f1, km=k["km"] * f2)
    draw_totals = {}
    for route, s in solved.items():
        p = {}
        for label, _st in s["steps"]:
            sid = label.split()[0]
            k = kin[(route, sid)]
            p[sid] = shared[(sid, k["kcat"], k["km"])]
        t, pp = route_cost(s["steps"], s["dgs"], kin, route, s["lnc"], s["var_idx"], params=p)
        mc_totals[route].append(t)
        mc_shares[route].append(max(c for _, c in pp) / t * 100)
        draw_totals[route] = t
    rank_counts[min(draw_totals, key=draw_totals.get)] += 1

# ------------------------------------------------------------------- reporting
for route, s in solved.items():
    total, per = s["total"], s["per"]
    dom_step, dom_cost = max(per, key=lambda t: t[1])
    share = dom_cost / total * 100
    totals = mc_totals[route]
    med = float(np.median(totals))
    p5, p95 = float(np.percentile(totals, 5)), float(np.percentile(totals, 95))
    p_cheapest = rank_counts[route] / N_DRAWS * 100
    exp_step, exp_share = CLAIM_SHARE[route]

    print(f"  {route}")
    print(f"      total {total:10.4f}   median {med:10.4f}   "
          f"5th-95th {p5:.3f} to {p95:.3f}   (enzyme conc. per unit flux)")
    print(f"      P(cheapest route) = {p_cheapest:.1f}%  over {N_DRAWS} paired draws")
    check(f"  {route}: dominant step share", share,
          exp_share if dom_step == exp_step else None, tol=3.0, unit="%")
    print(f"      dominant step: {dom_step}   (expected: {exp_step})")
    print(f"      share survives sampling: median {np.median(mc_shares[route]):.1f}%")
    for sid, c in sorted(per, key=lambda t: -t[1]):
        print(f"        {sid:10s} {c:12.1f}  {c/total*100:5.1f}%")
    print()

    rows.append([route, round(total, 1), round(med, 1), round(p5, 1), round(p95, 1),
                 round(p_cheapest, 1), dom_step, round(share, 1)])
    for sid, c in per:
        share_rows.append([route, sid, round(c, 2), round(c / total * 100, 2)])

write_csv("04_enzyme_cost.csv",
          ["route", "point_estimate", "mc_median", "mc_p5", "mc_p95",
           "mc_pct_cheapest", "dominant_step", "dominant_share_pct"], rows)
write_csv("04_cost_breakdown.csv",
          ["route", "step", "cost_au", "share_pct"], share_rows)

print("    The ranking is reported with its rank probabilities and should be read")
print("    with them. What this criterion delivers with confidence is the identity")
print("    of the enzyme that decides each route, which is the useful output for a")
print("    team about to build one of them. 04b asks what SACA's result depends on.")
sys.exit(finish("04"))
