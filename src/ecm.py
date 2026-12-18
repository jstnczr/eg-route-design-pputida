#!/usr/bin/env python3
"""
Enzyme cost minimisation core, shared by 04 and 04b.

Extracted verbatim from 04_criterion3_enzyme_cost.py so that the cost model
has exactly one implementation. 04 reports the comparison across routes; 04b
asks what the SACA result depends on. Both must use the same arithmetic or
their numbers cannot be quoted side by side.

Method follows Noor et al. 2016, PLoS Comput Biol 12:e1005167. Enzyme demand
for a step is

    E_i = v_i / (kcat_i * eta_thermo_i * eta_sat_i)

with eta_thermo = 1 - exp(dG'_i / RT), which penalises steps running close to
equilibrium, and eta_sat = S/(Km + S), which penalises enzymes that are not
saturated with their substrate.

Kinetic parameters come from data/kinetics.csv, one row per reaction slot,
each carrying its own provenance. That file is also Supplementary Table S1.
Rows with no kcat or no Km fall back to the defaults used by the framework
this work extends: Km = 0.1 mM, kcat = 10 /s.
"""
import os, csv
import numpy as np
from scipy.optimize import minimize
from thermo import FIXED, R, T, C_LO, C_HI

KM_DEFAULT = 0.1        # mM
KCAT_DEFAULT = 10.0     # 1/s

# No per-enzyme cost weight. Noor et al. allow any weight and report that equal
# weights give similar results. A uniform weight cancels exactly in the cost
# SHARES, so it is dropped rather than left in as an unsourced number. Costs
# are enzyme concentration per unit flux.
WEIGHT = 1.0

HERE = os.path.dirname(os.path.abspath(__file__))
KIN = os.path.join(os.path.dirname(HERE), "data", "kinetics.csv")


def load_kinetics(path=KIN):
    """Read the kinetic table. Returns {(route, step): params}, and the slots
    that fell back to a default."""
    rows = list(csv.DictReader(open(path)))
    out, missing = {}, []
    for r in rows:
        key = (r["route"], r["step"])
        kcat = float(r["kcat_s"]) if r["kcat_s"].strip() else None
        km = float(r["km_mM"]) if r["km_mM"].strip() else None
        if kcat is None or km is None:
            missing.append(f"{r['route'].split()[0]}/{r['step']}")
        out[key] = dict(kcat=kcat if kcat else KCAT_DEFAULT,
                        km=km if km else KM_DEFAULT,
                        measured=(kcat is not None and km is not None),
                        rel_flux=float(r["rel_flux"]),
                        source=r["source"])
    return out, missing


def primary_substrate(stoich):
    """The step's main substrate, for the saturation term."""
    for m, c in stoich.items():
        if c < 0 and m not in FIXED and m not in ("nad", "nadh", "coa", "pi", "nadp", "nadph"):
            return m
    for m, c in stoich.items():
        if c < 0 and m not in FIXED:
            return m
    return None


def route_cost(steps, dgs, kin, route, lnc_vec, var_idx, params=None):
    """Total enzyme cost and the per-step breakdown at one concentration vector."""
    per = []
    for (label, s), d in zip(steps, dgs):
        k = kin[(route, label.split()[0])]
        kcat = params[label.split()[0]]["kcat"] if params else k["kcat"]
        km = params[label.split()[0]]["km"] if params else k["km"]
        dg = d + R * T * sum(c * lnc_vec[var_idx[m]] for m, c in s.items() if m not in FIXED)
        dg = min(dg, -1e-6)                       # keep it feasible
        eta_t = 1.0 - np.exp(dg / (R * T))
        sub = primary_substrate(s)
        conc_mM = np.exp(lnc_vec[var_idx[sub]]) * 1e3 if sub in var_idx else 1.0
        eta_s = conc_mM / (km + conc_mM)
        per.append((label.split()[0], k["rel_flux"] / (kcat * eta_t * eta_s) * WEIGHT))
    return sum(p for _, p in per), per


def step_efficiencies(steps, dgs, kin, route, lnc_vec, var_idx):
    """Per-step eta_thermo and eta_sat at one concentration vector.

    04b needs these separately: converting a cost in arbitrary units into
    mmol of enzyme per gDW requires the saturation and thermodynamic terms,
    not just the total.
    """
    out = {}
    for (label, s), d in zip(steps, dgs):
        sid = label.split()[0]
        k = kin[(route, sid)]
        dg = d + R * T * sum(c * lnc_vec[var_idx[m]] for m, c in s.items() if m not in FIXED)
        dg = min(dg, -1e-6)
        eta_t = 1.0 - np.exp(dg / (R * T))
        sub = primary_substrate(s)
        conc_mM = np.exp(lnc_vec[var_idx[sub]]) * 1e3 if sub in var_idx else 1.0
        eta_s = conc_mM / (k["km"] + conc_mM)
        out[sid] = dict(eta_thermo=eta_t, eta_sat=eta_s, conc_mM=conc_mM,
                        kcat=k["kcat"], km=k["km"], rel_flux=k["rel_flux"])
    return out


def optimise(steps, dgs, kin, route, lnc0, var, var_idx):
    """Minimise total cost over the shared concentration vector."""
    def obj(x):
        return route_cost(steps, dgs, kin, route, x, var_idx)[0]
    cons = []
    for (label, s), d in zip(steps, dgs):
        def g(x, s=s, d=d):
            return -(d + R * T * sum(c * x[var_idx[m]] for m, c in s.items() if m not in FIXED)) - 1e-3
        cons.append({"type": "ineq", "fun": g})
    res = minimize(obj, lnc0, method="SLSQP", constraints=cons,
                   bounds=[(np.log(C_LO), np.log(C_HI))] * len(var),
                   options={"maxiter": 400, "ftol": 1e-9})
    return (res.x if res.success else lnc0)
