#!/usr/bin/env python3
"""Compare a re-run (results/) with the results reported in the manuscript (expected_results/).

Deterministic quantities must agree closely; Bayesian and stochastic-mapping quantities agree within Monte Carlo error:
  * odds ratios and credible limits: |log(new / published)| <= 0.25 for the point estimate, <= 0.40 for each limit
  * gene gain and loss counts: mean within 1.0 of the published mean; rates and log-likelihood within 0.001 (deterministic)
  * country introductions: mean within 1.5 of the published mean (200 maps)
usage: python scripts/check_reproduction.py [--root .]
"""
import argparse, os, sys
import numpy as np, pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--root", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
R = os.path.abspath(ap.parse_args().root)
E, O = f"{R}/expected_results", f"{R}/results"
bad = 0


def report(name, ok, n, detail=""):
    global bad
    bad += (not ok)
    print(f"[{'ok' if ok else 'DIFFERS'}] {name}: {n} {detail}")


def lcmp(new, pub, tol):
    return np.abs(np.log(new) - np.log(pub)) <= tol


def or_table(name, fn_new, fn_pub, keys):
    if not os.path.exists(fn_new):
        print(f"[missing] {name}: {fn_new} not found (run the step first)"); return
    n, p = pd.read_csv(fn_new), pd.read_csv(fn_pub)
    m = p.merge(n, on=keys, suffixes=("_pub", "_new"))
    ok = lcmp(m.OR_new, m.OR_pub, 0.25) & lcmp(m.OR_lo_new, m.OR_lo_pub, 0.40) & lcmp(m.OR_hi_new, m.OR_hi_pub, 0.40)
    report(name, bool(ok.all()), f"{int(ok.sum())} of {len(m)} rows agree", f"(rows missing from re-run: {len(p) - len(m)})")
    for _, r in m[~ok].iterrows():
        print("    ", *[r[k] for k in keys], f"published OR {r.OR_pub:.2f} [{r.OR_lo_pub:.2f},{r.OR_hi_pub:.2f}] re-run {r.OR_new:.2f} [{r.OR_lo_new:.2f},{r.OR_hi_new:.2f}]")


# 1. Input counts (deterministic)
tr = pd.read_csv(f"{R}/derived/traits.csv", index_col=0).sum()
pub = pd.read_csv(f"{E}/Bayesian_trait_carbapenemase_models_549.csv")
pub = pub[pub.adj == "ST+country+year"].drop_duplicates("trait").set_index("trait").n_trait
report("trait genome counts (Table 3)", bool((tr.reindex(pub.index) == pub).all()), f"{int((tr.reindex(pub.index) == pub).sum())} of {len(pub)} equal")
amr = pd.read_csv(f"{R}/derived/amr_outcomes.csv", index_col=0)
report("carbapenemase-positive genomes", int(amr.carb.sum()) == 455, f"{int(amr.carb.sum())} (published 455)")

# 2. Bayesian models
or_table("Bayesian models (Table 3 / B1)", f"{O}/bayes_results.csv", f"{E}/Bayesian_trait_carbapenemase_models_549.csv", ["outcome", "trait", "adj"])
or_table("within/between-ST effects", f"{O}/bayes_mundlak.csv", f"{E}/Bayesian_within_between_ST_549.csv", ["outcome", "trait", "component"])

# 3. Ancestral states
fn = f"{O}/ANC_gene_acquisition_Mk_results.csv"
if os.path.exists(fn):
    n, p = pd.read_csv(fn), pd.read_csv(f"{E}/ANC_gene_acquisition_Mk_results.csv")
    m = p.merge(n, on=["trait", "root_assumption"], suffixes=("_pub", "_new"))
    det = (np.abs(m.gain_rate_per_yr_new - m.gain_rate_per_yr_pub) <= 1e-3) & (np.abs(m.loss_rate_per_yr_new - m.loss_rate_per_yr_pub) <= 1e-3) & (np.abs(m.logL_new - m.logL_pub) <= 1e-3)
    report("Mk rates and log-likelihoods", bool(det.all()), f"{int(det.sum())} of {len(m)} rows equal")
    mc = (np.abs(m.gains_mean_new - m.gains_mean_pub) <= 1.0) & (np.abs(m.losses_mean_new - m.losses_mean_pub) <= 1.0)
    report("gene gains and losses (mean over 500 maps)", bool(mc.all()), f"{int(mc.sum())} of {len(m)} rows within 1.0")
else:
    print("[missing] ancestral states: run scripts/ancestral_states.py")
fn = f"{O}/ANC_country_transitions.csv"
if os.path.exists(fn):
    n, p = pd.read_csv(fn), pd.read_csv(f"{E}/ANC_country_transitions.csv")
    m = p.merge(n, on="country", suffixes=("_pub", "_new"))
    ok = np.abs(m.introductions_in_mean_new - m.introductions_in_mean_pub) <= 1.5
    report("country introductions (mean over 200 maps)", bool(ok.all()), f"{int(ok.sum())} of {len(m)} countries within 1.5")
else:
    print("[missing] country transitions: run scripts/ancestral_states.py")
sys.exit(1 if bad else 0)
