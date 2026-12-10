#!/usr/bin/env python3
"""Step 4. Ancestral states on the dated ST2 tree: gain/loss of carbapenemase genes and country introductions.

Reads  data/trees/ST2_dated_tree_arc1.nwk (dated tree; branch lengths in years; root at 1970.531),
       derived/amr_outcomes.csv (carbapenemase presence per genome), data/tables/selected_549_genomes.csv (country).
Writes results/ANC_gene_acquisition_Mk_results.csv and results/ANC_country_transitions.csv

Gene model: two-state Mk model with separate gain and loss rates fitted by maximum likelihood; stochastic mapping by
uniformization, 500 maps per gene and root prior (flat, root absent, root present). The reference tip (ACICU) is treated as
missing data, and its own branch is excluded from the event counts.
Country model: single-rate (equal-rates) model on 13 states (countries with <5 genomes pooled as 'Other'), 200 maps.
usage: python scripts/ancestral_states.py [--root .] [--seed 1]
"""
import argparse, os, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mk_stochmap as M

ap = argparse.ArgumentParser()
ap.add_argument("--root", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
ap.add_argument("--seed", type=int, default=1)
ap.add_argument("--gene-maps", type=int, default=500)
ap.add_argument("--country-maps", type=int, default=200)
a = ap.parse_args()
R = os.path.abspath(a.root); os.makedirs(f"{R}/results", exist_ok=True)

t = M.T(f"{R}/data/trees/ST2_dated_tree_arc1.nwk")
amr = pd.read_csv(f"{R}/derived/amr_outcomes.csv", index_col=0)
sel = pd.read_csv(f"{R}/data/tables/selected_549_genomes.csv").set_index("INSDC Sample Accession")
ref_i = t.name.index("Reference")
COL = {"OXA-23": "OXA23", "NDM": "NDM", "OXA-24/40": "OXA24/40"}
PI = {"flat": None, "root=0": np.array([1.0, 0.0]), "root=1": np.array([0.0, 1.0])}

rows = []
for trait, col in COL.items():
    states = {n: int(amr.loc[n, col]) for n in t.name if n in amr.index}
    # the reference tip has no state (treated as missing): this reproduces the published rates and log-likelihoods
    L0 = M.tipmat(t, states, 2)
    for rootname, pi in PI.items():
        rates, _ = M.fit_bin(t, L0, pi=pi)
        ga, lo = rates
        Q = M.Qbin(ga, lo)
        ll = M.loglik(t, Q, L0, pi=pi)
        _, ev = M.stochmap(t, Q, L0, a.gene_maps, seed=a.seed, pi=pi)
        gains = np.array([sum(1 for (i, tm, x, y) in e if x == 0 and y == 1 and i != ref_i) for e in ev])
        losses = np.array([sum(1 for (i, tm, x, y) in e if x == 1 and y == 0 and i != ref_i) for e in ev])
        q = lambda v: np.quantile(v, [0.025, 0.975])
        rows.append(dict(trait=trait, root_assumption=rootname, gain_rate_per_yr=round(ga, 4), loss_rate_per_yr=round(lo, 4),
                         logL=round(ll, 4), gains_mean=round(gains.mean(), 3), gains_lo=q(gains)[0], gains_hi=q(gains)[1],
                         losses_mean=round(losses.mean(), 3), losses_lo=q(losses)[0], losses_hi=q(losses)[1]))
        print(rows[-1], flush=True)
pd.DataFrame(rows).to_csv(f"{R}/results/ANC_gene_acquisition_Mk_results.csv", index=False)

# ---- country of isolation ----
cn = sel["CountryName"].replace({"Korea Republic of": "South Korea", "Viet Nam": "Vietnam"})  # names as printed in the paper
vc = cn.loc[[n for n in t.name if n in cn.index]].value_counts()
pool = set(vc[vc < 5].index)
lab = lambda n: ("Other (<5 genomes)" if cn[n] in pool else cn[n])
names = [c for c in vc.index if c not in pool] + ["Other (<5 genomes)"]
K = len(names); idx = {c: i for i, c in enumerate(names)}
cstates = {n: idx[lab(n)] for n in t.name if n in cn.index}          # 'Reference' has no country: missing
L0 = M.tipmat(t, cstates, K)
q_er, ll = M.fit_er(t, L0, K)
Q = M.Qer(q_er, K)
_, ev = M.stochmap(t, Q, L0, a.country_maps, seed=a.seed)
ins = np.zeros((a.country_maps, K)); outs = np.zeros((a.country_maps, K))
for s, e in enumerate(ev):
    for (i, tm, x, y) in e:
        outs[s, x] += 1; ins[s, y] += 1
ntips = pd.Series([lab(n) for n in t.name if n in cn.index]).value_counts()
out = pd.DataFrame(dict(country=names, n_tips=[int(ntips[c]) for c in names],
                        introductions_in_mean=ins.mean(0).round(2), in_lo=np.quantile(ins, 0.025, axis=0).round(2),
                        in_hi=np.quantile(ins, 0.975, axis=0).round(2), exports_out_mean=outs.mean(0).round(2)))
out.to_csv(f"{R}/results/ANC_country_transitions.csv", index=False)
print(out.to_string(index=False)); print("equal-rates q per year", round(q_er, 5), "logL", round(ll, 3))
