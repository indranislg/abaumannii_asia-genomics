#!/usr/bin/env python3
"""Step 1. Build the model inputs from the ABRicate tables.

Reads  data/tables/selected_549_genomes.csv and data/abricate/{CARD,ResFinder,VFDB}_raw_549.tsv.gz
Writes derived/amr_outcomes.csv   one row per genome: ST_pasteur, CountryName, Year, carb, OXA23, ...
       derived/traits.csv         one row per genome: the 12 virulence traits used in Table 3 (0/1)
       derived/gene_presence_vfdb.csv  gene-by-genome presence matrix (VFDB)

A gene is called present when at least one ABRicate hit has >=90% identity and >=80% coverage.
Carbapenemase classes (OXA-23-like includes OXA-167; OXA-24/40-like is OXA-72; 'other' is IMP-14, GES-11,
GES-22) follow the definitions in Methods. Trait definitions follow the counts in Table 3: see TRAITS below.
"""
import argparse, os
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--root", default=os.path.join(os.path.dirname(__file__), ".."))
ap.add_argument("--min-id", type=float, default=90.0)
ap.add_argument("--min-cov", type=float, default=80.0)
a = ap.parse_args()
R = os.path.abspath(a.root)

sel = pd.read_csv(f"{R}/data/tables/selected_549_genomes.csv")
accs = list(sel["INSDC Sample Accession"])


def load(db):
    d = pd.read_csv(f"{R}/data/abricate/{db}_raw_549.tsv.gz", sep="\t")
    d["acc"] = d["#FILE"].str.extract(r"([^/]+)\.fasta$")[0]
    d = d[d.acc.isin(accs)]
    return d[(d["%IDENTITY"] >= a.min_id) & (d["%COVERAGE"] >= a.min_cov)]


card, resf, vfdb = load("CARD"), load("ResFinder"), load("VFDB")


def has(d, pat):
    return set(d[d.GENE.str.fullmatch(pat)].acc)


# ---- carbapenemase outcomes (CARD and ResFinder merged) ----
cls = {
    "OXA23": has(card, r"OXA-23|OXA-167") | has(resf, r"blaOXA-23_1|blaOXA-167_1"),
    "OXA24/40": has(card, r"OXA-72") | has(resf, r"blaOXA-72_1"),
    "OXA58": has(card, r"OXA-58") | has(resf, r"blaOXA-58_1"),
    "OXA235": has(card, r"OXA-235") | has(resf, r"blaOXA-235_1"),
    "NDM": has(card, r"NDM-1") | has(resf, r"blaNDM-1_1"),
    "other_carb": has(resf, r"blaIMP-14_1|blaGES-11_1|blaGES-22_1"),  # ResFinder names, as defined in Methods
}
cls["carb"] = set().union(*cls.values())

amr = sel.set_index("INSDC Sample Accession")[["ST_pasteur", "CountryName", "Year"]].copy()
for k, v in cls.items():
    amr[k] = [int(i in v) for i in amr.index]
amr.index.name = "acc"
amr.to_csv(f"{R}/derived/amr_outcomes.csv")

# ---- virulence gene presence (VFDB) ----
P = pd.crosstab(vfdb.acc, vfdb.GENE).clip(upper=1).reindex(accs).fillna(0).astype(int)
P.index.name = "acc"
P.to_csv(f"{R}/derived/gene_presence_vfdb.csv")

T6 = ["tssE", "tssC", "tssG", "tssM", "clpV/tssH", "tssF", "tssA", "tssK", "tagX", "tssL", "tssB", "hcp/tssD", "vgrG/tssI"]
HEMO = [f"ACICU_RS0{n}" for n in (4565, 4570, 4575, 4580, 4585, 4590, 4595, 4605, 4610)] + ["hemO"]
CSU = ["csuA", "csuA/B", "csuB", "csuC", "csuD", "csuE"]
PSE = ["pseB", "pseC", "pseF", "pseG", "pseH", "pseI"]
s = lambda genes: P[genes].sum(axis=1)

# Cut-offs were chosen to reproduce the genome counts in Table 3 (n_trait); see README, "Trait definitions".
TRAITS = {
    "T6SS cluster": s(T6) >= 12,                       # 12 or more of 13 T6SS genes; n = 416
    "HemO cluster": s(HEMO) >= 8,                      # 8 or more of 10 genes (9 ACICU_RS046xx/045xx + hemO); n = 419
    "Csu fimbriae": s(CSU) >= 5,                       # 5 or more of 6 csu entries; n = 471
    "Bap": P["bap"] > 0,                               # n = 322
    "BauA (acinetobactin receptor)": P["bauA"] > 0,    # n = 328
    "PilA (type IV pilus)": P["pilA"] > 0,             # n = 288
    "Ata": P["ata"] > 0,                               # n = 32
    "CpaA": P["cpaA"] > 0,                             # n = 84
    "Quorum sensing (abaI/abaR)": (P["abaI"] > 0) & (P["abaR"] > 0),  # n = 425
    "Pseudaminic acid pathway (pse)": s(PSE) == 6,     # all six pse genes; n = 72
    "tviB (capsule)": P["tviB"] > 0,                   # n = 180
    "T6SS effectors (tse1–4, any)": s(["tse1", "tse2", "tse3", "tse4"]) > 0,  # n = 54
}
traits = pd.DataFrame({k: v.astype(int) for k, v in TRAITS.items()})
traits.to_csv(f"{R}/derived/traits.csv")
print("genomes", len(amr))
print(amr[list(cls)].sum().to_string())
print(traits.sum().to_string())
