#!/usr/bin/env python3
"""KEGG and GO over-representation for genes assigned to all PLEIO lead SNPs.

One-sided Fisher's exact (hypergeometric) tests on the Enrichr libraries KEGG_2026 and
GO_Biological_Process_2026, with Benjamini-Hochberg adjustment within each gout GWAS, disease pair and library.
The default background is the 20,000 genes used by Enrichr. The sensitivity analysis uses the protein-coding
genes covered by PLEIO input SNPs, written by 05_enrichment/1_go_preprocess.R.
Library files are downloaded once from Enrichr. Gene lists are analyzed locally and are not uploaded.

Run from the repository root:
  python3 05_enrichment/3_all_lead_enrichment.py                     # 20,000-gene background
  python3 05_enrichment/3_all_lead_enrichment.py --coding-background # PLEIO-covered coding genes
Requires: pandas, scipy
"""
import argparse, math, os, urllib.request
import pandas as pd
from scipy.stats import hypergeom

LIBRARIES = {"KEGG": "KEGG_2026", "GO_BP": "GO_Biological_Process_2026"}
URL = "https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName="
N_DEFAULT = 20000
GROUPS = ["E-dominant", "O-dominant", "PLEIO-only", "E-O-shared"]
PRIORITY = ["E-O-shared", "PLEIO-only", "E-dominant", "O-dominant"]  # one group per gene
PAIR = {("Gout GWAS 1", "CKD"): "GOUT_with_UA_CKD", ("Gout GWAS 1", "CAD"): "GOUT_with_UA_CAD",
        ("Gout GWAS 2", "CKD"): "GOUT_no_UA_CKD", ("Gout GWAS 2", "CAD"): "GOUT_no_UA_CAD"}


def library(name, folder):
    path = os.path.join(folder, name + ".txt")
    if not os.path.exists(path):
        os.makedirs(folder, exist_ok=True)
        with urllib.request.urlopen(URL + name, timeout=120) as r:
            text = r.read().decode("utf-8")
        with open(path, "w", encoding="utf-8") as f:
            f.write(text)
    sets = {}
    with open(path, encoding="utf-8") as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            genes = {x.split(",")[0].upper() for x in p[2:] if x}
            if genes:
                sets[p[0]] = genes
    return sets


def leads(path):
    d = pd.read_csv(path).rename(columns={"P_Gout": "P_gout", "P_Outcome": "P_outcome", "Classification": "Filter_group"})
    d["both"] = (pd.to_numeric(d.P_gout) < 0.05) & (pd.to_numeric(d.P_outcome) < 0.05)
    d["Gene"] = d.Gene.astype(str).str.upper()
    return d


def bh(p):
    s = p.sort_values(ascending=False)
    q = (s * len(s) / range(len(s), 0, -1)).cummin().clip(upper=1)
    return q.reindex(p.index)


def test(x, sets, background):
    """x: lead SNP rows of one gout GWAS and disease pair."""
    genes = set(x.Gene)
    group = {g: min(r, key=PRIORITY.index) for g, r in x.groupby("Gene").Filter_group}
    both = set(x.loc[x.both, "Gene"])
    n_total = N_DEFAULT
    if background is not None:
        genes &= background
        n_total = len(background)
    n, rows = len(genes), []
    for term, members in sets.items():
        if background is not None:
            members = members & background
        hit = sorted(genes & members)
        k, m = len(hit), len(members)
        if not k:
            continue
        p = hypergeom.sf(k - 1, n_total, m, n)
        den = (m - k) * (n - k)
        odds = k * (n_total - m - n + k) / den if den else math.inf
        rows.append({"Term": term, "Overlap": f"{k}/{m}", "P": p, "Odds_ratio": odds,
                     "Combined_score": -math.log(p) * odds if p > 0 else math.inf, "Genes": ";".join(hit),
                     **{"N_" + g: sum(group[h] == g for h in hit) for g in GROUPS},
                     "N_genes_both_P<0.05": sum(h in both for h in hit)})
    t = pd.DataFrame(rows)
    t.insert(3, "Adjusted_P", bh(t.P))
    return t.sort_values("P", kind="stable"), n, n_total


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--leads", default="03_pleio/results/pleio/lead_snp/final/PLEIO_Lead_LeadSNPs.csv")
    ap.add_argument("--library-dir", default="05_enrichment/reference")
    ap.add_argument("--coding-background", action="store_true")
    ap.add_argument("--background-dir", default="05_enrichment/results/GO_background")
    ap.add_argument("--out", default="05_enrichment/results/all_lead")
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    d = leads(args.leads)
    for tag, name in LIBRARIES.items():
        sets, out = library(name, args.library_dir), []
        for (g, o), pair in PAIR.items():
            bg = None
            if args.coding_background:
                with open(os.path.join(args.background_dir, pair + "_coding_background.txt")) as f:
                    bg = {x.strip().upper() for x in f if x.strip()}
            t, n, n_total = test(d[(d.Gout_GWAS == g) & (d.Outcome == o)], sets, bg)
            t.insert(0, "Outcome", o); t.insert(0, "Gout_GWAS", g)
            out.append(t)
            print(f"{tag} {g} {o}: {n} genes, background {n_total}, {len(t)} terms, "
                  f"{(t.Adjusted_P < 0.05).sum()} with FDR P < 0.05")
        suffix = "_coding_background" if args.coding_background else ""
        pd.concat(out).to_csv(os.path.join(args.out, tag + suffix + ".csv"), index=False)


if __name__ == "__main__":
    main()
