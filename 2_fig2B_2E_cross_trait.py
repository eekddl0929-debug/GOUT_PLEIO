#!/usr/bin/env python3
"""
Cross-trait and single-trait analysis of PLEIO lead SNPs:
Figures 2B and 2E.

Input  : 03_pleio/results/pleio/lead_snp/final/PLEIO_Lead_LeadSNPs.csv, written by 03_pleio/leads.py
Output : (in --out)
         cross_trait_by_filter_group.csv          cross-trait association by filter group (Figure 2B)
         O_dominant_strata.csv                    O-dominant lead SNPs by strength of disease association
         KEGG_cross_vs_single.csv                 Enrichr KEGG_2026 (Figure 2E)
         pathway_set_comparison.csv               Fisher tests between gene sets
         gene_sets_cross_single.csv               gene sets prepared for Enrichr
         Fig2B_cross_trait.pdf, Fig2E_KEGG.pdf    simple plots

Definitions (Methods):
  cross-trait  : gout P < 0.05 AND paired-disease P < 0.05
  Bonferroni   : both P < 0.05 / (number of lead SNPs in the pair)
  single-trait : all remaining lead SNPs
  concordance  : sign(Beta_gout) == sign(Beta_outcome) (allele-aligned)
  O-dominant strata: disease -log10 P < 15, 15 to < 30, >= 30;
                     equal-size: all O-dominant CKD SNPs vs the same number of
                     O-dominant CAD SNPs with the smallest CAD P values
  Enrichr      : library KEGG_2026, default background; BH-adjusted P within each set
  Set comparison: two-sided Fisher's exact test of the proportion of genes annotated
                  to a pathway (cross-trait vs single-trait)

Run from the repository root. The first command keeps the analysis local.
  python3 05_enrichment/2_fig2B_2E_cross_trait.py --no-enrichr
  python3 05_enrichment/2_fig2B_2E_cross_trait.py
Omitting --no-enrichr submits gene lists to the Enrichr service.
Requires: pandas, numpy, scipy, matplotlib, requests (for Enrichr)
"""
import argparse, os, time
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, binomtest

GROUPS = ["E-dominant", "O-dominant", "PLEIO-only", "E-O-shared"]
LIBRARY = "KEGG_2026"
FOCUS_TERMS = ["CHOLESTEROL METABOLISM", "INSULIN RESISTANCE"]
ENRICHR = "https://maayanlab.cloud/Enrichr"


# ----------------------------------------------------------------------------- input
def load(args):
    d = pd.read_csv(args.leads).rename(columns={"P_Gout": "P_gout", "P_Outcome": "P_outcome",
                                                "Classification": "Filter_group", "Gene": "Nearest_gene"})
    for c in ["P_gout", "P_outcome", "Beta_gout", "Beta_outcome"]:
        d[c] = pd.to_numeric(d[c])
    n_pair = d.groupby(["Gout_GWAS", "Outcome"])["SNP"].transform("size")
    d["both"] = (d.P_gout < 0.05) & (d.P_outcome < 0.05)
    d["both_bonf"] = (d.P_gout < 0.05 / n_pair) & (d.P_outcome < 0.05 / n_pair)
    d["concordant"] = np.sign(d.Beta_gout) == np.sign(d.Beta_outcome)
    return d


def fisher(a, n, b, m):
    return fisher_exact([[a, n - a], [b, m - b]], alternative="two-sided")[1]


# ----------------------------------------------------------------------------- Fig 2B
def table_cross_trait(d):
    rows = []
    for g in sorted(d.Gout_GWAS.unique()):
        for o in ["CKD", "CAD"]:
            for grp in GROUPS + ["All"]:
                x = d[(d.Gout_GWAS == g) & (d.Outcome == o)]
                if grp != "All":
                    x = x[x.Filter_group == grp]
                n, nb = len(x), int(x.both.sum())
                ncb = int((x.both & x.concordant).sum())
                rows.append(dict(Gout_GWAS=g, Outcome=o, Filter_group=grp, N_lead_SNPs=n,
                                 N_concordant=int(x.concordant.sum()),
                                 **{"N_both_P<0.05": nb, "N_both_Bonferroni": int(x.both_bonf.sum())},
                                 N_concordant_among_both=ncb,
                                 Binomial_P_concordance_among_both=(binomtest(ncb, nb, 0.5).pvalue if nb else np.nan)))
    t = pd.DataFrame(rows)
    for col, base in [("Pct_concordant", "N_concordant"), ("Pct_both_P<0.05", "N_both_P<0.05"),
                      ("Pct_both_Bonferroni", "N_both_Bonferroni")]:
        t[col] = (100 * t[base] / t.N_lead_SNPs).round(1)
    t["Pct_concordant_among_both"] = (100 * t.N_concordant_among_both / t["N_both_P<0.05"]).round(1)
    # CKD vs CAD within the same gout GWAS and filter group
    for col, num in [("Fisher_P_both_CKD_vs_CAD", "N_both_P<0.05"),
                     ("Fisher_P_Bonferroni_CKD_vs_CAD", "N_both_Bonferroni"),
                     ("Fisher_P_concordance_CKD_vs_CAD", "N_concordant")]:
        vals = {}
        for (g, grp), s in t.groupby(["Gout_GWAS", "Filter_group"]):
            k = s.set_index("Outcome")
            vals[(g, grp)] = fisher(k.loc["CKD", num], k.loc["CKD", "N_lead_SNPs"],
                                    k.loc["CAD", num], k.loc["CAD", "N_lead_SNPs"])
        t[col] = [vals[(g, grp)] for g, grp in zip(t.Gout_GWAS, t.Filter_group)]
    return t


def table_strata(d):
    rows = []
    o = d[d.Filter_group == "O-dominant"].copy()
    o["mlp"] = -np.log10(o.P_outcome)
    strata = [("−log10 P < 15", lambda v: v < 15), ("15 ≤ −log10 P < 30", lambda v: (v >= 15) & (v < 30)),
              ("−log10 P ≥ 30", lambda v: v >= 30)]
    for g in sorted(o.Gout_GWAS.unique()):
        k = o[(o.Gout_GWAS == g) & (o.Outcome == "CKD")]
        c = o[(o.Gout_GWAS == g) & (o.Outcome == "CAD")]
        for name, f in strata:
            ks, cs = k[f(k.mlp)], c[f(c.mlp)]
            rows.append([g, "Disease P-value stratum", name, len(ks), int((ks.P_gout < .05).sum()),
                         len(cs), int((cs.P_gout < .05).sum())])
        n = len(k)
        ct = c.nsmallest(n, "P_outcome")
        rows.append([g, "Smallest disease P values", f"All {n} (CKD) vs. {n} with smallest P (CAD)",
                     n, int((k.P_gout < .05).sum()), n, int((ct.P_gout < .05).sum())])
    t = pd.DataFrame(rows, columns=["Gout_GWAS", "Analysis", "Stratum", "N_O-dominant_CKD", "N_gout_P<0.05_CKD",
                                    "N_O-dominant_CAD", "N_gout_P<0.05_CAD"])
    t["Pct_CKD"] = (100 * t["N_gout_P<0.05_CKD"] / t["N_O-dominant_CKD"]).round(1)
    t["Pct_CAD"] = (100 * t["N_gout_P<0.05_CAD"] / t["N_O-dominant_CAD"]).round(1)
    t["Fisher_P_CKD_vs_CAD"] = [fisher(a, n, b, m) for a, n, b, m in
                                zip(t["N_gout_P<0.05_CKD"], t["N_O-dominant_CKD"], t["N_gout_P<0.05_CAD"], t["N_O-dominant_CAD"])]
    return t


# ----------------------------------------------------------------------------- Fig 2E
def gene_sets(d):
    sets = {}
    for (g, o), x in d.groupby(["Gout_GWAS", "Outcome"]):
        sets[(g, o, "Cross-trait")] = sorted(set(x.loc[x.both, "Nearest_gene"].dropna()))
        sets[(g, o, "Single-trait")] = sorted(set(x.loc[~x.both, "Nearest_gene"].dropna()))
    return sets


def enrichr(genes, library=LIBRARY, retries=4):
    import requests
    for k in range(retries):
        try:
            r = requests.post(f"{ENRICHR}/addList", files={"list": (None, "\n".join(genes)),
                                                           "description": (None, "pleio")}, timeout=60)
            r.raise_for_status()
            uid = r.json()["userListId"]
            r = requests.get(f"{ENRICHR}/enrich", params={"userListId": uid, "backgroundType": library}, timeout=60)
            r.raise_for_status()
            res = r.json()[library]
            # [rank, term, P, z, combined, genes, adjP, old P, old adjP]
            return pd.DataFrame([dict(Term=x[1].upper(), P=x[2], Adjusted_P=x[6], Odds_ratio=x[3],
                                      Combined_score=x[4], Genes=";".join(x[5]), N_overlap=len(x[5]))
                                 for x in res])
        except Exception as e:
            time.sleep(3 * (k + 1))
            last = e
    raise RuntimeError(f"Enrichr failed: {last}")


def library_sizes(library=LIBRARY):
    """Number of genes per term, used for the Overlap column (k/term size)."""
    import requests
    r = requests.get(f"{ENRICHR}/geneSetLibrary", params={"mode": "text", "libraryName": library}, timeout=120)
    r.raise_for_status()
    sizes = {}
    for line in r.text.splitlines():
        p = line.split("\t")
        sizes[p[0].upper()] = len([x for x in p[2:] if x])
    return sizes


def table_kegg(sets):
    sizes = library_sizes()
    out = []
    for (g, o, s), genes in sets.items():
        e = enrichr(genes)
        e.insert(0, "N_input_genes", len(genes))
        e.insert(0, "Gene_set", s); e.insert(0, "Outcome", o); e.insert(0, "Gout_GWAS", g)
        e["Overlap"] = [f"{n}/{sizes.get(t, np.nan)}" for n, t in zip(e.N_overlap, e.Term)]
        out.append(e)
        time.sleep(1)
    return pd.concat(out, ignore_index=True)


def pathway_comparison(kegg, sets):
    rows = []
    for (g, o) in sorted({(k[0], k[1]) for k in sets}):
        for term in FOCUS_TERMS:
            row = dict(Gout_GWAS=g, Outcome=o, Term=term)
            cnt = {}
            for s in ["Cross-trait", "Single-trait"]:
                hit = kegg[(kegg.Gout_GWAS == g) & (kegg.Outcome == o) & (kegg.Gene_set == s) & (kegg.Term == term)]
                k = int(hit.N_overlap.iloc[0]) if len(hit) else 0
                n = len(sets[(g, o, s)])
                cnt[s] = (k, n)
                row[f"{s}_genes"] = f"{k}/{n}"
                row[f"{s}_FDR_P"] = hit.Adjusted_P.iloc[0] if len(hit) else np.nan
            row["Fisher_P_cross_vs_single"] = fisher(*cnt["Cross-trait"], *cnt["Single-trait"])
            rows.append(row)
    return pd.DataFrame(rows)


# ----------------------------------------------------------------------------- plots
def plot_2b(t, path, gwas="Gout GWAS 1"):
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 2, figsize=(8, 3.2), sharey=True)
    for ax, o in zip(axes, ["CKD", "CAD"]):
        x = t[(t.Gout_GWAS == gwas) & (t.Outcome == o) & (t.Filter_group != "All")].set_index("Filter_group").loc[GROUPS]
        pct = x["N_both_P<0.05"] / x.N_lead_SNPs
        ypos = np.arange(len(GROUPS))
        ax.barh(ypos, [1] * 4, color="#d0d0d0")
        ax.barh(ypos, pct.values, color="#5b3f99")
        ax.set_yticks(ypos, GROUPS)
        for i, (a, n) in enumerate(zip(x["N_both_P<0.05"], x.N_lead_SNPs)):
            ax.text(1.02, i, f"{a}/{n} ({100 * a / n:.0f}%)", va="center", fontsize=8)
        ax.set_xlim(0, 1.45); ax.set_title(f"gout-{o}"); ax.set_xticks([])
    axes[0].invert_yaxis()  # shared y axis: invert once
    fig.suptitle("Lead SNPs with signal in both traits (P < 0.05)", fontsize=10)
    fig.tight_layout(); fig.savefig(path); plt.close(fig)


def plot_2e(cmp, path, gwas="Gout GWAS 1"):
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 2, figsize=(8, 3.2), sharey=True)
    for ax, o in zip(axes, ["CKD", "CAD"]):
        x = cmp[(cmp.Gout_GWAS == gwas) & (cmp.Outcome == o)].set_index("Term").loc[FOCUS_TERMS]
        pos = np.arange(len(FOCUS_TERMS))
        for j, (s, col) in enumerate([("Single-trait", "#bdbdbd"), ("Cross-trait", "#5b3f99")]):
            y = -np.log10(x[f"{s}_FDR_P"].fillna(1))
            ax.bar(pos + (j - .5) * .38, y, .38, color=col, label=s)
            for p_, yy, lab in zip(pos + (j - .5) * .38, y, x[f"{s}_genes"]):
                ax.text(p_, yy + .1, "n=" + lab.split("/")[0], ha="center", fontsize=7)
        ax.axhline(-np.log10(0.05), ls="--", c="grey", lw=.8)
        ax.set_xticks(pos, ["Cholesterol\nmetabolism", "Insulin\nresistance"]); ax.set_title(f"gout-{o}")
    axes[0].set_ylabel("−log10(FDR P)"); axes[1].legend(frameon=False, fontsize=8)
    fig.tight_layout(); fig.savefig(path); plt.close(fig)


# ----------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--leads", default="03_pleio/results/pleio/lead_snp/final/PLEIO_Lead_LeadSNPs.csv")
    ap.add_argument("--out", default="05_enrichment/results/cross_trait"); ap.add_argument("--no-enrichr", action="store_true")
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    d = load(args)

    cross = table_cross_trait(d); cross.to_csv(f"{args.out}/cross_trait_by_filter_group.csv", index=False)
    st = table_strata(d); st.to_csv(f"{args.out}/O_dominant_strata.csv", index=False)
    plot_2b(cross, f"{args.out}/Fig2B_cross_trait.pdf")

    sets = gene_sets(d)
    pd.DataFrame([dict(Gout_GWAS=g, Outcome=o, Gene_set=s, N_genes=len(v), Genes=";".join(v))
                  for (g, o, s), v in sets.items()]).to_csv(f"{args.out}/gene_sets_cross_single.csv", index=False)
    if not args.no_enrichr:
        kegg = table_kegg(sets); kegg.to_csv(f"{args.out}/KEGG_cross_vs_single.csv", index=False)
        cmp = pathway_comparison(kegg, sets); cmp.to_csv(f"{args.out}/pathway_set_comparison.csv", index=False)
        plot_2e(cmp, f"{args.out}/Fig2E_KEGG.pdf")
    print("done:", args.out)


if __name__ == "__main__":
    main()
