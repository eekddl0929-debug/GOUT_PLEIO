#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Figure 3B. PRKAG2 and CFL1/OVOL1 in gout GWAS 1, CKD and CAD.

Run bash 06_figures/10_run_fig3b.sh from the repository root. Inputs are GRCh37.
Colocalization results come from 04_coloc/results. Single-trait P values come
from the full GWAS files, and PLINK calculates LD using the EUR panel.
"""
import os
import re
import sys
import gzip
import shutil
import argparse
import subprocess
import urllib.request
from zlib import error as zlib_error

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle, Patch

DEF_GWAS_DIR = "03_pleio/work/processed"
DEF_COLOC_DIR = "04_coloc/results"
DEF_OUT_DIR = "06_figures/results/regional"
TRAITS = ["Gout", "CKD", "CAD"]
GWAS_FILE_NAMES = {
    "Gout": "GOUT_with_UA_processed.txt",   # GOUT GWAS 1
    "CKD": "CKD_processed.txt",
    "CAD": "CAD_processed.txt",
}

GTF_URL = {
    "hg19": "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_19/gencode.v19.annotation.gtf.gz",
}
R2_BINS = [  # (lower, upper, fill, edge, legend label)
    (0.8, 9.0, "#1f1f1f", "none", "r² ≥ 0.8"),
    (0.4, 0.8, "#6b6b6b", "none", "0.4–0.8"),
    (0.15, 0.4, "#a9a9a9", "none", "0.15–0.4"),
    (-9.0, 0.15, "#e6e6e6", "#b3b3b3", "< 0.15"),
]
SHARED_COLOR = "#D4AA5E"   # shared lead (Gout, CKD)
CKD_COLOR = "#8E6BB0"      # CKD lead
CAD_COLOR = "#2F6B63"      # CAD lead
LEAD_COLORS = {"shared": SHARED_COLOR, "ckd": CKD_COLOR, "cad": CAD_COLOR}
GENE_COLOR = "#4d4d4d"
VLINE_COLOR = "#D62728"    # position of the shared lead: red
GWSIG_COLOR = "#1F4E9C"    # P = 5e-8 line: dark blue
DIAMOND_EDGE = "#000000"   # edge of the lead diamonds
DIAMOND_EDGE_LW = 1.5
LEGEND_W = 1.45            # width of the legend column (inch, at font scale 1)
FONT_SCALE = 1.3           # scale of all text except gene names (change with --font-scale)
DEF_LOCUS_TAG = "PRKAG2=O-dominant,CFL1|OVOL1=E-O-shared"
DEF_FONT = "Arial"
DEF_FONT_DIR = "06_figures/reference/fonts"
GENE_TRACK_PAD = 0.35   # margin of the gene track (inch); smaller values lower the track
GENE_TRACK_PRESETS = {
    "compact": dict(fixed_h=1.09, row_h=None, bar=0.24, lab=0.20, ytop=0.45, ybot=0.20),
    "medium":  dict(fixed_h=None, row_h=0.30, bar=0.26, lab=0.22, ytop=0.45, ybot=0.05),
    "wide":    dict(fixed_h=None, row_h=0.45, bar=0.18, lab=0.16, ytop=0.55, ybot=0.15),
    "default": dict(fixed_h=None, row_h=0.26, bar=0.24, lab=0.20, ytop=0.40, ybot=0.10),
}

def log(msg):
    print(msg, flush=True)

def norm_chr(x):
    s = str(x).strip()
    s = re.sub(r"^chr", "", s, flags=re.I)
    s = re.sub(r"\.0$", "", s)
    return {"X": "23", "x": "23", "Y": "24", "y": "24"}.get(s, s)

def norm_chr_series(s):
    s = s.astype(str).str.strip()
    s = s.str.replace(r"^[cC][hH][rR]", "", regex=True).str.replace(r"\.0$", "", regex=True)
    return s.replace({"X": "23", "x": "23", "Y": "24", "y": "24"})

def detect_sep(path):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as f:
        line = f.readline()
    if "\t" in line:
        return "\t"
    if "," in line:
        return ","
    return r"\s+"

def fmt_pp(v):
    return "NA" if v is None or pd.isna(v) else f"{v:.2f}"

def setup_font(family, font_dir):
    """Register font files with matplotlib and use the font for text, math (−log10P) and PDF output."""
    from matplotlib import font_manager as fm
    n_added = 0
    if font_dir and os.path.isdir(font_dir):
        for fn in sorted(os.listdir(font_dir)):
            if fn.lower().endswith((".ttf", ".otf")):
                try:
                    fm.fontManager.addfont(os.path.join(font_dir, fn))
                    n_added += 1
                except Exception as e:
                    log(f"[WARN] Could not register font: {fn} ({e})")
    names = {f.name for f in fm.fontManager.ttflist}
    use = family
    if family not in names:
        use = next((f for f in ("Liberation Sans", "Arimo", "DejaVu Sans") if f in names), "DejaVu Sans")
        log(f"[WARN] Font '{family}' not found, using '{use}'. Set the TTF directory with --font-dir.")
    styles = sorted({(f.style, f.weight) for f in fm.fontManager.ttflist if f.name == use}, key=str)
    log(f"[font] using {use} ({n_added} files registered, styles: {', '.join(f'{s}/{w}' for s, w in styles)})")
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": [use, "DejaVu Sans"],
        "mathtext.fontset": "custom",             # use the same font for math such as −log10P
        "mathtext.rm": use,
        "mathtext.it": f"{use}:italic",
        "mathtext.bf": f"{use}:bold",
        "mathtext.sf": use,
        "mathtext.cal": use,                      # (avoids a warning about the 'cursive' font)
        "pdf.fonttype": 42,                       # save PDF text as editable TrueType
        "ps.fonttype": 42,
    })

def read_coloc(folder, trait, gout_gwas, window=500):
    """Colocalization loci of one gout GWAS, disease and window size."""
    path = os.path.join(folder, f"{window}kb", "coloc", "main", "coloc_locus_results.csv")
    if not os.path.exists(path):
        sys.exit(f"[ERROR] {path} not found. Run 04_coloc/2_coloc_abf.R with COLOC_KB={window} first.")
    df = pd.read_csv(path)
    df = df[(df["Gout_definition"] == gout_gwas) & (df["Outcome"] == trait)]
    if df.empty:
        sys.exit(f"[ERROR] {path} has no {gout_gwas} loci for {trait}.")
    log(f"[coloc] {trait}: {len(df)} loci, {gout_gwas}, {window} kb windows")
    return pd.DataFrame({"Chr": df["CHR"].map(norm_chr), "Start": df["locus_start"].astype(np.int64),
                         "End": df["locus_end"].astype(np.int64), "Lead_SNPs": df["locus_lead_SNPs"],
                         "Nearest_genes": df["Locus_label"].fillna(""), "PP.H3": df["PP.H3"],
                         "PP.H4": df["PP.H4"]}).reset_index(drop=True)

def split_tokens(s):
    return [t for t in re.split(r"[\s,;/|]+", str(s)) if t and t.lower() != "nan"]

def overlap(a_s, a_e, b_s, b_e):
    return max(0, min(a_e, b_e) - max(a_s, b_s))

def match_row(row, other, max_dist=500_000):
    """Row on the same chromosome with the largest overlap, or the nearest row if none overlaps."""
    sub = other[other["Chr"] == row["Chr"]]
    if sub.empty:
        return None
    ov = sub.apply(lambda r: overlap(row["Start"], row["End"], r["Start"], r["End"]), axis=1)
    if ov.max() > 0:
        return sub.loc[ov.idxmax()]
    c = (row["Start"] + row["End"]) / 2
    dist = ((sub["Start"] + sub["End"]) / 2 - c).abs()
    return sub.loc[dist.idxmin()] if dist.min() <= max_dist else None

def make_locus(label, ckd_row, cad_row):
    rows = [r for r in (ckd_row, cad_row) if r is not None]
    chr_ = rows[0]["Chr"]
    start = int(min(r["Start"] for r in rows))
    end = int(max(r["End"] for r in rows))
    leads = []
    for r in rows:
        leads += [t for t in split_tokens(r["Lead_SNPs"]) if t not in leads]
    g = lambda r, c: (r[c] if r is not None else np.nan)
    return {
        "id": f"{re.sub(r'[^A-Za-z0-9]', '_', label)}_chr{chr_}_{start}_{end}",
        "label": label, "chr": chr_, "start": start, "end": end,
        "lead_snps": leads,
        "ckd_leads": split_tokens(ckd_row["Lead_SNPs"]) if ckd_row is not None else [],
        "ckd_h3": g(ckd_row, "PP.H3"), "ckd_h4": g(ckd_row, "PP.H4"),
        "cad_h3": g(cad_row, "PP.H3"), "cad_h4": g(cad_row, "PP.H4"),
        "genes": (ckd_row if ckd_row is not None else cad_row)["Nearest_genes"],
    }

def select_loci(ckd, cad, gene_spec):
    loci = []
    for spec in gene_spec:
        alts = [a.strip().upper() for a in spec.split("|") if a.strip()]
        found = None
        for tab_name, tab in (("CKD", ckd), ("CAD", cad)):
            for _, r in tab.iterrows():
                toks = [t.upper() for t in split_tokens(r["Nearest_genes"])]
                hit = next((a for a in alts if a in toks), None)
                if hit:
                    found = (tab_name, r, hit)
                    break
            if found:
                break
        if not found:
            log(f"[WARN] Gene '{spec}' not found in the colocalization results, skipped.")
            continue
        tab_name, r, hit = found
        if hit in ("CFL1", "OVOL1"):
            hit = "CFL1/OVOL1"
        if tab_name == "CKD":
            loci.append(make_locus(hit, r, match_row(r, cad)))
        else:
            loci.append(make_locus(hit, match_row(r, ckd), r))
    return loci

def _to_float(x):
    """Convert with Python float, because pandas reads long decimals such as 0.000…0004278 (P < 1e-16) as 0."""
    try:
        return float(x)
    except (TypeError, ValueError):
        return np.nan

def load_gwas_regions(gwas_files, loci, ext, cache_dir, force):
    out = {t: {} for t in TRAITS}
    for t in TRAITS:
        path = gwas_files[t]
        need = []
        for L in loci:
            cf = os.path.join(cache_dir, f"{L['id']}_ext{ext // 1000}kb_{t}.tsv.gz")
            if os.path.exists(cf) and not force:
                out[t][L["id"]] = pd.read_csv(cf, sep="\t", dtype={"CHR": str, "SNP": str})
            else:
                need.append((L, cf))
        if not need:
            log(f"[gwas] {t}: using the cache (use --force if the source file has changed)")
            continue
        if not os.path.exists(path):
            sys.exit(f"[ERROR] GWAS file not found: {path}")
        log(f"[gwas] {t}: reading {path} (large files can take several minutes)")
        parts = {L["id"]: [] for L, _ in need}
        reader = pd.read_csv(path, sep=detect_sep(path), usecols=["CHR", "SNP", "BP", "P"],
                             dtype={"CHR": str, "SNP": str, "BP": str, "P": str},
                             chunksize=2_000_000)
        for ch in reader:
            ch["CHR"] = norm_chr_series(ch["CHR"])
            ch["BP"] = pd.to_numeric(ch["BP"], errors="coerce")
            chr_v, bp_v = ch["CHR"].values, ch["BP"].values
            for L, _ in need:
                m = (chr_v == L["chr"]) & (bp_v >= L["start"] - ext) & (bp_v <= L["end"] + ext)
                if m.any():
                    parts[L["id"]].append(ch.loc[m].copy())
        for L, cf in need:
            df = pd.concat(parts[L["id"]]) if parts[L["id"]] else pd.DataFrame(columns=["CHR", "SNP", "BP", "P"])
            df["P_raw"] = df["P"].astype(str)
            df["P"] = pd.to_numeric(df["P"].map(_to_float), errors="coerce")
            df = df.dropna(subset=["BP"])

            bad = df[(df["P"] <= 0) | (df["P"] > 1) | df["P"].isna()]
            if len(bad):
                log(f"[WARN] {L['label']}/{t}: {len(bad):,} invalid P values (<= 0, > 1 or not numeric) excluded. Examples:\n"
                    f"{bad.head(5)[['SNP', 'BP', 'P_raw']].to_string(index=False)}")
            df = df[(df["P"] > 0) & (df["P"] <= 1)]
            tiny = df[df["P"] < 1e-300]
            if len(tiny):
                log(f"[WARN] {L['label']}/{t}: {len(tiny):,} SNPs with P < 1e-300 (shown as 300 in the figure)")

            dup = df[df["SNP"].duplicated(keep=False)]
            if len(dup):
                log(f"[WARN] {L['label']}/{t}: {dup['SNP'].nunique():,} duplicated SNP IDs (the smallest P is used). Examples:\n"
                    f"{dup.sort_values('SNP').head(6)[['SNP', 'BP', 'P_raw']].to_string(index=False)}")

            df["P"] = df["P"].clip(lower=1e-300)
            df["BP"] = df["BP"].astype(np.int64)
            df = df.drop(columns="P_raw")
            df = df.sort_values("P").drop_duplicates("SNP").sort_values("BP").reset_index(drop=True)
            df.to_csv(cf, sep="\t", index=False, compression="gzip")
            out[t][L["id"]] = df
            log(f"        {L['label']}: {len(df):,} SNPs")
    return out

def bfile_for(ld_ref, chr_):
    return ld_ref.replace("{chr}", chr_)

def load_ref_positions(ld_ref, loci, ext):
    out = {L["id"]: [] for L in loci}
    groups = {}
    for L in loci:
        groups.setdefault(bfile_for(ld_ref, L["chr"]), []).append(L)
    for bf, Ls in groups.items():
        bim = bf + ".bim"
        if not os.path.exists(bim):
            sys.exit(f"[ERROR] LD reference .bim not found: {bim}")
        log(f"[ref ] reading {bim}")
        for ch in pd.read_csv(bim, sep=r"\s+", header=None,
                              names=["CHR", "SNP", "CM", "BP", "A1", "A2"],
                              usecols=["CHR", "SNP", "BP"],
                              dtype={"CHR": str, "SNP": str, "BP": np.int64},
                              chunksize=2_000_000):
            ch["CHR"] = norm_chr_series(ch["CHR"])
            for L in Ls:
                m = (ch["CHR"].values == L["chr"]) & (ch["BP"].values >= L["start"] - ext) & \
                    (ch["BP"].values <= L["end"] + ext)
                if m.any():
                    out[L["id"]].append(ch.loc[m, ["SNP", "BP"]])
    return {k: (pd.concat(v).drop_duplicates() if v else pd.DataFrame(columns=["SNP", "BP"]))
            for k, v in out.items()}

def attach_ref_id(df, ref, trait, label):
    df = df.copy()
    ref_ids = set(ref["SNP"])
    df["REF_ID"] = df["SNP"].where(df["SNP"].isin(ref_ids))
    by_id = df["REF_ID"].notna().sum()

    m = df.merge(ref, on="SNP", suffixes=("", "_ref"))
    same = (m["BP"] == m["BP_ref"]).mean() if len(m) else np.nan
    allow_bp = not (len(m) >= 20 and same < 0.5)
    if not allow_bp:
        log(f"[WARN] {label}/{trait}: many SNPs have the same rsID but different positions ({same:.0%} agree). "
            f"The GWAS and LD reference may use different genome builds (hg19/hg38).")
    by_bp = 0
    if allow_bp:
        cnt = ref["BP"].value_counts()
        uniq = ref[ref["BP"].map(cnt) == 1].set_index("BP")["SNP"]
        miss = df["REF_ID"].isna()
        df.loc[miss, "REF_ID"] = df.loc[miss, "BP"].map(uniq)
        by_bp = df["REF_ID"].notna().sum() - by_id
    log(f"        {label}/{trait}: {len(df):,} SNPs, matched to the reference: {by_id:,} (rsID) + {by_bp:,} (position)")
    return df

def plink_r2(plink, bfile, chr_, xlim, snp, tmp_prefix, threads):
    cmd = [plink, "--bfile", bfile, "--chr", chr_,
           "--from-bp", str(max(1, int(xlim[0]))), "--to-bp", str(int(xlim[1])),
           "--r2", "--ld-snp", snp,
           "--ld-window-kb", "100000", "--ld-window", "99999999", "--ld-window-r2", "0",
           "--threads", str(threads), "--out", tmp_prefix]
    res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)
    ld_file = tmp_prefix + ".ld"
    if res.returncode != 0 or not os.path.exists(ld_file):
        log(f"[WARN] PLINK failed ({snp}). Log: {tmp_prefix}.log\n{res.stdout[-1500:]}\n{res.stderr[-800:]}")
        sys.exit("[ERROR] PLINK LD calculation failed.")
    ld = pd.read_csv(ld_file, sep=r"\s+", dtype={"SNP_B": str})
    if ld.empty:
        sys.exit(f"[ERROR] Empty LD output for {snp}")
    r2 = dict(zip(ld["SNP_B"], ld["R2"]))
    r2[snp] = 1.0
    return r2

def pick_lead_row(d, bp, snp=None):
    """For several rows at one position, use the row with the same rsID, otherwise the smallest P."""
    if bp is None:
        return None
    cand = d[d["BP"] == bp]
    if cand.empty:
        return None
    if snp is not None:
        s = cand[cand["SNP"] == snp]
        if len(s):
            return s.index[0]
    return cand["P"].idxmin()

def prepare_locus(L, data, ref_pos, args, tmp_dir, data_dir):
    raw = {t: data[t][L["id"]] for t in TRAITS}
    g, k, c = (raw[t].copy() for t in TRAITS)
    core = lambda d: d[(d["BP"] >= L["start"]) & (d["BP"] <= L["end"])]

    gk = g.merge(k[["BP", "SNP", "P"]], on="BP", suffixes=("_g", "_k"))
    # The two annotated Gout-CKD leads must occur at a shared GWAS position.
    shared = L["ckd_leads"][0]
    hit = gk.loc[(gk["SNP_g"] == shared) | (gk["SNP_k"] == shared), "BP"].unique()
    if len(hit) != 1:
        sys.exit(f"[ERROR] Cannot locate {shared} in both GWAS tracks.")
    shared_bp, src = int(hit[0]), "window center"
    c_core = core(c)
    if c_core.empty:
        sys.exit(f"[ERROR] Empty CAD window for {L['label']}")
    cad_idx = c_core["P"].idxmin()
    cad_lead, cad_bp = c.loc[cad_idx, "SNP"], int(c.loc[cad_idx, "BP"])
    # Verify the CAD minimum instead of substituting the printed SNP or P value.
    expected = {"PRKAG2": ("rs6464165", "rs73169678"),
                "CFL1/OVOL1": ("rs12576996", "rs644740")}
    if (shared, cad_lead) != expected[L["label"]]:
        sys.exit(f"[ERROR] Lead IDs differ from Figure 3B: {shared}, {cad_lead}")
    pad = args.pad_kb * 1000
    xlim = (L["start"] - pad, L["end"] + pad)
    cad_txt = f"{cad_lead} ({cad_bp:,})" if cad_bp is not None else "NA"
    log(f"[locus] {L['label']} chr{L['chr']}:{xlim[0]:,}-{xlim[1]:,} | shared lead {shared} "
        f"({shared_bp:,}; {src}) | CAD lead {cad_txt}")

    ref = ref_pos[L["id"]]
    bfile = bfile_for(args.ld_ref, L["chr"])
    g = attach_ref_id(g, ref, "Gout", L["label"])
    k = attach_ref_id(k, ref, "CKD", L["label"])
    c = attach_ref_id(c, ref, "CAD", L["label"])

    gout_idx = pick_lead_row(g, shared_bp, shared)
    ckd_kind, ckd_lead, ckd_bp = "shared", shared, shared_bp
    ckd_idx = pick_lead_row(k, shared_bp, shared)
    anc = g.loc[gout_idx, "REF_ID"]
    if pd.isna(anc):
        anc = k.loc[ckd_idx, "REF_ID"]
    anc_c = c.loc[cad_idx, "REF_ID"]
    if pd.isna(anc) or pd.isna(anc_c):
        sys.exit(f"[ERROR] Missing LD reference lead for {L['label']}")
    r2_shared = plink_r2(args.plink, bfile, L["chr"], xlim, anc, os.path.join(tmp_dir, f"{L['id']}_shared"),
                         args.threads)
    r2_ckd = r2_shared
    r2_cad = plink_r2(args.plink, bfile, L["chr"], xlim, anc_c, os.path.join(tmp_dir, f"{L['id']}_cad"),
                      args.threads)
    tracks = {}
    for t, d, r2, idx in (("Gout", g, r2_shared, gout_idx), ("CKD", k, r2_ckd, ckd_idx),
                          ("CAD", c, r2_cad, cad_idx)):
        d = d.copy()
        d["R2"] = d["REF_ID"].map(r2)
        d["is_lead"] = False
        if idx is not None:
            d.loc[idx, "R2"] = 1.0
            d.loc[idx, "is_lead"] = True
        d.to_csv(os.path.join(data_dir, f"{L['id']}_{t}_with_r2.tsv"), sep="\t", index=False)
        tracks[t] = d
        win = d[(d["BP"] >= xlim[0]) & (d["BP"] <= xlim[1])]
        lead_txt = ""
        if idx is not None:
            lead_txt = f"lead {d.loc[idx, 'SNP']} −log10P = {-np.log10(d.loc[idx, 'P']):.2f}, "
        if len(win):
            log(f"        {t}: {lead_txt}maximum −log10P in the region = {-np.log10(win['P'].min()):.2f} "
                f"({win.loc[win['P'].idxmin(), 'SNP']})")

    sub = f"CKD PP.H4 = {fmt_pp(L['ckd_h4'])} · CAD PP.H3 = {fmt_pp(L['cad_h3'])}"
    if L["cad_h3"] >= .8 and L["cad_h3_250"] < .8:
        sub += "†"
    return {"L": L, "xlim": xlim, "tracks": tracks, "subtitle": sub,
            "shared": shared, "shared_bp": shared_bp, "cad_lead": cad_lead, "cad_bp": cad_bp,
            "ckd_lead": ckd_lead, "ckd_bp": ckd_bp, "ckd_kind": ckd_kind}

def gz_ok(path):
    """Check that a gzip file can be read to the end (detects incomplete downloads)."""
    try:
        with gzip.open(path, "rb") as f:
            while f.read(1 << 24):
                pass
        return True
    except (EOFError, OSError, zlib_error):
        return False

def download(url, dest, tries=3):
    tmp = dest + ".part"
    for k in range(1, tries + 1):
        try:
            log(f"[gene] Downloading ({k}/{tries}): {url}")
            if os.path.exists(tmp):
                os.remove(tmp)
            urllib.request.urlretrieve(url, tmp)
            if gz_ok(tmp):
                os.replace(tmp, dest)
                return True
            log("[WARN] The downloaded file is incomplete. Trying again.")
        except Exception as e:
            log(f"[WARN] Download failed: {e}")
    if os.path.exists(tmp):
        os.remove(tmp)
    return False

def parse_gtf(gtf):
    rows = []
    opener = gzip.open if gtf.endswith(".gz") else open
    with opener(gtf, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 9 or p[2] != "gene":
                continue
            nm = re.search(r'gene_name "([^"]+)"', p[8])
            ty = re.search(r'gene_(?:type|biotype) "([^"]+)"', p[8])
            rows.append((norm_chr(p[0]), int(p[3]), int(p[4]),
                         nm.group(1) if nm else "", ty.group(1) if ty else "", p[6]))
    return pd.DataFrame(rows, columns=["chr", "start", "end", "gene", "type", "strand"])

def load_genes(args, ref_dir):
    if args.gene_file:
        g = pd.read_csv(args.gene_file, sep="\t")
        g.columns = [c.lower() for c in g.columns]
        g = g.rename(columns={"gene_name": "gene", "name": "gene", "chrom": "chr"})
        g["chr"] = g["chr"].map(norm_chr)
        if "type" not in g.columns:
            g["type"] = "protein_coding"
    else:
        cache = os.path.join(ref_dir, f"genes_{args.build}.tsv")
        if os.path.exists(cache):
            g = pd.read_csv(cache, sep="\t", dtype={"chr": str})
        else:
            url = GTF_URL[args.build]
            manual = (f"       To download it manually:\n"
                      f"       wget -c -O {os.path.join(ref_dir, os.path.basename(url))} {url}\n"
                      f"       (or download it elsewhere and set --gtf)")
            if args.gtf:
                gtf = args.gtf
                if gtf.endswith(".gz") and not gz_ok(gtf):
                    log(f"[WARN] {gtf} is damaged. Check the gene track.\n{manual}")
                    return None
            else:
                gtf = os.path.join(ref_dir, os.path.basename(url))
                if os.path.exists(gtf) and not gz_ok(gtf):
                    log(f"[WARN] {gtf} is damaged. It will be deleted and downloaded again.")
                    os.remove(gtf)
                if not os.path.exists(gtf) and not download(url, gtf):
                    log(f"[WARN] The GTF could not be downloaded. Check the gene track.\n{manual}")
                    return None
            log(f"[gene] parsing {gtf}")
            g = parse_gtf(gtf)
            g.to_csv(cache, sep="\t", index=False)
            log(f"[gene] {len(g):,} genes → {cache}")
    if args.gene_types != "all":
        g = g[g["type"].isin(args.gene_types.split(","))]
    return g

def r2_style(r2):
    r = np.nan_to_num(np.asarray(r2, dtype=float), nan=-1.0)
    fc = np.empty(len(r), dtype=object)
    ec = np.empty(len(r), dtype=object)
    for lo, hi, f, e, _ in R2_BINS:
        m = (r >= lo) & (r < hi)
        fc[m], ec[m] = f, (f if e == "none" else e)
    return list(fc), list(ec)

def parse_locus_tag(spec):
    """'PRKAG2=O-dominant,OVOL1|CFL1=E-O-shared' → {'PRKAG2': 'O-dominant', 'OVOL1': ..., 'CFL1': ...}"""
    out = {}
    for item in [x.strip() for x in (spec or "").split(",") if x.strip()]:
        if "=" not in item:
            sys.exit(f"[ERROR] Invalid --locus-tag: '{item}' (example: PRKAG2=O-dominant)")
        key, tag = item.split("=", 1)
        for k in key.split("|"):
            if k.strip():
                out[k.strip().upper()] = tag.strip()
    return out

def tag_for(tags, L):
    for n in [L["label"].upper()] + [t.upper() for t in split_tokens(L.get("genes", ""))]:
        if n in tags:
            return tags[n]
    return None

def draw_locus_title(fig, ax, L, tag, y, fs):
    """Draw 'PRKAG2 locus' (bold italic) and ' [O-dominant]' (italic) on one centered line."""
    t1 = ax.text(0.5, y, f"{L['label']} locus", transform=ax.transAxes, ha="center", va="bottom",
                 fontsize=11 * fs, fontweight="bold", style="italic")
    if not tag:
        return
    gap_pt = 3 * fs
    t2 = ax.annotate(f"[{tag}]", xy=(1, 0), xycoords=t1, xytext=(gap_pt, 0), textcoords="offset points",
                     ha="left", va="bottom", fontsize=11 * fs, fontweight="normal", style="italic")
    t1.set_ha("left")
    r = fig.canvas.get_renderer()
    w = t1.get_window_extent(r).width + gap_pt * fig.dpi / 72 + t2.get_window_extent(r).width
    t1.set_x(0.5 - w / ax.get_window_extent(r).width / 2)

def draw_track(ax, d, name, lead, kind, xlim, vline_bp, args):
    fs = args.font_scale
    d = d[(d["BP"] >= xlim[0]) & (d["BP"] <= xlim[1])].copy()
    d["r2s"] = d["R2"].fillna(-1)
    d = d.sort_values("r2s")
    y = -np.log10(d["P"]).values
    fc, ec = r2_style(d["R2"])
    fc, ec = np.array(fc, dtype=object), np.array(ec, dtype=object)
    ax.scatter(d["BP"].values / 1e6, y, s=16, c=list(fc), edgecolors=list(ec),
               linewidths=0.5, zorder=2, rasterized=True)
    ymax = y.max() if len(y) else 1
    if args.show_gwsig:
        ax.axhline(-np.log10(5e-8), ls=(0, (4, 2)), lw=0.9, color=GWSIG_COLOR, zorder=1)
        ymax = max(ymax, -np.log10(5e-8))
    if vline_bp is not None:
        ax.axvline(vline_bp / 1e6, ls="--", lw=1.0, color=VLINE_COLOR, zorder=1)
    lead_rows = d[d["is_lead"].astype(bool)] if "is_lead" in d.columns else d.iloc[0:0]
    if len(lead_rows):
        r = lead_rows.iloc[0]
        x, yl = r["BP"] / 1e6, -np.log10(r["P"])
        txt = lead if lead else r["SNP"]
        ax.scatter([x], [yl], marker="D", s=62, c=LEAD_COLORS.get(kind, SHARED_COLOR),
                   edgecolors=DIAMOND_EDGE, linewidths=DIAMOND_EDGE_LW, zorder=4)
        right = (r["BP"] - xlim[0]) / (xlim[1] - xlim[0]) > 0.72
        ax.annotate(txt, (x, yl), xytext=(-7 if right else 7, 3), textcoords="offset points",
                    ha="right" if right else "left", va="bottom", fontsize=7.5 * fs, zorder=5,
                    annotation_clip=False)
    ax.set_ylim(0, ymax * 1.18 + 0.3)
    ax.set_xlim(xlim[0] / 1e6, xlim[1] / 1e6)
    ax.text(0.015, 0.96, name, transform=ax.transAxes, ha="left", va="top", fontsize=9 * fs, fontweight="bold")
    ax.tick_params(labelsize=7 * fs, length=2.5)
    for s in ax.spines.values():
        s.set_color("#bdbdbd")

def layout_genes(genes, chr_, xlim, ax_width_in, max_rows):
    """Assign genes to rows without overlap. If there are too few rows, draw the bar without a name."""
    if genes is None:
        return [], 1
    g = genes[(genes["chr"] == chr_) & (genes["end"] >= xlim[0]) & (genes["start"] <= xlim[1])]
    g = g.sort_values("start")
    span = xlim[1] - xlim[0]
    char_bp = span * (0.060 / max(ax_width_in, 1))   # approximate width of one 7 pt italic character (bp)
    rows_end, placed = [], []
    for _, r in g.iterrows():
        s, e = max(r["start"], xlim[0]), min(r["end"], xlim[1])
        mid, half = (s + e) / 2, char_bp * (len(r["gene"]) + 2) / 2
        left, right = min(s, mid - half), max(e, mid + half)
        row = next((i for i, x in enumerate(rows_end) if x < left), None)
        show = True
        if row is None:
            if len(rows_end) < max_rows:
                rows_end.append(right)
                row = len(rows_end) - 1
            else:
                row = next((i for i, x in enumerate(rows_end) if x < s), int(np.argmin(rows_end)))
                show = False
        rows_end[row] = max(rows_end[row], right if show else e)
        placed.append((s, e, r["gene"], row, show))
    return placed, max(len(rows_end), 1)

def draw_genes(ax, placed, nrows, xlim, st):
    ax.set_xlim(xlim[0] / 1e6, xlim[1] / 1e6)
    ax.set_yticks([])
    for sp in ("left", "right", "top"):
        ax.spines[sp].set_visible(False)
    ax.spines["bottom"].set_color("#bdbdbd")
    ax.tick_params(labelsize=7, length=2.5)
    span = xlim[1] - xlim[0]
    for s, e, name, row, show in placed:
        ax.add_patch(Rectangle((s / 1e6, -row - st["bar"] / 2), max((e - s) / 1e6, span / 1e6 * 0.002), st["bar"],
                               facecolor=GENE_COLOR, edgecolor="none"))
        if show:
            ax.text((s + e) / 2e6, -row - st["lab"], name, ha="center", va="top", fontsize=7, style="italic")
    ax.set_ylim(-nrows + st["ybot"], st["ytop"])

def draw_legends(fig, results, args, x0, y_top):
    """Legend on the right: r² color blocks above, lead diamonds below."""
    fs = args.font_scale
    r2_handles = [Patch(facecolor=f, edgecolor=(f if e == "none" else e), linewidth=0.6,
                        label=lab.replace("r² ", ""))          # the title is r², so 'r² ≥ 0.8' becomes '≥ 0.8'
                  for _, _, f, e, lab in R2_BINS]
    leg1 = fig.legend(handles=r2_handles, title="r²", loc="upper left", bbox_to_anchor=(x0, y_top),
                      frameon=False, fontsize=7.5 * fs, title_fontsize=8.5 * fs,
                      handlelength=1.4, handleheight=1.4, labelspacing=0.0, handletextpad=0.6, borderaxespad=0.0,
                      borderpad=0.0)
    leg1._legend_box.align = "left"   # align the title 'r²' to the left
    diamond = lambda col, lab: Line2D([], [], ls="", marker="D", markersize=6 * fs, markerfacecolor=col,
                                      markeredgecolor=DIAMOND_EDGE, markeredgewidth=DIAMOND_EDGE_LW, label=lab)
    handles = [diamond(SHARED_COLOR, "shared lead\n(Gout, CKD)")]
    handles.append(diamond(CAD_COLOR, "CAD lead"))
    fig.canvas.draw()   # the height of leg1 is needed to place the next legend below it
    bb = leg1.get_window_extent(fig.canvas.get_renderer()).transformed(fig.transFigure.inverted())
    leg2 = fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(x0, bb.y0 - 0.025),
                      frameon=False, fontsize=7.5 * fs, handlelength=1.4, handletextpad=0.6, labelspacing=0.7,
                      borderaxespad=0.0, borderpad=0.0)

def plot_loci(results, genes, out_prefix, args, preset):
    n = len(results)
    col_w, track_h = args.col_width, args.track_height   # width of one locus column / height of one track (inch)
    st = dict(GENE_TRACK_PRESETS[preset])
    if args.gene_row_height:                      # overrides the row height of the preset
        st.update(fixed_h=None, row_h=args.gene_row_height)
    ref_rows = [layout_genes(genes, R["L"]["chr"], R["xlim"], 4.4 * 0.85, args.max_gene_rows)[1] for R in results]
    layouts = [layout_genes(genes, R["L"]["chr"], R["xlim"], col_w * 0.85, min(args.max_gene_rows, rr))
               for R, rr in zip(results, ref_rows)]
    nrows_max = max(nr for _, nr in layouts)
    if st["fixed_h"]:
        gene_ratio = st["fixed_h"]
    else:
        gene_ratio = st["row_h"] * nrows_max + GENE_TRACK_PAD
    fs = args.font_scale                           # scale of text except gene names
    top_in, bottom_in = 0.85 * fs, 0.55 * fs       # space for the title / x-axis label
    left_in = 0.95 * fs                            # space for the y-axis label and ticks
    legend_w = LEGEND_W * fs                       # width of the legend column (inch)
    fig_h = top_in + 3 * track_h + gene_ratio + bottom_in
    fig_w = left_in + col_w * n + legend_w + 0.15
    fig = plt.figure(figsize=(fig_w, fig_h))
    gs = fig.add_gridspec(4, n, height_ratios=[track_h, track_h, track_h, gene_ratio], hspace=0.10,
                          wspace=0.30 * fs, left=left_in / fig_w, right=1 - (legend_w + 0.15) / fig_w,
                          top=1 - top_in / fig_h, bottom=bottom_in / fig_h)
    for j, R in enumerate(results):
        L, xlim = R["L"], R["xlim"]
        ax0 = fig.add_subplot(gs[0, j])
        axes = [ax0] + [fig.add_subplot(gs[i, j], sharex=ax0) for i in (1, 2)]
        gax = fig.add_subplot(gs[3, j], sharex=ax0)
        lead_info = {"Gout": (R["shared"], "shared"),
                     "CKD": (R["ckd_lead"], R["ckd_kind"]),
                     "CAD": (R["cad_lead"], "cad")}
        for ax, t in zip(axes, TRAITS):
            lead, kind = lead_info[t]
            draw_track(ax, R["tracks"][t], t, lead, kind, xlim, R["shared_bp"], args)
            plt.setp(ax.get_xticklabels(), visible=False)
        placed, nrows = layouts[j]
        draw_genes(gax, placed, nrows_max, xlim, st)          # gene names stay at 7 pt
        ticks = np.arange(np.ceil(xlim[0] / 250000), np.floor(xlim[1] / 250000) + 1) / 4
        gax.set_xticks(ticks, [f"{v:.2f}" for v in ticks])
        if j == 0:
            axes[1].set_ylabel(r"$-\log_{10}P$", fontsize=8 * fs)
        gax.tick_params(axis="x", labelsize=7 * fs)           # larger x-axis tick labels
        gax.set_xlabel(f"Chromosome {L['chr']} position (Mb)", fontsize=8 * fs)
        axes[0].set_title(R["subtitle"], fontsize=8.5 * fs, pad=4)
        draw_locus_title(fig, axes[0], L, tag_for(args.locus_tags, L), 1 + 0.24 * fs / track_h, fs)
    draw_legends(fig, results, args, x0=1 - legend_w / fig_w, y_top=0.69)
    for ext in ("png", "pdf"):
        fig.savefig(f"{out_prefix}.{ext}", dpi=300)
    plt.close(fig)
    log(f"[plot] {out_prefix}.png / .pdf  (gene track: {preset})")

def parse_args():
    p = argparse.ArgumentParser(description="Gout/CKD/CAD regional association plot")
    p.add_argument("--ld-ref", default=os.environ.get("LD_REF"),
                   help="1000G EUR plink bfile prefix. Use {chr} for files split by chromosome (example: 06_figures/reference/1000G.EUR.QC.{chr})")
    p.add_argument("--plink", default=os.environ.get("PLINK", "plink"))
    p.set_defaults(genes="PRKAG2,CFL1|OVOL1", show_gwsig=True, gout_gwas="with_UA",
                   pad_kb=100, build="hg19", gene_track="default", gene_row_height=None,
                   locus_tag=DEF_LOCUS_TAG, col_width=3.0, track_height=1.9, font_scale=FONT_SCALE)
    p.add_argument("--gtf", default=None, help="path of the GENCODE GTF(.gz), if it cannot be downloaded")
    p.add_argument("--gene-file", default=None, help="TSV with chr/start/end/gene columns (instead of a GTF)")
    p.add_argument("--gene-types", default="protein_coding", help="comma-separated, or all")
    p.add_argument("--max-gene-rows", type=int, default=6, help="maximum number of rows in the gene track")
    p.add_argument("--font", default=DEF_FONT, help=f"font name (default {DEF_FONT})")
    p.add_argument("--font-dir", default=DEF_FONT_DIR,
                   help="directory with TTF files, if matplotlib does not find the font")
    p.add_argument("--gwas-dir", default=DEF_GWAS_DIR)
    p.add_argument("--coloc-dir", default=DEF_COLOC_DIR)
    p.add_argument("--outdir", default=DEF_OUT_DIR)
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--force", action="store_true", help="ignore the cached GWAS regions and extract them again")
    return p.parse_args()

def main():
    args = parse_args()
    args.locus_tags = parse_locus_tag(args.locus_tag)
    setup_font(args.font, args.font_dir)
    if not args.ld_ref:
        sys.exit("[ERROR] Set --ld-ref (1000G EUR PLINK prefix).")
    plink = shutil.which(args.plink)
    if not plink:
        sys.exit(f"[ERROR] PLINK not found: {args.plink}")
    args.plink = plink

    dirs = {k: os.path.join(args.outdir, k) for k in ("cache", "tmp", "data", "ref")}
    for d in [args.outdir] + list(dirs.values()):
        os.makedirs(d, exist_ok=True)
    ckd = read_coloc(args.coloc_dir, "CKD", args.gout_gwas)
    cad = read_coloc(args.coloc_dir, "CAD", args.gout_gwas)
    sensitivity = read_coloc(args.coloc_dir, "CAD", args.gout_gwas, window=250)
    loci = select_loci(ckd, cad, args.genes.split(","))
    if [L["label"] for L in loci] != ["PRKAG2", "CFL1/OVOL1"]:
        sys.exit("[ERROR] Both Figure 3B loci are required.")
    for L in loci:
        row = match_row({"Chr": L["chr"], "Start": L["start"], "End": L["end"]}, cad)
        small = sensitivity[sensitivity["Lead_SNPs"] == row["Lead_SNPs"]]
        if len(small) != 1:
            sys.exit(f"[ERROR] Verify the CAD 250 kb row for {L['label']}")
        L["cad_h3_250"] = small.iloc[0]["PP.H3"]
    summ = pd.DataFrame(loci)
    summ["lead_snps"] = summ["lead_snps"].map(";".join)
    summ.to_csv(os.path.join(args.outdir, "loci_summary.tsv"), sep="\t", index=False)
    log(summ[["label", "chr", "start", "end", "ckd_h4", "ckd_h3", "cad_h4", "cad_h3", "lead_snps"]].to_string(index=False))

    ext = args.pad_kb * 1000
    gwas_files = {t: os.path.join(args.gwas_dir, f) for t, f in GWAS_FILE_NAMES.items()}
    data = load_gwas_regions(gwas_files, loci, ext, dirs["cache"], args.force)
    ref_pos = load_ref_positions(args.ld_ref, loci, ext)
    genes = load_genes(args, dirs["ref"])
    if genes is None or genes.empty:
        sys.exit("[ERROR] Figure 3B requires GRCh37 gene coordinates.")
    results = []
    for L in loci:
        R = prepare_locus(L, data, ref_pos, args, dirs["tmp"], dirs["data"])
        if R is not None:
            results.append(R)
    if len(results) != 2:
        sys.exit("[ERROR] Missing regional track.")
    plot_loci(results, genes, os.path.join(args.outdir, "Fig3B"), args, args.gene_track)
    log("[done]")

if __name__ == "__main__":
    main()
