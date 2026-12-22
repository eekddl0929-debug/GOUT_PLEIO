#!/usr/bin/env python3
"""Prepare GRCh37 colocalization windows for the four gout and CKD/CAD pairs.

Run from the repository root with Python 3 and PLINK 1.9. COLOC_KB selects the
half-width in kb (500 for the main analysis, 250 for sensitivity).
Read the regional extracts under 04_coloc/data/ and the PLEIO lead SNP table of 03_pleio/leads.py.
Write harmonized tables and LD summaries to 04_coloc/work/<width>kb/00_prep/.
"""
import bisect, csv, datetime, math, os, shutil, subprocess, sys

# ============================ settings ==========================================================
KB = os.environ.get("COLOC_KB", "500")
if KB not in ("500", "250"):
    sys.exit("COLOC_KB must be 500 or 250")
OUT_ROOT = os.path.join("04_coloc/work", KB + "kb")
LD_REF = "04_coloc/reference/1000G.EUR.QC.{chr}"
PLINK_CANDIDATES = ["04_coloc/tools/plink", "plink", "plink1.9"]

DEFS = ["no_UA", "with_UA"]
OUTCOMES = ["CKD", "CAD"]
WINDOW = int(KB) * 1000     # bp each side of the representative lead
CLUSTER_BP = 10000         # leads closer than this (chained) share one window
MIN_SNP = 10
PAL_MAF_MAX = 0.42         # palindromic SNP is rescued only if MAF < this in BOTH GWAS
AF_DIFF_MAX = 0.20         # after orientation |AF_gout - AF_outcome| must be <= this, else dropped
PROXY_R2 = 0.80
PROXY_KB = 500

IN_DIR = "04_coloc/data/input_regions_v2"
LEAD_FILE = "03_pleio/results/pleio/lead_snp/final/PLEIO_Lead_LeadSNPs.csv"

COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}
PAL = {frozenset("AT"), frozenset("CG")}

def die(msg):
    sys.exit("STOP: " + msg)

def fnum(x):
    try:
        v = float(x)
    except (TypeError, ValueError):
        return None
    return v if math.isfinite(v) else None

# ============================ checks ============================================================
if os.path.exists(OUT_ROOT):
    die("output dir exists: " + OUT_ROOT)
PLINK = None
for c in PLINK_CANDIDATES:
    p = shutil.which(c) or (c if os.path.isfile(c) and os.access(c, os.X_OK) else None)
    if p:
        PLINK = p
        break
if PLINK is None:
    die("plink not found; tried " + ", ".join(PLINK_CANDIDATES))
for d in DEFS:
    for f in [IN_DIR + "/gout_%s_regions.tsv" % d] + [IN_DIR + "/outcome_%s_%s_regions.tsv" % (o, d) for o in OUTCOMES]:
        if not os.path.isfile(f):
            die("missing input: " + f)
for f in [IN_DIR + "/regions.tsv", LEAD_FILE]:
    if not os.path.isfile(f):
        die("missing input: " + f)
for ch in range(1, 23):
    pre = LD_REF.format(chr=ch)
    for ext in (".bed", ".bim", ".fam"):
        if not os.path.isfile(pre + ext):
            die("LD reference file missing: " + pre + ext)

os.makedirs(OUT_ROOT)
PREP = OUT_ROOT + "/00_prep"
HARM = PREP + "/harm"
TMP = PREP + "/tmp_ld"
os.makedirs(HARM)
os.makedirs(TMP)

# ============================ readers ===========================================================
def read_tsv(fn, need, delimiter="\t"):
    with open(fn) as f:
        rd = csv.DictReader(f, delimiter=delimiter)
        miss = [k for k in need if k not in (rd.fieldnames or [])]
        if miss:
            die("%s: missing columns %s (found %s)" % (fn, miss, rd.fieldnames))
        return list(rd)

def load_sumstats(fn, kind):
    need = ["CHR", "BP", "SNP", "A1_effect", "A2_other", "BETA", "SE", "P", "AF_effect" if kind == "g" else "EAF"]
    rows = read_tsv(fn, need + (["N_case", "N_ctrl"] if kind == "g" else ["N", "N_case"]))
    bychr = {}
    for r in rows:
        try:
            bp = int(r["BP"])
        except ValueError:
            continue
        bychr.setdefault(r["CHR"], []).append((bp, r))
    idx = {}
    for c, lst in bychr.items():
        lst.sort(key=lambda x: x[0])
        idx[c] = ([x[0] for x in lst], [x[1] for x in lst])
    return idx

def rows_in(idx, chrom, s, e):
    t = idx.get(chrom)
    if not t:
        return []
    i = bisect.bisect_left(t[0], s)
    j = bisect.bisect_right(t[0], e)
    return t[1][i:j]

# ============================ plink helpers =====================================================
_bim_cache = {}

def bim_ids(chrom):
    if chrom not in _bim_cache:
        s = set()
        with open(LD_REF.format(chr=chrom) + ".bim") as f:
            for l in f:
                s.add(l.split()[1])
        _bim_cache[chrom] = s
    return _bim_cache[chrom]

def run_plink(args):
    r = subprocess.run([PLINK] + args + ["--silent"], stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if r.returncode:
        die("PLINK failed: "+r.stderr.decode(errors="replace")[-500:])
    return r.returncode

def pair_r2(chrom, a, b, tag):
    """1000G EUR r2 between two SNPs; returns (r2 or None, note)."""
    if a == b:
        return 1.0, "same_snp"
    if not chrom.isdigit() or not (1 <= int(chrom) <= 22):
        return None, "non_autosome"
    ids = bim_ids(chrom)
    miss = [x for x in (a, b) if x not in ids]
    if miss:
        return None, "not_in_1000G:" + ",".join(miss)
    lst = os.path.join(TMP, tag + ".snps")
    with open(lst, "w") as f:
        f.write(a + "\n" + b + "\n")
    outp = os.path.join(TMP, tag)
    run_plink(["--bfile", LD_REF.format(chr=chrom), "--extract", lst, "--r2", "--ld-window-r2", "0",
               "--ld-window", "99999", "--ld-window-kb", "100000", "--out", outp])
    fn = outp + ".ld"
    if not os.path.isfile(fn):
        return None, "plink_no_output(monomorphic?)"
    val = None
    with open(fn) as f:
        next(f)
        for l in f:
            x = l.split()
            if len(x) >= 7:
                val = float(x[6])
    for ext in (".ld", ".snps", ".log", ".nosex"):
        if os.path.isfile(outp + ext):
            os.remove(outp + ext)
    return val, ("ok" if val is not None else "plink_no_pair")

def proxies(chrom, lead, candidates, tag):
    """candidates: dict snp -> sort key (lower is better). Returns (best_snp, r2) or (None, None)."""
    if not chrom.isdigit() or lead not in bim_ids(chrom):
        return None, None
    outp = os.path.join(TMP, tag)
    run_plink(["--bfile", LD_REF.format(chr=chrom), "--ld-snp", lead, "--ld-window-kb", str(PROXY_KB),
               "--ld-window", "99999", "--ld-window-r2", str(PROXY_R2), "--r2", "--out", outp])
    fn = outp + ".ld"
    best = (None, None, None)
    if os.path.isfile(fn):
        with open(fn) as f:
            next(f)
            for l in f:
                x = l.split()
                if len(x) < 7:
                    continue
                snp, r2 = x[5], float(x[6])
                if snp == lead or snp not in candidates:
                    continue
                key = (-r2, candidates[snp])
                if best[0] is None or key < best[0]:
                    best = (key, snp, r2)
    for ext in (".ld", ".log", ".nosex"):
        if os.path.isfile(outp + ext):
            os.remove(outp + ext)
    return best[1], best[2]

# ============================ windows from PLEIO leads ==========================================
lead_table = {}   # pair -> [(CHR, BP, SNP)]
annot, stat = {}, {}
for r in read_tsv(LEAD_FILE, ["Pair", "SNP", "CHR", "BP", "Gene", "PLEIO_stat"], ","):
    lead_table.setdefault(r["Pair"], []).append((r["CHR"], int(r["BP"]), r["SNP"]))
    annot[r["SNP"]] = r["Gene"]
    stat[r["Pair"], r["SNP"]] = fnum(r["PLEIO_stat"])

old_regions = {}
for r in read_tsv(IN_DIR + "/regions.tsv", ["Pair", "CHR", "region_start", "region_end"]):
    old_regions.setdefault((r["Pair"], r["CHR"]), []).append((int(r["region_start"]), int(r["region_end"])))

windows = []   # dicts
for d in DEFS:
    for o in OUTCOMES:
        pair = "GOUT_%s_%s" % (d, o)
        leads = lead_table.get(pair, [])
        if not leads or len(set(s for _,_,s in leads))!=len(leads):
            die("Missing or duplicate leads for "+pair)
        if any(stat[pair, s] is None for _,_,s in leads):
            die("Missing PLEIO_stat in "+pair)
        byc = {}
        for c, bp, s in leads:
            byc.setdefault(c, []).append((bp, s))
        n = 0
        for c in sorted(byc, key=lambda x: (int(x) if x.isdigit() else 99, x)):
            lst = sorted(byc[c])
            clusters, cur = [], [lst[0]]
            for item in lst[1:]:
                if item[0] - cur[-1][0] <= CLUSTER_BP:
                    cur.append(item)
                else:
                    clusters.append(cur)
                    cur = [item]
            clusters.append(cur)
            for cl in clusters:
                n += 1
                rep = max(cl, key=lambda x: stat[pair, x[1]])
                s0, e0 = max(1, rep[0] - WINDOW), rep[0] + WINDOW
                if not any(a <= s0 and e0 <= b for a, b in old_regions.get((pair, c), [])):
                    die("%s window chr%s:%d-%d is not inside an extracted region of input_regions_v2" % (pair, c, s0, e0))
                wid = "%s_W%03d_chr%s_%d_%d" % (pair, n, c, s0, e0)
                windows.append(dict(Pair=pair, Gout_definition=d, Outcome=o, Window_ID=wid, CHR=c, start=s0, end=e0,
                                    Rep_Lead=rep[1], Rep_POS=rep[0], leads=cl, n_leads=len(cl),
                                    Genes="/".join(dict.fromkeys(annot.get(s, "Unknown") for _, s in cl))))
        for w in windows:
            if w["Pair"] == pair:
                inside = sorted((bp, sn) for cc, bp, sn in leads if cc == w["CHR"] and w["start"] <= bp <= w["end"])
                w["Genes_in_window"] = "/".join(dict.fromkeys(annot.get(sn, "Unknown") for _, sn in inside))
                w["n_leads_in_window"] = len(inside)
                w["Leads_in_window"] = ";".join(sn for _, sn in inside)
        print("%s: %d leads -> %d windows" % (pair, len(leads), n))

# ============================ harmonise each window =============================================
gidx = {d: load_sumstats(IN_DIR + "/gout_%s_regions.tsv" % d, "g") for d in DEFS}
oidx = {(o, d): load_sumstats(IN_DIR + "/outcome_%s_%s_regions.tsv" % (o, d), "o") for o in OUTCOMES for d in DEFS}

def clean(rows, kind):
    """valid single-nucleotide rows; returns dict snp -> parsed tuple, plus sets of invalid / duplicated ids"""
    good, invalid, seen, dup = {}, set(), set(), set()
    for r in rows:
        s = r["SNP"].strip()
        a1, a2 = r["A1_effect"].upper(), r["A2_other"].upper()
        b, se = fnum(r["BETA"]), fnum(r["SE"])
        af = fnum(r["AF_effect" if kind == "g" else "EAF"])
        ok = (s and s != "." and len(a1) == 1 and len(a2) == 1 and a1 in COMP and a2 in COMP and a1 != a2
              and b is not None and se is not None and se > 0)
        if not ok:
            invalid.add(s)
            continue
        if s in seen:
            dup.add(s)
        seen.add(s)
        good[s] = (r["CHR"], int(r["BP"]), a1, a2, b, se, r["P"], af, r)
    for s in dup:
        good.pop(s, None)
    return good, invalid, dup

def fmt(x):
    return "NA" if x is None else repr(x) if isinstance(x, float) else str(x)

qc_rows, lead_rows, ld_rows, harm_cache = [], [], [], {}
for w in windows:
    d, o, c = w["Gout_definition"], w["Outcome"], w["CHR"]
    g_rows = rows_in(gidx[d], c, w["start"], w["end"])
    o_rows = rows_in(oidx[(o, d)], c, w["start"], w["end"])
    g, g_inv, g_dup = clean(g_rows, "g")
    ob, o_inv, o_dup = clean(o_rows, "o")
    q = dict(Window_ID=w["Window_ID"], n_gout_rows=len(g_rows), n_outcome_rows=len(o_rows),
             n_invalid_gout=len(g_inv), n_invalid_outcome=len(o_inv), n_dup_gout=len(g_dup), n_dup_outcome=len(o_dup),
             n_common=0, n_pos_mismatch=0, n_palindromic=0, n_palin_rescued=0, n_palin_ambiguous=0,
             n_palin_af_inconsistent=0, n_allele_mismatch=0, n_used=0, gout_N=None, gout_s=None, outcome_N=None,
             outcome_s=None, status="ok")
    reason, used = {}, []
    for s, gv in g.items():
        if s not in ob:
            continue
        ov = ob[s]
        q["n_common"] += 1
        if gv[0] != ov[0] or gv[1] != ov[1]:
            q["n_pos_mismatch"] += 1
            reason[s] = "pos_mismatch"
            continue
        # This regional export stores SAIGE Allele2 in A2_other, despite its name.
        # Both the gout BETA and AF_effect must refer to that allele.
        ea, oa = gv[3], gv[2]
        oea, ooa = ov[2], ov[3]
        rescued = 0
        if frozenset((ea, oa)) in PAL and {ea,oa}!={oea,ooa}:
            q["n_allele_mismatch"] += 1
            reason[s] = "allele_mismatch"
            continue
        if frozenset((ea, oa)) in PAL:
            q["n_palindromic"] += 1
            fg, fo = gv[7], ov[7]
            if fg is None or fo is None or min(fg, 1 - fg) >= PAL_MAF_MAX or min(fo, 1 - fo) >= PAL_MAF_MAX:
                q["n_palin_ambiguous"] += 1
                reason[s] = "palindromic_MAF>=%.2f_or_AF_missing" % PAL_MAF_MAX
                continue
            if abs(fg - fo) <= abs(fg - (1 - fo)):
                sign, fo_al = 1.0, fo
            else:
                sign, fo_al = -1.0, 1 - fo
            if abs(fg - fo_al) > AF_DIFF_MAX:
                q["n_palin_af_inconsistent"] += 1
                reason[s] = "palindromic_AF_inconsistent"
                continue
            rescued = 1
            q["n_palin_rescued"] += 1
        else:
            if (oea, ooa) == (ea, oa) or (oea, ooa) == (COMP[ea], COMP[oa]):
                sign = 1.0
            elif (oea, ooa) == (oa, ea) or (oea, ooa) == (COMP[oa], COMP[ea]):
                sign = -1.0
            else:
                q["n_allele_mismatch"] += 1
                reason[s] = "allele_mismatch"
                continue
            fg, fo = gv[7], ov[7]
            fo_al = None if fo is None else (fo if sign > 0 else 1 - fo)
        used.append((s, c, gv[1], ea, oa, gv[4], gv[5], gv[6], gv[7], ov[4] * sign, ov[5], ov[6], fo_al, rescued, gv, ov))
    q["n_used"] = len(used)
    if len(used) < MIN_SNP:
        q["status"] = "skipped_<%d_SNPs" % MIN_SNP
    else:
        # sample sizes (informational: beta/varbeta coloc.abf does not use N or s)
        gr = used[0][-2][8]
        orow = used[0][-1][8]
        try:
            gn = float(gr["N_case"]) + float(gr["N_ctrl"])
            q["gout_N"], q["gout_s"] = gn, float(gr["N_case"]) / gn
            on = 417274.0 if o == "CAD" else float(orow["N"])
            q["outcome_N"], q["outcome_s"] = on, float(orow["N_case"]) / on
        except (ValueError, KeyError):
            die("cannot read N / case counts for " + w["Window_ID"])
        with open(os.path.join(HARM, w["Window_ID"] + ".tsv"), "w") as f:
            f.write("SNP\tCHR\tBP\tEA\tOA\tbeta_g\tse_g\tp_g\teaf_g\tbeta_o\tse_o\tp_o\teaf_o\tpalin_rescued\n")
            for u in used:
                f.write("\t".join([u[0], u[1], str(u[2]), u[3], u[4], repr(u[5]), repr(u[6]), u[7], fmt(u[8]),
                                   repr(u[9]), repr(u[10]), u[11], fmt(u[12]), str(u[13])]) + "\n")
    qc_rows.append(q)

    # ---- lead retention ----
    used_set = {u[0]: u for u in used}
    cand = {u[0]: min(fnum(u[7]) if fnum(u[7]) is not None else 1.0, 1.0) for u in used}
    for pos, snp in w["leads"]:
        lr = dict(Pair=w["Pair"], Window_ID=w["Window_ID"], Lead_SNP=snp, POS=pos, Is_rep_lead=int(snp == w["Rep_Lead"]),
                  status="", reason="", proxy_SNP="", proxy_r2="")
        if q["status"] != "ok":
            lr["status"], lr["reason"] = "missing", "window_skipped"
        elif snp in used_set:
            lr["status"] = "rescued" if used_set[snp][13] else "original"
        else:
            if snp in reason:
                why = reason[snp]
            elif snp in g_inv or snp in o_inv:
                why = "indel_or_non_SNV_" + ("gout" if snp in g_inv else "outcome")
            elif snp in g_dup or snp in o_dup:
                why = "duplicate_rsID_" + ("gout" if snp in g_dup else "outcome")
            elif snp not in g and snp not in g_inv:
                why = "not_in_gout"
            elif snp not in ob and snp not in o_inv:
                why = "not_in_outcome"
            else:
                why = "other"
            lr["reason"] = why
            px, r2 = proxies(c, snp, cand, "px_" + w["Window_ID"][-40:] + "_" + snp)
            if px is not None:
                lr["status"], lr["proxy_SNP"], lr["proxy_r2"] = "proxy", px, "%.3f" % r2
            else:
                lr["status"] = "missing"
                if snp not in bim_ids(c) if c.isdigit() else True:
                    lr["reason"] += ";lead_not_in_1000G"
        lead_rows.append(lr)

    # ---- gout-lead / outcome-lead (min P) and their 1000G r2 ----
    lw = dict(Window_ID=w["Window_ID"], gout_lead="", gout_lead_POS="", gout_lead_P="", outcome_lead="",
              outcome_lead_POS="", outcome_lead_P="", dist_kb="", r2_1000G="", r2_note="no_window_data")
    if used:
        gm = min(used, key=lambda u: (fnum(u[7]) if fnum(u[7]) is not None else 1.0, u[2]))
        om = min(used, key=lambda u: (fnum(u[11]) if fnum(u[11]) is not None else 1.0, u[2]))
        r2, note = pair_r2(c, gm[0], om[0], "lead_" + str(len(ld_rows)))
        lw.update(gout_lead=gm[0], gout_lead_POS=gm[2], gout_lead_P=gm[7], outcome_lead=om[0], outcome_lead_POS=om[2],
                  outcome_lead_P=om[11], dist_kb="%.1f" % (abs(gm[2] - om[2]) / 1000.0),
                  r2_1000G="NA" if r2 is None else "%.4f" % r2, r2_note=note)
    ld_rows.append(lw)

# ---- locus links: windows of the same pair that overlap, with gout-lead SNPs that are identical or in LD ----
ldmap = {r["Window_ID"]: r for r in ld_rows}
link_rows, _r2cache = [], {}
for pair in dict.fromkeys(w["Pair"] for w in windows):
    wp = [w for w in windows if w["Pair"] == pair and ldmap[w["Window_ID"]]["gout_lead"]]
    for i in range(len(wp)):
        for j in range(i + 1, len(wp)):
            a, b = wp[i], wp[j]
            if a["CHR"] != b["CHR"] or b["start"] > a["end"] or a["start"] > b["end"]:
                continue
            ga, gb = ldmap[a["Window_ID"]]["gout_lead"], ldmap[b["Window_ID"]]["gout_lead"]
            key = tuple(sorted((ga, gb)))
            if key not in _r2cache:
                _r2cache[key] = pair_r2(a["CHR"], ga, gb, "lk_" + str(len(_r2cache)))
            r2, note = _r2cache[key]
            link_rows.append(dict(Pair=pair, Window_A=a["Window_ID"], Window_B=b["Window_ID"], gout_lead_A=ga,
                                  gout_lead_B=gb, same_lead=int(ga == gb), r2_1000G=r2, r2_note=note))

# ============================ write tables ======================================================
def write_tsv(fn, rows, cols):
    with open(fn, "w") as f:
        f.write("\t".join(cols) + "\n")
        for r in rows:
            f.write("\t".join("NA" if r.get(k) is None else str(r.get(k)) for k in cols) + "\n")

write_tsv(PREP + "/windows.tsv",
          [dict(w, Lead_SNPs=";".join(s for _, s in w["leads"]), Lead_POS=";".join(str(p) for p, _ in w["leads"]),
                Cluster_span_kb="%.1f" % ((w["leads"][-1][0] - w["leads"][0][0]) / 1000.0)) for w in windows],
          ["Pair", "Gout_definition", "Outcome", "Window_ID", "CHR", "start", "end", "Rep_Lead", "Rep_POS", "n_leads",
           "Lead_SNPs", "Lead_POS", "Cluster_span_kb", "Genes", "Genes_in_window", "n_leads_in_window",
           "Leads_in_window"])
write_tsv(PREP + "/window_qc.tsv", qc_rows,
          ["Window_ID", "status", "n_gout_rows", "n_outcome_rows", "n_invalid_gout", "n_invalid_outcome", "n_dup_gout",
           "n_dup_outcome", "n_common", "n_pos_mismatch", "n_palindromic", "n_palin_rescued", "n_palin_ambiguous",
           "n_palin_af_inconsistent", "n_allele_mismatch", "n_used", "gout_N", "gout_s", "outcome_N", "outcome_s"])
write_tsv(PREP + "/lead_status.tsv", lead_rows,
          ["Pair", "Window_ID", "Lead_SNP", "POS", "Is_rep_lead", "status", "reason", "proxy_SNP", "proxy_r2"])
write_tsv(PREP + "/window_lead_ld.tsv", ld_rows,
          ["Window_ID", "gout_lead", "gout_lead_POS", "gout_lead_P", "outcome_lead", "outcome_lead_POS",
           "outcome_lead_P", "dist_kb", "r2_1000G", "r2_note"])

write_tsv(PREP + "/locus_links.tsv", link_rows,
          ["Pair", "Window_A", "Window_B", "gout_lead_A", "gout_lead_B", "same_lead", "r2_1000G", "r2_note"])

# lead recovery summary: before (v1 policy: palindromic dropped = 'original') vs after (rescue + proxy)
summ = []
for pair in dict.fromkeys(w["Pair"] for w in windows):
    L = [r for r in lead_rows if r["Pair"] == pair]
    cnt = lambda s: sum(r["status"] == s for r in L)
    summ.append(dict(Pair=pair, n_leads=len(L), before_original=cnt("original"), rescued_palindromic=cnt("rescued"),
                     proxy=cnt("proxy"), missing=cnt("missing"),
                     after_original_rescued_proxy=cnt("original") + cnt("rescued") + cnt("proxy")))
write_tsv(PREP + "/lead_recovery_summary.tsv", summ,
          ["Pair", "n_leads", "before_original", "rescued_palindromic", "proxy", "missing", "after_original_rescued_proxy"])

with open(PREP + "/prep_settings.txt", "w") as f:
    f.write("date: %s\nplink: %s\nLD_REF: %s\nWINDOW: %d\nCLUSTER_BP: %d\nMIN_SNP: %d\nPAL_MAF_MAX: %s\n"
            "AF_DIFF_MAX: %s\nPROXY_R2: %s\nPROXY_KB: %d\nleads: %s\ninputs: %s\n"
            "gout effect allele = SAIGE Allele2 (A2_other column); beta/AF refer to Allele2\n"
            % (datetime.datetime.now().isoformat(timespec="seconds"), PLINK, LD_REF, WINDOW, CLUSTER_BP, MIN_SNP,
               PAL_MAF_MAX, AF_DIFF_MAX, PROXY_R2, PROXY_KB, LEAD_FILE, IN_DIR))
shutil.rmtree(TMP, ignore_errors=True)

print("\nlead recovery (before = original only; after = original+rescued+proxy):")
for s in summ:
    print("  %(Pair)s: leads=%(n_leads)d before=%(before_original)d rescued=%(rescued_palindromic)d "
          "proxy=%(proxy)d missing=%(missing)d after=%(after_original_rescued_proxy)d" % s)
print("windows: %d (skipped: %d)" % (len(windows), sum(q["status"] != "ok" for q in qc_rows)))
print("DONE", PREP)
