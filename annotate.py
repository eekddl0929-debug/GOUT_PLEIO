#!/usr/bin/env python3
"""Nearest genes of the forward MR instruments and the PLEIO lead SNPs (Supplementary Methods 4).
No live API request is made unless --live is given.
"""
import argparse
import bisect
import json
import time
import urllib.request
import urllib.error
from collections import defaultdict
from study import ROOT, GWAS, PAIRS, PLEIO, rows, write, positions, Path

WINDOW = 500000
CORE = ("ABCG2","SLC2A9","SLC17A1","SLC22A12")
EXTRA = ("GCKR","SLC16A9","SLC22A11")

def gene(r):
    gid = r.get("Ensembl_ID") or r.get("gene_id") or r.get("id")
    if not gid:
        raise ValueError("No Ensembl ID")
    c = str(r.get("CHR") or r["seq_region_name"]).lower().replace("chr","")
    a,b = int(r.get("START") or r["start"]),int(r.get("END") or r["end"])
    if a<1 or a>b:
        raise ValueError(gid)
    return (c,a,b,gid,r.get("Gene") or r.get("external_name") or gid,
            r.get("Biotype") or r.get("biotype") or "NA")

def assign(snp, chrom, bp, genes):
    candidates = {}
    for c,a,b,gid,name,typ in genes:
        d = max(0,a-bp,bp-b)
        if c!=str(chrom) or d>WINDOW:
            continue
        key = (d,b-a+1 if d==0 and typ=="protein_coding" else 0,gid,name,typ,a,b)
        if candidates.setdefault(gid,key)!=key:
            raise ValueError("Conflicting reference records for "+gid)
    if not candidates:
        return dict(SNP=snp,CHR=chrom,BP=bp,Gene="NA",Gene_ID="NA",Biotype="NA",
                    Distance_bp="NA",Gene_start="NA",Gene_end="NA",Nearest_any_Gene="NA",
                    Nearest_any_Distance_bp="NA",n_tied_genes=0,Tied_genes="NA",rule="no_gene")
    allgenes = sorted(candidates.values(),key=lambda x:(x[0],x[2]))
    coding = [x for x in allgenes if x[4]=="protein_coding"]
    pool = sorted(coding or allgenes)
    dist,_,gid,name,typ,a,b = pool[0]
    ties = [x[3] for x in pool if x[0]==dist]
    rule = ("shortest_overlapping_coding" if dist==0 and len(ties)>1 else "nearest_coding") if coding else "nearest_any"
    return dict(SNP=snp,CHR=chrom,BP=bp,Gene=name,Gene_ID=gid,Biotype=typ,
                Distance_bp=dist,Gene_start=a,Gene_end=b,Nearest_any_Gene=allgenes[0][3],
                Nearest_any_Distance_bp=allgenes[0][0],n_tied_genes=len(ties),
                Tied_genes="/".join(ties),rule=rule)

def lookup(snp,c,bp,cache,live):
    path = cache/f"overlap_{snp}_w{WINDOW}.json"
    if path.parent.resolve()!=cache.resolve():
        raise ValueError(snp)
    if not path.exists():
        if not live:
            raise FileNotFoundError(path)
        cache.mkdir(parents=True,exist_ok=True)
        url = ("https://grch37.rest.ensembl.org/overlap/region/human/"
               f"{c}:{max(1,bp-WINDOW)}-{bp+WINDOW}?feature=gene;content-type=application/json")
        for n in range(5):
            try:
                with urllib.request.urlopen(url,timeout=60) as handle:
                    records = json.load(handle)
                if not isinstance(records,list):
                    raise ValueError("Ensembl response not a list")
                path.write_text(json.dumps(records),encoding="utf8")
                time.sleep(0.2)
                break
            except (urllib.error.URLError,TimeoutError):
                if n==4:
                    raise
                time.sleep(2**n)
    return [gene(r) for r in json.loads(path.read_text(encoding="utf8"))]

def main(args):
    groups = {}
    if args.mode=="iv":
        for d in GWAS:
            groups[d] = positions(args.iv_dir/f"lead_snp_GOUT_{d}.txt")
    else:
        for pair in PAIRS:
            groups[pair] = positions(args.lead_dir/f"lead_snp_{pair}.txt")
    unique = {}
    for g in groups.values():
        for s,pos in g.items():
            if unique.setdefault(s,pos)!=pos:
                raise ValueError("Conflicting positions for "+s)
    nearby = defaultdict(list)
    if args.reference:
        points = defaultdict(list)
        for s,(c,bp) in unique.items():
            points[str(c)].append((bp,s))
        for v in points.values():
            v.sort()
        for r in rows(args.reference):
            record = gene(r)
            c,a,b = record[:3]
            pts = points[c]
            left = bisect.bisect_left(pts,(a-WINDOW,))
            right = bisect.bisect_left(pts,(b+WINDOW+1,))
            for _,s in pts[left:right]:
                nearby[s].append(record)
        absent = set(str(c) for c,bp in unique.values())-set(t[0] for vv in nearby.values() for t in vv)
        if absent:
            raise ValueError(f"No reference hits on chromosome(s) {absent}")
    ann = {}
    for s,(c,bp) in unique.items():
        genes = nearby[s] if args.reference else lookup(s,c,bp,args.cache or ROOT/"03_pleio/work/ensembl_live",args.live)
        ann[s] = assign(s,c,bp,genes)
    if args.mode=="iv":
        for d,g in groups.items():
            out = ROOT/"02_mr"/"results"/("GOUT_"+d)/"iv_annotation"
            kept = [{r["SNP"] for r in rows(out.parent/"1.harmonize/use"/(t+"_harmonized_mr_keep.csv"),",")}
                    for t in ("CKD","CAD","HVD","HF","CA")]
            if any(ids!=kept[0] for ids in kept):
                raise ValueError("Different harmonized sets by disease: produce outcome-specific lists before proceeding")
            if not kept[0] or not kept[0].issubset(g):
                raise ValueError("Empty or unresolved harmonized IV set")
            data = [dict(ann[s],Used_in_MR=s in kept[0],Core=ann[s]["Gene"] in CORE,
                         Additional=ann[s]["Gene"] in EXTRA) for s in g]
            write(out/"forward_iv_annotation.tsv",data)
            if any(not x["Gene"] or x["Gene"]=="NA" for x in data if x["Used_in_MR"]):
                raise ValueError(f"{d}: incomplete gene coverage for used IVs")
            print(d,"candidates",len(g),"harmonized",len(kept[0]))
    else:
        for pair in PAIRS:
            data = [ann[s] for s in groups[pair]]
            write(PLEIO/"lead_snp"/"annotation"/(pair+".txt"),data)
            print(pair,"lead SNPs",len(data))

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode",choices=["iv","pleio"])
    p.add_argument("--iv-dir",type=Path,default=ROOT/"01_gwas/results/lead_snp")
    p.add_argument("--lead-dir",type=Path,default=PLEIO/"lead_snp")
    g=p.add_mutually_exclusive_group(required=True)
    g.add_argument("--reference",type=Path,help="GRCh37 TSV: CHR START END Ensembl_ID Gene Biotype")
    g.add_argument("--cache",type=Path,help="Archived GRCh37 JSON directory (no requests)")
    g.add_argument("--live",action="store_true",help="Send regions to Ensembl GRCh37. Not release-pinned.")
    main(p.parse_args())
