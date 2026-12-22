#!/usr/bin/env python3
"""Extract the seven GRCh37 region files used by 04_coloc/1_prepare.py.
The windows are centered on the PLEIO lead SNPs of 03_pleio/leads.py.
"""
import argparse
import bisect
import csv
import re
import tempfile
from collections import defaultdict
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"03_pleio"))  # shared functions
from study import ROOT,COLOC,MASTER,PAIRS,GWAS,TRAITS,Path,readfile,write,rows,num

def centers(table):
    result = []
    data = list(rows(table,","))
    for pair in PAIRS:
        leads,score = {},{}
        for r in data:
            if r["Pair"]==pair:
                if r["SNP"] in leads:
                    raise ValueError(f"Repeated lead SNP: {pair} {r['SNP']}")
                leads[r["SNP"]] = (int(r["CHR"]),int(r["BP"]))
                score[r["SNP"]] = num(r["PLEIO_stat"])
        if not leads:
            raise ValueError("No lead SNPs for "+pair)
        clusters = []
        for c,b,s in sorted((c,b,s) for s,(c,b) in leads.items()):
            if not clusters or c!=clusters[-1][-1][0] or b-clusters[-1][-1][1]>10000:
                clusters.append([])
            clusters[-1].append((c,b,s))
        for cl in clusters:
            snp = max(cl,key=lambda x:score[x[2]])[2]
            c,b = leads[snp]
            result.append(dict(Pair=pair,CHR=c,region_start=max(1,b-500000),
                               region_end=b+500000,Rep_Lead=snp))
        print(pair,len(leads),"PLEIO lead SNPs",len(clusters),"windows")
    return result

def intervals(regions):
    # Merge for I/O only. Keep each analysis window in regions.tsv.
    merged = defaultdict(list)
    for r in sorted(regions,key=lambda x:(x["CHR"],x["region_start"])):
        q = merged[r["CHR"]]
        a,b = r["region_start"],r["region_end"]
        if q and a<=q[-1][1]+1:
            q[-1][1] = max(q[-1][1],b)
        else:
            q.append([a,b])
    return {c:([x[0] for x in q],[x[1] for x in q]) for c,q in merged.items()}

def extract(path,kind,targets):
    gout = kind=="gout"
    # Legacy input contract: gout BETA and AF_effect always refer to A2_other=Allele2.
    fields = ["CHR","BP","SNP","A1_effect","A2_other","BETA","SE","P"]
    if gout:
        fields += ["AF_effect","N_case","N_ctrl"]
        want = "CHR POS MarkerID Allele1 Allele2 BETA SE p.value AF_Allele2 N_case N_ctrl".split()
    else:
        fields += ["EAF","N","N_case"]
        want = "chromosome base_pair_location rsid effect_allele other_allele beta se p_value effect_allele_frequency".split()
    from contextlib import ExitStack
    counts = defaultdict(int)
    with ExitStack() as stack:
        source = stack.enter_context(readfile(path))
        hdr = source.readline().strip().split("\t")
        if not gout and "se" not in hdr:
            want[6] = "standard_error"
        if len(hdr)!=len(set(hdr)) or set(want)-set(hdr):
            raise ValueError(f"{path} missing columns {set(want)-set(hdr)} or duplicate names")
        indices = [hdr.index(k) for k in want]
        outputs = {}
        for dest,regions in targets.items():
            stream = stack.enter_context(dest.open("w",encoding="utf8",newline=""))
            writer = csv.writer(stream,delimiter="\t",lineterminator="\n")
            writer.writerow(fields)
            outputs[dest] = (writer,intervals(regions))
        for line_no,line in enumerate(source,2):
            if not line.strip():
                continue
            v = line.rstrip("\r\n").split("\t")
            if len(v)!=len(hdr):
                raise ValueError(f"Malformed {path}:{line_no}")
            chrom = re.sub("^chr","",v[indices[0]].lower())
            if not chrom.isdigit() or not 1<=int(chrom)<=22:
                continue
            c,b = int(chrom),int(v[indices[1]])
            for dest,(writer,index) in outputs.items():
                if c not in index:
                    continue
                starts,ends = index[c]
                j = bisect.bisect_right(starts,b)-1
                if j<0 or b>ends[j]:
                    continue
                record = [c,b]+[v[i] for i in indices[2:]]
                if not gout:
                    record += {"CKD":[432642,63705],"CAD":[417274,141465]}[kind]
                if record[8] in ("","NA",".","NaN","#NA"):
                    record[8] = "NA"
                elif not 0<=num(record[8])<=1:
                    raise ValueError(f"Frequency out of bounds at {path}:{line_no}")
                writer.writerow(record)
                counts[dest] += 1
    for dest in targets:
        if not counts[dest]:
            raise ValueError("No rows extracted for "+str(dest))
        print(dest.name,counts[dest])

def resolve(folder,name):
    p = folder/name
    return p if p.is_file() else folder/(name+".gz")

def build(root,regions,gwas,mvp):
    out = root/"input_regions_v2"
    if out.exists():
        raise FileExistsError(f"Refusing to replace {out}")
    root.mkdir(exist_ok=True,parents=True)
    with tempfile.TemporaryDirectory(dir=root) as tmp:
        folder = Path(tmp)/"input_regions_v2"
        write(folder/"regions.tsv",regions)
        for d in GWAS:
            extract(resolve(gwas,f"GOUT_{d}.txt"),"gout",
                    {folder/f"gout_{d}_regions.tsv":[r for r in regions if PAIRS[r["Pair"]][0]==d]})
        for t in TRAITS:
            extract(resolve(mvp,f"hg19_{t}.tsv"),t,
                    {folder/f"outcome_{t}_{d}_regions.tsv":[r for r in regions if PAIRS[r["Pair"]]==(d,t)] for d in GWAS})
        folder.rename(out)

if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--gwas",type=Path,default=ROOT/"01_gwas/results")
    p.add_argument("--mvp",type=Path,default=ROOT/"02_mr/data/mvp")
    p.add_argument("--leads",type=Path,default=MASTER)
    p.add_argument("--windows-only",action="store_true")
    a = p.parse_args()
    regions = centers(a.leads)
    write(COLOC/"centers_checked.tsv",regions)
    if not a.windows_only:
        build(COLOC,regions,a.gwas,a.mvp)
