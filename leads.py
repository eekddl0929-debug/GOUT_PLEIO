#!/usr/bin/env python3
"""PLEIO lead SNP table: effects, P values, filter groups and effect directions.
The lead SNPs are those of 03_pleio/8_lead_snp.sh. 04_coloc, 05_enrichment and 06_figures read this table.
"""
import argparse
from study import ROOT, PLEIO, MASTER, PAIRS, GWAS, Path, positions, selected, rows, write, num, prob

def classify(pg,po):
    return {(True,False):"E-dominant",(False,True):"O-dominant",
            (False,False):"PLEIO-only",(True,True):"E-O-shared"}[pg<5e-8,po<5e-8]

def record(pair,s,c,bp,gene,pp,pg,po,bg,bo,sg,so,ea,oa):
    d,t = PAIRS[pair]
    pg,po,pp = map(prob,(pg,po,pp))
    bg,bo,sg,so = map(num,(bg,bo,sg,so))
    if sg<=0 or so<=0 or not gene or gene=="NA" or pp>=5e-8 or not ea or not oa or ea==oa:
        raise ValueError(f"Invalid lead {pair} / {s}")
    concord = bg*bo>0
    direction = ("Concordant (+/+)" if bg>0 else "Concordant (-/-)") if concord else "Discordant"
    return dict(Pair=pair,Gout_definition=d,Gout_GWAS=GWAS[d],Outcome=t,SNP=s,CHR=int(c),BP=int(bp),
                EA=ea,OA=oa,Gene=gene,P_PLEIO=pp,P_Gout=pg,P_Outcome=po,Beta_gout=bg,SE_gout=sg,
                Beta_outcome=bo,SE_outcome=so,Classification=classify(pg,po),
                Effect_direction=direction,Concordant=concord,Cross_trait=pg<.05 and po<.05)

def from_inputs(pleio,work):
    out = []
    for pair,(d,t) in PAIRS.items():
        leads = positions(pleio/"lead_snp"/f"lead_snp_{pair}.txt")
        ann = {}
        for item in rows(pleio/"lead_snp/annotation"/(pair+".txt")):
            snp = item["SNP"]
            if snp in ann:
                raise ValueError("Duplicate annotation: "+snp)
            ann[snp] = item
        if set(ann)!=set(leads):
            raise ValueError(f"{pair}: annotation and clumping indices differ")
        orig = dict(SNP="SNP",P="P",CHR="CHR",BP="BP",A1="A1",A2="A2")
        g,o = [selected(work/"processed"/(k+"_processed.txt"),leads,orig) for k in ("GOUT_"+d,t)]
        test = selected(pleio/pair/(pair+".txt.gz"),leads,dict(SNP="SNP",p="pleio_p",stat="pleio_stat"))
        meta = selected(work/"covariance"/pair/"metain.txt.gz",leads,
                        dict(SNP="SNP",
                             bg=f"GOUT_{d}_beta GOUT_beta",sg=f"GOUT_{d}_se GOUT_se",
                             bo=t+"_beta",so=t+"_se"))
        for s,(c,bp) in leads.items():
            # Lead positions come from the 1000 Genomes panel. A 1 bp difference from the GWAS is accepted
            # (rs76527351), and the position in the gout GWAS is reported.
            for raw in (g[s],o[s],ann[s]):
                if int(raw["CHR"])!=c or abs(int(raw["BP"])-bp)>1:
                    raise ValueError(f"{pair}: incompatible GRCh37 coordinates {s}")
            if int(g[s]["BP"])!=bp:
                print(f"{pair}: {s} position {bp} in the reference panel, {g[s]['BP']} in the gout GWAS (used)")
                bp = int(g[s]["BP"])
            # metain.txt.gz has no allele columns. PLEIO keeps only SNPs with the same A1 and A2 in both traits,
            # so both effects refer to A1 of the processed files.
            m = meta[s]
            ea,oa = g[s]["A1"].upper(),g[s]["A2"].upper()
            if (o[s]["A1"].upper(),o[s]["A2"].upper())!=(ea,oa):
                raise ValueError(f"{pair}: inconsistent alleles {s}")
            out.append(record(pair,s,c,bp,ann[s]["Gene"],test[s]["p"],g[s]["P"],o[s]["P"],
                              m["bg"],m["bo"],m["sg"],m["so"],ea,oa))
            out[-1]["PLEIO_stat"] = num(test[s]["stat"])
            for key in ("Gene_ID","Biotype","Distance_bp","Nearest_any_Gene","rule","Tied_genes"):
                out[-1][key] = ann[s].get(key,"NA")
    return out

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,default=MASTER)
    p.add_argument("--pleio",type=Path,default=PLEIO)
    p.add_argument("--work",type=Path,default=ROOT/"03_pleio/work")
    a=p.parse_args()
    data=from_inputs(a.pleio,a.work)
    write(a.out,data)
    for pair in PAIRS:
        x=[r for r in data if r["Pair"]==pair]
        print(pair,len(x),"lead SNPs,",sum(r["Cross_trait"] for r in x),"with P < 0.05 in both traits")
