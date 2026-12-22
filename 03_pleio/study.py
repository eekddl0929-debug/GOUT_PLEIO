"""Shared I/O and statistics. No execution on import. Python 3.8+."""
import csv
import gzip
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
GWAS = {"with_UA": "Gout GWAS 1", "no_UA": "Gout GWAS 2"}
TRAITS = ("CKD","CAD")
PAIRS = {f"GOUT_{v}_{t}": (v,t) for v in GWAS for t in TRAITS}
PLEIO = ROOT/"03_pleio"/"results"/"pleio"
COLOC = ROOT/"04_coloc"/"data"
FINAL = PLEIO/"lead_snp"/"final"
MASTER = FINAL/"PLEIO_Lead_LeadSNPs.csv"

def readfile(path):
    fn = gzip.open if str(path).endswith(".gz") else open
    return fn(path, "rt", encoding="utf-8-sig", newline="")

def rows(path, delim="\t"):
    with readfile(path) as f:
        rd = csv.DictReader(f, delimiter=delim)
        if not rd.fieldnames or len(set(rd.fieldnames)) != len(rd.fieldnames):
            raise ValueError(f"Empty or duplicate header in {path}")
        for r in rd:
            if None in r or None in r.values():
                raise ValueError(f"Malformed {path}:{rd.line_num}")
            yield r

def write(path, data, fields=None):
    data = list(data)
    if not data and not fields:
        raise ValueError(f"No data for {path}")
    path.parent.mkdir(exist_ok=True, parents=True)
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields or list(data[0]),
                           delimiter="," if path.suffix==".csv" else "\t",
                           lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(data)

def num(x):
    x = float(x)
    if not math.isfinite(x):
        raise ValueError("Nonfinite number")
    return x

def prob(x):
    x = num(x)
    if not 0 <= x <= 1:
        raise ValueError(f"Invalid probability {x}")
    return x

def positions(path):
    out = {}
    for r in rows(path):
        s = r["SNP"].strip()
        pos = (int(r["CHR"]),int(r["BP"]))
        if s in out or not s or not 1<=pos[0]<=22 or pos[1]<1:
            raise ValueError(f"{path}: invalid or duplicate SNP {s}")
        out[s] = pos
    if not out:
        raise ValueError(f"No SNPs in {path}")
    return out

def selected(path, wanted, aliases):
    """Stream a genome-wide file, keeping only selected IDs."""
    found = {}
    with readfile(path) as f:
        h = f.readline().rstrip("\r\n").split("\t")
        if len(h)==1:
            raise ValueError(f"Expected a tab header in {path}")
        keys = {s.lower():i for i,s in enumerate(h)}
        idx = {}
        for name, names in aliases.items():
            choices = next((keys[s.lower()] for s in names.split() if s.lower() in keys),None)
            if choices is None:
                raise ValueError(f"{path}: need {name} ({names}), columns: {h}")
            idx[name] = choices
        for line in f:
            if not line.strip():
                continue
            row = line.rstrip("\r\n").split("\t")
            snp = row[idx["SNP"]]
            if snp in wanted:
                if snp in found:
                    raise ValueError(f"{path}: ambiguous duplicate {snp}")
                found[snp] = {k:row[i] for k,i in idx.items()}
    if set(wanted)-set(found):
        raise ValueError(f"{path} missing IDs: {sorted(set(wanted)-set(found))[:8]}")
    return found
