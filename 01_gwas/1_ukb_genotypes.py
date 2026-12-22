#!/usr/bin/env python3
"""Convert UKB imputed BGEN files to PGEN and merge chromosomes 1-22.
Run from the repository root. The default is a dry run; add --execute to run PLINK."""
import argparse
from pathlib import Path
import shlex
import subprocess


def run(args):
    def launch(cmd, outputs):
        print(shlex.join([str(x) for x in cmd]), flush=True)
        if args.execute:
            if any(f.exists() for f in outputs):
                raise FileExistsError("Output exists: " + str(outputs))
            outputs[0].parent.mkdir(exist_ok=True, parents=True)
            subprocess.run([str(x) for x in cmd], check=True)
            if not all(f.is_file() and f.stat().st_size for f in outputs):
                raise ValueError("Incomplete result: " + str(outputs))
    def trio(prefix, extensions="pgen pvar psam"):
        return [Path(str(prefix)+"."+e) for e in extensions.split()]
    if args.bed_list:
        if args.execute and not args.bed_list.is_file():
            raise FileNotFoundError(args.bed_list)
        bed = Path("01_gwas/data/genotype/ukb22418_merged")
        launch([args.plink, "--merge-list", args.bed_list, "--make-bed", "--out", bed],
               trio(bed, "bed bim fam"))
        return
    if args.threads < 1:
        raise ValueError("threads must be positive")
    work = Path("01_gwas/work/ukb_pgen")
    prefixes = []
    plan = []
    for c in range(1, 23):
        stem = "ukb22828_c%d_b0_v3" % c
        bgen = args.bgen_dir/(stem+".bgen")
        sample = args.sample_dir/(stem+".sample") if args.sample_dir else bgen.with_suffix(".sample")
        prefix = work/("ukb22828_c%d_imp" % c)
        prefixes.append(prefix)
        if args.execute and not args.merge_only:
            for f in (bgen, sample):
                if not f.is_file():
                    raise FileNotFoundError(f)
        if args.execute and args.merge_only and not all(x.is_file() for x in trio(prefix)):
            raise FileNotFoundError(prefix)
        if not args.merge_only:
            plan.append(([args.convert, "--bgen", bgen, "ref-first", "--sample", sample,
                          "--make-pgen", "--out", prefix], trio(prefix)))
    merged = Path("01_gwas/data/genotype/UK_all")
    if args.execute and any(f.exists() for f in trio(merged)):
        raise FileExistsError(merged)
    for cmd, outputs in plan:
        launch(cmd, outputs)
    listing = work/"mergelist"
    if args.execute:
        samples = trio(prefixes[0])[-1].read_bytes()
        for prefix in prefixes[1:]:
            if trio(prefix)[-1].read_bytes() != samples:
                raise ValueError("PSAM contents differ: "+str(prefix))
        lines = "".join(x.as_posix()+"\n" for x in prefixes)
        if listing.exists() and listing.read_text() != lines:
            raise FileExistsError(listing)
        listing.write_text(lines, encoding="utf-8")
    launch([args.merge, "--pmerge-list", listing, "--threads", args.threads, "--make-pgen",
            "--out", merged], trio(merged))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--bgen-dir", type=Path, default=Path("01_gwas/data/bgen"))
    p.add_argument("--sample-dir", type=Path)
    p.add_argument("--convert", default="plink2", help="PLINK2 BGEN reader (log: a3.1LM)")
    p.add_argument("--merge", default="plink2", help="PLINK2 pmerge (log: a5LM)")
    p.add_argument("--plink", default="plink", help="PLINK1.9 for optional typed BED merge")
    p.add_argument("--threads", type=int, default=20)
    g = p.add_mutually_exclusive_group()
    g.add_argument("--merge-only", action="store_true")
    g.add_argument("--bed-list", type=Path, help="Only run genotyped BED merge, separate from imputed PGEN")
    p.add_argument("--execute", action="store_true")
    run(p.parse_args())
