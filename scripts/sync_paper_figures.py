#!/usr/bin/env python3
"""Verify or restore reviewed source figures into the five public figure modules.

This helper cannot introduce unreviewed new results. Source hashes must match
released_assets.csv. New scientific results require a fresh evidence review.
No retired paper-redistribution directory is created in the public repository.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import shutil

ROOT=Path(__file__).resolve().parents[1]
RETIRED={'Paper_Figure_Redistribution','F3_ds_analysis','F5_durg_gwas','StromalClock_Rebenchmark_2026'}

def digest(path):
    h=hashlib.sha256()
    with path.open('rb') as handle:
        for block in iter(lambda:handle.read(1048576),b''):h.update(block)
    return h.hexdigest()

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source-root',type=Path,default=ROOT.parent)
    parser.add_argument('--apply',action='store_true',help='Restore reviewed image bytes at their current public paths')
    args=parser.parse_args();source_root=args.source_root.resolve()
    with (ROOT/'audit/released_assets.csv').open() as handle:assets=list(csv.DictReader(handle))
    eligible=[a for a in assets if a['kind']=='figure' and '/archive/' not in a['repository_file'] and a['source_file'].startswith('Paper_Figure_Redistribution/')]
    plans=[]
    for record in eligible:
        src=source_root/record['source_file'];dst=ROOT/record['repository_file']
        if Path(record['repository_file']).parts[0] in RETIRED:raise ValueError('Retired public destination in receipt')
        if not dst.resolve().is_relative_to(ROOT):raise ValueError('Destination escapes repository')
        if not src.is_file():raise FileNotFoundError(src)
        if digest(src)!=record['source_sha256']:raise ValueError('Source changed after review: '+record['source_file'])
        if record['sha256']!=record['source_sha256']:raise ValueError('Image receipt is not an unchanged-source figure')
        plans.append((src,dst,record))
    if args.apply:
        for src,dst,record in plans:
            dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(src,dst)
    mismatches=[r['repository_file'] for _,dst,r in plans if not dst.is_file() or digest(dst)!=r['sha256']]
    if mismatches:raise ValueError('Public image mismatch; review or use --apply: '+str(mismatches))
    print(json.dumps(dict(reviewed_figures_verified=len(plans),restored=args.apply,unreviewed_results_exported=False),indent=2))

if __name__=='__main__':main()
