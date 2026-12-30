#!/usr/bin/env python3
"""
Per-sample call table (no VEP): Sample.* / FORMAT columns from normalized caller VCFs,
built with vep_vcf_parser's own sample logic so values match the old cohort-mode output.
Sample.ID = --ids (cases tsv), not the VCF sample column: Mutect2 writes the BAM's SM tag there.

    python scripts/3_vcf_calls.py -o calls.csv --ids S1 S2 --vcfs S1.norm.vcf.gz S2.norm.vcf.gz
"""
import argparse
import importlib
import csv
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
_vp = importlib.import_module("4_vep_vcf_parser")
VEPannotation, FORMAT_COLS, open_variant_file = _vp.VEPannotation, _vp.FORMAT_COLS, _vp.open_variant_file

KEY = ['Chr', 'Start', 'REF', 'ALT', 'FILTER', 'ID']
COLS = ['Sample.ID', *KEY, 'Sample.Zyg', 'Sample.Depth', 'Sample.AltDepth', 'Sample.AltFrac', 'Sample.AF', *FORMAT_COLS]


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('-o', '--output', required=True)
    p.add_argument('--ids', nargs='+', required=True, help='Sample ID per VCF, same order')
    p.add_argument('--vcfs', nargs='+', required=True, help='Single-sample normalized VCFs')
    args = p.parse_args()
    if len(args.ids) != len(args.vcfs):
        sys.exit(f'{len(args.ids)} ids vs {len(args.vcfs)} vcfs')

    n = 0
    with open(args.output, 'w', newline='') as out:
        w = csv.DictWriter(out, fieldnames=COLS, restval='.', extrasaction='ignore',
                           quoting=csv.QUOTE_NONNUMERIC, dialect='excel')
        w.writeheader()
        for sid, vcf in zip(args.ids, args.vcfs):
            reader = open_variant_file(vcf)
            if len(reader.header.samples.names) != 1:
                sys.exit(f'{vcf}: expected 1 sample, got {reader.header.samples.names}')
            for record in reader:
                if 'RefCall' in record.FILTER:  # parser skips these by default
                    continue
                v = VEPannotation(record, reader)  # cohort mode: HOM_REF / no-GT calls already dropped
                for call in v.calls:
                    w.writerow({**{k: v.fields[k] for k in KEY}, **call, 'Sample.ID': sid})
                    n += 1
            reader.close()
    print(f'{n} calls from {len(args.vcfs)} VCFs -> {args.output}')


if __name__ == '__main__':
    main()
