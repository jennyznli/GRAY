"""Joint cases tsv: per-batch bam tables (raw_id<TAB>bam) -> sample_id<TAB>bam<TAB>batch via the sample key."""
import argparse
import csv
import sys


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--key', required=True, help='TSV w/ batch, raw_id, sample_id columns')
    p.add_argument('--bams', nargs='+', required=True, metavar='BATCH=BAM_TABLE',
                   help='e.g. 1=input/bam.table 2=input/bam.table (same table is fine)')
    p.add_argument('--out', required=True)
    args = p.parse_args()

    with open(args.key) as f:
        key = {(r['batch'], r['raw_id']): r['sample_id'] for r in csv.DictReader(f, delimiter='\t')}

    rows, seen, dropped, batches = [], set(), [], set()
    for arg in args.bams:
        batch, table = arg.split('=', 1)
        batches.add(batch)
        with open(table) as f:
            for line in f:
                if not line.strip() or line.startswith('#'):
                    continue
                raw, bam = line.rstrip('\n').split('\t')[:2]
                sid = key.get((batch, raw), '')
                if sid in ('', 'NA'):
                    dropped.append(f'{batch}:{raw}')
                    continue
                rows.append((sid, bam, batch))
                seen.add((batch, raw))

    missing = sorted(f'{b}:{r}' for (b, r), s in key.items()
                     if b in batches and s not in ('', 'NA') and (b, r) not in seen)
    if missing:
        sys.exit(f'ERROR: in key but no BAM: {",".join(missing)}')
    ids = [r[0] for r in rows]
    dups = sorted({s for s in ids if ids.count(s) > 1})
    if dups:
        sys.exit(f'ERROR: duplicate sample_id: {",".join(dups)}')

    with open(args.out, 'w') as f:
        f.write('#sample_id\tbam\tbatch\n')
        for r in sorted(rows, key=lambda r: (r[2], r[0])):
            f.write('\t'.join(r) + '\n')
    print(f'{len(rows)} samples -> {args.out}; BAMs not in key (dropped): {",".join(dropped) or "none"}')


if __name__ == '__main__':
    main()
