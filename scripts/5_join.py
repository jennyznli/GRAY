"""
Join merged calls (3b_merge.py) to the prioritized sites (5a_functional.py -> 5b_whitelist.py).

    python scripts/5_join.py -c calls/merged.csv -s prioritize/sites.whitelist.csv \
        -r prioritize/sites_removed.csv -o prioritize/calls.annotated.csv --removed prioritize/calls_removed.csv
"""
import csv
import argparse
from collections import Counter

SITE = ('Chr', 'Start', 'REF', 'ALT')
FROM_CALLS = {'FILTER', 'ID'}  # the sites VCF has placeholders


def load(path):
    with open(path, newline='') as f:
        r = csv.DictReader(f)
        rows = {}
        for x in r:
            rows[tuple(x[k] for k in SITE)] = x
        return r.fieldnames, rows


def main(argv=None):
    p = argparse.ArgumentParser()
    p.add_argument('-c', '--calls', required=True, help='merged.csv')
    p.add_argument('-s', '--sites', required=True, help='prioritized sites')
    p.add_argument('-r', '--removed-sites', required=True, help='5a_functional.py --removed')
    p.add_argument('-o', '--output', required=True)
    p.add_argument('--removed', required=True)
    a = p.parse_args(argv)

    site_cols, sites = load(a.sites)
    _, removed_sites = load(a.removed_sites)
    add = [c for c in site_cols if c not in SITE and c not in FROM_CALLS]

    n = Counter()
    with open(a.calls, newline='') as fi, open(a.output, 'w', newline='') as fo, open(a.removed, 'w', newline='') as fr:
        r = csv.DictReader(fi)
        cols = r.fieldnames + [c for c in add if c not in r.fieldnames]
        w = csv.DictWriter(fo, fieldnames=cols, extrasaction='ignore')
        w_rm = csv.DictWriter(fr, fieldnames=cols + ['removed_at'], extrasaction='ignore', restval='.')
        w.writeheader()
        w_rm.writeheader()
        for x in r:
            n['calls'] += 1
            k = tuple(x[c] for c in SITE)
            if k in sites:
                w.writerow({**x, **{c: sites[k][c] for c in add}})
                n['kept'] += 1
            elif k in removed_sites:
                rs = removed_sites[k]
                w_rm.writerow({**x, **{c: rs.get(c, '.') for c in add}, 'removed_at': rs['removed_at']})
                n[rs['removed_at']] += 1
            else:
                w_rm.writerow({**x, 'removed_at': 'not_annotated'})
                n['not_annotated'] += 1
    print(', '.join(f'{k}={v}' for k, v in n.items()) + f' -> {a.output}')


if __name__ == '__main__':
    main()
