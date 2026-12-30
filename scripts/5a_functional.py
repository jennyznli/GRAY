"""
Functional tier on the unique annotated sites (4_annotate.smk sites csv).

    python scripts/5a_functional.py -i annotate/sites.vep.oncokb.csv -g genes.txt \
        -o prioritize/sites.functional.csv --removed prioritize/sites_removed.csv --stats reports/prioritize/functional_stats.tsv
"""
import re
import csv
import argparse
from collections import Counter

STEPS = ['e01_gene', 'e02_protein_coding', 'e03_mane']
MISSING = ('', '.', 'NA')
POLYQE_RE = re.compile(r'p\.[GQ]l[nu][0-9]+(?:_[GQ]l[nu][0-9]+)?(?:del|dup)')
SPLICEAI = ['SpliceAI.DS_AG', 'SpliceAI.DS_AL', 'SpliceAI.DS_DG', 'SpliceAI.DS_DL']


def clin(v, term):
    v = (v or '').lower()
    return term in v and 'conflicting' not in v


def spliceai_max(x):
    s = []
    for c in SPLICEAI:
        try:
            s.append(float(x.get(c)))
        except (TypeError, ValueError):
            pass
    return max(s) if s else None


CRITERIA = [  # (name, tier, test)
    ('clinvar_plp', 1, lambda x: clin(x.get('ClinVar.SIG'), 'pathogenic')),
    ('autogvp_plp', 1, lambda x: clin(x.get('AutoGVP'), 'pathogenic')),
    ('oncokb', 1, lambda x: x.get('OncoKB.Oncogenic') in ('Oncogenic', 'Likely Oncogenic')),
    ('clinvar_blb', 4, lambda x: clin(x.get('ClinVar.SIG'), 'benign')),
    ('autogvp_blb', 4, lambda x: clin(x.get('AutoGVP'), 'benign')),
    ('loftee_hc', 2, lambda x: x.get('LOFTEE.lof') == 'HC'),
    ('alphamissense_lp', 2, lambda x: (x.get('AM.class') or '').lower() == 'likely_pathogenic'),
    ('spliceai_ge0.5', 2, lambda x: (spliceai_max(x) or 0) >= 0.5),
]
TIER2_EXCLUDE = [  # block tier 2 (still listed in tier_reason)
    ('loftee_lc', lambda x: x.get('LOFTEE.lof') == 'LC'),
    ('polyqe_indel', lambda x: 'inframe' in (x.get('Variant.Consequence') or '')
     and bool(POLYQE_RE.match(x.get('HGVSp') or ''))),
]


def tier(x):
    hits = {t: [n for n, tt, f in CRITERIA if tt == t and f(x)] for t in (1, 2, 4)}
    excl = [n for n, f in TIER2_EXCLUDE if f(x)]
    reason = ';'.join(hits[1] + hits[4] + hits[2] + excl) or '.'
    if hits[1]:
        return '1', reason
    if hits[4]:
        return '4', reason
    if hits[2] and not excl:
        return '2', reason
    return '3', reason


def main(argv=None):
    p = argparse.ArgumentParser()
    p.add_argument('-i', '--input', required=True, help='annotated sites csv')
    p.add_argument('-g', '--genes', required=True, help='one gene per line')
    p.add_argument('-o', '--output', required=True)
    p.add_argument('--removed', required=True)
    p.add_argument('--stats', required=True)
    a = p.parse_args(argv)

    with open(a.genes) as fh:
        genes = {l.strip() for l in fh if l.strip() and not l.startswith('#')}

    n = Counter()
    with open(a.input, newline='') as fi, open(a.output, 'w', newline='') as fo, open(a.removed, 'w', newline='') as fr:
        r = csv.DictReader(fi)
        w = csv.DictWriter(fo, fieldnames=r.fieldnames + ['functional_tier', 'tier_reason'])
        w_rm = csv.DictWriter(fr, fieldnames=r.fieldnames + ['removed_at'])
        w.writeheader()
        w_rm.writeheader()
        for x in r:
            n['sites'] += 1
            ok = [x['Gene'] in genes,
                  x['Bio.type'] == 'protein_coding',
                  x['MANE.Select'] not in MISSING or x['MANE.PlusClinical'] not in MISSING]
            if not all(ok):
                x['removed_at'] = STEPS[ok.index(False)]
                n[x['removed_at']] += 1
                w_rm.writerow(x)
                continue
            x['functional_tier'], x['tier_reason'] = tier(x)
            n[f"tier_{x['functional_tier']}"] += 1
            w.writerow(x)

    order = ['sites'] + STEPS + [f'tier_{t}' for t in '1234']
    with open(a.stats, 'w') as fs:
        fs.write('step\tn\n' + ''.join(f'{k}\t{n[k]}\n' for k in order))
    print(', '.join(f'{k}={n[k]}' for k in order) + f' -> {a.output}')


if __name__ == '__main__':
    main()
