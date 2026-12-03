"""Export all 32 coarse coefficients and both staple orientations from the coefficient archive."""
import argparse
import csv
from collections import defaultdict
from pathlib import Path

INPUT = Path('results/phase2_recovery/coefficients.csv')


def export(destination):
    if destination.resolve() == INPUT.resolve():
        raise ValueError('Choose a separate output for the expanded table')
    with INPUT.open() as f:
        data = list(csv.DictReader(f))
    groups = defaultdict(dict)
    for r in data:
        key = tuple(r[k] for k in ('model','flavor','xbar','k_GeV'))
        groups[key].setdefault(r['link'], []).append(r)
    with destination.open('w') as f:
        writer = csv.DictWriter(f, [*data[0], 'link_provenance', 'audit_link'], lineterminator='\n')
        writer.writeheader()
        for variants in groups.values():
            for link, rows in variants.items():
                assert len(rows)==len({r['label'] for r in rows})==32
                for r in rows:
                    writer.writerow(dict(r, link_provenance='archived', audit_link=link))
                    if len(variants)==1:
                        assert '+' in link
                        reverse = dict(r, link=link.replace('+','-'),
                                       link_provenance='exact coefficient reversal', audit_link=link)
                        for col in ('raw_C','weighted','display_ratio'):
                            if r[col]:
                                reverse[col] = float(r[col])*int(r['reversal_sign'])
                        writer.writerow(reverse)


if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('destination',type=Path)
    export(parser.parse_args().destination)
