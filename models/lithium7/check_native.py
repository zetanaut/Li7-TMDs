"""Evaluate the three native tree densities and compare all projections with the reference grid."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np
from nuclear_model.spin import projector
from phase2.convolution import Spectator, direct, weighted
from phase2.production import MODEL
from recovery.model import Restricted


def check():
    path = Path('results/phase2_recovery/coefficients.csv')
    with path.open() as stream:
        rows = {(r['model'], r['flavor'], r['label']): r for r in csv.DictReader(stream)
                if float(r['xbar']) == .30 and float(r['k_GeV']) == .45 and '+' in r['link']}
    results = []
    for tag, backend in [('A-BCR08_tree-v1', Spectator('quark')), ('R1-tree-v1', Restricted())]:
        species = 'gluon' if tag.startswith('R1') else 'quark'
        values = weighted(direct(.30, .45, MODEL, backend, (36, 24, 24)), backend.flavors)
        labels = projector(species)[0]
        for fl, vector in zip(backend.flavors, values):
            maximum = 0.
            report = {'model': tag, 'flavor': fl, 'xbar': .30, 'k_GeV': .45,
                      'link': '[+,+]' if fl == 'g' else '[+]', 'f00': vector[0]}
            for label, value in zip(labels, vector):
                row = rows[tag, fl, label.id()]
                difference = abs(value - float(row['weighted']))
                assert difference <= 8 * float(row['error'])
                maximum = max(maximum, difference)
                if (label.channel, label.K, label.m) in [('f', 2, 0), ('g', 3, 0)]:
                    report[label.id()] = value / vector[0]
            report.update(compared_slots=len(labels), max_absolute_difference=maximum)
            results.append(report)
            if species == 'gluon':
                break  # The other three output blocks add signed inputs.
    return results


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path)
    output = parser.parse_args().output
    payload = json.dumps(check(), indent=2) + '\n'
    if output:
        output.write_text(payload)
    else:
        print(payload, end='')
