"""Score the fixed and rotation-dependent transition dipoles against the same measurements."""
import argparse
import csv
from pathlib import Path

import numpy as np

from compare import HERE, draw, score, spectra


def compare(measured, predictions, dest):
    dest.mkdir(parents=True, exist_ok=True)
    bands, scores = {}, {}
    for band in ('bend', 'stretch'):
        x, y = spectra(measured, predictions, band, prefix='hw-', models=('rigid', 'hw'))
        if np.array_equal(y[:, 1], y[:, 2]):
            raise ValueError(f'No change in {band} intensity')
        # A centroid checks broad redistribution without relying on the
        # single highest sample. Both integrals cover the same fixed grid.
        def integral(a):
            return .5 * np.diff(x) @ (a[1:] + a[:-1])

        centers = integral(x[:, None] * y) / integral(y)
        rows = list(score(band, x, y, ('rigid', 'herman_wallis')))
        for i, row in enumerate(rows, 1):
            row['measured_centroid_cm_inv'] = round(centers[0], 6)
            row['predicted_centroid_cm_inv'] = round(centers[i], 6)
        bands[band], scores[band] = (x, y), rows
    with (dest / 'hw-scores.csv').open('w', newline='') as fp:
        writer = csv.DictWriter(fp, fieldnames=scores['bend'][0], lineterminator='\n')
        writer.writeheader()
        for rows in scores.values():
            writer.writerows(rows)
    draw(dest, bands, scores, herman_wallis=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('measured', type=Path, help='Output of measurement.py with --nist')
    parser.add_argument('--predictions', type=Path, default=HERE)
    parser.add_argument('--dest', type=Path, default=HERE)
    args = parser.parse_args()
    compare(args.measured, args.predictions, args.dest)
