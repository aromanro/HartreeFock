"""Compare general top calculations and the dedicated water solver on the same grids."""
import argparse
import csv
from pathlib import Path

import numpy as np

from compare import HERE, draw, score, spectra


def compare(measured, predictions, dest, controls=HERE):
    dest.mkdir(parents=True, exist_ok=True)
    bands, panels = {}, {}
    with (dest / 'top-scores.csv').open('w', newline='') as fp:
        for band in ('bend', 'stretch'):
            x, top = spectra(measured, predictions, band, prefix='top-', models=('no_coriolis', 'coupled'))
            if np.allclose(top[:, 1], top[:, 2]):
                raise ValueError(f'No Coriolis effect on {band}')
            # Keep the no-mixing water calculation, which uses the same
            # state widths as the other three bend spectra.
            _, hw = spectra(measured, controls, band, prefix='hw-', models=('rigid', 'hw'))
            _, dedicated = spectra(measured, controls, band, prefix='coupled-',
                                   models=('state', 'mixed') if band == 'bend' else ('coupled',))
            y = np.column_stack((top[:, 0], hw[:, 2], top[:, 1:], dedicated[:, 1]))
            rows = list(score(band, x, y, ('herman_wallis', 'no_coriolis', 'coupled_top', 'water')))
            if band == 'bend':
                writer = csv.DictWriter(fp, fieldnames=rows[0], lineterminator='\n')
                writer.writeheader()
            writer.writerows(rows)
            bands[band], panels[band] = (x, y[:, [0, 1, 3]]), [rows[0], rows[2]]
    draw(dest, bands, panels, coupled_top=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('measured', type=Path, help='Output of measurement.py with --nist')
    parser.add_argument('--predictions', type=Path, default=HERE, help='Output of coupled-top')
    parser.add_argument('--controls', type=Path, default=HERE, help='Outputs of herman-wallis and coupled')
    parser.add_argument('--dest', type=Path, default=HERE)
    args = parser.parse_args()
    compare(args.measured, args.predictions, args.dest, args.controls)
