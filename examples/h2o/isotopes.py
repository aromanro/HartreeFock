"""Score deuterated-water rotational splittings against SUMIRE and HDO origins against MARVEL."""
import argparse
import csv
from pathlib import Path
from statistics import mean


HERE = Path(__file__).resolve().parent
# Watanabe et al., PASJ 73 (2021), Table 2, SUMIRE column in MHz.
# Keys are the species followed by upper and lower J Ka Kc.
MEASURED = (
    ('HDO', '312', '221', 225896.7840),
    ('HDO', '211', '212', 241561.6341),
    ('HDO', '734', '643', 241973.5883),
    ('HDO', '523', '432', 255050.3051),
    ('HDO', '753', '844', 258223.9080),
    ('D2O', '422', '331', 227010.6218),
    ('HD18O', '312', '221', 240871.970),
    ('HD18O', '211', '212', 241680.370),
)
# Tennyson et al., JQSRT 111 (2010), Table 5, HD16O in cm^-1.
ORIGINS = {'010': 1403.483724, '100': 2723.679737, '020': 2782.011177, '001': 3707.466740}


def compare(predictions, dest):
    with (predictions / 'isotope-rotation.csv').open(newline='') as fp:
        terms = {(r['model'], r['J'] + r['Ka'] + r['Kc']): r for r in csv.DictReader(fp)}
    if len(terms) != 3 * 81:
        raise ValueError('Expected every ground rotational term through J=8 for all three isotopologues')
    with (predictions / 'hdo-origins.csv').open(newline='') as fp:
        origins = {r['v_OD'] + r['v_bend'] + r['v_OH']: float(r['cm_inv']) for r in csv.DictReader(fp)}
    for label, obs in ORIGINS.items():
        print(f'HDO {label}   calculated {origins[label]:.5f}   reference {obs:.5f}   '
              f'difference {origins[label] - obs:+.5f} cm^-1')

    methods = ('rigid', 'no_coriolis', 'coupled')
    rows = []
    for name, upper, lower, mhz in MEASURED:
        row = dict(species=name, upper=upper, lower=lower, measured_GHz=round(mhz/1000., 7))
        for method in methods:
            key = method + '_cm_inv'
            gap = float(terms[name, upper][key]) - float(terms[name, lower][key])
            # Keep the sign of the experimental assignment even if the
            # chosen Hamiltonian gets the level ordering wrong.
            row[method + '_GHz'] = round(gap * 29.9792458, 8)
        rows.append(row)
    dest.mkdir(parents=True, exist_ok=True)
    with (dest / 'isotope-lines.csv').open('w', newline='') as fp:
        writer = csv.DictWriter(fp, fieldnames=rows[0], lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    for method in methods:
        mae = mean(abs(r[method + '_GHz']-r['measured_GHz']) for r in rows)
        print(f'{method}   MAE {mae:.6f} GHz')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--predictions', type=Path, default=HERE)
    parser.add_argument('--dest', type=Path, default=HERE)
    args = parser.parse_args()
    compare(args.predictions, args.dest)
