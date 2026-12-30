"""Reproduce the CO2 overlay and metrics with Python 3 and gnuplot.

Run from the root with the Release hartreefock_co2 executable, NIST JCAMP-DX
file and output directory. Electronic grids are cached beside this script.
Only the scoring and drawing code has access to the experimental trace.
"""
import csv
import math
from pathlib import Path
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
WINDOWS = [(560, 740, 'Bend'), (2240, 2480, 'Asymmetric stretch'),
           (3500, 3850, 'Combination bands')]
MODELS = {
    'old': ['mp2-631plus.field'],
    'mp2': ['mp2-avdz.field'],
    'composite': ['mp2-avdz.field', 'ccsd-t-minus-mp2.field'],
    'diffuse': ['mp2-avdz.field', 'ccsd-t-minus-mp2-631plus.field'],
}


def calculate(executable, dest):
    for name, fields in MODELS.items():
        subprocess.run([executable, 'spectrum', HERE / fields[0], dest / name,
                        *(HERE / f for f in fields[1:])], check=True)

    # The supplementary triple-split valence run has a potential correction
    # only. Keep its band origins separate from the complete intensity runs.
    with tempfile.TemporaryDirectory(dir=dest) as folder:
        prefix = Path(folder) / 'valence'
        subprocess.run([executable, 'spectrum', HERE / 'mp2-avdz.field', prefix,
                        HERE / 'ccsd-t-minus-mp2-6311g-energy.field'], check=True)
        paths = {m: dest / f'{m}-bands.csv' for m in MODELS if m != 'old'}
        paths['valence'] = Path(folder) / 'valence-bands.csv'
        labels = ['bend', 'asym', 'low', 'high', 'dyad1', 'dyad2']
        with (dest / 'origins.csv').open('w', newline='') as out:
            writer = csv.writer(out, lineterminator='\n')
            writer.writerow(['model', 'cutoff', *labels])
            for name, path in paths.items():
                with path.open() as fp:
                    values = {(int(r['cutoff']), r['band']): float(r['cm_inv'])
                              for r in csv.DictReader(fp) if r['isotope'] == '626'}
                for label in labels:
                    if not abs(values[8, label] - values[7, label]) < 1:
                        raise ValueError(f'Unstable VCI assignment for {name} {label}')
                for n in (7, 8):
                    writer.writerow([name, n, *(values[n, label] for label in labels)])


def reference(path):
    # Plain, uncompressed NIST/EPA CO2 absorbance file only.
    meta = {}
    data = {}
    for row in path.read_text(encoding='latin-1').splitlines():
        if row.startswith('##'):
            key, value = row[2:].split('=', 1)
            meta[key] = value.strip()
        elif 'XYDATA' in meta and row.strip():
            first, *ys = map(float, row.split())
            for i, y in enumerate(ys):
                data[first + i * float(meta['DELTAX'])] = y * float(meta['YFACTOR'])
    if (meta['CAS REGISTRY NO'] != '124-38-9' or meta['STATE'] != 'gas' or meta['YUNITS'] != 'ABSORBANCE'
            or meta['XUNITS'] != '1/CM' or float(meta['XFACTOR']) != 1
            or len(data) != int(meta['NPOINTS']) or sorted(data) != list(range(450,3967,4))):
        raise ValueError('Expected the 880-point NIST/EPA gas-phase CO2 spectrum')
    return data


def check_calculations(dest):
    # Checks against the model itself, before reading any experiment.
    for model in MODELS:
        with (dest / (model + '-rotors.csv')).open() as fp:
            species = {r['isotope']: r for r in csv.DictReader(fp)}
        if (set(species) != {'626', '636', '628', '627'}
                or abs(sum(float(r['fraction']) for r in species.values()) - 1) > 1e-10
                or any(int(r['lines']) <= 0 or not 0 <= float(r['omitted_population']) < .001
                       for r in species.values())):
            raise ValueError(f'Incomplete thermal mixture for {model}')
        with (dest / (model + '-bands.csv')).open() as fp:
            bands = {(r['cutoff'], r['band']): (float(r['cm_inv']), float(r['km_mol']))
                     for r in csv.DictReader(fp) if r['isotope'] == '626'}
        for label in ('bend', 'asym', 'low', 'high'):
            pos, area = bands['8', label]
            if not (pos > 0 and area > 0 and abs(pos - bands['7', label][0]) < 1):
                raise ValueError(f'Unstable VCI assignment for {model} {label}')
        if any(not 0 <= bands['8', name][1] < 1e-10 for name in ('dyad1', 'dyad2')):
            raise ValueError(f'Broken dipole selection rule for {model}')


def predictions(dest, measured):
    curves = {'NIST': measured}
    for model in MODELS:
        with (dest / (model + '-spectrum.csv')).open() as fp:
            data = list(csv.DictReader(fp))
        for label, key in [('rigid', 'rigid_km_mol_per_cm_inv'), ('thermal', 'km_mol_per_cm_inv')]:
            series = {float(r['cm_inv']): float(r[key]) for r in data}
            if series.keys() != measured.keys() or not all(math.isfinite(y) and y >= 0 for y in series.values()):
                raise ValueError('Invalid prediction or mismatched wavenumber grid')
            curves[model + '_' + label] = series
    with (dest / 'predictions.csv').open('w', newline='') as fp:
        writer = csv.writer(fp, lineterminator='\n')
        writer.writerow(['cm_inv', *list(curves)[1:]])
        for x in sorted(measured):
            writer.writerow([int(x), *(curves[k][x] for k in curves if k != 'NIST')])
    return curves


def score(dest, curves):
    panels = []
    with (dest / 'scores.csv').open('w', newline='') as fp:
        writer = csv.writer(fp, lineterminator='\n')
        writer.writerow(['band', 'model', 'points', 'rms_percent_of_peak'])
        for lo, hi, title in WINDOWS + [(450, 3966, 'Full range')]:
            xs = sorted(x for x in curves['NIST'] if lo <= x <= hi)
            normalized, rms = {}, {}
            for key, curve in curves.items():
                peak = max(curve[x] for x in xs)
                if not peak > 0:
                    raise ValueError(f'No absorption for {key} in {title}')
                normalized[key] = [curve[x]/peak for x in xs]
                if key == 'NIST':
                    continue
                difference = [a-b for a,b in zip(normalized[key], normalized['NIST'])]
                rms[key] = 100 * math.sqrt(sum(d*d for d in difference)/len(xs))
                writer.writerow([title, key, len(xs), round(rms[key], 5)])
            panels.append((xs, normalized, rms))
    return panels


def draw(dest, panels, model, method, filename):
    ink, line = ('#704d99', '#885bb0') if model == 'composite_thermal' else ('#b44212', '#db5821')
    compare_basis = model == 'diffuse_thermal'
    if compare_basis:
        heading = 'CO₂    /    CCSD(T) correction basis'
        legend = """
set label 3 'NIST / EPA' at screen .104,.877 tc rgb '#007a7d'
set arrow 1 from screen .066,.877 to screen .096,.877 nohead lw 5 lc rgb '#007a7d'
set label 4 'MP2 / aug-cc-pVDZ' at screen .289,.877 tc rgb '#b44212'
set arrow 2 from screen .248,.877 to screen .281,.877 nohead lw 4 dt (9,5) lc rgb '#db5821'
set label 5 'ΔCCSD(T) / 6-31G*' at screen .532,.877 tc rgb '#704d99'
set arrow 3 from screen .491,.877 to screen .524,.877 nohead lw 4 dt (4,4) lc rgb '#885bb0'
set label 8 'ΔCCSD(T) / 6-31+G*' at screen .778,.877 tc rgb '#143e77'
set arrow 4 from screen .737,.877 to screen .770,.877 nohead lw 5 lc rgb '#194c97'
"""
    else:
        heading = 'Gas-phase CO₂    /    Infrared absorption'
        legend = f"""
set label 3 'NIST / EPA measurement' at screen .104,.877 tc rgb '#007a7d'
set arrow 1 from screen .066,.877 to screen .096,.877 nohead lw 5 lc rgb '#007a7d'
set label 4 'Original MP2' at screen .384,.877 tc rgb '#596c82'
set arrow 2 from screen .343,.877 to screen .376,.877 nohead lw 4 dt (9,5) lc rgb '#73879e'
set label 5 '{method}' at screen .573,.877 tc rgb '{ink}'
set arrow 3 from screen .535,.877 to screen .565,.877 nohead lw 5 lc rgb '{line}'
"""
    gp = f"""
set encoding utf8
set term pngcairo size 1700,1120 font "Segoe UI,17" noenhanced background "#ffffff"
set output "{filename}"
set multiplot
set border 1 lc rgb '#a9bdc9' lw 1.5
set tics scale 0 nomirror textcolor rgb '#435c70' font 'Segoe UI,14'
set grid ytics back lc rgb '#dce5eb'
set ytics ('0' 0, '50' .5, '100%%' 1)
set yrange [0:1.07]
set key off
set label 1 '{heading}' at screen .066,.950 font 'Segoe UI Semibold,30' tc rgb '#102f45'
set label 2 'Model     296 K    ·    8 cm⁻¹ Gaussian FWHM' at screen .956,.947 right font 'Segoe UI,17' tc rgb '#435c70'
{legend}
set label 6 'Wavenumber (cm⁻¹)' at screen .956,.090 right font 'Segoe UI,15' tc rgb '#435c70'
set label 7 'Each trace is scaled to its own peak per panel. RMS errors use all measured samples. No frequency shifts or fitted intensities.' at screen .066,.036 font 'Segoe UI,15' tc rgb '#435c70'
"""
    layouts = [(.066,.476,.554,.755,30),(.55,.956,.554,.755,40),(.066,.956,.142,.368,50)]
    for index, (left,right,bottom,top,step) in enumerate(layouts):
        lo, hi, title = WINDOWS[index]
        xs, norm, error = panels[index]
        if compare_basis:
            data = '\n'.join(f"{x} {a} {b} {c} {d}" for x,a,b,c,d in zip(
                xs, norm['NIST'], norm['mp2_thermal'], norm['composite_thermal'], norm[model]))
            detail = (f"RMS     MP2  {error['mp2_thermal']:.1f}%       "
                      f"6-31G*  {error['composite_thermal']:.1f}%       6-31+G*  {error[model]:.1f}%")
            lines = ("'' using 1:3 with lines lc rgb '#db5821' lw 2.8 dt (9,5), "
                     "'' using 1:4 with lines lc rgb '#885bb0' lw 3.2 dt (4,4), "
                     "'' using 1:5 with lines lc rgb '#194c97' lw 3.4")
        else:
            data = '\n'.join(f"{x} {a} {b} {c}" for x,a,b,c in zip(
                xs, norm['NIST'], norm['old_rigid'], norm[model]))
            detail = f"RMS error     {error['old_rigid']:.1f}% original      {error[model]:.1f}% revised"
            lines = ("'' using 1:3 with lines lc rgb '#73879e' lw 2.8 dt (9,5), "
                     f"'' using 1:4 with lines lc rgb '{line}' lw 3.6")
        ticks = '\n'.join(
            f"set label '{x}' at screen {left+(right-left)*(x-lo)/(hi-lo)},{bottom-.027} "
            "center tc rgb '#435c70' font 'Arial,14'"
            for x in range(math.ceil(lo/step)*step, hi+1, step))
        gp += f"""
set lmargin at screen {left}
set rmargin at screen {right}
set bmargin at screen {bottom}
set tmargin at screen {top}
set label 11 '{title}' at screen {left},{top+.065} font 'Segoe UI Semibold,20' tc rgb '#102f45'
set label 12 '{detail}' at screen {left},{top+.026} font 'Segoe UI,15' tc rgb '#435c70'
set xrange [{lo}:{hi}]
unset xtics
{ticks}
$panel{index} << EOD
{data}
EOD
plot $panel{index} using 1:2 with filledcurves y1=0 fc rgb '#d6efee' fs solid 1 noborder, \
 '' using 1:2 with linespoints pt 7 ps .43 lc rgb '#007a7d' lw 3.4, \
 {lines}
unset label
unset arrow
"""
    render(dest, gp + 'unset multiplot\nunset output\n')


def overview(dest, panel):
    xs, norm, error = panel
    data = '\n'.join(f"{x} {a} {b} {c} {d}" for x,a,b,c,d in zip(
        xs, norm['NIST'], norm['old_rigid'], norm['mp2_thermal'], norm['composite_thermal']))
    render(dest, f"""
set encoding utf8
set term pngcairo size 1700,740 font "Segoe UI,17" noenhanced background "#ffffff"
set output "overview.png"
set border 1 lc rgb '#a9bdc9' lw 1.5
set tics scale 0 nomirror textcolor rgb '#435c70' font 'Segoe UI,14'
set grid ytics back lc rgb '#dce5eb'
set lmargin at screen .08
set rmargin at screen .955
set bmargin at screen .205
set tmargin at screen .755
set xtics 250
set ytics ('0' 0, '25' .25, '50' .5, '75' .75, '100%%' 1)
set xrange [450:3966]
set yrange [0:1.04]
set label 1 'Gas-phase CO₂    /    Full spectrum' at screen .08,.923 font 'Segoe UI Semibold,28' tc rgb '#102f45'
set label 2 'Model     296 K    ·    8 cm⁻¹ Gaussian FWHM' at screen .955,.919 right tc rgb '#435c70'
set label 3 'Wavenumber (cm⁻¹)' at screen .955,.093 right font 'Segoe UI,15' tc rgb '#435c70'
set label 4 'RMS error over 880 points, one peak per trace      Original  {error["old_rigid"]:.2f}%       Larger MP2  {error["mp2_thermal"]:.2f}%       Composite  {error["composite_thermal"]:.2f}%' at screen .08,.067 font 'Segoe UI,15' tc rgb '#435c70'
set key off
set label 5 'NIST / EPA measurement' at screen .118,.824 tc rgb '#007a7d'
set arrow 1 from screen .08,.824 to screen .11,.824 nohead lw 5 lc rgb '#007a7d'
set label 6 'Original MP2' at screen .371,.824 tc rgb '#596c82'
set arrow 2 from screen .331,.824 to screen .363,.824 nohead lw 4 dt (9,5) lc rgb '#73879e'
set label 7 'MP2 / aug-cc-pVDZ' at screen .542,.824 tc rgb '#b44212'
set arrow 3 from screen .504,.824 to screen .534,.824 nohead lw 5 lc rgb '#db5821'
set label 8 'With CCSD(T) correction' at screen .767,.824 tc rgb '#704d99'
set arrow 4 from screen .729,.824 to screen .759,.824 nohead lw 4 dt (4,3) lc rgb '#885bb0'
$data << EOD
{data}
EOD
plot $data using 1:2 with lines lc rgb '#007a7d' lw 3.8 title 'NIST / EPA measurement', \
 '' using 1:3 with lines lc rgb '#73879e' lw 3 dt (9,5) title 'Original MP2', \
 '' using 1:5 with lines lc rgb '#885bb0' lw 3 dt (4,3), \
 '' using 1:4 with lines lc rgb '#db5821' lw 3
unset output
""")


def render(dest, gp):
    result = subprocess.run(['gnuplot'], input=gp.encode('utf-8'),
                            cwd=dest, stderr=subprocess.PIPE, check=True)
    if result.stderr.strip():
        raise RuntimeError(result.stderr.decode('utf-8', errors='replace'))


if __name__ == '__main__':
    executable, jcamp, target = map(Path, sys.argv[1:])
    target.mkdir(parents=True, exist_ok=True)
    calculate(executable.resolve(), target)
    check_calculations(target)
    panels = score(target, predictions(target, reference(jcamp)))
    draw(target, panels, 'composite_thermal', 'Composite CCSD(T) correction  +  thermal VCI', 'composite.png')
    draw(target, panels, 'mp2_thermal', 'MP2 / aug-cc-pVDZ  +  thermal VCI', 'mp2.png')
    draw(target, panels, 'diffuse_thermal', None, 'basis-comparison.png')
    overview(target, panels[-1])
