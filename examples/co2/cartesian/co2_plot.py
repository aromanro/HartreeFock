"""Reproduce the CO2 comparison figure from the model table and NIST JCAMP-DX.
Run from the repository root with Python 3 and gnuplot with pngcairo installed.
"""
import csv
import math
from pathlib import Path
import subprocess
import sys

here = Path(__file__).resolve().parent
client, jcamp, basis, output = sys.argv[1:]
folder = Path(output)
folder.mkdir(parents=True, exist_ok=True)
with (here/'co2-models.csv').open() as fp:
    model, = [r for r in csv.DictReader(fp)
              if (r['electronic'],r['basis'],r['grid'],r['solver']) == ('MP2',basis,'extrapolated','VCI8')]
bands = [(float(model[k+'_cm']),float(model[k+'_km_mol'])) for k in ('bend','asym','low','high')]
rotor = subprocess.run([client,'--lines',model['r_A']],capture_output=True,check=True,text=True,
                       input=''.join(f'{nu} {area}\n' for nu,area in bands))
lines = [(int(r['band']),float(r['cm_inv']),float(r['km_mol']))
         for r in csv.DictReader(rotor.stdout.splitlines())]

# This specific numeric spectrum uses a plain, uncompressed XYDATA table.
meta = {}
measured = []
for line in Path(jcamp).read_text(encoding='latin-1').splitlines():
    if line.startswith('##'):
        key, val = line[2:].split('=',1)
        meta[key]=val.strip()
    elif 'XYDATA' in meta and line.strip():
        x,*ys = map(float,line.split())
        measured.extend((x+float(meta['DELTAX'])*i,y*float(meta['YFACTOR'])) for i,y in enumerate(ys))
assert meta['CAS REGISTRY NO']=='124-38-9' and meta['YUNITS']=='ABSORBANCE'
assert len(measured)==int(meta['NPOINTS']) and measured[-1][0]==float(meta['LASTX'])

# Give each trace its own peak normalization *within each window*. The
# combination bands share a scale to preserve their relative strength.
def curves(lo, hi, include):
    obs = [(x,y) for x,y in measured if lo <= x <= hi]
    sim = []
    kernel = 4*math.log(2)/8**2  # 8 cm^-1 Gaussian FWHM
    for j in range((hi-lo)*4+1):
        x=lo+j*.25
        y=sum(w*math.exp(-kernel*(x-nu)**2) for k,nu,w in lines if k in include)
        sim.append((x,y))
    def data(rows):
        peak=max(y for x,y in rows)
        return '\n'.join(f'{x:.2f} {y/peak:.7g}' for x,y in rows)
    return data(obs), data(sim)


gp = """
set encoding utf8
set term pngcairo size 1600,1010 font "Segoe UI,16" noenhanced background "#ffffff"
set output "co2.png"
set multiplot
set border 1 lc rgb '#b0bfc9' lw 1.5
set tics scale 0 nomirror textcolor rgb '#41586c' font 'Segoe UI,14'
set grid ytics back lc rgb '#e3eaf0' lw 1.2
set ytics ('0' 0, '50' 0.5, '100%%' 1)
set yrange [0:1.09]
set key off
set label 1 'Gas-phase CO₂    /    Infrared absorption' at screen .067,.951 left font 'Segoe UI Semibold,29' tc rgb '#102f45'
set label 2 'NIST / EPA measurement' at screen .105,.881 left font 'Segoe UI Semibold,17' tc rgb '#007a7d'
set arrow 1 from screen .067,.881 to screen .097,.881 nohead lw 5 lc rgb '#007a7d'
set label 3 'Calculated    MP2 / BASIS   +   VCI' at screen .382,.881 left font 'Segoe UI Semibold,17' tc rgb '#c34a17'
set arrow 2 from screen .344,.881 to screen .374,.881 nohead lw 5 lc rgb '#db5821'
set label 4 'Wavenumber (cm⁻¹)' at screen .953,.881 right font 'Segoe UI,16' tc rgb '#40566d'
set label 5 'Dashed lines mark band centers. Each trace is normalized to its own peak per panel. Frequencies are unscaled.' at screen .067,.038 left font 'Segoe UI,15' tc rgb '#40566d'
""".replace('BASIS',basis)

def panel(x0,x1,y0,y1,low,high,ticks,include,title,detail):
    obs,sim=curves(low,high,include)
    markers = []
    for i in include:
        for nu,color in [(references[i], '#007a7d'), (bands[i][0], '#db5821')]:
            markers.append(f"set arrow from {nu},0 to {nu},1.025 nohead front dt (3,5) lw 1.7 lc rgb '{color}'")
    return f"""
set lmargin at screen {x0}
set rmargin at screen {x1}
set bmargin at screen {y0}
set tmargin at screen {y1}
set label 11 '{title}' at screen {x0},{y1+.059} left font 'Segoe UI Semibold,19' tc rgb '#102f45'
set label 12 '{detail}' at screen {x0},{y1+.021} left font 'Segoe UI,14' tc rgb '#40566d'
set xrange [{low}:{high}]
set xtics {ticks} offset 0,-.3
{chr(10).join(markers)}
plot '-' using 1:2 with filledcurves y1=0 fc rgb '#d6efee' fs solid 1.0 noborder, \
     '-' using 1:2 with lines lc rgb '#007a7d' lw 3.4, \
     '-' using 1:2 with lines lc rgb '#db5821' lw 3.7
{obs}
e
{obs}
e
{sim}
e
unset label 11
unset label 12
unset label 1
unset label 2
unset label 3
unset label 4
unset label 5
unset arrow
"""

references = [667.38,2349.16,3612,3714]
def centers(i):
    return f'Band origin    {references[i]:.2f} measured      {bands[i][0]:.2f} calculated'
gp+=panel(.067,.477,.548,.762,560,740,30,[0],'Bend',centers(0))
gp+=panel(.557,.955,.548,.762,2240,2480,40,[1],'Asymmetric stretch',centers(1))
gp+=panel(.067,.955,.130,.380,3500,3850,50,[2,3],'Weaker combination bands',
          f'Band centers    ≈{references[2]} and ≈{references[3]} measured      {bands[2][0]:.1f} and {bands[3][0]:.1f} calculated')
gp+='unset multiplot\nunset output\n'
subprocess.run(['gnuplot'],input=gp.encode('utf-8'),cwd=folder,check=True)
