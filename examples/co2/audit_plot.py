"""Compare angular-space controls and the calculated CO2 band positions."""
import argparse
from pathlib import Path

from compare import HERE, render
from triple_zeta import rows


def plot(source, dest):
    k = {(v['zeta'],v['angular']):float(v['all_cm']) for v in rows(source/'shell-curvatures.csv')}
    levels = {v['model']:v for v in rows(source/'positions.csv') if v['cutoff']=='8'}
    gp = """
set encoding utf8
set term pngcairo size 1600,1220 font 'Segoe UI,17' noenhanced background '#ffffff'
set output 'basis-audit.png'
set multiplot
set key off
set border 1 lc rgb '#acbecd' lw 1.5
set tics scale 0 nomirror textcolor rgb '#41596b' font 'Segoe UI,15'
set grid xtics back lc rgb '#dce5eb'
set lmargin at screen .254
set rmargin at screen .935
set label 1 'CO₂  /  The role of the angular basis' at screen .047,.95 font 'Segoe UI Semibold,26' tc rgb '#102f45'
set label 2 'Bending curvature on a frequency scale (cm⁻¹)' at screen .047,.872 font 'Segoe UI Semibold,20' tc rgb '#102f45'
set label 3 'All-electron MP2/aug-cc-pVTZ    ·    Fixed C–O length of 1.16393 Å' at screen .047,.828 font 'Segoe UI,15' tc rgb '#41596b'
set tmargin at screen .805
set bmargin at screen .557
set yrange [.5:5.5]
set xrange [660:730]
set xtics 660,10,730
set ytics ('All Cartesian' 5, 'Spherical C d only' 4, 'Spherical O d only' 3, 'Spherical f only' 2, 'All spherical' 1)
"""
    for i,mode in enumerate(('cart','pure_c_d','pure_o_d','pure_f','spherical')):
        y = 5-i
        x = k['t',mode]
        color = ['#b7461b','#4f6788','#4f6788','#4f6788','#00796d'][i]
        gp += f"""
set arrow from 660,{y} to {x},{y} nohead lw 3 lc rgb '{color}'
set label '{x:.2f}' at {x},{y} offset 1,0 point pt 7 ps 1.7 lc rgb '{color}' tc rgb '{color}' front
"""
    gp += """
plot NaN notitle
unset arrow
unset label
set label 1 'Band-origin error (cm⁻¹)' at screen .047,.455 font 'Segoe UI Semibold,20' tc rgb '#102f45'
set label 2 'MP2/aug-cc-pVTZ + ΔCCSD(T)/aug-cc-pVDZ' at screen .047,.412 font 'Segoe UI,15' tc rgb '#41596b'
set label 3 'Cartesian' at screen .60,.414 offset 1,0 point pt 7 ps 1.6 lc rgb '#b7461b' tc rgb '#b7461b'
set label 4 'Spherical' at screen .774,.414 offset 1,0 point pt 5 ps 1.6 lc rgb '#00796d' tc rgb '#00796d'
set label 5 'Zero marks the spectroscopic reference. Both calculations use the same eight-quanta vibrational solver.' at screen .047,.035 font 'Segoe UI,15' tc rgb '#41596b'
set tmargin at screen .38
set bmargin at screen .108
set yrange [.5:4.5]
set xrange [-12:40]
set xtics -10,5,40
set ytics ('Bend' 4, 'Asymmetric stretch' 3, 'Lower combination' 2, 'Upper combination' 1)
set arrow from 0,.5 to 0,4.5 nohead lc rgb '#758a9b' lw 2 dt (5,4) back
"""
    for i,(band,observed) in enumerate([('bend',667.38),('asym',2349.16),('low',3612.84),('high',3714.78)]):
        y = 4-i
        left,right = [float(levels[key][band])-observed for key in ('t_native_cc','t_cart_cc')]
        align = 'right offset -1.3,0' if left < 0 else 'left offset 1.3,0.65'
        gp += f"""
set arrow from {left},{y} to {right},{y} nohead lw 3 lc rgb '#afc2d1' back
set label '{left:+.2f}' at {left},{y} {align} point pt 5 ps 1.8 lc rgb '#00796d' tc rgb '#00796d' front
set label '{right:+.2f}' at {right},{y} offset 1,0 point pt 7 ps 1.8 lc rgb '#b7461b' tc rgb '#b7461b' front
"""
    render(dest,gp+'plot NaN notitle\nunset multiplot\nunset output\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source',type=Path,nargs='?',default=HERE/'audit')
    parser.add_argument('dest',type=Path,nargs='?',default=HERE)
    args = parser.parse_args()
    plot(args.source,args.dest)
