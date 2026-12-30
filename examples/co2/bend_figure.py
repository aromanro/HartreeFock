"""Plot project spectra on an absolute absorption scale with the measured samples."""
import numpy as np
from compare import render
from collision_figure import block


def draw(dest):
    observed = np.loadtxt(dest/'comparison.csv', delimiter=',', skiprows=1)
    model = np.loadtxt(dest/'prediction.csv', delimiter=',', skiprows=1)
    labels = {2: '213 K     /     0.1976 atm     /     4.97 m',
              11: '293 K     /     0.010 atm     /     48.74 m',
              7: '293 K     /     1.003 atm     /     48.74 m'}
    for zoom in (True, False):
        name = 'shoulders' if zoom else 'comparison'
        height = 1140 if zoom else 1430
        gp = f"""
set encoding utf8
set term pngcairo size 1620,{height} font 'Segoe UI,17' noenhanced background '#ffffff'
set output '{name}.png'
set multiplot
set key off
set border 1 lc rgb '#acbecd' lw 1.5
set tics scale 0 nomirror textcolor rgb '#41596b' font 'Segoe UI,15'
set grid ytics back lc rgb '#dce5eb'
set lmargin at screen .082
set rmargin at screen .958
set style line 1 lc rgb '#b24a1f' pt 7 ps 1.27 lw 2
set style line 2 lc rgb '#667581' lw 2.7 dt (6,3)
set style line 3 lc rgb '#005e93' lw 4
set label 1 'The CO₂ bend in nitrogen' at screen .046,.952 font 'Segoe UI Semibold,26' tc rgb '#102f45'
set label 2 '1% CO₂     /     99% N₂     /     Light absorbed (% of incident)' at screen .958,.95 right tc rgb '#41596b'
set label 3 '  Measured' at screen .084,.89 point ls 1 tc rgb '#a34019'
set arrow 1 from screen .302,.89 to screen .348,.89 nohead ls 3
set label 4 'J-dependent widths + line mixing' at screen .36,.89 tc rgb '#005e93'
set arrow 2 from screen .693,.89 to screen .739,.89 nohead ls 2
set label 5 'J-dependent widths only' at screen .751,.89 tc rgb '#536370'
set label 6 'Wavenumber (cm⁻¹)' at screen .52,.040 center tc rgb '#41596b'
"""
        if zoom:
            gp += """
set xrange [635:700]
set xtics 635,5,700
set obj 1 rect from 645,graph 0 to 662,graph 1 behind fc rgb '#eaf4f5' fs solid 1.0 noborder
set obj 2 rect from 674,graph 0 to 690,graph 1 behind fc rgb '#eaf4f5' fs solid 1.0 noborder
"""
        else:
            gp += """
set xrange [579:771]
set xtics 580,10,770
"""
        for i, case in enumerate((2,11) if zoom else (2,11,7)):
            meas = observed[observed[:,0]==case]
            x = model[model[:,0]==case]
            top = .785 - (.39 if zoom else .264)*i
            bottom = top - (.287 if zoom else .176)
            gp += block('obs',meas[:,1],100*(1-meas[:,2]))
            gp += block('pred',x[:,1],100*(1-x[:,2]),100*(1-x[:,3]))
            gp += f"""
set tmargin at screen {top}
set bmargin at screen {bottom}
set label 10 '{labels[case]}' at screen .082,{top+.035} font 'Segoe UI Semibold,19' tc rgb '#102f45'
set label 11 'NASA TM-75102    /    Spectrum {case}' at screen .958,{top+.035} right font 'Segoe UI,15' tc rgb '#526776'
set yrange [-1:{63 if case==11 else 104}]
set ytics 0,{10 if case==11 else 20},{60 if case==11 else 100}
"""
            if zoom:
                gp += """
set label 12 'P side' at 653.5,graph .9 center font 'Segoe UI Semibold,16' tc rgb '#2f686e'
set label 13 'R side' at 682,graph .9 center font 'Segoe UI Semibold,16' tc rgb '#2f686e'
"""
            gp += """plot $pred using 1:3 with lines ls 3, '' using 1:2 with lines ls 2, $obs using 1:2 with points ls 1
unset label
unset arrow
"""
        render(dest, gp+'unset multiplot\nunset output\n')
