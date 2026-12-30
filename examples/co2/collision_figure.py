"""Static views of the completed predictions. The two references enter only here."""
import io
import numpy as np
from compare import render, reference
import cell


def block(name, *columns):
    buf = io.StringIO()
    np.savetxt(buf, np.column_stack(columns), fmt='%.10g')
    return '$'+name+' << EOD\n'+buf.getvalue()+'EOD\n'


def draw(dest, archive, jcamp):
    x, observed = cell.measured(archive)
    m = (x >= 1900) & (x <= 6600)
    x, observed = x[m], observed[m]
    spec = np.loadtxt(dest/'transmission.csv', delimiter=',', skiprows=1)
    np.testing.assert_allclose(x, spec[:,0], atol=1e-5, rtol=0.)
    bend = np.genfromtxt(dest/'bend-components.csv', delimiter=',', names=True)
    ref = reference(jcamp)
    bx = bend['cm_inv']
    by = np.array([ref[q] for q in bx])
    by /= by.max()
    np.testing.assert_allclose(bend['P']+bend['Q']+bend['R'], bend['total'],atol=1.e-10)
    bc = np.loadtxt(dest/'bend-cell.csv', delimiter=',', skiprows=1)
    widths = np.genfromtxt(dest/'widths.csv', names=True, delimiter=',')
    j = (widths['J'] % 2 == 0) & (widths['J'] <= 80)
    gp = """
set encoding utf8
set term pngcairo size 1700,1480 font 'Segoe UI,17' noenhanced background '#ffffff'
set output 'comparison.png'
set multiplot
set key off
set border 1 lc rgb '#acbecd' lw 1.5
set tics scale 0 nomirror textcolor rgb '#41596b' font 'Segoe UI,15'
set grid ytics back lc rgb '#dce5eb'
set ytics ('0' 0, '25' .25, '50' .5, '75' .75, '100%%' 1)
set yrange [-.01:1.04]
set lmargin at screen .082
set rmargin at screen .957
set label 1 'CO₂ absorption in a 30.28 mm cell' at screen .046,.959 font 'Segoe UI Semibold,26' tc rgb '#102f45'
set label 2 'Pure gas    /    296.75 K    /    1.02 bar    /    1 cm⁻¹ sinc²' at screen .957,.957 right tc rgb '#41596b'
set style line 1 lc rgb '#007a76' lw 3
set style line 2 lc rgb '#966043' lw 2.8 dt (6,3)
set style line 3 lc rgb '#af4081' lw 2.6 dt (2,3)
set style line 4 lc rgb '#2d4d93' lw 3
set arrow 1 from screen .083,.913 to screen .118,.913 nohead ls 1
set label 3 'Measured' at screen .128,.913 tc rgb '#006f6c'
set arrow 2 from screen .283,.913 to screen .318,.913 nohead ls 2
set label 4 'Uniform width' at screen .328,.913 tc rgb '#894329'
set arrow 3 from screen .516,.913 to screen .551,.913 nohead ls 3
set label 5 'J-dependent widths' at screen .561,.913 tc rgb '#93366f'
set arrow 4 from screen .775,.913 to screen .810,.913 nohead ls 4
set label 6 'With line mixing' at screen .820,.913 tc rgb '#23478d'
set label 7 'Fraction of incident light absorbed    /    Dammann et al. (2024), condition 1    /    MP2/aug-cc-pVTZ + ΔCCSD(T)/aug-cc-pVDZ' at screen .045,.028 tc rgb '#41596b' font 'Segoe UI,15'
"""
    for i,(lo,hi,step,title) in enumerate([(3500,3850,25,'Combination bands'),(2240,2480,20,'Asymmetric stretch')]):
        use = (x>=lo)&(x<=hi)
        yy = 1 - np.column_stack([observed, spec[:,1:]])[use]
        area = np.sum((yy[1:]+yy[:-1])*.5*np.diff(x[use])[:,None],axis=0)
        top = .825 - .272*i
        gp += block('band', x[use], *yy.T)
        gp += f"""
set label 8 '{title}' at screen .082,{top+.032} font 'Segoe UI Semibold,20' tc rgb '#102f45'
set label 9 'Absorbed area (cm⁻¹)     Measured  {area[0]:.2f}      With line mixing  {area[3]:.2f}' at screen .957,{top+.032} right font 'Segoe UI,15' tc rgb '#41596b'
set tmargin at screen {top}
set bmargin at screen {top-.185}
set xrange [{lo}:{hi}]
set xtics {lo},{step},{hi}
plot $band using 1:2 with filledcurves y1=0 fc rgb '#d5efeb' fs solid 1 noborder, '' using 1:2 with lines ls 1, '' using 1:3 with lines ls 2, '' using 1:5 with lines ls 4, '' using 1:4 with lines ls 3
unset label
unset arrow
"""
    gp += block('widths', widths['J'][j], widths['capture'][j], widths['R_width'][j])
    gp += block('cell', *bc.T)
    gp += """
set label 8 'Bend    /    prediction only' at screen .082,.310 font 'Segoe UI Semibold,19' tc rgb '#102f45'
set label 9 'Wavenumber (cm⁻¹)' at screen .34,.067 center font 'Segoe UI,15' tc rgb '#41596b'
set tmargin at screen .279
set bmargin at screen .112
set rmargin at screen .593
set xrange [560:740]
set xtics 560,20,740
plot $cell using 1:2 with lines ls 2, '' using 1:4 with lines ls 4, '' using 1:3 with lines ls 3
unset label
set label 8 'R-branch HWHM (cm⁻¹/atm)' at screen .681,.310 font 'Segoe UI Semibold,18' tc rgb '#102f45'
set label 9 'Lower rotational quantum number J' at screen .820,.067 center font 'Segoe UI,15' tc rgb '#41596b'
set lmargin at screen .680
set rmargin at screen .957
set xrange [0:80]
set xtics 0,20,80
set yrange [.045:.13]
set ytics ('0.05' .05, '0.07' .07, '0.09' .09, '0.11' .11, '0.13' .13)
plot $widths using 1:2 with lines ls 2, '' using 1:3 with linespoints ls 3 dt 1 pt 7 ps .45
unset multiplot
unset output
"""
    gp += block('branches', bx, by, bend['total'], bend['P'], bend['Q'], bend['R'],
                bend['dyad_lower']+bend['dyad_upper'])
    gp += """
reset
set encoding utf8
set term pngcairo size 1580,910 font 'Segoe UI,17' noenhanced background '#ffffff'
set output 'branches.png'
set multiplot
set key off
set border 1 lc rgb '#acbecd' lw 1.5
set tics scale 0 nomirror textcolor rgb '#41596b' font 'Segoe UI,15'
set grid ytics back lc rgb '#dce5eb'
set lmargin at screen .085
set rmargin at screen .965
set xrange [560:740]
set xtics 560,20,740
set label 1 'The CO₂ bend' at screen .046,.947 font 'Segoe UI Semibold,26' tc rgb '#102f45'
set label 2 'Relative absorbance   /   296 K calculation   /   8 cm⁻¹ Gaussian' at screen .965,.944 right tc rgb '#41596b'
set label 3 'NIST/EPA' at screen .085,.866 tc rgb '#007a76'
set label 4 'Calculated sum' at screen .241,.866 tc rgb '#2d4d93'
set label 5 'Peak normalized separately for each spectrum' at screen .965,.866 right font 'Segoe UI,15' tc rgb '#41596b'
set tmargin at screen .818
set bmargin at screen .545
set yrange [0:1.04]
set ytics ('0' 0, '25' .25, '50' .5, '75' .75, '100%%' 1)
plot $branches using 1:2 with filledcurves y1=0 fc rgb '#d5efeb' fs solid 1 noborder, '' using 1:2 with linespoints lw 3 pt 7 ps .7 lc rgb '#007a76', '' using 1:3 with lines lw 4 lc rgb '#2d4d93'
unset label
set label 1 'P   21.6%' at screen .085,.422 tc rgb '#a74c12'
set label 2 'Q   49.8%' at screen .230,.422 tc rgb '#2d4d93'
set label 3 'R   28.7%' at screen .374,.422 tc rgb '#237664'
set label 4 'Fermi hot bands   3.2%   /   included in P, Q and R' at screen .965,.422 right tc rgb '#953d73'
set label 5 'Central Q peak extends to 93%' at graph .045,.83 tc rgb '#2d4d93' font 'Segoe UI,15'
set label 6 'Wavenumber (cm⁻¹)' at screen .525,.043 center font 'Segoe UI,16' tc rgb '#41596b'
set tmargin at screen .370
set bmargin at screen .122
set yrange [0:.21]
set ytics ('0' 0, '5' .05, '10' .10, '15' .15, '20%%' .20)
plot $branches using 1:4 with lines lw 4 lc rgb '#bc5814', '' using 1:5 with lines lw 4 lc rgb '#2d4d93', '' using 1:6 with lines lw 4 lc rgb '#237664', '' using 1:7 with lines lw 3 dt (6,3) lc rgb '#a93e7f'
unset multiplot
unset output
"""
    render(dest, gp)
