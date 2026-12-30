"""Summarize the band assignments from a single CO2 baseline calculation."""
import csv
import sys
from pathlib import Path


def summarize(table):
    solvers = list(dict.fromkeys(r['solver'] for r in table))
    if solvers != ['harmonic', 'VPT2', 'VCI6', 'VCI7', 'VCI8']:
        raise ValueError('Missing or incomplete CO2 calculation')
    for method in solvers:
        rows = [r for r in table if r['solver'] == method]
        def wn(r):
            return float(r['cm_inv'])
        def area(r):
            return float(r['km_mol'])
        def pair(r):
            return [wn(r), area(r)]
        # Project onto the two-dimensional bending subspace. This avoids
        # depending on the ordering of two degenerate eigenvectors.
        bending = [r for r in rows if float(r['bend_weight']) > .5]
        stretch, = [r for r in rows if float(r['asym_weight']) > .5]
        if len(bending) != 2 or abs(wn(bending[0])-wn(bending[1])) >= .1:
            raise ValueError('Expected two degenerate bends')
        total = sum(map(area, bending))
        bend_pos = sum(area(r)*wn(r) for r in bending)/total
        # Both mixed states may have the same largest component. Select
        # bright members of the pair together, then order by energy.
        combination = sorted((r for r in rows if r['quanta'] in ('0011','2001','0201')
                              and area(r) > .05), key=wn)
        dyad = [r for r in rows if float(r['sym_weight']) > .02]
        if any(area(r) > 1.e-6 for r in dyad):
            raise ValueError('Unexpected IR intensity in the symmetric stretch dyad')
        partners = sorted(map(wn, dyad))
        bands = [bend_pos,total,*pair(stretch)]
        bands += [x for r in combination for x in pair(r)] if len(combination)==2 else [None]*4
        bands += partners if len(partners)==2 else [None]*2
        yield [method]+bands


if __name__ == '__main__':
    basis, filename = sys.argv[1:]
    with Path(filename).open(newline="", encoding="utf-8-sig") as source:
        rows = list(csv.DictReader(source))
    (method, angular, distance), = {(r["electronic"], r["angular_basis"], r["r_A"]) for r in rows}
    grids = list(dict.fromkeys(r["grid"] for r in rows))
    if grids not in (["half", "extrapolated"], ["Cartesian"]):
        raise ValueError("Incomplete CO2 displacement grid")
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["electronic", "basis", "angular_basis", "r_A", "grid", "solver", "bend_cm",
                     "bend_km_mol", "asym_cm", "asym_km_mol", "low_cm", "low_km_mol", "high_cm",
                     "high_km_mol", "dyad1_cm", "dyad2_cm"])
    for step in grids:
        for row in summarize([r for r in rows if r["grid"] == step]):
            writer.writerow([method, basis, angular, distance, step, row[0]] +
                            ["" if x is None else f"{x:.7f}" for x in row[1:]])
