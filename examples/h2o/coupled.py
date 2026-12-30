"""Compare the two water optical calculations at fixed collision settings."""
import argparse
import csv
from pathlib import Path

import numpy as np

from compare import HERE, draw, read, score, spectra


def compare(measured, predictions, dest):
    x, ref = spectra(measured, predictions, "bend")
    old = read(predictions / "collisions.csv", "cm_inv,T_capture,T_state,T_mixed")
    new = read(predictions / "coupled-bend.csv", "cm_inv,T_state,T_mixed")
    if any(not np.array_equal(x, grid) for grid in (old[:, 0], new[:, 0])):
        raise ValueError("Inconsistent bend grids")
    widths = np.column_stack((ref[:, 0], 1 - old[:, 2], 1 - new[:, 1]))
    mixed = np.column_stack((ref[:, 0], 1 - old[:, 3], 1 - new[:, 2]))

    nu, ref = spectra(measured, predictions, "stretch")
    stretch = read(predictions / "coupled-stretch.csv", "cm_inv,I_coupled")
    if not np.array_equal(nu, stretch[:, 0]) or stretch[:, 1].max() <= 0:
        raise ValueError("Invalid stretch grid or intensity")
    thin = np.column_stack((ref[:, 0], ref[:, 2], stretch[:, 1] / stretch[:, 1].max()))

    bands = {"bend": (x, widths), "stretch": (nu, thin)}
    models = ("independent", "coupled")
    scores = {band: list(score(band, *pair, models)) for band, pair in bands.items()}
    mixed_scores = list(score("bend", x, mixed, ("independent_mixed", "coupled_mixed")))
    with (predictions / "branches.csv").open(newline="") as fp:
        origin = float(next(csv.DictReader(fp))["origin_cm_inv"])
    # Split the transmitted-light integral at the same calculated
    # origin used for the optical strength audit, interpolating one pixel.
    for data, rows in ((widths, scores["bend"]), (mixed, mixed_scores)):
        for i, row in enumerate(rows, 1):
            for label, y in (("measured", data[:, 0]), ("predicted", data[:, i])):
                full = .5 * np.dot(np.diff(x), y[1:] + y[:-1])
                lo = np.append(y[x < origin], np.interp(origin, x, y))
                below = .5 * np.dot(np.diff(np.append(x[x < origin], origin)), lo[1:] + lo[:-1])
                row[label + "_below_cm_inv"] = round(below, 6)
                row[label + "_above_cm_inv"] = round(full - below, 6)
    dest.mkdir(parents=True, exist_ok=True)
    with (dest / "coupled-scores.csv").open("w", newline="") as fp:
        out = csv.DictWriter(fp, fieldnames=scores["bend"][0], lineterminator="\n")
        out.writeheader()
        out.writerows(scores["bend"])
        out.writerows(mixed_scores)
        out.writerows(scores["stretch"])
    draw(dest, bands, scores, coupled=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("measured", type=Path, help="Output of measurement.py with --nist")
    parser.add_argument("--predictions", type=Path, default=HERE)
    parser.add_argument("--dest", type=Path, default=HERE)
    args = parser.parse_args()
    compare(args.measured, args.predictions, args.dest)
