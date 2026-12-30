"""Rebuild the electronic crossover table using the compiled Automatic policy."""
import argparse
from collections import defaultdict
import csv
import io
import json
import math
from pathlib import Path
from statistics import median
import subprocess


HERE = Path(__file__).resolve().parent
EXE = HERE.parents[1] / "obj/build-ci/HartreeFock/Release/hartreefock_electronic_scale.exe"


def measurements(directory):
    cases = defaultdict(list)
    for name in ("electronic_scale.csv", "eom_scale.csv"):
        with (directory / name).open(newline="", encoding="utf-8-sig") as file:
            for row in csv.DictReader(file):
                if "method" in row:
                    op, fixture = row["method"], row["series"] + "-" + row["units"]
                else:
                    op, fixture = row["reference"], row["system"]
                key = op, int(row["dimension"]), int(row["roots"]), fixture
                dense, dl, error = (float(row[k]) for k in ("dense_ms", "dl_ms", "max_error_ha"))
                if not (0 < dense < math.inf and 0 < dl < math.inf and 0 <= error <= 1e-8):
                    raise ValueError(f"Bad timing or energy comparison in {name} for {key}")
                cases[key].append((dense, dl, error))
    return cases


def policy(keys, exe):
    requests = "".join(f"{op} {n} {k}\n" for op, n, k, _ in keys)
    result = subprocess.run([exe, "--policy"], text=True, input=requests, stdout=subprocess.PIPE, check=True)
    choices = [line.split() for line in result.stdout.splitlines()]
    if not keys or len(keys) != len(choices):
        raise ValueError("Missing or invalid Automatic choices")
    return choices


def verify_solves(directory, exe, cpu):
    """Replay the recorded Automatic checks, including successful dense retries."""
    with (directory / "auto_check.csv").open(newline="", encoding="utf-8-sig") as file:
        rows = list(csv.DictReader(file))
    cases = [(r["method"], int(r["dimension"]), int(r["roots"]), r["series"]) for r in rows]
    groups = defaultdict(list)
    for r, (start, _) in zip(rows, policy(cases, exe)):
        if r["actual"] not in (start, "Dense"):
            raise ValueError(f"Unexpected recorded solver for {r}")
        groups[r["series"], r["units"], r["method"]].append(r)
    worst = 0.
    for (series, units, method), group in groups.items():
        group.sort(key=lambda r: int(r["roots"]))
        cmd = [exe.resolve(), series, units, str(cpu), "1", method, *(r["roots"] for r in group), "--auto"]
        result = subprocess.run(cmd, check=True, text=True, stdout=subprocess.PIPE, cwd=HERE.parents[1])
        actual = list(csv.DictReader(io.StringIO(result.stdout), fieldnames=rows[0].keys()))
        if len(actual) != len(group):
            raise ValueError(f"Missing Automatic results for {series} {units} {method}")
        for expected, run in zip(group, actual):
            error = float(run["max_error_ha"])
            if not 0 <= error <= 1e-8 or any(run[key] != expected[key] for key in
                    ("series", "units", "method", "dimension", "roots", "actual")):
                raise ValueError(f"Expected {expected}, got {run}")
            worst = max(worst, error)
        print(series, units, method, [r["actual"] for r in actual], flush=True)
    print(f"Verified the solver and energies in {len(rows)} Automatic runs. Max error {worst:.3g} Ha")


def summarize(cases, exe):
    keys = sorted(cases)
    choices = policy(keys, exe)
    thresholds = defaultdict(dict)
    table = io.StringIO()
    writer = csv.writer(table, lineterminator="\n")
    writer.writerow(("operator", "fixture", "dimension", "roots", "repeats", "dense_ms",
                     "dl_ms", "dense_over_dl", "automatic_start", "max_error_ha"))
    old = current = close = 0
    worst = 0.
    for key, (choice, threshold) in zip(keys, choices):
        op, n, k, fixture = key
        threshold = int(threshold)
        if choice != ("Davidson" if 0 < threshold <= n else "Dense"):
            raise ValueError(f"Incorrect preview for {key}")
        thresholds[op][k] = threshold
        rows = cases[key]
        dense_times, dl_times, errors = zip(*rows)
        dense, dl = median(dense_times), median(dl_times)
        worst = max(worst, max(errors))
        writer.writerow((op, fixture, n, k, len(rows), round(dense, 5), round(dl, 5),
                         round(dense/dl, 4), choice, max(errors)))
        fastest = min(dense, dl)
        selected = dl if choice == "Davidson" else dense
        old += (dl if n >= 128 and k <= n//8 else dense) == fastest
        current += selected == fastest
        close += selected <= 1.10*fastest
    print(f"{sum(map(len, cases.values()))} comparisons, {len(keys)} cases, max error {worst:.3g} Ha")
    print(f"Faster median chosen in {old} cases by the old rule and {current} by Automatic."
          f" Automatic was within 10% in {close} cases.")
    text = table.getvalue()
    data = {"thresholds": thresholds, "rows": list(csv.DictReader(io.StringIO(text)))}
    template = (HERE / "scale_template.html").read_text(encoding="utf-8")
    page = template.replace("/*DATA*/", json.dumps(data, separators=(",", ":")).replace("<", r"\u003c"))
    return {"crossover.csv": text, "crossover.html": page}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe", type=Path, default=EXE)
    parser.add_argument("--results", type=Path, default=HERE / "results")
    parser.add_argument("--check", action="store_true", help="compare with the saved table without writing")
    parser.add_argument("--verify-solves", action="store_true", help="rerun auto_check.csv cases against dense")
    parser.add_argument("--cpu", type=int, default=0, help="logical processor for --verify-solves")
    args = parser.parse_args()
    for name, text in summarize(measurements(args.results), args.exe).items():
        output = args.results / name
        if args.check:
            if output.suffix == ".html" and not output.exists():
                continue  # Only the calibration table is versioned.
            if text != output.read_text(encoding="utf-8"):
                raise SystemExit(f"Measured data or Automatic policy differs from {output}")
        else:
            with output.open("w", newline="", encoding="utf-8") as file:
                file.write(text)
    if args.verify_solves:
        verify_solves(args.results, args.exe, args.cpu)
