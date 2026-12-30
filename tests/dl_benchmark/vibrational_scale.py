"""Reproduce the vibrational measurements and check the compiled solver policy."""
import argparse
import csv
import math
from pathlib import Path
import subprocess

from run import DEFAULT, observe, summarize


TABLE = Path(__file__).parent / "results/vibrational_scale.csv"


def repeat(exe, row):
    case = row["method"], int(row["size"]), int(row["roots"])
    samples = []
    for pair in range(1, int(row["pairs"]) + 1):
        for solver in (("dense", "dl") if pair % 2 else ("dl", "dense")):
            samples.append(observe(exe, case, solver, pair))
    result = summarize(samples)
    if result["dimension"] != int(row["dimension"]) or result["count"] != int(row["count"]):
        raise ValueError(f"Changed output dimensions for {case}")
    return result


def annotate(rows, exe, check):
    requests = "".join(f"{r['method']} {r['dimension']} {r['roots']}\n" for r in rows)
    result = subprocess.run([exe, "--vibrational-policy"], input=requests, text=True,
                            check=True, stdout=subprocess.PIPE)
    choices = result.stdout.splitlines()
    if not rows or len(choices) != len(rows):
        raise ValueError("Missing compiled solver choices")
    for r, value in zip(rows, choices):
        n, k = int(r["dimension"]), int(r["roots"])
        if not (int(r["pairs"]) > 0 and 0 <= float(r["max_abs_error_ha"]) <= 1e-8 and
                all(0 < float(r[key]) < math.inf for key in
                    ("dense_ms", "dl_ms", "dense_peak_ws_mib", "dl_peak_ws_mib"))):
            raise ValueError(f"Invalid measurements for {r['method']} {n} {k}")
        solver, threshold = value.split()
        if solver != ("Davidson" if 0 < int(threshold) <= n else "Dense"):
            raise ValueError(f"Preview disagrees with dispatcher for {r['method']} {n} {k}")
        candidates = min(k+2, n) if r["method"] == "ir" else k
        old = "Davidson" if n >= 128 and candidates <= n//8 else "Dense"
        policy = dict(automatic_start=solver, threshold=threshold, old_start=old)
        if check and any(r[key] != val for key, val in policy.items()):
            raise ValueError(f"Stale policy for {r['method']} {n} {k}")
        r.update(policy)


def score(label, rows):
    old = current = close = 0
    for r in rows:
        times = {"Dense": float(r["dense_ms"]), "Davidson": float(r["dl_ms"])}
        best = min(times.values())
        old += times[r["old_start"]] == best
        current += times[r["automatic_start"]] == best
        close += times[r["automatic_start"]] <= 1.10*best
    print(label, len(rows), sum(int(r["pairs"]) for r in rows), old, current, close,
          max(float(r["max_abs_error_ha"]) for r in rows))


def verify_solves(exe, rows):
    worst = 0.
    for r in rows:
        case = r["method"], int(r["size"]), int(r["roots"])
        dense = observe(exe, case, "dense", 1)
        auto = observe(exe, case, "auto", 1)
        if auto["actual"] != r["automatic_start"] or any(
                s["dimension"] != int(r["dimension"]) or len(s["energies"]) != int(r["count"])
                for s in (dense, auto)):
            raise ValueError(f"Unexpected fallback or output dimensions for {case}")
        error = max(abs(a-b) for a, b in zip(dense["energies"], auto["energies"]))
        if not error <= 1e-8:
            raise ValueError(f"Automatic and dense differ for {case} by {error} Ha")
        worst = max(worst, error)
    print(f"Verified the solver and energies in {len(rows)} Automatic runs. Max error {worst:.3g} Ha")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe", type=Path, default=DEFAULT)
    parser.add_argument("--table", type=Path, default=TABLE)
    parser.add_argument("--verify-solves", action="store_true", help="compare every Automatic solve with dense")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--rerun", type=Path, metavar="DIR", help="repeat every pair in a new results directory")
    mode.add_argument("--check", action="store_true", help="check the saved choices without writing")
    args = parser.parse_args()
    with args.table.open(newline="", encoding="utf-8-sig") as file:
        rows = list(csv.DictReader(file))
    exe = args.exe.resolve()
    output = args.table
    if args.rerun:
        output = args.rerun / TABLE.name
        if output.resolve() == args.table.resolve():
            parser.error("Use a separate directory to retain the original timings")
        args.rerun.mkdir(parents=True, exist_ok=True)
        rows = [repeat(exe, row) for row in rows]
    annotate(rows, exe, args.check)
    if not args.check:
        with output.open("w", newline="", encoding="utf-8") as file:
            writer = csv.DictWriter(file, fieldnames=rows[0], lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
    print("method cases pairs old_fastest new_fastest within_10% max_error_Ha")
    for method in dict.fromkeys(r["method"] for r in rows):
        score(method, [r for r in rows if r["method"] == method])
    score("all", rows)
    if args.verify_solves:
        verify_solves(exe, rows)


if __name__ == "__main__":
    main()
