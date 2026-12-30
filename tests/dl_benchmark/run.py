"""Paired, isolated Release runs. No third-party Python packages required."""
import argparse
import csv
import json
from pathlib import Path
import statistics
import subprocess

ROOT = Path(__file__).resolve().parents[2]
DEFAULT = ROOT / "obj/build-ci/HartreeFock/Release/hartreefock_dl_benchmark.exe"
METHODS = ("geometry", "guess", "uguess", "eom", "triplet", "soc", "tdhf", "utdhf",
           "cis", "ucis", "cisd", "ucisd")
CASES = {
    "electronic": [(method, 1, 5) for method in METHODS],
    "vibrational": [
        *(("vci", q, 10) for q in (7, 10, 13)), ("vci", 13, 40),
        *(("dvr", n, 5) for n in (128, 256, 512, 1024, 2048)), ("dvr", 512, 12),
        ("ir", 256, 5), ("ir", 512, 5),
    ],
    "scale": [("track", 1, 5), ("triplet", 1, 1), ("tdhf", 1, 1),
              ("triplet", 4, 5), ("tdhf", 4, 5), ("utdhf", 2, 5)],
}


def observe(executable, case, algorithm, trial, spherical=False):
    command = [executable, *map(str, case), algorithm]
    if spherical:
        command.append("--spherical")
    p = subprocess.run(command, cwd=ROOT, text=True, capture_output=True, check=False)
    if p.returncode:
        raise RuntimeError(f"{case} {algorithm} failed ({p.returncode}): {p.stderr or p.stdout}")
    return dict(method=case[0], size=case[1], roots=case[2], solver=algorithm,
                trial=trial, **json.loads(p.stdout))


def summarize(samples):
    first = samples[0]
    key = ("method", "size", "roots", "dimension")
    row = {name: first[name] for name in key}
    row["count"] = len(first["energies"])
    row["pairs"] = len(samples) // 2
    for solver in ("dense", "dl"):
        runs = [s for s in samples if s["solver"] == solver]
        assert len(runs) == row["pairs"]
        def middle(field):
            return statistics.median(s[field] for s in runs)
        row[solver+"_ms"] = round(middle("solve_ms"), 5)
        row[solver+"_min_ms"] = round(min(s["solve_ms"] for s in runs), 5)
        row[solver+"_max_ms"] = round(max(s["solve_ms"] for s in runs), 5)
        row[solver+"_total_ms"] = round(statistics.median(
            s["solve_ms"]+s["setup_ms"] for s in runs), 5)
        for field in ("setup_peak_ws", "peak_ws", "peak_commit"):
            row[solver+"_"+field+"_mib"] = round(middle(field)/2**20, 4)
    row["speedup"] = round(row["dense_ms"]/row["dl_ms"], 5)
    row["peak_ws_ratio"] = round(row["dense_peak_ws_mib"]/row["dl_peak_ws_mib"], 5)
    if not all(all(s[name] == row[name] for name in key) and len(s["energies"]) == row["count"]
               for s in samples):
        raise ValueError(f"Inconsistent output dimensions for {row}")
    error = max(abs(a-b) for s in samples for a,b in zip(s["energies"], first["energies"]))
    if error > 1e-8:
        raise ValueError(f"Energy mismatch for {row}, max difference {error} hartree")
    row["max_abs_error_ha"] = f"{error:.6g}"
    return row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe", type=Path, default=DEFAULT)
    parser.add_argument("--repeats", type=int, default=5)
    parser.add_argument("--suite", choices=CASES)
    parser.add_argument("--spherical", action="store_true",
                        help="Use pure spherical shells for the electronic or scale suite.")
    parser.add_argument("--out", type=Path, default=ROOT/"obj/dl_results")
    args = parser.parse_args()
    if args.repeats < 1:
        parser.error("Choose at least one paired trial.")
    if args.spherical and args.suite not in ("electronic", "scale"):
        parser.error("--spherical requires --suite electronic or --suite scale.")
    cases = CASES[args.suite] if args.suite else sum(CASES.values(), [])
    args.out.mkdir(exist_ok=True, parents=True)
    with (args.out/"samples.jsonl").open("w") as raw, (args.out/"comparison.csv").open("w", newline="") as out:
        writer = None
        for case in cases:
            samples = []
            angular = "" if case in CASES["vibrational"] else ("spherical" if args.spherical else "Cartesian")
            for trial in range(1, args.repeats+1):
                for algorithm in (("dense", "dl") if trial%2 else ("dl", "dense")):
                    sample = observe(args.exe.resolve(), case, algorithm, trial, args.spherical)
                    sample["angular_basis"] = angular
                    print(json.dumps(sample, separators=(",",":")), file=raw, flush=True)
                    samples.append(sample)
            row = summarize(samples)
            row["angular_basis"] = angular
            if writer is None:
                writer = csv.DictWriter(out, fieldnames=row)
                writer.writeheader()
            writer.writerow(row)
            out.flush()
            print(*case, row["dimension"], "ms", row["dense_ms"], row["dl_ms"], "peak MiB",
                  row["dense_peak_ws_mib"], row["dl_peak_ws_mib"], "error", row["max_abs_error_ha"],
                  flush=True)


if __name__ == "__main__":
    main()
