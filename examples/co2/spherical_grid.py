"""Run independent project CCSD(T)−MP2 jobs, then assemble and verify the grid.

Use a separate output directory per model. The program validates the coordinates
and electric fields of the 59 archived energies before taking derivatives.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess
import time

BASIS = Path(__file__).resolve().parents[2] / "HartreeFock" / "aug-cc-pvdz.1.nw"
FLAGS = ["--spherical", "--probe-step", "3"]
HEADER = "r_bohr,bend,sym,asym,field_x,field_z,spherical_delta_hartree"


def main(exe, minimum, dest, jobs, resume):
    dest.mkdir(parents=True, exist_ok=True)
    prefix = dest / "delta"
    directory = dest / "probes"
    directory.mkdir(exist_ok=True)
    run = minimum.read_bytes() + BASIS.read_bytes() + " ".join(FLAGS).encode()
    stamp = directory / "inputs"
    if resume and (not stamp.exists() or stamp.read_bytes() != run):
        raise ValueError("The saved probes have different inputs")
    if not resume and any(directory.iterdir()):
        raise FileExistsError("Use an empty output folder or --resume with the same build and inputs")
    stamp.write_bytes(run)

    def evaluate(i):
        start = time.monotonic()
        target = directory / f"{i:02}.csv"
        if not (resume and target.is_file()):
            temp = target.with_suffix(".tmp")
            with target.with_suffix(".log").open("w") as log:
                subprocess.run([exe, "probe", BASIS, minimum, temp, str(i), *FLAGS],
                               check=True, stderr=log)
            temp.replace(target)
        header, data = target.read_text().splitlines()
        if header != HEADER or len(data.split(",")) != 7:
            raise ValueError(f"Incorrect probe {i}")
        print(f"Probe {i:02} complete in {time.monotonic()-start:.1f} s", flush=True)
        return data

    with ThreadPoolExecutor(max_workers=jobs) as pool:
        rows = list(pool.map(evaluate, range(59)))
    (dest / "delta-probes.csv").write_text("\n".join([HEADER, *rows, ""]))
    subprocess.run([exe, "assemble", BASIS, minimum, prefix, *FLAGS], check=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("exe", type=Path)
    parser.add_argument("minimum", type=Path)
    parser.add_argument("dest", type=Path)
    parser.add_argument("--jobs", type=int, default=1, help="Allow up to 6 GiB per worker")
    parser.add_argument("--resume", action="store_true")
    main(**vars(parser.parse_args()))
