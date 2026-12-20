"""Check the simulated Kerr observations. Use --help to select a calculation."""
from __future__ import annotations

import argparse
import ast
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parent


def verify_files():
    """Compare each source table and executable with its checked-in digest."""
    names = set()
    for row in (ROOT / "SHA256SUMS.txt").read_text(encoding="ascii").splitlines():
        digest, name = row.split("  ", 1)
        path = ROOT / name
        if name in names or not path.resolve().is_relative_to(ROOT) or not path.is_file():
            raise ValueError(f"Missing or invalid input {name}")
        with path.open("rb") as stream:
            if hashlib.file_digest(stream, "sha256").hexdigest() != digest:
                raise ValueError(f"Digest mismatch for {name}")
        if path.suffix == ".py":
            ast.parse(path.read_text(encoding="utf-8"), filename=name)
        names.add(name)
    print(f"Input integrity verified for {len(names)} files", flush=True)


def run(rel, *args, capture=False):
    """Isolate the readers so that similarly named modules cannot shadow each other."""
    src = ROOT / rel
    env = {**os.environ, "PYTHONUTF8": "1", "PYTHONDONTWRITEBYTECODE": "1"}
    for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
                "NUMBA_NUM_THREADS", "BLIS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
        env[key] = "1"
    print("\n", rel, *args, flush=True)
    result = subprocess.run(
        [sys.executable, "-B", "-u", str(src), *args],
        cwd=src.parent,
        env=env,
        check=True,
        stdout=subprocess.PIPE if capture else None,
        encoding="utf8",
    )
    if capture:
        return json.loads(result.stdout)


def close_to(data, reference, key="table"):
    if isinstance(reference, dict):
        assert set(data) == set(reference), key
        for k, v in reference.items():
            close_to(data[k], v, key + "/" + k)
    elif isinstance(reference, list):
        assert len(data) == len(reference), key
        for k, (v, r) in enumerate(zip(data, reference)):
            close_to(v, r, key + "/" + str(k))
    elif isinstance(reference, (float, int)) and not isinstance(reference, bool):
        assert math.isclose(data, reference, abs_tol=3e-9, rel_tol=3e-8), key
    else:
        assert data == reference, key


def bbo(full):
    run("bbo/verify.py", *(["--full"] if full else []))
    equal = run("bbo/equal_power.py", capture=True)
    for grid, record in equal.items():
        q = record["positive"]
        print(f"{grid}  full eleven-line SNR {q['matched_snr']:.5f}  "
              f"all rows {q['n_wide']} / {q['n_high']}  "
              f"wide-band lower {q['wide']['success']:.6f}  "
              f"raised-cut upper {q['high']['with_budget']:.3f}")
    matched = run("bbo/matched.py", capture=True)
    for row in matched:
        print(f"{row['job']}  thresholded SNR {row['common_snr']:.5f}  "
              f"Kerr lower bound {row['success_noisy']:.6f}  "
              f"raised-cut upper bound {row['p_upper_unit']:.3f}")
    for stem in ("selected_lines", "all_lines"):
        name = "bbo/windows/" + stem
        rows = run(name + ".py", capture=True)
        close_to(rows, json.loads((ROOT / (name + ".json")).read_text(encoding="utf8")))
        for grid in ("reference", "dense"):
            if stem == "selected_lines":
                z = rows[grid + "_selected"]
                print(f"{grid}  selected  {z['n']} rows  retained power {z['share']:.8f}  "
                      f"upper with physical errors only {z['upper_no_extra_rescaled']:.6f}  "
                      f"overlap at unit budget {z['overlap']}")
            else:
                for z in rows[grid]:
                    print(f"{grid}  {z['cut']:.2f} Hz  {z['cells']} rows  "
                          f"retained power {z['share']:.8f}  "
                          f"unit budget upper at 0.95 gain {z['rounded_minimum_gain']['b1']:.6f}")
    if full:
        run("bbo/compare_readouts.py")
        run("bbo/diagnostics/orbit_fit/verify.py")
        run("bbo/diagnostics/displaced_orbits/verify.py")


def four_year(full):
    for path in ("short_return/check.py", "response/check.py", "comparison/check.py",
                 "cross_grid/cross_filters.py", "coherence/early_only.py",
                 "late_windows/check.py", "phase_labels/risk.py"):
        run("four_year/" + path)
    if full:
        for path in ("short_return/compare.py", "short_return/readout.py",
                     "response/cover.py", "response/orbit.py", "response/direct.py",
                     "response/witness.py", "response/smooth.py",
                     "phase_labels/mass_check.py"):
            run("four_year/" + path)
        run("four_year/cross_grid/verify_sources.py", "../response")
        for grid in ("reference", "dense"):
            run("four_year/coherence/replay.py", "../response", grid)
        run("four_year/short_return/replay.py", "--full")
        run("four_year/response/scores.py", "--full")
        run("four_year/phase_labels/local_check.py", "--full")


def controls():
    run("controls/single_frequency/check.py")
    run("controls/circular_torque/check.py")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--part", choices=("bbo", "four-year", "controls", "figure", "all"),
                        default="all", help="choose a set of numerical checks")
    parser.add_argument("--full", action="store_true",
                        help="also rebuild fitted, injected, and cellwise results")
    parser.add_argument("--hash-only", action="store_true", help="only check the file manifest")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Leave Python assertions enabled.")
    start = time.perf_counter()
    verify_files()
    if args.hash_only:
        return
    if args.part in ("bbo", "all"):
        bbo(args.full)
    if args.part in ("four-year", "all"):
        four_year(args.full)
    if args.part in ("controls", "all"):
        controls()
    if args.part == "figure":
        run("bbo/compare_readouts.py")
    verify_files()
    print(f"\nPASS  {args.part} checks finished in {time.perf_counter()-start:.1f} s")


if __name__ == "__main__":
    main()
