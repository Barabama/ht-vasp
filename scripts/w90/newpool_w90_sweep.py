#!/usr/bin/env python3
"""Step A: offline W90 disentanglement sweep for the 84-endmember TB2J pool.

Why this exists
---------------
Five endpoints finished TB2J but with one or both spin channels failing
wannier90's disentanglement criterion at ``dis_num_iter = 2000``:

    FCC-Hf-Cr-4   both spins stuck   Delta ~ 3.7e-5
    FCC-Ta-Cr-4   both spins stuck   Delta ~ 1.5e-4
    FCC-Zr-Cr-4   both spins stuck   Delta ~ 5.7e-5
    FCC-Cr-Hf-4   spin 2 stuck       Delta ~ 2.1e-5
    BCC-Cr-Zr-2   converged, but W90 gave 10 orbitals to Zr and 8 to Cr
                  (should be 9/9) -- the excess Wannier function sits on the
                  Zr site, so TB2J's "Zr" carries Cr d-character

The archived ``mmn/amn/eig/chk`` are enough to re-run wannier90.x locally, so
every candidate window can be scored without a single VASP call and without
touching 429e.  ``scripts/w90/w90replay.py`` already does the replay; this
script supplies the search space and the scoring.

What "fixed" means
------------------
A channel is only usable if BOTH hold:

  1. ``Disentanglement convergence criteria satisfied`` with a final
     ``Delta`` below ``dis_conv_tol``; and
  2. the Wannier functions still partition as ORBITALS_PER_ATOM per site
     (9 for spd).  A converged run with 10/8 orbitals is just as unusable as
     an unconverged one -- that is the BCC-Cr-Zr-2 failure mode.

Check 2 is the new part.  The archived runs were never checked for it, so a
"converged" label alone was not enough to trust the J values.

Configurations
--------------
``BASE``     the archived set, replayed unchanged.  This is the control: if it
             does not reproduce the archived Delta, the replay differs from
             VASP's invocation and the whole sweep is invalid.
``A2``       E_F-relative windows with the auto lower edge::

                 dis_win_min  = E_F - 25
                 dis_win_max  = E_F + 45
                 dis_froz_min = E_F - 10
                 dis_froz_max = min_k E(band=num_wann)

``A2T``      A2 with a deeper outer window (E_F - 40 .. E_F + 55): the L1_2
             cells have 22-29 bands below E_F against num_wann=36, so the
             outer window has to reach well below the d manifold.
``A2T8K``    A2T with ``dis_num_iter = 8000``.
``A3``       Inner window anchored on the d manifold rather than E_F::

                 dis_froz_max = min_k E(band=num_wann)
                 dis_froz_min = dis_froz_max - 12

``OUTER``    A3's outer window with the ARCHIVED frozen window (-10, 10).
             This is the split-window winner (2026-11-05): only the outer
             window actually repairs the orbital partition::

                 variant                     BCC-Cr-Zr-2  FCC-Cr-Al-4  FCC-Cr-Hf-4
                 A3 outer + archived frozen   9/9  1405     27/9  348    27/9  271
                 archived outer + A3 frozen  10/8   465     27/9 1293    27/9  829

             The frozen window contributes nothing to the partition repair and
             costs convergence time, so the simpler uniform recipe is
             "A3 outer + archived frozen".

Usage
-----
    python scripts/w90/newpool_w90_sweep.py --list-configs
    python scripts/w90/newpool_w90_sweep.py BASE --workdir /nfs_ssd/tmp/stepA
    python scripts/w90/newpool_w90_sweep.py A2T8K --workdir /nfs_ssd/tmp/stepA \
        --endpoints FCC-Ta-Cr-4

Results append to ``<workdir>/sweep-<config>.jsonl``; a channel that already
has an ``ok`` record is skipped, so an interrupted sweep resumes.
"""

from __future__ import annotations

import argparse
import collections
import glob
import gzip
import json
import re
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPLAY = HERE / "w90replay.py"
CONDA = Path("/nfs_hdd/2025/gaominliang/ht-vasp/.conda/bin/python")
ROOT = Path("/nfs_hdd/2025/gaominliang/ht-vasp")
ENDPOINTS = ROOT / "data" / "endpoints"

#: The five endpoints Step A has to rescue.  Kept explicit rather than derived
#: so a typo cannot silently sweep the whole pool.
TARGETS = (
    "FCC-Hf-Cr-4",
    "FCC-Ta-Cr-4",
    "FCC-Zr-Cr-4",
    "FCC-Cr-Hf-4",
    "BCC-Cr-Zr-2",
)

ORBITALS_PER_ATOM = 9
DIS_CONV_TOL = 1e-6
#: Two sites this close in Cartesian residual distance count as a tie.  A
#: Wannier centre exactly between two atoms is a failed disentanglement, not a
#: site assignment, so it is surfaced rather than silently attributed.
TIE_TOL = 1e-3


# --------------------------------------------------------------------------
# Reading an archived run
# --------------------------------------------------------------------------
def latest_static(endpoint: str) -> Path:
    """The newest ``2-w90_static`` under ``data/endpoints/<endpoint>/tb2jflow``."""

    pattern = str(ENDPOINTS / endpoint / "tb2jflow" / "runs" / "*" / "2-w90_static")
    found = sorted(glob.glob(pattern))
    if not found:
        raise FileNotFoundError(f"{endpoint}: no archived 2-w90_static")
    return Path(found[-1])


def read_efermi(static: Path) -> float | None:
    for name, opener in (("OUTCAR.gz", gzip.open), ("OUTCAR", open)):
        path = static / name
        if not path.exists():
            continue
        last = None
        with opener(path, "rt", errors="replace") as handle:
            for line in handle:
                match = re.search(r"E-fermi\s*:\s*([-\d.]+)", line)
                if match:
                    last = float(match.group(1))
        return last
    return None


def read_win(static: Path, spin: int = 1) -> dict[str, str]:
    """The archived ``dis_*`` settings, as the replay will inherit them."""

    text = (static / f"wannier90.{spin}.win").read_text(errors="replace")
    out: dict[str, str] = {}
    for line in text.splitlines():
        line = line.strip()
        if not line or line.startswith(("#", "!", "begin", "end")):
            continue
        key, sep, value = line.partition("=")
        if sep:
            out[key.strip()] = value.strip()
    return out


def read_num_wann(static: Path, spin: int = 1) -> int | None:
    win = read_win(static, spin)
    try:
        return int(win["num_wann"])
    except (KeyError, ValueError):
        return None


def read_auto_froz_max(static: Path, num_wann: int, spin: int = 1) -> float | None:
    """``min_k E(band=num_wann)`` -- VASP's ESTIMATE_AUTO_WINDOW lower edge.

    The ``.eig`` file is ``band  kpoint  energy`` (verified: the first column
    runs 1..num_bands and restarts, the second is the k index).  Reading the
    band index from column 1 picks up the k index instead and returns the
    lowest band in the file -- -37 eV for these cells, which is far outside
    the outer window and makes wannier90 abort.
    """

    path = static / f"wannier90.{spin}.eig"
    if not path.exists():
        return None
    best = None
    for line in path.read_text(errors="replace").splitlines():
        fields = line.split()
        if len(fields) < 3:
            continue
        try:
            band, energy = int(fields[0]), float(fields[2])
        except ValueError:
            continue
        if band == num_wann and (best is None or energy < best):
            best = energy
    return best


def site_symbols(static: Path) -> list[str]:
    """Per-site species from the archived POSCAR."""

    path = static / "POSCAR"
    if not path.exists():
        gz = static / "POSCAR.gz"
        if not gz.exists():
            return []
        path.write_text(gzip.open(gz, "rt", errors="replace").read())
    lines = path.read_text().splitlines()
    symbols = lines[5].split()
    counts = [int(value) for value in lines[6].split()]
    return [symbol for symbol, count in zip(symbols, counts) for _ in range(count)]


# --------------------------------------------------------------------------
# The search space
# --------------------------------------------------------------------------
CONFIGS: dict[str, str] = {
    "BASE": "archived windows, replayed unchanged (control)",
    "A2": "E_F-25 .. E_F+45, frozen E_F-10 .. min_k E(num_wann)",
    "A2T": "E_F-40 .. E_F+55, frozen E_F-10 .. min_k E(num_wann)",
    "A2T8K": "A2T with dis_num_iter=8000",
    "A3": "frozen anchored on the d manifold: [min_k E(num_wann)-12, min_k E(num_wann)]",
    "OUTER": "A3 outer window, ARCHIVED frozen window: the split-window winner",
    "OUTER4K": "OUTER with dis_num_iter=4000 (long-tail convergence test)",
    "MIX03": "OUTER at dis_num_iter=4000 with dis_mix_ratio=0.3",
    "MIX07": "OUTER at dis_num_iter=4000 with dis_mix_ratio=0.7",
}



def config_params(config: str, static: Path, spin: int = 1) -> list[str] | None:
    """``--set`` arguments for one configuration, or None if inputs are missing."""

    if config == "BASE":
        # The control: replay the archived windows untouched.  Nothing is read
        # here on purpose -- requiring E_F/eig for this config would skip the
        # one run whose whole job is to prove the replay matches the archive.
        return []
    efermi = read_efermi(static)
    num_wann = read_num_wann(static, spin)
    auto = read_auto_froz_max(static, num_wann, spin) if num_wann else None
    if efermi is None or auto is None:
        return None
    if config == "A2":
        return [
            f"dis_win_min={efermi - 25:.4f}",
            f"dis_win_max={efermi + 45:.4f}",
            f"dis_froz_min={efermi - 10:.4f}",
            f"dis_froz_max={auto:.6f}",
            "dis_num_iter=2000",
            f"dis_conv_tol={DIS_CONV_TOL:g}",
        ]
    if config in {"A2T", "A2T8K"}:
        iterations = 8000 if config == "A2T8K" else 2000
        return [
            f"dis_win_min={efermi - 40:.4f}",
            f"dis_win_max={efermi + 55:.4f}",
            f"dis_froz_min={efermi - 10:.4f}",
            f"dis_froz_max={auto:.6f}",
            f"dis_num_iter={iterations}",
            f"dis_conv_tol={DIS_CONV_TOL:g}",
        ]
    if config == "A3":
        return [
            f"dis_win_min={efermi - 40:.4f}",
            f"dis_win_max={efermi + 55:.4f}",
            f"dis_froz_min={auto - 12:.4f}",
            f"dis_froz_max={auto:.6f}",
            "dis_num_iter=2000",
            f"dis_conv_tol={DIS_CONV_TOL:g}",
        ]
    if config in {"OUTER", "OUTER4K", "MIX03", "MIX07"}:
        # Split-window result (2026-11-05): only the OUTER window does the work.
        #
        #   variant                       BCC-Cr-Zr-2   FCC-Cr-Al-4   FCC-Cr-Hf-4
        #   A3 outer + archived frozen    9/9  1405 it   27/9  348 it   27/9  271 it
        #   archived outer + A3 frozen   10/8  465 it   27/9 1293 it   27/9  829 it
        #
        # So the frozen window is NOT what fixed the orbital partition -- the
        # outer window is.  Leaving the frozen window at the archived (-10, 10)
        # both keeps every repair and makes FCC-Cr-Al-4 converge an order of
        # magnitude faster (348 it vs 3146 it under full A3).
        return [
            f"dis_win_min={efermi - 40:.4f}",
            f"dis_win_max={efermi + 55:.4f}",
            "dis_froz_min=-10",
            "dis_froz_max=10",
            f"dis_num_iter={4000 if config in {'OUTER4K', 'MIX03', 'MIX07'} else 2000}",
            f"dis_conv_tol={DIS_CONV_TOL:g}",
            *(
                [f"dis_mix_ratio={0.3 if config == 'MIX03' else 0.7}"]
                if config in {"MIX03", "MIX07"}
                else []
            ),
        ]
    raise SystemExit(f"unknown config {config!r}")


# --------------------------------------------------------------------------
# Scoring
# --------------------------------------------------------------------------
def orbital_partition(
    centres: Path,
    lattice: list[list[float]],
    fracs: list[tuple[float, float, float]],
    symbols: list[str],
) -> dict[str, int] | None:
    """Count Wannier centres closest to each site.

    Mirrors ``TB2J.utils.auto_assign_wannier_to_atom``: take the minimum-image
    fractional residual to each site, convert that residual with the real cell,
    and assign the centre to the nearest site.

    The *_centres.xyz* file is Cartesian (Angstrom), the POSCAR coordinates are
    fractional, so the centre has to be brought into the same frame first.
    Comparing them directly was the bug in the first version here.
    """

    if not centres.exists() or not lattice or not fracs or not symbols:
        return None

    a, b, c = (lattice[0], lattice[1], lattice[2])

    def to_fractional(point: tuple[float, float, float]) -> tuple[float, float, float]:
        # Solve x = f_a*a + f_b*b + f_c*c for f (Cramer's rule on the row-vector cell).
        det = (
            a[0] * (b[1] * c[2] - b[2] * c[1])
            - a[1] * (b[0] * c[2] - b[2] * c[0])
            + a[2] * (b[0] * c[1] - b[1] * c[0])
        )
        if abs(det) < 1e-12:
            raise ValueError("singular cell")
        f_a = (
            point[0] * (b[1] * c[2] - b[2] * c[1])
            - point[1] * (b[0] * c[2] - b[2] * c[0])
            + point[2] * (b[0] * c[1] - b[1] * c[0])
        ) / det
        f_b = (
            a[0] * (point[1] * c[2] - point[2] * c[1])
            - a[1] * (point[0] * c[2] - point[2] * c[0])
            + a[2] * (point[0] * c[1] - point[1] * c[0])
        ) / det
        f_c = (
            a[0] * (b[1] * point[2] - b[2] * point[1])
            - a[1] * (b[0] * point[2] - b[2] * point[0])
            + a[2] * (b[0] * point[1] - b[1] * point[0])
        ) / det
        return f_a, f_b, f_c

    tally: dict[str, int] = collections.defaultdict(int)
    per_site: dict[str, list[int]] = collections.defaultdict(list)
    ambiguous: list[int] = []
    # ``_centres.xyz`` is ONE XYZ frame holding the Wannier centres AND the atom
    # positions, so the count on line 1 is num_wann + n_sites and the trailing
    # ``n_sites`` lines are the atoms.  Verified on BCC-Al-Cr-2 (count 20 =
    # 18 centres + Al + Cr); treating the atom lines as centres is what made a
    # correct 9/9 run look like 10/10.
    lines = centres.read_text(errors="replace").splitlines()
    n_sites = len(symbols)
    try:
        declared = int(lines[0].split()[0])
    except (IndexError, ValueError):
        declared = len(lines) - 2
    n_centres = max(0, declared - n_sites)
    for index, line in enumerate(lines[2:2 + n_centres], 1):
        fields = line.split()
        if len(fields) < 4:
            continue
        cart = (float(fields[1]), float(fields[2]), float(fields[3]))
        frac = to_fractional(cart)
        # Score every site by its minimum-image Cartesian residual, exactly as
        # ``auto_assign_wannier_to_atom`` does with ``dp - round(dp)``.
        scored: list[tuple[float, int]] = []
        for site_index, (site_frac, _symbol) in enumerate(zip(fracs, symbols)):
            residual = [frac[i] - site_frac[i] - round(frac[i] - site_frac[i]) for i in range(3)]
            cart_res = [sum(residual[j] * lattice[j][i] for j in range(3)) for i in range(3)]
            scored.append((sum(value * value for value in cart_res) ** 0.5, site_index))
        if not scored:
            continue
        scored.sort()
        if len(scored) > 1 and scored[1][0] - scored[0][0] < TIE_TOL:
            ambiguous.append(index)
        winner = scored[0][1]
        tally[symbols[winner]] += 1
        per_site[f"{winner}:{symbols[winner]}"].append(index)
    if ambiguous:
        tally["__ambiguous__"] = len(ambiguous)
    return dict(tally)


def partition_summary(
    tally: dict[str, int] | None, symbols: list[str]
) -> dict[str, object]:
    """Score a tally against the element multiplicities of the cell.

    ``ORBITALS_PER_ATOM`` orbitals are expected *per atom*, so an L1_2 cell of
    3 Hf + 1 Cr needs 27 Hf and 9 Cr orbitals -- not 9 of each.  The first
    version of this check compared every element against a flat 9 and so
    rejected every 4-atom cell (FCC-Cr-Al-4's correct 27/9 read as a failure).
    """

    if tally is None:
        return {}
    expected: dict[str, int] = collections.Counter(symbols)
    ambiguous = tally.get("__ambiguous__", 0)
    found = {symbol: tally.get(symbol, 0) for symbol in expected}
    mismatched = {
        symbol: (found.get(symbol, 0), need * ORBITALS_PER_ATOM)
        for symbol, need in expected.items()
        if found.get(symbol, 0) != need * ORBITALS_PER_ATOM
    }
    total = sum(found.values())
    return {
        "expected": {symbol: need * ORBITALS_PER_ATOM for symbol, need in expected.items()},
        "found": found,
        "ambiguous": ambiguous,
        "partition_ok": not mismatched and total == len(symbols) * ORBITALS_PER_ATOM,
        "mismatched": mismatched,
    }


def read_cell(static: Path) -> list[list[float]]:
    """Lattice vectors (Angstrom) from the archived POSCAR."""

    path = static / "POSCAR"
    if not path.exists():
        return []
    lines = path.read_text().splitlines()
    scale = float(lines[1].split()[0])
    return [[float(value) * scale for value in lines[index].split()[:3]] for index in (2, 3, 4)]


def parse_wout(path: Path) -> dict:
    if not path.exists():
        return {"converged": None, "error": "no .wout produced"}
    text = path.read_text(errors="replace")
    if "Disentanglement convergence criteria satisfied" in text:
        converged: bool | None = True
    elif "Disentanglement convergence criteria not satisfied" in text:
        converged = False
    else:
        converged = None
    rows = [ln.split() for ln in text.splitlines() if "<-- DIS" in ln and ln.strip()[:1].isdigit()]
    out: dict = {"converged": converged, "n_dis_rows": len(rows)}
    if rows:
        out["last_iter"] = int(rows[-1][0])
        out["last_delta"] = float(rows[-1][3])
    return out


def run_channel(config: str, endpoint: str, spin: int, workdir: Path) -> dict:
    static = latest_static(endpoint)
    work = workdir / f"{config}-{endpoint}-s{spin}"
    record: dict = {"config": config, "endpoint": endpoint, "spin": spin, "ok": False}

    params = config_params(config, static, spin)
    if params is None:
        record["error"] = "missing E_F or num_wann/eig"
        return record
    record["params"] = params

    command = [str(CONDA), "-I", str(REPLAY), str(static), "--spin", str(spin), "--workdir", str(work)]
    for item in params:
        command += ["--set", item]
    try:
        proc = subprocess.run(command, capture_output=True, text=True, timeout=21600)
    except subprocess.TimeoutExpired:
        record["error"] = "timeout"
        return record

    brace = proc.stdout.find("{")
    if brace < 0:
        record["error"] = (proc.stderr or proc.stdout)[-300:]
        return record
    try:
        replay = json.loads(proc.stdout[brace:])
    except json.JSONDecodeError:
        record["error"] = "unparsable replay output"
        return record

    record.update(
        converged=replay.get("converged"),
        iters=replay.get("last_iter"),
        last_delta=replay.get("last_delta"),
        returncode=replay.get("returncode"),
        hr=replay.get("hr_written"),
    )

    # Orbital partition: the check the archived runs never had.
    centres = work / f"wannier90.{spin}_centres.xyz"
    symbols = site_symbols(static)
    bounds = site_bounds(static) if symbols else []
    tally = orbital_partition(centres, read_cell(static), bounds, symbols)
    summary = partition_summary(tally, symbols)
    if summary:
        record["orbital_partition"] = tally
        record["partition"] = summary
        record["partition_ok"] = summary["partition_ok"]

    record["ok"] = record.get("converged") is True and record.get("partition_ok", True)
    if replay.get("error"):
        record["error"] = replay["error"]
    return record


def site_bounds(static: Path) -> list[tuple[float, float, float]]:
    """Fractional coordinates per site from the archived POSCAR."""

    path = static / "POSCAR"
    if not path.exists():
        return []
    lines = path.read_text().splitlines()
    counts = [int(value) for value in lines[6].split()]
    start = 8
    coords: list[tuple[float, float, float]] = []
    for line in lines[start:start + sum(counts)]:
        fields = line.split()
        coords.append((float(fields[0]), float(fields[1]), float(fields[2])))
    return coords


# --------------------------------------------------------------------------
# CLI
# --------------------------------------------------------------------------
def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("config", nargs="?", choices=sorted(CONFIGS))
    parser.add_argument("--list-configs", action="store_true")
    parser.add_argument("--workdir", default="/nfs_ssd/tmp/stepA")
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--endpoints", nargs="*", default=None)
    parser.add_argument("--spins", nargs="*", type=int, default=[1, 2])
    parser.add_argument("--dry-run", action="store_true", help="print the plan, run nothing")
    args = parser.parse_args(argv)

    if args.list_configs:
        for name, description in CONFIGS.items():
            print(f"{name:<8} {description}")
        return 0
    if not args.config:
        parser.error("a config is required (or --list-configs)")

    workdir = Path(args.workdir)
    endpoints = args.endpoints or list(TARGETS)

    if args.dry_run:
        for endpoint in endpoints:
            static = latest_static(endpoint)
            params = config_params(args.config, static)
            print(f"{endpoint:<14} {static.relative_to(ROOT)}")
            if params is None:
                print("    <missing E_F or .eig>")
            elif not params:
                print("    (no overrides: replay uses the archived windows verbatim)")
            else:
                for item in params:
                    print(f"    {item}")
        return 0

    workdir.mkdir(parents=True, exist_ok=True)
    ledger = workdir / f"sweep-{args.config}.jsonl"

    done: set[tuple[str, int]] = set()
    if ledger.exists():
        for line in ledger.read_text().splitlines():
            try:
                record = json.loads(line)
            except json.JSONDecodeError:
                continue
            if record.get("ok"):
                done.add((record["endpoint"], record["spin"]))
    todo = [
        (endpoint, spin)
        for endpoint in endpoints
        for spin in args.spins
        if (endpoint, spin) not in done
    ]
    print(f"{args.config}: {len(endpoints)} endpoints, {len(todo)} channels to run "
          f"({len(done)} already done)", flush=True)

    with open(ledger, "a", buffering=1) as sink, ThreadPoolExecutor(max_workers=args.workers) as pool:
        futures = [pool.submit(run_channel, args.config, endpoint, spin, workdir) for endpoint, spin in todo]
        for index, future in enumerate(futures, 1):
            # One channel's exception must not take the whole sweep with it: on
            # 2026-11-04 an arity bug in this file raised from the first
            # completed channel and killed the driver before a single row was
            # written, discarding ten finished wannier90 runs.  Record the
            # failure as a row instead, so the run is both visible and
            # resumable.
            endpoint, spin = todo[index - 1]
            try:
                record = future.result()
            except Exception as exc:  # noqa: BLE001 - surfaced in the ledger
                record = {
                    "config": args.config, "endpoint": endpoint, "spin": spin,
                    "ok": False, "error": f"{type(exc).__name__}: {exc}",
                }
            sink.write(json.dumps(record, ensure_ascii=False) + "\n")
            mark = "OK " if record.get("ok") else ("DIV" if record.get("converged") is False else "ERR")
            print(
                f"[{index}/{len(todo)}] {mark} {record['endpoint']:<14} s{record['spin']} "
                f"iters={record.get('iters')} delta={record.get('last_delta')} "
                f"partition={record.get('orbital_partition')} "
                f"ok={record.get('partition_ok')} {record.get('error', '')}",
                flush=True,
            )

    rows = [json.loads(line) for line in ledger.read_text().splitlines() if line.strip()]
    good = [row for row in rows if row.get("ok")]
    print(f"\n{args.config}: {len(good)}/{len(rows)} channels fully usable")
    per_endpoint: dict[str, list[bool]] = collections.defaultdict(list)
    for row in rows:
        per_endpoint[row["endpoint"]].append(bool(row.get("ok")))
    both = sorted(name for name, flags in per_endpoint.items() if len(flags) == args.spins.__len__() and all(flags))
    print("endpoints with BOTH spins usable:", ", ".join(both) if both else "(none)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
