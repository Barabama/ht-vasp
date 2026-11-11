#!/usr/bin/env python
"""Read the converged magnetic state out of the archived DFPT-QHA runs.

The DFPT-QHA analysis JSON carries no magnetic information at all -- no moment,
no BMAGN, no magnetic verdict.  But every run archived its
``1-EOS_equilibrium_relaxation/OUTCAR.gz``, and that file's last
``magnetization (x)`` block *is* the converged per-site moment of the cell the
EOS was built from.  So the magnetic state of the endpoints that already exist
can be recovered without a single new VASP run.

Two things make this worth a script rather than a grep:

* **The moment is not in the JSON, so nothing downstream can see it.**  A TDB
  needs ``BMAGN`` (and a ``TC`` sign) per phase.  This writes
  ``data/endpoints/<name>/magnetic-state.json`` beside the analysis artifact,
  with the source OUTCAR's SHA-256 so the number is traceable, and does not
  touch the immutable run directory.
* **The moment has to be interpreted, not just printed.**  A net moment of zero
  can mean "nonmagnetic" or "antiferromagnetic with the sublattices cancelling",
  and those two are opposite answers for CALPHAD: the first has no magnetic
  Gibbs term, the second has one with a negative TC.  ``mean|m|`` separates
  them; the net moment does not.

The EOS relaxation is the 2-atom (BCC/B2) or 4-atom (FCC/L1_2) cell, so the
per-site list is short and the site order is the recipe's.

    ./.conda/bin/python scripts/extract_magnetic_state.py --pool
    ./.conda/bin/python scripts/extract_magnetic_state.py -n BCC-Cr-Cr-2 --dry-run
    ./.conda/bin/python scripts/extract_magnetic_state.py --all --volume-scan

For an endpoint whose run directory exists only on the other cluster, pass
``--remote-root`` to read it from a mounted copy, or copy the single
``OUTCAR.gz`` (about 100 kB) into ``data/remote/<cluster>/`` first.

Why the volume scan exists
--------------------------
Reading only the equilibrium cell answers "what is the moment at V0(T)?" but a
QHA scan is a 7-point EOS, and the magnetic state is a function of volume: it
can collapse at small volume and re-appear (or grow) at large volume.  A run
archive therefore holds seven converged cells for the same Hamiltonian, and
reading one of them throws six away.  ``--volume-scan`` reads the
``*-DFPT_volume_*/<n>/OUTCAR.gz`` files of the *same run* the equilibrium record
came from, and records each volume's per-site moment beside the phonon
diagnostics the analysis already carries (``n_mesh_imaginary_modes``).

The default output stays v1-shaped: without ``--volume-scan`` the record is
``htvasp-magnetic-state/v1`` and describes the equilibrium cell only -- except
when a scan is already on disk, which is carried forward rather than thrown
away (this file is untracked data; "regenerate" would mean "lose it").  A
carried-forward scan whose run no longer matches the record is marked
``"stale": true``.
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import logging
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
POOL = Path("/nfs_ssd/tmp/legacy-qha-pool/stage0/pool_recipes.json")
MAGNETIZATION_TOL = 0.05   # mu_B; below this the cell is treated as nonmagnetic

#: Bumped when a field is added.  v1 records stay readable: every v2 field is
#: additive, and a v1 reader that ignores ``volume_scan`` is still correct.
SCHEMA_V1 = "htvasp-magnetic-state/v1"
SCHEMA_V2 = "htvasp-magnetic-state/v2"

log = logging.getLogger("magnetic-state")

#: ``magnetization (x)`` followed by the per-ion table.  ``tot`` is the fourth
#: column; s/p/d are the orbital projections and are kept only for the record.
_BLOCK = re.compile(
    r"magnetization \(x\)\s*\n\s*\n"
    r"# of ion\s+s\s+p\s+d\s+tot\s*\n"
    r"-+\n"
    r"((?:\s*\d+\s+[-\d.]+\s+[-\d.]+\s+[-\d.]+\s+[-\d.]+\s*\n)+)"
)
_VOLUME = re.compile(r"volume of cell :\s*([\d.]+)")
_NIONS = re.compile(r"number of ions\s+NIONS =\s*(\d+)")


def _display_path(path: Path) -> str:
    try:
        return str(path.resolve().relative_to(ROOT))
    except ValueError:
        return str(path)


def read_text(path: Path | str) -> str:
    path = Path(path)
    if path.suffix == ".gz":
        with gzip.open(path, "rt", errors="replace") as handle:
            return handle.read()
    return path.read_text(errors="replace")


def per_site_moments_from_text(text: str) -> list[float] | None:
    """The ``tot`` column of the last magnetization block, or None."""
    blocks = _BLOCK.findall(text)
    if not blocks:
        return None
    rows = [line.split() for line in blocks[-1].strip().splitlines()]
    return [float(row[4]) for row in rows]


def per_site_moments(outcar: Path) -> list[float] | None:
    return per_site_moments_from_text(read_text(outcar))


def cell_volume_per_recipe_cell(text: str, n_atoms_cell: int) -> tuple[float, int] | None:
    """The run cell's volume rescaled to the recipe cell, plus its atom count.

    The DFPT job runs on a phonon supercell (16 atoms for B2, 32 for L1_2),
    while ``analysis["volumes"]`` counts the recipe's conventional cell (2 or 4
    atoms).  VASP prints the *primitive* cell volume first and the supercell
    volume later, so the largest printed volume is the calculation cell.

    Returns ``(volume_angstrom3, n_ions)`` or None when the OUTCAR does not
    carry both numbers.
    """
    volumes = [float(v) for v in _VOLUME.findall(text)]
    nions = _NIONS.search(text)
    if not volumes or nions is None:
        return None
    ions = int(nions.group(1))
    if ions <= 0:
        return None
    return max(volumes) * n_atoms_cell / ions, ions


def initial_moments(outcar: Path) -> str | None:
    incar = outcar.with_name("INCAR.gz")
    if not incar.is_file():
        incar = outcar.with_name("INCAR")
    if not incar.is_file():
        return None
    match = re.search(r"^\s*MAGMOM\s*=\s*(.+)$", read_text(incar), re.M)
    return match.group(1).strip() if match else None


def classify(moments: list[float]) -> dict:
    """Net and absolute averages, plus the magnetic verdict they imply.

    ``nonmagnetic`` needs both averages to vanish: a zero net moment with a
    large mean|m| is antiferromagnetic, and IHJ represents that as a positive
    BMAGN with a negative TC.
    """
    net = sum(moments)
    mean_signed = net / len(moments)
    mean_abs = sum(abs(m) for m in moments) / len(moments)
    if mean_abs < MAGNETIZATION_TOL:
        kind = "nonmagnetic"
    elif abs(mean_signed) < MAGNETIZATION_TOL:
        kind = "antiferromagnetic"
    else:
        kind = "ferromagnetic"
    return {
        "n_sites": len(moments),
        "moments_muB": moments,
        "net_moment_muB": net,
        "mean_signed_muB": mean_signed,
        "mean_abs_muB": mean_abs,
        "kind": kind,
        # IHJ writes BMAGN as the magnitude that enters the magnetic Gibbs term,
        # so an antiferromagnet still carries one; the sign lives on TC.
        "bmagn_ihj_muB": mean_abs,
        "tc_sign": {"nonmagnetic": 0, "ferromagnetic": 1,
                    "antiferromagnetic": -1}[kind],
    }


def _analysis_candidates(name: str, roots: list[Path]) -> list[tuple[float, Path, dict]]:
    """Every ``ok=True`` analysis JSON for an endpoint, newest last."""
    out: list[tuple[float, Path, dict]] = []
    for root in roots:
        for path in (root / name / "dfpt-qhaflow" / "runs").glob(f"*/{name}-dfpt-qha.json"):
            try:
                payload = json.loads(path.read_text())
            except (OSError, ValueError):
                continue
            if payload.get("ok") is True:
                out.append((path.stat().st_mtime, path, payload))
    return sorted(out, key=lambda item: item[0])


def primary_analysis(name: str, roots: list[Path]) -> tuple[Path, dict] | None:
    """The newest analysis for an endpoint.

    The volume scan must describe the *same run* the equilibrium moment came
    from, or the seven F(V,T) columns and the seven moments would belong to
    different calculations.  Every other reader in this repository
    (``gather_status``, ``audit_endpoint_consistency``, ``main_dfpt_qha``)
    resolves "the" result the same way: newest ``ok=True`` analysis, so this
    matches them instead of inventing a fourth convention.
    """
    candidates = _analysis_candidates(name, roots)
    if not candidates:
        return None
    _, path, payload = candidates[-1]
    return path, payload


def eos_outcar(run_dirs: list[Path]) -> Path | None:
    """The newest ``1-EOS_equilibrium_relaxation/OUTCAR.gz`` among the runs."""
    candidates = [d / "OUTCAR.gz" for d in run_dirs]
    candidates = [p for p in candidates if p.is_file()]
    return max(candidates, key=lambda p: p.stat().st_mtime) if candidates else None


def run_dirs(name: str, roots: list[Path]) -> list[Path]:
    found: list[Path] = []
    for root in roots:
        base = root / name / "dfpt-qhaflow" / "runs"
        if base.is_dir():
            found += [p / "1-EOS_equilibrium_relaxation" for p in base.iterdir()
                      if (p / "1-EOS_equilibrium_relaxation").is_dir()]
    return found


def _previous_record(path: Path) -> dict:
    """The record already on disk, or an empty dict.

    Read only so a rerun without ``--volume-scan`` can keep the expensive part
    instead of discarding it; a corrupt or absent file is simply no record.
    """
    try:
        payload = json.loads(path.read_text())
    except (OSError, ValueError):
        return {}
    return payload if isinstance(payload, dict) else {}


def _run_root(analysis: Path) -> Path:
    """``.../runs/<run_id>`` from ``.../runs/<run_id>/<name>-dfpt-qha.json``."""
    return analysis.parent


def volume_outcars(run_root: Path) -> list[tuple[str, Path]]:
    """``(dir name, OUTCAR)`` for every ``*-DFPT_volume_*`` job of one run.

    The DFPT job directory is ``<n>-DFPT_volume_<i>/<task>/OUTCAR.gz``; the
    task sub-directory is a small integer today but is not assumed, so any
    immediate child holding an OUTCAR counts.
    """
    found: list[tuple[str, Path]] = []
    if not run_root.is_dir():
        return found
    for job in sorted(run_root.glob("*-DFPT_volume_*"), key=lambda p: p.name):
        for child in sorted(job.iterdir()):
            if child.is_dir() and (child / "OUTCAR.gz").is_file():
                found.append((job.name, child / "OUTCAR.gz"))
                break
    return found


def _match_volume(volume: float, analysis_volumes: list[float]) -> int | None:
    """Index into ``analysis_volumes`` of the grid point ``volume`` sits on."""
    if not analysis_volumes:
        return None
    best = min(range(len(analysis_volumes)),
               key=lambda i: abs(analysis_volumes[i] - volume))
    # 1e-3 relative: the two numbers come from different files (VASP prints 4
    # decimals; the analysis recomputes from the POSCAR), so they agree only to
    # the print precision.
    if abs(analysis_volumes[best] - volume) <= 1e-3 * max(1.0, analysis_volumes[best]):
        return best
    return None


def build_volume_scan(analysis: dict, run_root: Path) -> dict:
    """Per-volume moments beside the phonon diagnostics the analysis recorded.

    ``n_imaginary``/``n_modes`` are the interpolated 12x12x12 mesh diagnostic
    ``classify_dfpt_stability`` attached to the analysis -- the same numbers the
    QHA curve was built from -- not a fresh frequency calculation.  The moment
    is the run's own converged cell, read from that volume's OUTCAR.

    Pairing gotcha: ``analysis["volumes"]`` is sorted by volume, and so are
    ``mesh_diagnostics``/``volume_stability`` -- but each of those records still
    carries the *jobflow job index* it was born with, which is NOT its position
    in the sorted list (BCC-Hf-Ti-2's list starts at index 1, then 2, 3, 0, ...).
    Pairing by that index would attach volume 0's imaginary count to volume 3.
    Everything here is therefore positional: the entry's ``index`` is its
    position in the sorted volume grid, the same index that addresses
    ``free_energies_eV[i][j]``.  The jobflow index is kept as
    ``volume_job_index`` so the original job can still be found.

    A volume without an OUTCAR (an older run whose outputs were pruned, or a
    mirror that carried only the analysis) is recorded with ``moments_muB:
    null`` and an explicit ``note``; it is not silently dropped, because a
    missing point is exactly what would make a peak look falsely low.
    """
    volumes = [float(v) for v in analysis.get("volumes") or []]
    diagnostics_by_position = {
        position: diagnostic
        for position, diagnostic in enumerate(analysis.get("mesh_diagnostics") or [])
    }
    stability_by_position = {
        position: record.get("status")
        for position, record in enumerate(analysis.get("volume_stability") or [])
    }
    n_atoms_cell = analysis.get("n_atoms_cell")

    entries: list[dict] = []
    for dir_name, outcar in volume_outcars(run_root):
        text = read_text(outcar)
        moments = per_site_moments_from_text(text)
        volume = None
        if n_atoms_cell:
            scaled = cell_volume_per_recipe_cell(text, int(n_atoms_cell))
            if scaled is not None:
                volume = scaled[0]
        match = re.search(r"DFPT_volume_(\d+)", dir_name)
        job_index = int(match.group(1)) - 1 if match else None
        position = _match_volume(volume, volumes) if volume is not None else None
        if position is None:
            # No readable cell volume: fall back to the spawn order.  The
            # analysis sorted by volume, so this is only a guess -- say so.
            position = job_index if job_index is not None else len(entries)
        entries.append({
            "dir_name": dir_name,
            "job_index": job_index,
            "position": position,
            "volume_angstrom3": volume,
            "moments": moments,
            "source_outcar": _display_path(outcar),
        })

    # One entry per grid point.  Two job directories can land on the same
    # volume after a restart; keep the one whose volume was actually read.
    unique: dict[int, dict] = {}
    for entry in entries:
        current = unique.get(entry["position"])
        if current is None or (current["volume_angstrom3"] is None
                               and entry["volume_angstrom3"] is not None):
            unique[entry["position"]] = entry
    ordered = sorted(unique.values(),
                     key=lambda e: (e["volume_angstrom3"] is None,
                                    e["volume_angstrom3"] or 0.0))

    scan_entries: list[dict] = []
    for position, entry in enumerate(ordered):
        diagnostic = diagnostics_by_position.get(position) or {}
        moments = entry["moments"]
        record = {
            "index": position,
            "volume_angstrom3": (entry["volume_angstrom3"] if entry["volume_angstrom3"] is not None
                                 else (volumes[position] if position < len(volumes) else None)),
            "n_imaginary": diagnostic.get("n_mesh_imaginary_modes"),
            "n_modes": diagnostic.get("n_modes"),
            "moments_muB": moments,
            "max_abs_muB": max(abs(m) for m in moments) if moments else None,
            "mean_abs_muB": (sum(abs(m) for m in moments) / len(moments)
                             if moments else None),
            "status": stability_by_position.get(position),
            "volume_job_index": diagnostic.get("index", entry["job_index"]),
            "source_outcar": entry["source_outcar"],
        }
        if moments is None:
            record["note"] = "no magnetization block in this volume's OUTCAR"
        elif entry["volume_angstrom3"] is None:
            record["note"] = "cell volume unreadable; index taken from the job name"
        scan_entries.append(record)

    scanned = [e for e in scan_entries if e["max_abs_muB"] is not None]
    peak = max(scanned, key=lambda e: e["max_abs_muB"]) if scanned else None

    # The decisive volume is not the largest one, it is the one the Gibbs
    # minimisation actually reports at a given temperature: a cell that is
    # magnetic at a volume the curve never selects is a curiosity, while one
    # that is magnetic at the reported V(T) is a moment the TDB would be wrong
    # to omit.  ``equilibrium_volume_angstrom3`` is the argmin over the sampled
    # grid, so it maps onto exactly one entry.
    by_volume = [(e["volume_angstrom3"], e) for e in scan_entries
                 if e["volume_angstrom3"] is not None]
    at_equilibrium: list[dict] = []
    temperatures = [float(t) for t in analysis.get("temperatures") or []]
    for i, eq in enumerate(analysis.get("equilibrium_volume_angstrom3") or []):
        if eq is None or not by_volume:
            continue
        volume, entry = min(by_volume, key=lambda pair: abs(pair[0] - float(eq)))
        matches = abs(volume - float(eq)) <= 1e-3 * max(1.0, abs(volume))
        at_equilibrium.append({
            "temperature_K": temperatures[i] if i < len(temperatures) else None,
            "volume_index": entry["index"] if matches else None,
            "volume_angstrom3": float(eq),
            "max_abs_muB": entry["max_abs_muB"],
            "mean_abs_muB": entry["mean_abs_muB"],
        })
    moments_at_eq = [row["max_abs_muB"] for row in at_equilibrium
                     if row["max_abs_muB"] is not None]

    scan = {
        "available": bool(scan_entries),
        "n_volumes_expected": len(volumes) or None,
        "n_volumes_scanned": len(scan_entries),
        "n_volumes_with_moments": len(scanned),
        "run_id": run_root.name,
        "source": "*-DFPT_volume_*/<task>/OUTCAR.gz",
        "volumes": scan_entries,
        "peak_abs_muB_any_volume": peak["max_abs_muB"] if peak else None,
        "peak_volume_index": peak["index"] if peak else None,
        "peak_volume_angstrom3": peak["volume_angstrom3"] if peak else None,
        # max over temperatures of the moment at the argmin volume -- i.e. the
        # moment of the cell the reported V(T) and G(T) actually belong to
        "max_abs_muB_at_gibbs_volume": max(moments_at_eq) if moments_at_eq else None,
        "at_equilibrium_volume": at_equilibrium,
    }
    if not scan_entries:
        scan["reason"] = ("no per-volume OUTCAR archived for the run this analysis "
                          "came from; only the analysis JSON is present")
    elif len(scan_entries) != len(volumes):
        scan["warning"] = (f"{len(scan_entries)} volume OUTCARs for {len(volumes)} "
                           "analysis grid points; the scan is incomplete")
    return scan


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("-n", "--name", action="append", default=[],
                    help="endpoint name; repeatable")
    ap.add_argument("--pool", action="store_true",
                    help="every endpoint whose recipe magnetic_policy is not nonmagnetic")
    ap.add_argument("--all", action="store_true",
                    help="every endpoint with a run directory, magnetic or not")
    ap.add_argument("--remote-root", type=Path, action="append", default=[],
                    help="extra endpoints/ tree to read (e.g. a B5070 mirror); "
                         "the local tree is always read first")
    ap.add_argument("--volume-scan", action="store_true",
                    help="also read every EOS volume's OUTCAR of the same run and "
                         "write the volume_scan section (schema v2)")
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args(argv)

    recipes = json.loads(POOL.read_text())["endpoints"]
    names = list(args.name)
    if args.pool:
        names += [n for n, v in recipes.items()
                  if v["recipe"]["magnetic_policy"] != "nonmagnetic"]
    if args.all:
        names += sorted(recipes)
    names = sorted(dict.fromkeys(names))
    if not names:
        ap.error("nothing to do: pass -n, --pool or --all")

    roots = [ROOT / "data" / "endpoints"] + [Path(r).resolve() for r in args.remote_root]
    written = 0
    missing: list[str] = []
    scan_missing: list[str] = []
    scan_incomplete: list[str] = []
    for name in names:
        outcar = eos_outcar(run_dirs(name, roots))
        if outcar is None:
            missing.append(name)
            continue
        moments = per_site_moments(outcar)
        if moments is None:
            missing.append(f"{name} (OUTCAR has no magnetization block)")
            continue
        record = {
            "schema": SCHEMA_V2 if args.volume_scan else SCHEMA_V1,
            "endpoint": name,
            # relative to the repository when possible, so the record survives
            # being read on the other cluster or after the tree is moved
            "source_outcar": _display_path(outcar),
            "source_sha256": hashlib.sha256(outcar.read_bytes()).hexdigest(),
            "initial_moments": initial_moments(outcar),
            "magnetic_policy": recipes.get(name, {}).get("recipe", {})
                                     .get("magnetic_policy"),
            **classify(moments),
        }
        policy = record["magnetic_policy"]
        if policy == "nonmagnetic" and record["kind"] != "nonmagnetic":
            record["warning"] = (
                f"the recipe says nonmagnetic but the converged cell carries "
                f"{record['mean_abs_muB']:.3f} mu_B/atom -- either the recipe is "
                "wrong or the run left the intended branch"
            )
        if policy and policy != "nonmagnetic" and record["kind"] == "nonmagnetic":
            record["warning"] = (
                "the recipe expects a magnetic branch but the run converged "
                "nonmagnetic.  This does NOT establish that the run is wrong: the "
                "SCF may have found a genuinely lower nonmagnetic state at this "
                "volume.  What it does establish is that the endpoint's magnetic "
                "state is unresolved, because the only evidence for the magnetic "
                "branch came from a different cell or volume -- so a comparison "
                "at THIS relaxed volume is needed before the curve is used."
            )

        # A plain ``--pool`` / ``--all`` rerun must not silently throw away a
        # volume_scan that a previous ``--volume-scan`` run wrote: the block is
        # the only record of the other six volumes, and this file is not under
        # version control, so "regenerate" would mean "lose it".  The previous
        # block is carried forward and marked stale only when the run it
        # describes is no longer the one this record points at.
        if not args.volume_scan:
            previous = _previous_record(ROOT / "data" / "endpoints" / name
                                        / "magnetic-state.json")
            scan = (previous or {}).get("volume_scan")
            if scan:
                record["schema"] = SCHEMA_V2
                record["volume_scan"] = scan
                record["volume_scan"]["carried_forward"] = True
                # The scan describes one run's seven volumes.  If this record
                # now points at a different run, keeping the numbers without
                # saying so would pair a fresh equilibrium moment with an old
                # volume series -- silently, since both are plausible.
                current_run = outcar.parent.parent.name
                if scan.get("run_id") != current_run:
                    record["volume_scan"]["stale"] = True
                    record["volume_scan"]["note"] = (
                        f"carried forward from run {scan.get('run_id')!r} but this "
                        f"record now points at {current_run!r}; re-run with "
                        "--volume-scan to rebuild it")
                    record.pop("volume_scan_warning", None)
                elif previous.get("volume_scan_warning"):
                    record["volume_scan_warning"] = previous["volume_scan_warning"]

        if args.volume_scan:
            primary = primary_analysis(name, roots)
            if primary is None:
                record["volume_scan"] = {
                    "available": False,
                    "reason": "no ok=True dfpt-qha analysis to index the volumes",
                }
                scan_missing.append(f"{name} (no analysis JSON)")
            else:
                analysis_path, analysis = primary
                scan = build_volume_scan(analysis, _run_root(analysis_path))
                record["volume_scan"] = scan
                if not scan["available"]:
                    scan_missing.append(f"{name} (no volume OUTCAR)")
                elif scan.get("warning"):
                    scan_incomplete.append(f"{name}: {scan['warning']}")
                peak = scan.get("peak_abs_muB_any_volume")
                at_gibbs = scan.get("max_abs_muB_at_gibbs_volume")
                if record["kind"] == "nonmagnetic" and (
                        (at_gibbs is not None and at_gibbs >= 0.2)
                        or (peak is not None and peak >= 0.2)):
                    if at_gibbs is not None and at_gibbs >= 0.2:
                        record["volume_scan_warning"] = (
                            f"the equilibrium cell is nonmagnetic, but the volume "
                            f"the Gibbs curve selects at high temperature carries "
                            f"{at_gibbs:.3f} mu_B/atom (peak over all volumes "
                            f"{peak:.3f} mu_B/atom at V="
                            f"{scan['peak_volume_angstrom3']:.3f} A^3).  The "
                            "'nonmagnetic' verdict is equilibrium-only and must "
                            "not be read as a property of the phase at every "
                            "volume"
                        )
                    else:
                        record["volume_scan_warning"] = (
                            f"the equilibrium cell is nonmagnetic but volume "
                            f"{scan['peak_volume_index']} "
                            f"(V={scan['peak_volume_angstrom3']:.3f} A^3) carries "
                            f"{peak:.3f} mu_B/atom; the 'nonmagnetic' verdict is "
                            "equilibrium-only and must not be read as a property "
                            "of the phase at every volume"
                        )

        target = ROOT / "data" / "endpoints" / name / "magnetic-state.json"
        log.info("%-14s %-17s net=%+6.3f mean|m|=%.3f%s%s",
                 name, record["kind"], record["net_moment_muB"],
                 record["mean_abs_muB"],
                 (f" peak(any V)={record['volume_scan']['peak_abs_muB_any_volume']:.3f}"
                  if args.volume_scan
                  and record.get("volume_scan", {}).get("peak_abs_muB_any_volume") is not None
                  else ""),
                 " -> " + record["warning"] if "warning" in record else "")
        if not args.dry_run:
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_text(json.dumps(record, indent=2) + "\n")
            written += 1

    print(f"wrote {written} magnetic-state.json" if not args.dry_run
          else f"dry-run: {len(names) - len(missing)} readable")
    if missing:
        print(f"{len(missing)} without a readable EOS OUTCAR:")
        for item in missing:
            print(f"  {item}")
    if scan_missing:
        print(f"{len(scan_missing)} without a volume scan (skipped, not failed):")
        for item in scan_missing:
            print(f"  {item}")
    if scan_incomplete:
        print(f"{len(scan_incomplete)} with an incomplete volume scan:")
        for item in scan_incomplete:
            print(f"  {item}")
    return 0


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO, format="%(message)s")
    raise SystemExit(main())
