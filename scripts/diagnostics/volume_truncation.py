#!/usr/bin/env python
"""Quantify the "imaginary-mode truncation artifact" across the EOS grid.

Phonopy's thermal sum omits non-positive frequencies. This scanner flags a
large sampled F(V,T) decrease when the reported negative-frequency sample count
also decreases, and records where the grid minimum lies relative to the flag.
This co-occurrence does not prove a discontinuity or its cause.  A constant
mode count is not sufficient evidence of dynamical stability either.

The added mode-sample variability is an unweighted, tolerance-dependent mesh
diagnostic. It is not phonopy's weighted integrated-mode count. Neither
metric changes qha_applicability or determines production admission.

Data sources, both already archived (no VASP):

* per-volume ``F(V, T)``, ``volumes``, ``temperatures`` and
  ``mesh_diagnostics`` from ``<endpoint>-dfpt-qha.json``;
* the temperature-dependent equilibrium volume
  ``equilibrium_volume_angstrom3`` from the same file, which is the argmin of
  ``F(V,T)`` over the sampled grid -- i.e. which volume the high-temperature
  Gibbs curve actually sits on.

    ./.conda/bin/python scripts/diagnostics/volume_truncation.py
    ./.conda/bin/python scripts/diagnostics/volume_truncation.py --json out.json \
        --markdown out.md

The local tree and ``data/remote/*`` are both read; the newest ``ok=True``
analysis wins, matching every other reader in the repository.
"""

from __future__ import annotations

import argparse
import glob
import json
import math
import os
from pathlib import Path

from htvasp.dfpt_qha.stability import SOFT_FREQUENCY_TOL_THz

ROOT = Path(__file__).resolve().parent.parent.parent
POOL = Path("/nfs_ssd/tmp/legacy-qha-pool/stage0/pool_recipes.json")

#: A step this large, coinciding with a drop in the imaginary count, is what
#: this diagnostic looks for.  20 meV/atom is ~k_B T at 230 K: at 1000 K it is
#: a 2% correction to the thermal part, small enough that a real soft-mode
#: collapse (100+ meV/atom here) stands out and a smooth curve does not trip it.
STEP_MEV_PER_ATOM = 20.0
EV_TO_MEV = 1000.0
MODE_FRACTION_THRESHOLD = 0.05


def analysis_index() -> dict[str, tuple[float, Path, dict]]:
    """``endpoint -> (mtime, path, payload)`` for the newest ok analysis."""
    best: dict[str, tuple[float, Path, dict]] = {}
    for pattern in ("data/endpoints/*/dfpt-qhaflow/runs/*/*-dfpt-qha.json",
                    "data/remote/*/data/endpoints/*/dfpt-qhaflow/runs/*/*-dfpt-qha.json"):
        for path in glob.glob(str(ROOT / pattern)):
            try:
                payload = json.loads(Path(path).read_text())
            except (OSError, ValueError):
                continue
            if payload.get("ok") is not True:
                continue
            name = Path(path).name[: -len("-dfpt-qha.json")]
            stamp = os.path.getmtime(path)
            if name not in best or stamp > best[name][0]:
                best[name] = (stamp, Path(path), payload)
    return best


def temperature_index(temperatures: list[float], target: float) -> int | None:
    for i, value in enumerate(temperatures):
        if abs(float(value) - target) < 1e-6:
            return i
    return None


def _optional_nonnegative_int(value: object) -> int | None:
    """Return a finite, non-negative integer value, or ``None`` if malformed."""
    if isinstance(value, bool):
        return None
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    if not math.isfinite(number) or number < 0 or not number.is_integer():
        return None
    return int(number)


def _mesh_diagnostics_by_volume_position(payload: dict) -> dict[int, dict]:
    """Pair mesh diagnostics to sorted volume positions.

    ``analyze_dfpt_qha`` sorts ``per_volume`` by volume before emitting both
    ``volumes`` and ``mesh_diagnostics``.  The diagnostic record's ``index`` is
    the original spawn index, not the position in the sorted volume array.  A
    consumer must therefore use the list position for pairing and retain the
    record index only as provenance.
    """
    diagnostics: dict[int, dict] = {}
    raw = payload.get("mesh_diagnostics")
    if not isinstance(raw, list):
        return diagnostics
    volumes = [float(v) for v in payload.get("volumes") or []]
    explicit = any(isinstance(d, dict) and "volume_angstrom3" in d for d in raw)
    # Do not fall back to position after an explicit-volume pairing fails.
    if explicit:
        candidates = []
        for diagnostic in raw:
            if not isinstance(diagnostic, dict):
                continue
            try:
                volume = float(diagnostic.get("volume_angstrom3"))
            except (TypeError, ValueError):
                continue
            if math.isfinite(volume):
                candidates.append((volume, diagnostic))
        for position, volume in enumerate(volumes):
            matches = [d for v, d in candidates if abs(v - volume) <= 1e-6]
            if len(matches) == 1:
                diagnostics[position] = matches[0]
        return diagnostics

    # Legacy artifacts emitted these parallel arrays from the same sorted
    # records. A shortened/extra array has no safe positional pairing.
    if len(raw) != len(volumes):
        return diagnostics

    for position, diagnostic in enumerate(raw):
        if not isinstance(diagnostic, dict):
            continue
        diagnostics[position] = diagnostic
    return diagnostics


def _mesh_sample_estimate(
    volumes: list[float], diagnostics: dict[int, dict]
) -> tuple[list[int | None], list[int | None], list[int | None], dict]:
    """Build an unweighted mesh-sample estimate, not an integrated mode count.

    ``n_modes`` and ``n_mesh_imaginary_modes`` are unweighted counts over the
    irreducible-q-point frequency samples stored in the interpolated-mesh JSON.
    The stored imaginary count uses ``frequency < -SOFT_FREQUENCY_TOL_THz``;
    modes in ``[-tol, 0]`` are therefore not removed by this estimate even though
    phonopy's thermal-properties cutoff at zero excludes non-positive modes.
    The result is neither an exact unweighted positive-frequency count nor
    phonopy's q-weight integrated mode count ``sum(weight_q * n_positive(q))``.
    Missing or inconsistent records stay ``None`` rather than inventing a value.
    """
    n_mesh_imaginary_modes: list[int | None] = []
    n_modes: list[int | None] = []
    n_mesh_samples_after_soft_mode_filter: list[int | None] = []
    by_volume: list[dict] = []

    for index, volume in enumerate(volumes):
        diagnostic = diagnostics.get(index, {})
        total = _optional_nonnegative_int(diagnostic.get("n_modes"))
        imaginary = _optional_nonnegative_int(
            diagnostic.get("n_mesh_imaginary_modes")
        )
        after = None
        if total is not None and imaginary is not None and imaginary <= total:
            after = total - imaginary

        n_modes.append(total)
        n_mesh_imaginary_modes.append(imaginary)
        n_mesh_samples_after_soft_mode_filter.append(after)
        by_volume.append({
            "volume_rank": index,
            "source_index": diagnostic.get("index"),
            "volume_angstrom3": volume,
            "n_modes": total,
            "n_mesh_imaginary_modes": imaginary,
            "n_mesh_samples_after_soft_mode_filter": after,
        })

    valid = [value for value in n_mesh_samples_after_soft_mode_filter if value is not None]
    complete = bool(volumes) and len(valid) == len(volumes)
    minimum = min(valid) if complete else None
    maximum = max(valid) if complete else None
    delta = maximum - minimum if minimum is not None and maximum is not None else None
    fraction = (
        delta / maximum
        if delta is not None and maximum is not None and maximum > 0
        else None
    )
    estimate = {
        "scope": (
            "unweighted count over irreducible-q-point frequency samples on the "
            "interpolated mesh after the stored soft-mode threshold; diagnostic "
            "estimate only, not an exact positive-frequency count or phonopy's "
            "q-weight integrated mode count"
        ),
        "count_semantics": "unweighted_irreducible_qpoint_frequency_samples",
        "not_equivalent_to": "phonopy_q_weight_integrated_mode_count",
        "metric": "n_mesh_samples_after_soft_mode_filter",
        "formula": (
            "n_mesh_samples_after_soft_mode_filter = n_modes - "
            "n_mesh_imaginary_modes"
        ),
        "n_mesh_imaginary_modes_cutoff_THz": -SOFT_FREQUENCY_TOL_THz,
        "cutoff_source": "current writer convention; legacy JSON does not serialize tolerance",
        "nonpositive_samples_within_tolerance_may_remain": True,
        "by_volume": by_volume,
        "n_volumes_with_estimate": len(valid),
        "n_volumes_total": len(volumes),
        "complete": complete,
        "min": minimum,
        "max": maximum,
        "delta": delta,
        "fraction": fraction,
    }
    return n_mesh_imaginary_modes, n_modes, n_mesh_samples_after_soft_mode_filter, estimate


def scan(name: str, payload: dict, target_t: float,
         step_threshold: float = STEP_MEV_PER_ATOM) -> dict | None:
    volumes = [float(v) for v in payload.get("volumes") or []]
    temperatures = [float(t) for t in payload.get("temperatures") or []]
    free = payload.get("free_energies_eV") or payload.get("free_energies_eV_conditional")
    if not volumes or free is None or len(free) != len(volumes):
        return None
    i_t = temperature_index(temperatures, target_t)
    if i_t is None:
        return None
    n_atoms = int(payload.get("n_atoms_cell") or 1)
    f_curve = [row[i_t] * EV_TO_MEV / n_atoms for row in free]
    diagnostics = _mesh_diagnostics_by_volume_position(payload)
    ni, nm, n_after, mode_estimate = _mesh_sample_estimate(volumes, diagnostics)

    steps = []
    for k in range(len(volumes) - 1):
        delta = f_curve[k + 1] - f_curve[k]
        drop = (ni[k] is not None and ni[k + 1] is not None and ni[k + 1] < ni[k])
        steps.append({
            "from_volume": volumes[k],
            "to_volume": volumes[k + 1],
            "dF_meV_per_atom": delta,
            "n_imaginary_from": ni[k],
            "n_imaginary_to": ni[k + 1],
            "imaginary_dropped": drop,
            "flagged": delta <= -step_threshold and drop,
        })

    eq = payload.get("equilibrium_volume_angstrom3") or []
    eq_v = float(eq[i_t]) if i_t < len(eq) else None
    # The minimum uses E_static + F_vib + PV on the sampled grid. Flags only
    # describe its position relative to adjacent F_vib/count changes:
    # strict = immediately above a flag, loose = above any flag, stopped = below.
    # The legacy "entered_via" field is positional and does not establish cause.
    eq_index = None
    if eq_v is not None and volumes:
        eq_index = min(range(len(volumes)), key=lambda i: abs(volumes[i] - eq_v))
        if abs(volumes[eq_index] - eq_v) > 1e-6:
            eq_index = None
    strict: list[dict] = []
    loose: list[dict] = []
    stopped_before: list[dict] = []
    if eq_index is not None:
        for position, step in enumerate(steps):
            if not step["flagged"]:
                continue
            if eq_index >= position + 1:
                loose.append(step)
            if eq_index == position + 1:
                strict.append(step)
            if eq_index == position:
                stopped_before.append(step)

    return {
        "endpoint": name,
        "temperature_K": target_t,
        "n_atoms_cell": n_atoms,
        "volumes": volumes,
        "free_energy_meV_per_atom": f_curve,
        "n_imaginary": ni,
        "n_mesh_imaginary_modes": ni,
        "n_modes": nm,
        "n_mesh_samples_after_soft_mode_filter": n_after,
        "mesh_mode_count_estimate": mode_estimate,
        "imaginary_fraction": [None if (a is None or b in (None, 0)) else a / b
                               for a, b in zip(ni, nm)],
        "steps": steps,
        "n_flagged_steps": sum(1 for s in steps if s["flagged"]),
        "largest_drop_meV_per_atom": min((s["dF_meV_per_atom"] for s in steps),
                                         default=None),
        "equilibrium_volume_angstrom3_at_T": eq_v,
        "equilibrium_index": eq_index,
        # strict: the minimum is immediately above a flagged interval
        "equilibrium_entered_via_flagged_step": bool(strict),
        "entry_step": strict[0] if strict else None,
        # loose: any flagged step at or below the minimum
        "equilibrium_crosses_flagged_step": bool(loose),
        "n_flagged_steps_below_equilibrium": len(loose),
        # the flagged interval immediately above the minimum, if any
        "step_above_equilibrium": next(
            (s for position, s in enumerate(steps)
             if s["flagged"] and eq_index is not None and eq_index == position), None),
        "equilibrium_stops_before_flagged_step": bool(stopped_before) and not loose,
        "stopped_before_step": stopped_before[0] if stopped_before else None,
        "qha_applicability": payload.get("qha_applicability"),
    }


def summarize_mode_fraction(
    rows: list[dict], threshold: float = MODE_FRACTION_THRESHOLD
) -> dict:
    """Summarize mesh-estimated mode variability without changing applicability."""
    if not math.isfinite(threshold) or not 0 <= threshold <= 1:
        raise ValueError("mode fraction threshold must be finite and within [0, 1]")
    above_threshold: list[dict] = []
    n_with_estimate = 0
    for row in rows:
        estimate = row.get("mesh_mode_count_estimate") or {}
        fraction = estimate.get("fraction")
        if fraction is None:
            continue
        n_with_estimate += 1
        if fraction > threshold:
            above_threshold.append(row)

    by_applicability: dict[str, int] = {}
    for row in above_threshold:
        applicability = str(row.get("qha_applicability") or "unknown")
        by_applicability[applicability] = by_applicability.get(applicability, 0) + 1

    return {
        "mode_fraction_threshold": threshold,
        "mode_fraction_metric": (
            "(max-min)/max of n_mesh_samples_after_soft_mode_filter, where the "
            "count is an unweighted irreducible-q-point frequency-sample estimate "
            "using the stored soft-mode tolerance; it is not an exact positive-"
            "frequency count or phonopy's q-weight integrated mode count"
        ),
        "mesh_imaginary_count_cutoff_THz": -SOFT_FREQUENCY_TOL_THz,
        "n_endpoints_with_mode_fraction_estimate": n_with_estimate,
        "n_endpoints_mode_fraction_unavailable": len(rows) - n_with_estimate,
        "n_mode_fraction_above_threshold": len(above_threshold),
        "n_mode_fraction_above_threshold_by_applicability": dict(
            sorted(by_applicability.items())
        ),
        "mode_fraction_threshold_is_diagnostic_only": True,
    }


def _format_mode_estimate(row: dict, threshold: float | None) -> str:
    estimate = row.get("mesh_mode_count_estimate") or {}
    minimum = estimate.get("min")
    maximum = estimate.get("max")
    delta = estimate.get("delta")
    fraction = estimate.get("fraction")
    if minimum is None or maximum is None or delta is None:
        return "-"
    if fraction is None:
        text = f"{minimum}–{maximum} (Δ{delta}, fraction n/a)"
    else:
        text = f"{minimum}–{maximum} (Δ{delta}, {fraction:.1%})"
        if threshold is not None and fraction > threshold:
            return f"**{text}**"
    return text


def markdown_table(
    rows: list[dict],
    target_t: float,
    mode_fraction_threshold: float | None = None,
) -> str:
    lines = [
        f"# 虚频截断伪影扫描（F at {target_t:.0f} K）",
        "",
        "> 诊断，不是判据。模式样本 fraction 是无权不可约 q 点计数，经存档的 −1e−4 THz 软模容差筛选；"
        "容差内仍可能包括非正频率，因此不是严格正频计数或 phonopy 加权积分数。该结果不自动改变"
        " `qha_applicability`，也不单独否决端基。",
        "",
        "| 端基 | 体积数 | mesh 样本估计 min–max (Δ, fraction; 无权；阈值 −1e−4 THz) | 标记段数 | 最大 F 降 (meV/atom) | T 平衡体积 | 落入标记段(严) | 跨过任一段(宽) | 停在段前 | applicability |",
        "|---|---|---|---|---|---|---|---|---|---|",
    ]
    for row in sorted(rows, key=lambda r: (r["largest_drop_meV_per_atom"] or 0.0)):
        eq = row["equilibrium_volume_angstrom3_at_T"]
        lines.append(
            "| {endpoint} | {n} | {mode_estimate} | {flagged} | {drop:.1f} | {eq} | {enter} | {cross} | {stop} | {app} |".format(
                endpoint=row["endpoint"],
                n=len(row["volumes"]),
                mode_estimate=_format_mode_estimate(row, mode_fraction_threshold),
                flagged=row["n_flagged_steps"],
                drop=row["largest_drop_meV_per_atom"] if row["largest_drop_meV_per_atom"] is not None else float("nan"),
                eq=f"{eq:.2f}" if eq is not None else "-",
                enter="**yes**" if row["equilibrium_entered_via_flagged_step"] else "no",
                cross="**yes**" if row["equilibrium_crosses_flagged_step"] else "no",
                stop="yes" if row["equilibrium_stops_before_flagged_step"] else "no",
                app=row["qha_applicability"] or "-",
            ))
    return "\n".join(lines) + "\n"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--temperature", type=float, default=1000.0,
                    help="temperature at which to read F(V,T) (default 1000 K)")
    ap.add_argument("--step-mev-per-atom", type=float, default=STEP_MEV_PER_ATOM)
    ap.add_argument(
        "--mode-fraction-threshold",
        type=float,
        default=MODE_FRACTION_THRESHOLD,
        help=(
            "mesh diagnostic threshold for (max-min)/max of unweighted "
            "irreducible-q sample estimates after the stored soft-mode filter "
            "(default 0.05; does not alter applicability)"
        ),
    )
    ap.add_argument("--json", type=Path, default=None)
    ap.add_argument("--markdown", type=Path, default=None)
    args = ap.parse_args(argv)
    if not math.isfinite(args.mode_fraction_threshold) or not 0 <= args.mode_fraction_threshold <= 1:
        ap.error("--mode-fraction-threshold must be finite and within [0, 1]")
    global_step = args.step_mev_per_atom

    pool = set(json.loads(POOL.read_text())["endpoints"])
    index = analysis_index()
    rows = []
    skipped = []
    for name, (_, path, payload) in sorted(index.items()):
        result = scan(name, payload, args.temperature, global_step)
        if result is None:
            skipped.append(name)
            continue
        result["in_pool"] = name in pool
        result["analysis"] = str(path.relative_to(ROOT)) if str(path).startswith(str(ROOT)) else str(path)
        rows.append(result)

    flagged = [r for r in rows if r["n_flagged_steps"]]
    crossing = [r for r in rows if r["equilibrium_crosses_flagged_step"]]
    pool_rows = [r for r in rows if r["in_pool"]]
    noncr = [r for r in pool_rows if "Cr" not in r["endpoint"]]
    summary = {
        "temperature_K": args.temperature,
        "step_threshold_meV_per_atom": global_step,
        **summarize_mode_fraction(rows, args.mode_fraction_threshold),
        "n_endpoints_scanned": len(rows),
        "n_in_pool": len(pool_rows),
        "n_in_pool_63_no_Cr": len(noncr),
        "n_with_flagged_step": len(flagged),
        "n_with_flagged_step_in_pool": len([r for r in flagged if r["in_pool"]]),
        "n_with_flagged_step_no_Cr": len([r for r in flagged if r["in_pool"] and "Cr" not in r["endpoint"]]),
        "n_equilibrium_entered_via_flagged_step": len(
            [r for r in rows if r["equilibrium_entered_via_flagged_step"]]),
        "n_equilibrium_entered_via_flagged_step_in_pool": len(
            [r for r in pool_rows if r["equilibrium_entered_via_flagged_step"]]),
        "n_equilibrium_crosses_flagged_step_loose": len(crossing),
        "n_equilibrium_crosses_flagged_step_loose_in_pool": len(
            [r for r in crossing if r["in_pool"]]),
        "n_skipped_no_curve": len(skipped),
        "skipped": skipped,
        "caveat": ("F is phonopy's harmonic sum with imaginary modes dropped, not "
                   "imagined; flagged intervals indicate coincident sampled changes, "
                   "not proof of causality. This is a diagnostic and it "
                   "cannot see a soft mode the 12x12x12 mesh does not sample.  "
                   "Mesh mode fractions use unweighted irreducible-q-point "
                   "frequency samples after the stored soft-mode tolerance; "
                   "non-positive modes within that tolerance may remain in the "
                   "estimate. These are not phonopy q-weight integrated mode "
                   "counts, are diagnostic estimates, and do not alter "
                   "qha_applicability."),
    }
    payload = {"summary": summary, "endpoints": rows}
    if args.json:
        args.json.parent.mkdir(parents=True, exist_ok=True)
        args.json.write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n")
    if args.markdown:
        args.markdown.parent.mkdir(parents=True, exist_ok=True)
        args.markdown.write_text(markdown_table(
            rows, args.temperature, args.mode_fraction_threshold))

    print(json.dumps(summary, indent=2, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
