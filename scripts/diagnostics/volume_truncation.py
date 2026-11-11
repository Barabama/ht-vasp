#!/usr/bin/env python
"""Quantify the "imaginary-mode truncation artifact" across the EOS grid.

phonopy's thermal sum drops every mode with a negative frequency instead of
imagining it (``imaginary`` modes have no real oscillator).  At a volume where
the interpolated mesh shows many imaginary modes the free energy is therefore
missing those modes' entropy and zero-point energy, and F(V,T) steps down
discontinuously when the imaginary count collapses between two adjacent
volumes.  The quasi-harmonic step then minimises over a curve with a step in
it.

This is a **diagnostic, not a verdict**.  A large step says "do not trust the
QHA at this volume / this temperature"; it does not say the endpoint must be
discarded, because the exact commensurate q points can all be stable while the
interpolated mesh dips (that is the documented reason the mesh minimum is not a
gate -- see ``htvasp.dfpt_qha.qha``).  It also cannot see a soft mode the 12x12x12
mesh happens not to sample.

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
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent.parent
POOL = Path("/nfs_ssd/tmp/legacy-qha-pool/stage0/pool_recipes.json")

#: A step this large, coinciding with a drop in the imaginary count, is what
#: this diagnostic looks for.  20 meV/atom is ~k_B T at 230 K: at 1000 K it is
#: a 2% correction to the thermal part, small enough that a real soft-mode
#: collapse (100+ meV/atom here) stands out and a smooth curve does not trip it.
STEP_MEV_PER_ATOM = 20.0
EV_TO_MEV = 1000.0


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


def scan(name: str, payload: dict, target_t: float,
         step_threshold: float = STEP_MEV_PER_ATOM) -> dict | None:
    volumes = [float(v) for v in payload.get("volumes") or []]
    temperatures = [float(t) for t in payload.get("temperatures") or []]
    free = payload.get("free_energies_eV") or payload.get("free_energies_eV_conditional")
    diagnostics = {int(d.get("index")): d for d in payload.get("mesh_diagnostics") or []
                   if d.get("index") is not None}
    if not volumes or free is None or len(free) != len(volumes):
        return None
    i_t = temperature_index(temperatures, target_t)
    if i_t is None:
        return None
    n_atoms = int(payload.get("n_atoms_cell") or 1)
    f_curve = [row[i_t] * EV_TO_MEV / n_atoms for row in free]
    ni = [diagnostics.get(i, {}).get("n_mesh_imaginary_modes") for i in range(len(volumes))]
    nm = [diagnostics.get(i, {}).get("n_modes") for i in range(len(volumes))]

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
    # ``equilibrium_volume_angstrom3`` is the argmin of F(V,T) over the sampled
    # grid, so it is always exactly one of ``volumes``.  Two different questions
    # can be asked of that, and they give very different counts, so both are
    # reported and labelled:
    #
    # strict -- the segment *immediately below* the minimum is a flagged step.
    #   The minimiser fell through the discontinuity to land where it is; the
    #   G it reports there is one-sided and the step's entropy is the reason.
    # loose  -- any flagged step lies at or below the minimum.  The curve
    #   crossed some discontinuity somewhere on the way, which makes the
    #   absolute G suspect even when the local slope is fine.
    #
    # A minimum that sits exactly at the *lower* endpoint of a flagged segment
    # has NOT crossed it -- it stopped before the step -- and is reported
    # separately.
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
        "n_modes": nm,
        "imaginary_fraction": [None if (a is None or b in (None, 0)) else a / b
                               for a, b in zip(ni, nm)],
        "steps": steps,
        "n_flagged_steps": sum(1 for s in steps if s["flagged"]),
        "largest_drop_meV_per_atom": min((s["dF_meV_per_atom"] for s in steps),
                                         default=None),
        "equilibrium_volume_angstrom3_at_T": eq_v,
        "equilibrium_index": eq_index,
        # strict: the minimum was reached by falling through a discontinuity
        "equilibrium_entered_via_flagged_step": bool(strict),
        "entry_step": strict[0] if strict else None,
        # loose: any flagged step at or below the minimum
        "equilibrium_crosses_flagged_step": bool(loose),
        "n_flagged_steps_below_equilibrium": len(loose),
        # the discontinuity immediately above the minimum, if any
        "step_above_equilibrium": next(
            (s for position, s in enumerate(steps)
             if s["flagged"] and eq_index is not None and eq_index == position), None),
        "equilibrium_stops_before_flagged_step": bool(stopped_before) and not loose,
        "stopped_before_step": stopped_before[0] if stopped_before else None,
        "qha_applicability": payload.get("qha_applicability"),
    }


def markdown_table(rows: list[dict], target_t: float) -> str:
    lines = [
        f"# 虚频截断伪影扫描（F at {target_t:.0f} K）",
        "",
        "> 诊断，不是判据。标记只说明 QHA 在该体积/温度不可信，不自动否决端基。",
        "",
        "| 端基 | 体积数 | 标记段数 | 最大 F 降 (meV/atom) | T 平衡体积 | 落入标记段(严) | 跨过任一段(宽) | 停在段前 | applicability |",
        "|---|---|---|---|---|---|---|---|---|",
    ]
    for row in sorted(rows, key=lambda r: (r["largest_drop_meV_per_atom"] or 0.0)):
        eq = row["equilibrium_volume_angstrom3_at_T"]
        lines.append(
            "| {endpoint} | {n} | {flagged} | {drop:.1f} | {eq} | {enter} | {cross} | {stop} | {app} |".format(
                endpoint=row["endpoint"],
                n=len(row["volumes"]),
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
    ap.add_argument("--json", type=Path, default=None)
    ap.add_argument("--markdown", type=Path, default=None)
    args = ap.parse_args(argv)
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
                   "imagined; a step therefore means the thermal part is truncated "
                   "at that volume.  This is a diagnostic, not a verdict, and it "
                   "cannot see a soft mode the 12x12x12 mesh does not sample."),
    }
    payload = {"summary": summary, "endpoints": rows}
    if args.json:
        args.json.parent.mkdir(parents=True, exist_ok=True)
        args.json.write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n")
    if args.markdown:
        args.markdown.parent.mkdir(parents=True, exist_ok=True)
        args.markdown.write_text(markdown_table(rows, args.temperature))

    print(json.dumps(summary, indent=2, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
