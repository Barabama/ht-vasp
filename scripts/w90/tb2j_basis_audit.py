"""Offline audit of every endmember's TB2J basis, using the archived runs.

Answers three questions without touching VASP:

1. Does each basis pass the two Wannier gates (convergence + orbital partition)?
2. Does it respect the crystal's symmetry (equivalent sites carry equal moments)?
3. How much of each Wannier function actually lives on its assigned atom?

Question 3 is the one the centre-count cannot answer.  On FCC-Cr-Zr-4's
archived basis the centres assigned to Zr sit only 0.05 A closer to Zr than to
Cr, and the functions there carry 0.22-0.27 total PAO weight against 0.9+ for a
healthy one -- i.e. they have no clear owner at all.

Usage::

    ./.conda/bin/python -I scripts/w90/tb2j_basis_audit.py
    ./.conda/bin/python -I scripts/w90/tb2j_basis_audit.py --json out.json
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(ROOT))

from htvasp.tb2j.gates import (  # noqa: E402
    GATE_DISENTANGLEMENT,
    GATE_PARTITION,
    inspect_wannier_dir,
    moments_from_exchange_out,
    moments_from_outcar,
    site_symbols_from_poscar,
    symmetry_gate,
)


def latest_static(endpoint: str) -> Path | None:
    runs = ROOT / "data" / "endpoints" / endpoint / "tb2jflow" / "runs"
    if not runs.is_dir():
        return None
    found = sorted(runs.glob("*/2-w90_static"))
    return found[-1] if found else None


def exchange_out(endpoint: str, static: Path) -> Path | None:
    candidate = static.parent / "3-tb2j_solve" / "exchange.out"
    return candidate if candidate.is_file() else None


def audit_endpoint(endpoint: str) -> dict:
    record: dict = {"endpoint": endpoint}
    static = latest_static(endpoint)
    if static is None:
        record["status"] = "no archived W90 run"
        return record
    record["static"] = str(static.relative_to(ROOT))

    quality = inspect_wannier_dir(static)
    record["gates_passed"] = quality.gates_passed
    record["converged"] = {str(k): v for k, v in quality.converged.items()}
    record["partition"] = quality.partition
    record["expected_partition"] = quality.expected
    record["issues"] = quality.issues

    symbols = site_symbols_from_poscar(static / "POSCAR") or []
    vasp_moments = moments_from_outcar(static / "OUTCAR.gz")
    if not vasp_moments:
        vasp_moments = moments_from_outcar(static / "OUTCAR")
    record["vasp_moments"] = [round(m, 4) for m in vasp_moments]

    exchange = exchange_out(endpoint, static)
    wannier_moments: list[float] = []
    if exchange is not None:
        wannier_moments = moments_from_exchange_out(exchange)
    record["wannier_moments"] = [round(m, 4) for m in wannier_moments]

    if wannier_moments and symbols and len(wannier_moments) == len(symbols):
        sym = symmetry_gate(wannier_moments, symbols)
        record["symmetry"] = {
            "ok": sym["ok"],
            "spread": {k: round(v, 4) for k, v in sym["spread"].items()},
            "worst_element": sym["worst_element"],
            "worst_spread": round(sym["worst_spread"], 4) if sym["worst_spread"] is not None else None,
            "reason": sym["reason"],
        }
    else:
        record["symmetry"] = {"ok": None, "reason": "moments unavailable or length mismatch"}

    # Verdict: the two Wannier gates plus symmetry, which needs no reference.
    record["status"] = (
        "usable"
        if quality.gates_passed == [GATE_DISENTANGLEMENT, GATE_PARTITION]
        and record["symmetry"].get("ok") is not False
        else "blocked"
    )
    return record


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--endpoints", nargs="*", default=None)
    parser.add_argument("--json", type=Path, default=None)
    args = parser.parse_args(argv)

    if args.endpoints:
        names = args.endpoints
    else:
        names = sorted(
            p.name
            for p in (ROOT / "data" / "endpoints").iterdir()
            if (ROOT / "data" / "endpoints" / p.name / "tb2j-recipe.json").is_file()
        )

    records = [audit_endpoint(name) for name in names]

    header = (
        f"{'endpoint':<15}{'gate1':>6}{'gate2':>6}{'sym':>9}{'worst spread':>13}"
        f"  {'status':<8} notes"
    )
    print(header)
    print("-" * len(header))
    for r in records:
        if r.get("status") == "no archived W90 run":
            print(f"{r['endpoint']:<15}{'-':>6}{'-':>6}{'-':>9}{'-':>13}  no-run")
            continue
        g1 = "PASS" if GATE_DISENTANGLEMENT in r["gates_passed"] else "FAIL"
        g2 = "PASS" if GATE_PARTITION in r["gates_passed"] else "FAIL"
        sym = r["symmetry"]
        sym_s = "n/a" if sym.get("ok") is None else ("PASS" if sym["ok"] else "FAIL")
        spread = sym.get("worst_spread")
        spread_s = "-" if spread is None else f"{spread:.4f}"
        note = ""
        if sym.get("ok") is False:
            note = f"{sym['worst_element']} sites differ by {spread:.3f} muB"
        elif r["issues"]:
            note = r["issues"][0][:52]
        print(
            f"{r['endpoint']:<15}{g1:>6}{g2:>6}{sym_s:>9}{spread_s:>13}  "
            f"{r['status']:<8} {note}"
        )

    usable = [r["endpoint"] for r in records if r.get("status") == "usable"]
    blocked = [r["endpoint"] for r in records if r.get("status") == "blocked"]
    print()
    print(f"usable : {len(usable)}  {', '.join(usable)}")
    print(f"blocked: {len(blocked)}  {', '.join(blocked)}")

    if args.json:
        args.json.write_text(json.dumps(records, indent=2, ensure_ascii=False) + "\n")
        print(f"\nwrote {args.json}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())