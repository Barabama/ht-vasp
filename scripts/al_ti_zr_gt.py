#!/usr/bin/env python
"""G(T) for the nine Al-Ti-Zr FCC_L1_2 endpoints.

A focused view of one ternary, for reading off curve quality by eye before any
of it goes near a TDB.  Everything is read from the archived
``*-dfpt-qha.json``; nothing is written outside ``data/diagnostics``.

Two panels, because the endpoint naming convention (``FCC-A-B-4`` means A on
the 1a corner site and B on the 3c face-centre sites) makes the two sublattice
directions physically different -- AlTi3 and TiAl3 are not the same compound
and should not share an axis of comparison by accident.
"""

from __future__ import annotations

import argparse
import glob
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "data" / "diagnostics" / "al-ti-zr"

ELEMENTS = ("Al", "Ti", "Zr")
ENDPOINTS = [f"FCC-{a}-{b}-4" for a in ELEMENTS for b in ELEMENTS]

#: Readable labels.  The 1a site is 1/4 of the atoms, so ``A-B-4`` is A B3.
LABELS = {f"FCC-{a}-{b}-4": f"{a}₁{B if (B := b) else ''}₃" for a in ELEMENTS for b in ELEMENTS}

COLOURS = {
    "FCC-Al-Al-4": "#1f77b4", "FCC-Al-Ti-4": "#ff7f0e", "FCC-Al-Zr-4": "#2ca02c",
    "FCC-Ti-Al-4": "#d62728", "FCC-Ti-Ti-4": "#9467bd", "FCC-Ti-Zr-4": "#8c564b",
    "FCC-Zr-Al-4": "#e377c2", "FCC-Zr-Ti-4": "#7f7f7f", "FCC-Zr-Zr-4": "#bcbd22",
}


def load(endpoint: str) -> dict | None:
    """Newest ok analysis that carries ``qha_applicability``."""

    candidates = (
        glob.glob(str(ROOT / f"data/endpoints/{endpoint}/dfpt-qhaflow/runs/*/{endpoint}-dfpt-qha.json"))
        + glob.glob(str(ROOT / f"data/remote/B5070/data/endpoints/{endpoint}/dfpt-qhaflow/runs/*/{endpoint}-dfpt-qha.json"))
    )
    best = None
    for path in candidates:
        try:
            payload = json.loads(Path(path).read_text())
        except Exception:
            continue
        if payload.get("ok") is not True:
            continue
        score = (1 if "qha_applicability" in payload else 0, Path(path).stat().st_mtime)
        if best is None or score > best[0]:
            best = (score, payload)
    return None if best is None else best[1]


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default=str(OUT / "GT-al-ti-zr.png"))
    args = ap.parse_args(argv)

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    loaded = {name: load(name) for name in ENDPOINTS}
    available = {n: p for n, p in loaded.items() if p is not None}

    fig, axes = plt.subplots(1, 2, figsize=(13.5, 6.0), sharey=True)
    # Left: the three that put Al on 1a.  Right: the other six.
    groups = (
        ("1a = Al   (Al on the corner site)", [n for n in ENDPOINTS if n.split("-")[1] == "Al"]),
        ("1a = Ti / Zr", [n for n in ENDPOINTS if n.split("-")[1] != "Al"]),
    )
    for ax, (title, members) in zip(axes, groups):
        for name in members:
            payload = available.get(name)
            if payload is None:
                ax.plot([], [], label=f"{name}  (no result)", linestyle=":")
                continue
            temperatures = payload["temperatures"]
            n_atoms = int(payload.get("n_atoms_cell") or 1)
            baseline = payload["gibbs_eV"][0]
            curve = [(g - baseline) * 1000.0 / n_atoms for g in payload["gibbs_eV"]]
            applicability = payload.get("qha_applicability", "?")
            style = "--" if applicability != "harmonic_QHA_applicable" else "-"
            ax.plot(temperatures, curve, color=COLOURS.get(name, "#333333"),
                    linestyle=style, linewidth=1.8,
                    label=f"{name}  [{applicability}]")
            # Mark the volume the argmin picks, so a reader can see whether the
            # curve crosses a volume step.
            volumes = payload["equilibrium_volume_angstrom3"]
            for t, v0, v1 in zip(temperatures[1:], volumes[:-1], volumes[1:]):
                if v0 != v1:
                    ax.axvline(t, color=COLOURS.get(name, "#333333"),
                               alpha=0.18, linewidth=0.8)
        ax.set_xlabel("T (K)")
        ax.set_title(title, fontsize=10)
        ax.grid(alpha=0.3)
        ax.legend(fontsize=7.5, loc="best")
    axes[0].set_ylabel("G(T) − G(0 K)   (meV/atom)")
    fig.suptitle("Al–Ti–Zr  FCC_L1₂  G(T)   —  solid = harmonic, dashed = soft mode, "
                 "faint vertical lines = volume switch", fontsize=10)
    fig.tight_layout()

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=160)
    plt.close(fig)
    print(f"wrote {out}")
    print(f"  {len(available)}/9 endpoints have a result")
    missing = [n for n in ENDPOINTS if n not in available]
    if missing:
        print(f"  no result: {', '.join(missing)}")
    for name in ENDPOINTS:
        payload = available.get(name)
        if payload is None:
            continue
        temperatures = payload["temperatures"]
        n_atoms = int(payload.get("n_atoms_cell") or 1)
        g1000 = (payload["gibbs_eV"][-1] - payload["gibbs_eV"][0]) * 1000 / n_atoms
        print(f"  {name:14} {payload.get('qha_applicability', '?'):32} "
              f"G(1000)−G(0) = {g1000:7.2f} meV/atom")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
