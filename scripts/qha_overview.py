#!/usr/bin/env python
"""Build a quality overview of the 84-endpoint DFPT-QHA pool.

Answers one question -- are these G(T) curves usable -- without touching
em-tdb.  The pool's analysis files are ``*-dfpt-qha.json`` under a
``htvasp-dfpt-qha-analysis/v1`` schema, which em-tdb's ``fit`` cannot read: it
expects atomate2's ``QhaData`` (gibbs_temperature / free_energies /
deformation_energies...) and finds 0 of them here.  Reading the files direct
is both simpler and strictly more informative, because the atomate2 schema
carries no ``qha_applicability`` and no ``mesh_diagnostics`` -- and those two
are exactly what decides whether a curve is trustworthy.

Panel 1 (``--panel``): one row per endpoint -- the numbers that decide quality.
Panels 2 and 3 (``--curves``): G(T) and V(T) on one canvas per applicability
class.  ``--eos`` writes the per-endpoint E(V) fits, one PDF page each.

Everything here is read-only; output goes to ``data/diagnostics/qha-overview``.
"""

from __future__ import annotations

import argparse
import glob
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "data" / "diagnostics" / "qha-overview"

#: Order matters: it drives both the panel sort and the curve colours.
APPLICABILITY_ORDER = [
    "harmonic_QHA_applicable",
    "gamma_soft_mode",
    "finite_q_soft_mode",
    "incommensurate_soft_mode_suspected",
    "numerical_unresolved",
    "NO_RESULT",
]


def _best(paths: list[str]) -> dict | None:
    """Prefer an ok run that carries ``qha_applicability``, then the newest."""

    best = None
    for path in paths:
        try:
            payload = json.loads(Path(path).read_text())
        except Exception:
            continue
        if payload.get("ok") is not True:
            continue
        score = (1 if "qha_applicability" in payload else 0, Path(path).stat().st_mtime)
        if best is None or score > best[0]:
            best = (score, payload, path)
    return None if best is None else {"json": best[1], "path": best[2]}


def load_pool() -> dict[str, dict]:
    """Every endpoint in the manifest, with its authoritative analysis file."""

    manifest = [
        line.split("|")[1].strip()
        for line in (ROOT / "config/dfpt_qha_batches/MANIFEST.md").read_text().splitlines()
        if line.strip().startswith("| ") and "endpoint" not in line and "--" not in line
    ]
    names = [n for n in manifest if n]
    pool = {}
    for name in names:
        candidates = (
            glob.glob(str(ROOT / f"data/endpoints/{name}/dfpt-qhaflow/runs/*/{name}-dfpt-qha.json"))
            + glob.glob(str(ROOT / f"data/remote/B5070/data/endpoints/{name}/dfpt-qhaflow/runs/*/{name}-dfpt-qha.json"))
        )
        pool[name] = _best(candidates) or {"json": None, "path": None}
    return pool


def _mode_gap(payload: dict) -> dict | None:
    """The mode accounting that decides whether a QHA argmin is legitimate.

    phonopy silently drops non-positive frequencies when it integrates the
    vibrational free energy, so every volume's ``F_vib`` is a sum over a
    *different number of modes*.  ``argmin_V`` then compares truncated sums
    from different function spaces.

    Three numbers, because two conventions disagree and the difference is
    real:

    * ``sample_gap``   -- unweighted irreducible-q-point frequency samples,
      ``n_modes - n_mesh_imaginary_modes``.  This is what the archived JSON
      carries; it is a *sample* count, not phonopy's integrated-mode count.
    * ``sample_frac``  -- ``sample_gap`` over the largest surviving sample
      count.  Dividing by the full ``n_modes`` understates the gap: the
      denominator shrinks as modes are dropped.
    * `near_zero_risk` -- ``True`` when the archived counter and the thermal
      integrator use different cutoffs (``f < -1e-4 THz`` for the stored
      count vs ``f > 0`` for ``run_thermal_properties``), so frequencies in
      between are omitted by the integral without being counted as imaginary
      here.  ``scripts/p06_hf_ti_pretend_real.py`` recomputes the q-weighted
      truth from the force constants; this JSON cannot.
    """

    diagnostics = payload.get("mesh_diagnostics") or []
    if not diagnostics:
        return None
    surviving = [
        d.get("n_modes", 0) - d.get("n_mesh_imaginary_modes", 0)
        for d in diagnostics
        if "n_modes" in d
    ]
    if not surviving:
        return None
    gap = max(surviving) - min(surviving)
    denominator = max(surviving) or 1
    return {
        "sample_gap": gap,
        "sample_frac": gap / denominator,
        "near_zero_risk": any(
            (d.get("mesh_min_THz") is not None and d["mesh_min_THz"] < 0.0)
            for d in diagnostics
        ),
    }


def _worst_residual_mev(payload: dict) -> float | None:
    """Largest BM3 residual over temperatures, if a ``-vt`` companion exists."""

    vt = Path(str(payload.get("_path"))).with_name(
        Path(str(payload.get("_path"))).name.replace("-dfpt-qha.json", "-dfpt-qha-vt.json")
    )
    if not vt.is_file():
        return None
    try:
        checks = json.loads(vt.read_text()).get("checks") or {}
        value = checks.get("max_residual_meV_per_atom")
        return None if value is None else float(value)
    except Exception:
        return None


def build_rows(pool: dict[str, dict]) -> list[dict]:
    rows = []
    for name, entry in pool.items():
        payload = entry["json"]
        if payload is None:
            rows.append({"endpoint": name, "applicability": "NO_RESULT", "n_validated": 0})
            continue
        payload = dict(payload)
        payload["_path"] = entry["path"]
        diagnostics = payload.get("mesh_diagnostics") or []
        n_imag_max = max((d.get("n_mesh_imaginary_modes", 0) for d in diagnostics), default=0)
        n_modes = max((d.get("n_modes", 0) for d in diagnostics), default=0)
        volume_steps = sum(
            1
            for a, b in zip(
                payload["equilibrium_volume_angstrom3"][:-1],
                payload["equilibrium_volume_angstrom3"][1:],
            )
            if a != b
        )
        accounting = _mode_gap(payload) or {}
        rows.append(
            {
                "endpoint": name,
                "applicability": payload.get("qha_applicability", "NO_FIELD"),
                "n_validated": payload.get("n_validated", 0),
                "n_requested": payload.get("n_requested", 0),
                "n_atoms_cell": payload.get("n_atoms_cell"),
                "n_imag_max": n_imag_max,
                "n_modes": n_modes,
                "imag_frac": (n_imag_max / n_modes) if n_modes else None,
                "mode_gap": accounting.get("sample_gap"),
                "mode_frac": accounting.get("sample_frac"),
                "near_zero_risk": accounting.get("near_zero_risk"),
                "v0_inside": payload.get("v0_inside_sampled_window"),
                "volume_steps": volume_steps,
                "worst_residual_mev": _worst_residual_mev(payload),
                "b0_gpa": (payload.get("eos") or {}).get("B0_GPa"),
                "has_volume_scan": Path(
                    str(ROOT / f"data/endpoints/{name}/magnetic-state.json")
                ).is_file(),
            }
        )
    rows.sort(key=lambda r: (APPLICABILITY_ORDER.index(r["applicability"])
                             if r["applicability"] in APPLICABILITY_ORDER else 99,
                             r["endpoint"]))
    return rows


def write_panel(rows: list[dict]) -> Path:
    OUT.mkdir(parents=True, exist_ok=True)
    json_path = OUT / "quality_panel.json"
    json_path.write_text(json.dumps(rows, indent=2) + "\n")

    def fmt(value, spec="", dash="—"):
        return dash if value is None else format(value, spec)

    lines = [
        "# QHA 曲线质量面板（2026-11-12）",
        "",
        "**性质**：只读诊断。**不进下游**，不修改任何 `data/endpoints/` 文件。",
        "",
        "## 怎么读这张表",
        "",
        "| 列 | 含义 | 判据 |",
        "|---|---|---|",
        "| `applic` | `qha_applicability` | 只有 `harmonic_QHA_applicable` 是无条件可用 |",
        "| `imag` | 虚频数最大值（该端基最差的那个体积） | >0 即 phonopy 会静默跳过 |",
        "| `frac` | 虚频占全部模式的比例 | **>20% 说明丢了五分之一的声子** |",
        "| `mode_gap` | 无权 q 点频率样本的「参与积分样本数」max−min | **QHA argmin 合法性的关键**：>0 表示在不同函数空间里比大小 |",
        "| `mode_frac` | `mode_gap` / max(存活样本数) | 分母用**存活样本数**不是 `n_modes`；后者会低估 |",
        "| `nz` | 归档虚频计数与热积分 cutoff 不一致的风险 | 归档用 `f < −1e-4`，热积分用 `f > 0`，中间区间的近零负频被漏计 |",
        "| `dVsteps` | V(T) 台阶数（0–1000 K） | 台阶多说明体积选择在跳 |",
        "| `BM3res` | BM3 拟合最大残差 meV/atom | 只有 `-vt.json` 存在时才有 |",
        "| `V0in` | EOS 极小值是否在采样窗内 | False 时 V0 是扫描边界的伪影 |",
        "",
        "## 汇总",
        "",
    ]
    from collections import Counter

    counts = Counter(r["applicability"] for r in rows)
    for key in APPLICABILITY_ORDER:
        if counts.get(key):
            lines.append(f"- `{key}`：**{counts[key]}**")
    gapped = [r for r in rows if (r.get("mode_gap") or 0) > 0]
    above5 = [r for r in rows if (r.get("mode_frac") or 0) > 0.05]
    big = [r for r in rows if (r.get("imag_frac") or 0) > 0.20]
    outside = [r for r in rows if r.get("v0_inside") is False]
    lines += [
        f"- 有模式数跨体积差（`mode_gap > 0`）：**{len(gapped)}**",
        f"- `mode_frac > 5%`（建议门）：**{len(above5)}**",
        f"- 虚频占比 >20%：**{len(big)}**",
        f"- `V0` 在采样窗外：**{len(outside)}**",
        "",
        "## 逐端基",
        "",
        "| endpoint | applic | imag | frac | mode_gap | mode_frac | nz | dVsteps | BM3res | V0in |",
        "|---|---|---:|---:|---:|---:|---|---:|---:|---|",
    ]
    for r in rows:
        lines.append(
            f"| {r['endpoint']} | {r['applicability']} "
            f"| {fmt(r.get('n_imag_max'))} | {fmt(r.get('imag_frac'), '.1%')} "
            f"| {fmt(r.get('mode_gap'))} | {fmt(r.get('mode_frac'), '.1%')} "
            f"| {'!' if r.get('near_zero_risk') else ''} "
            f"| {fmt(r.get('volume_steps'))} "
            f"| {fmt(r.get('worst_residual_mev'), '.2f')} "
            f"| {fmt(r.get('v0_inside'))} |"
        )
    md_path = OUT / "quality_panel.md"
    md_path.write_text("\n".join(lines) + "\n")
    return md_path


#: Colours per applicability class.  The two "usable" classes share a hue
#: family so the eye separates them from the four that are conditional.
COLOURS = {
    "harmonic_QHA_applicable": "#1f77b4",
    "gamma_soft_mode": "#ff7f0e",
    "finite_q_soft_mode": "#d62728",
    "incommensurate_soft_mode_suspected": "#9467bd",
    "numerical_unresolved": "#7f7f7f",
    "NO_RESULT": "#c7c7c7",
}


def _curves(pool: dict[str, dict]) -> None:
    """G(T) and V(T), one canvas per panel, coloured by applicability."""

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    OUT.mkdir(parents=True, exist_ok=True)
    figures = {
        "GT": ("G(T)  —  eV per atom, referenced to its own G(0 K)", "gibbs_eV", None),
        "VT": ("V(T)  —  Å³ per atom", "equilibrium_volume_angstrom3", True),
    }
    for tag, (title, field, per_atom_volume) in figures.items():
        fig, ax = plt.subplots(figsize=(11, 7.5))
        drawn = {key: 0 for key in COLOURS}
        for name, entry in sorted(pool.items()):
            payload = entry["json"]
            if payload is None:
                continue
            applicability = payload.get("qha_applicability", "NO_FIELD")
            if applicability not in COLOURS:
                continue
            temperatures = payload["temperatures"]
            n_atoms = int(payload.get("n_atoms_cell") or 1)
            values = payload[field]
            if field == "gibbs_eV":
                # Referencing each curve to its own 0 K value keeps all 80 on
                # one axis; absolute DFT energies differ by hundreds of eV
                # between endpoints and would flatten every curve into the x
                # axis.
                baseline = values[0]
                plotted = [(v - baseline) * 1000.0 / n_atoms for v in values]
                unit = "meV/atom relative to G(0 K)"
            else:
                plotted = [v / n_atoms for v in values]
                unit = "Å³/atom"
            ax.plot(temperatures, plotted, color=COLOURS[applicability],
                    alpha=0.55, linewidth=1.0)
            drawn[applicability] += 1
        ax.set_xlabel("T (K)")
        ax.set_ylabel(unit)
        ax.set_title(title)
        handles = [
            plt.Line2D([], [], color=COLOURS[key], linewidth=2,
                       label=f"{key} ({drawn[key]})")
            for key in APPLICABILITY_ORDER
            if drawn.get(key)
        ]
        ax.legend(handles=handles, fontsize=8, loc="best")
        ax.grid(alpha=0.3)
        fig.tight_layout()
        fig.savefig(OUT / f"{tag}.png", dpi=150)
        plt.close(fig)
        print(f"wrote {OUT / f'{tag}.png'}")


def _eos(pool: dict[str, dict]) -> None:
    """One E(V) page per endpoint: sampled points and the BM3 fit through them."""

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    from htvasp.dfpt_qha.qha import birch_murnaghan_3rd, birch_murnaghan_3rd_energy

    OUT.mkdir(parents=True, exist_ok=True)
    usable = {n: e for n, e in pool.items() if e["json"] is not None}
    columns = 6
    rows_n = (len(usable) + columns - 1) // columns
    fig, axes = plt.subplots(rows_n, columns, figsize=(columns * 3.0, rows_n * 2.6))
    axes = np.atleast_1d(axes).ravel()
    for ax, (name, entry) in zip(axes, sorted(usable.items())):
        payload = entry["json"]
        volumes = np.asarray(payload["volumes"], dtype=float)
        n_atoms = int(payload.get("n_atoms_cell") or 1)
        energies = np.asarray(payload["static_energies_eV"], dtype=float) / n_atoms
        try:
            fit = birch_murnaghan_3rd(volumes, np.asarray(payload["static_energies_eV"], float))
            grid = np.linspace(volumes.min(), volumes.max(), 120)
            model = birch_murnaghan_3rd_energy(
                grid, fit["E0_eV"], fit["B0_GPa"], fit["B0prime"], fit["V0_angstrom3"]
            ) / n_atoms
            ax.plot(grid, model, color="#1f77b4", linewidth=1.0)
        except Exception:
            pass
        applicability = payload.get("qha_applicability", "NO_FIELD")
        ax.plot(volumes, energies, "o", markersize=2.5,
                color=COLOURS.get(applicability, "#333333"))
        ax.set_title(name.replace("-", " "), fontsize=6.5)
        ax.tick_params(labelsize=5)
        residual = (energies.max() - energies.min()) * 1000
        ax.set_ylim(energies.min() - 0.15 * (energies.max() - energies.min()),
                    energies.max() + 0.05 * (energies.max() - energies.min()))
        ax.set_ylabel("E (eV/atom)", fontsize=5.5)
    for ax in axes[len(usable):]:
        ax.axis("off")
    fig.suptitle("E(V) per endpoint: points = sampled volumes, line = BM3 fit", fontsize=10)
    fig.tight_layout()
    fig.savefig(OUT / "EOS.png", dpi=150)
    plt.close(fig)
    print(f"wrote {OUT / 'EOS.png'}")


def _mode_gap_figure(rows: list[dict]) -> None:
    """The two plots that make the truncation problem visible."""

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    OUT.mkdir(parents=True, exist_ok=True)
    keys = [k for k in APPLICABILITY_ORDER if any(r["applicability"] == k for r in rows)]
    fig, axes = plt.subplots(1, 2, figsize=(13, 5.5))

    for index, key in enumerate(keys):
        gaps = [(r.get("mode_gap") or 0) for r in rows if r["applicability"] == key]
        axes[0].scatter([index] * len(gaps), gaps, s=18, alpha=0.6,
                        color=COLOURS[key])
    axes[0].set_xticks(range(len(keys)))
    axes[0].set_xticklabels([k.replace("_soft_mode", "").replace("_QHA_applicable", "")
                             .replace("incommensurate", "incomm")
                             .replace("susppected", "susp") for k in keys],
                            rotation=25, fontsize=8, ha="right")
    axes[0].set_ylabel("mode gap  (max - min of modes integrated)")
    axes[0].set_title("Mode-count gap per endpoint, by applicability label")
    axes[0].axhline(0, color="k", lw=0.6, ls="--")
    axes[0].grid(alpha=0.3)

    for key in keys:
        xs = [(r.get("imag_frac") or 0) * 100 for r in rows if r["applicability"] == key]
        ys = [(r.get("mode_gap") or 0) for r in rows if r["applicability"] == key]
        if xs:
            axes[1].scatter(xs, ys, s=18, alpha=0.6, label=key, color=COLOURS[key])
    axes[1].set_xlabel("imaginary-mode fraction (%)")
    axes[1].set_ylabel("mode gap")
    axes[1].set_title("Truncation severity: imaginary fraction vs mode gap")
    axes[1].legend(fontsize=6.5)
    axes[1].grid(alpha=0.3)

    fig.tight_layout()
    fig.savefig(OUT / "mode_gap.png", dpi=150)
    plt.close(fig)
    print(f"wrote {OUT / 'mode_gap.png'}")


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--panel", action="store_true", help="write the quality table")
    ap.add_argument("--curves", action="store_true", help="write G(T) and V(T) panels")
    ap.add_argument("--eos", action="store_true", help="write per-endpoint E(V) fits")
    ap.add_argument("--gap", action="store_true", help="write the mode-gap diagnostic")
    args = ap.parse_args(argv)
    pool = load_pool()
    rows = build_rows(pool)
    if args.panel or not any((args.curves, args.eos, args.gap)):
        path = write_panel(rows)
        print(f"wrote {path}")
        print(f"  {len(rows)} endpoints, "
              f"{sum(1 for r in rows if r['applicability'] != 'NO_RESULT')} with a result")
    if args.curves:
        _curves(pool)
    if args.eos:
        _eos(pool)
    if args.gap:
        _mode_gap_figure(rows)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
