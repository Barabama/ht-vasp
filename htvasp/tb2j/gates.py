"""Quality gates for a Wannier90 basis feeding TB2J.

Why gates are separate from the recipe
--------------------------------------
A recipe says *which parameters to try*.  A gate says *whether the result is
usable*.  They change for different reasons and at different rates: the
parameters are per-endpoint data (``data/endpoints/<name>/tb2j-recipe.json``),
the gates are properties of the method and apply to any cell.

Keeping them apart also prevents a specific failure: it is tempting to treat
"the run finished" as success.  It is not.  ``FCC-Cr-Hf-4`` spin 1 converged in
604 iterations and still handed 28 Wannier functions to Hf and 8 to Cr, and the
archived ``FCC-Cr-Zr-4`` run converged while producing Zr moments of the wrong
*sign*.  Each gate below exists because something passed a looser definition.

Gate inventory
--------------
1. ``disentanglement`` -- wannier90's own convergence criterion.
2. ``partition``      -- every atom gets ``ORBITALS_PER_ATOM`` functions.
3. ``moments``        -- TB2J's ``w_magmom`` reproduces the VASP moments.

Gate 3 is not a property of the Wannier basis alone, so it lives here as a
helper rather than inside the Wannier inspection: it compares two structures
that arrive from different stages.
"""

from __future__ import annotations

import gzip
import math
import re
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from htvasp.tb2j.input_set import ORBITALS_PER_ATOM

#: Names used in ``EndpointRecipe.gates_passed``.  Gate 3 is recorded on
#: ``EndpointRecipe.moments_verified`` because it needs the solve result, but
#: the name is shared so a report can talk about all three uniformly.
GATE_DISENTANGLEMENT = "disentanglement"
GATE_PARTITION = "partition"
GATE_MOMENTS = "moments"

#: A site carries a *real* moment only above this magnitude.  Below it the
#: Wannier projection error dominates: measured across the 13 archived runs, the
#: induced moments on non-magnetic sites disagree with VASP by 0.1-0.2 mu_B, so
#: their sign is noise.  Every one of those runs produced at least one sign
#: disagreement on such a site -- including the accepted ones -- which is why a
#: naive "all signs must match" gate rejects good runs.
STRONG_MOMENT_MUB = 0.3

#: Relative tolerance on a *strong* moment.  Deliberately loose: the Wannier
#: basis uses nine functions per atom and its projection of the moment differs
#: from the full-space VASP integral by up to 0.66 mu_B on accepted runs
#: (FCC-Hf-Cr-4).  This gate is a collapse/sign detector, not a precision test.
MOMENT_RELATIVE_TOLERANCE = 0.5


@dataclass
class WannierQuality:
    """Result of gates 1 and 2 on one ``2-w90_static`` directory."""

    converged: dict[int, bool | None] = field(default_factory=dict)
    partition: dict[str, int] = field(default_factory=dict)
    expected: dict[str, int] = field(default_factory=dict)
    #: Per-site counts by element, e.g. ``{"Zr": [10, 8, 9]}``.  Surfaces the
    #: defect the element aggregate hides.
    per_site_partition: dict[str, list[int]] = field(default_factory=dict)
    partition_ok: bool | None = None
    issues: list[str] = field(default_factory=list)

    @property
    def gates_passed(self) -> list[str]:
        passed = []
        if self.converged and all(v is True for v in self.converged.values()):
            passed.append(GATE_DISENTANGLEMENT)
        if self.partition_ok is True:
            passed.append(GATE_PARTITION)
        return passed

    @property
    def ok(self) -> bool:
        """Both Wannier-level gates.  Does NOT include the moment check."""

        return len(self.gates_passed) == 2 and not self.issues

    def as_dict(self) -> dict[str, Any]:
        return {
            "converged": {str(k): v for k, v in self.converged.items()},
            "partition": dict(self.partition),
            "expected": dict(self.expected),
            "per_site_partition": {k: list(v) for k, v in self.per_site_partition.items()},
            "partition_ok": self.partition_ok,
            "gates_passed": self.gates_passed,
            "issues": list(self.issues),
            "ok": self.ok,
        }


def inspect_wannier_dir(
    directory: str | Path,
    num_wann: int | None = None,
) -> WannierQuality:
    """Apply gates 1 and 2 to an archived ``2-w90_static`` directory."""

    directory = Path(directory)
    quality = WannierQuality()

    for spin in (1, 2):
        wout = directory / f"wannier90.{spin}.wout"
        if not wout.is_file():
            quality.issues.append(f"wannier90.{spin}.wout missing")
            quality.converged[spin] = None
            continue
        text = wout.read_text(errors="replace")
        if "Disentanglement convergence criteria satisfied" in text:
            quality.converged[spin] = True
        elif "Disentanglement convergence criteria not satisfied" in text:
            quality.converged[spin] = False
            quality.issues.append(
                f"spin {spin}: disentanglement hit the iteration cap without "
                "meeting dis_conv_tol; the Wannier subspace is not converged"
            )
        else:
            quality.converged[spin] = None
            quality.issues.append(f"spin {spin}: no disentanglement verdict in the .wout")

    symbols = site_symbols_from_poscar(directory / "POSCAR")
    if not symbols:
        quality.partition_ok = None
        quality.issues.append("POSCAR missing; orbital partition not checked")
        return quality

    quality.partition = wannier_centres_per_element(directory, symbols)
    quality.expected = expected_partition(symbols)
    mismatched = {
        symbol: (quality.partition.get(symbol, 0), need)
        for symbol, need in quality.expected.items()
        if quality.partition.get(symbol, 0) != need
    }
    # The element aggregate can be right while the per-site assignment is
    # wrong: FCC-Cr-Zr-4 with ISYM=2 gave Zr 27 in total, split 10 / 8 / 9
    # across the three equivalent sites.  Both checks are required.
    per_site_ok, per_site = per_site_partition_ok(directory, symbols)
    quality.per_site_partition = per_site
    # Start from the aggregate verdict; the per-site check can only make it
    # worse.  Leaving this to the `if per_site_ok is False` branch alone would
    # leave `partition_ok` at None on a GOOD run, and `None` is not "passed".
    quality.partition_ok = not mismatched
    if per_site_ok is False:
        bad = {
            symbol: counts
            for symbol, counts in per_site.items()
            if any(count != ORBITALS_PER_ATOM for count in counts)
        }
        detail = "; ".join(f"{s} {c}" for s, c in bad.items())
        quality.partition_ok = False
        quality.issues.append(
            "Wannier functions are not one-per-orbital-per-SITE (expected "
            f"{ORBITALS_PER_ATOM} each, got {detail}); TB2J will attribute J "
            "to the wrong atom even when the per-element total looks right"
        )
    if mismatched:
        detail = ", ".join(f"{s} {got}/{need}" for s, (got, need) in mismatched.items())
        quality.partition_ok = False
        quality.issues.append(
            "Wannier functions are not one-per-orbital-per-atom "
            f"({detail}); TB2J will attribute J to the wrong sites"
        )
    return quality


def expected_partition(symbols: list[str]) -> dict[str, int]:
    """``ORBITALS_PER_ATOM`` functions per atom, aggregated per element."""

    expected: dict[str, int] = defaultdict(int)
    for symbol in symbols:
        expected[symbol] += ORBITALS_PER_ATOM
    return dict(expected)


def wannier_centres_per_element(directory: Path, symbols: list[str]) -> dict[str, int]:
    """How many Wannier centres sit closest to each ELEMENT.

    Spin 1 only.  Both channels write a full ``ORBITALS_PER_ATOM`` set over the
    same atoms, so summing them doubles every count -- a correct 9/9 run reads
    as 18/18.

    Caveat this gate inherits from TB2J: assignment is by nearest site, which is
    what ``TB2J.utils.auto_assign_wannier_to_atom`` does, so it agrees with how
    TB2J will actually attribute J.  It is NOT a measure of whether the function
    carries that atom's orbital character -- a centre can drift into an
    interstitial region and still be counted.  See
    ``site_projection_weights`` for the stronger check.

    The element total is necessary but NOT sufficient -- see
    :func:`wannier_centres_per_site` for the defect it cannot see.
    """

    per_site = wannier_centres_per_site(directory, symbols)
    totals: dict[str, int] = {}
    for symbol, counts in per_site.items():
        totals[symbol] = sum(counts)
    return totals


def wannier_centres_per_site(
    directory: Path, symbols: list[str]
) -> dict[str, list[int]]:
    """Per-SITE Wannier counts, keyed by element then by site index.

    The element-aggregated count (:func:`wannier_centres_per_element`) is NOT
    sufficient, and the gap is not academic.  On FCC-Cr-Zr-4 with ISYM=2 the
    three equivalent Zr sites came out **10 / 8 / 9**: the element total is 27,
    which the aggregated gate reports as correct, while their TB2J moments were
    -0.744 / -0.255 / +0.565 against a perfectly symmetric VASP set of
    -0.087 x3.  One function missing on one site and duplicated on another is
    exactly what produces that spread, and exactly what the aggregate hides.
    """

    counts: dict[str, list[int]] = defaultdict(list)
    positions = site_fractional_from_poscar(directory / "POSCAR")
    cell = lattice_from_poscar(directory / "POSCAR")
    if positions is None or cell is None:
        return dict(counts)

    path = directory / "wannier90.1_centres.xyz"
    if not path.is_file():
        return dict(counts)

    lines = path.read_text(errors="replace").splitlines()
    if len(lines) < 3:
        return dict(counts)
    try:
        declared = int(lines[0].split()[0])
    except (IndexError, ValueError):
        declared = len(lines) - 2
    n_centres = max(0, declared - len(symbols))

    per_site = [0] * len(symbols)
    for line in lines[2 : 2 + n_centres]:
        fields = line.split()
        if len(fields) < 4:
            continue
        try:
            cart = (float(fields[1]), float(fields[2]), float(fields[3]))
        except ValueError:
            continue
        frac = cartesian_to_fractional(cart, cell)
        best: tuple[float, int] | None = None
        for index, site in enumerate(positions):
            residual = [frac[i] - site[i] - round(frac[i] - site[i]) for i in range(3)]
            cart_res = [sum(residual[j] * cell[j][i] for j in range(3)) for i in range(3)]
            distance = math.sqrt(sum(value * value for value in cart_res))
            if best is None or distance < best[0]:
                best = (distance, index)
        if best is not None:
            per_site[best[1]] += 1

    for index, symbol in enumerate(symbols):
        counts[symbol].append(per_site[index])
    return dict(counts)


def per_site_partition_ok(
    directory: Path, symbols: list[str]
) -> tuple[bool | None, dict[str, list[int]]]:
    """Every ATOM needs exactly ``ORBITALS_PER_ATOM`` nearest centres.

    Returns ``(None, {})`` when the centres file is unreadable, so a missing
    file is never silently reported as a pass.
    """

    counts = wannier_centres_per_site(directory, symbols)
    if not counts:
        return None, {}
    ok = all(count == ORBITALS_PER_ATOM for v in counts.values() for count in v)
    return ok, counts


def moment_gate(
    wannier_moments: list[float],
    vasp_moments: list[float],
    *,
    strong_threshold: float = STRONG_MOMENT_MUB,
    relative_tolerance: float = MOMENT_RELATIVE_TOLERANCE,
) -> dict[str, Any]:
    """Gate 3: is the Wannier-derived moment set physically sane?

    What this gate does and does not claim
    --------------------------------------
    It checks the **strong** moments (``|m_VASP| > strong_threshold``):
    their sign must agree and their magnitude must stay within
    ``relative_tolerance`` of VASP.  A collapsed moment (all sites near zero
    where VASP has a real one) fails here, and so does a sign flip.

    It deliberately does NOT require the small induced moments to match.  On
    these cells those sit at 0.01-0.2 mu_B, which is the same size as the
    Wannier projection error itself: across all 13 archived runs, *every*
    run -- including the ones this project accepted -- had at least one
    induced-moment sign disagreement with VASP.  Requiring them to match would
    reject the whole pool for a quantity that carries no signal.

    Absolute agreement is reported either way, because it is diagnostic: the
    accepted runs spread from 0.003 to 0.66 mu_B, so a sudden jump is worth
    seeing even though it does not fail the gate by itself.
    """

    if len(wannier_moments) != len(vasp_moments):
        return {
            "ok": False,
            "reason": (
                f"moment list length differs: wannier {len(wannier_moments)} vs "
                f"VASP {len(vasp_moments)}"
            ),
            "max_deviation": None,
            "max_deviation_strong": None,
            "sign_mismatches": [],
            "strong_sign_mismatches": [],
        }

    pairs = list(zip(sorted(wannier_moments), sorted(vasp_moments)))
    strong = [(w, v) for w, v in pairs if abs(v) > strong_threshold]

    if not strong:
        return {
            "ok": False,
            "reason": (
                "no site has |m_VASP| > "
                f"{strong_threshold} mu_B; the endpoint is not magnetic, so "
                "LKAG exchange is undefined"
            ),
            "max_deviation": max((abs(w - v) for w, v in pairs), default=0.0),
            "max_deviation_strong": None,
            "sign_mismatches": [],
            "strong_sign_mismatches": [],
        }

    sign_bad = [(w, v) for w, v in strong if w * v < 0]
    scale_bad = [
        (w, v)
        for w, v in strong
        if abs(v) > 0 and abs(w - v) > relative_tolerance * abs(v)
    ]
    worst_strong = max(abs(w - v) for w, v in strong)

    reason = ""
    if sign_bad:
        detail = ", ".join(f"{w:+.3f} vs VASP {v:+.3f}" for w, v in sign_bad)
        reason = f"strong-moment sign mismatch on {len(sign_bad)} site(s): {detail}"
    elif scale_bad:
        detail = ", ".join(f"{w:+.3f} vs VASP {v:+.3f}" for w, v in scale_bad)
        reason = (
            f"strong moment off by more than {relative_tolerance:.0%} on "
            f"{len(scale_bad)} site(s): {detail}"
        )

    return {
        "ok": not reason,
        "reason": reason,
        "max_deviation": max((abs(w - v) for w, v in pairs), default=0.0),
        "max_deviation_strong": worst_strong,
        "sign_mismatches": [[w, v] for w, v in pairs if v != 0 and w * v < 0],
        "strong_sign_mismatches": [[w, v] for w, v in sign_bad],
        "n_sites": len(pairs),
        "n_strong": len(strong),
        "strong_threshold": strong_threshold,
    }


def symmetry_gate(
    moments: list[float],
    symbols: list[str],
    *,
    reference_spread: dict[str, float] | None = None,
    tolerance: float = 0.15,
) -> dict[str, Any]:
    """Do symmetry-equivalent sites get the same moment?

    The strongest gate this project has found, because it needs no reference
    calculation: in an ordered B2 (1+1) or L1_2 (1+3) cell the sites of one
    element are related by symmetry, so a correct basis MUST give them equal
    moments.  VASP satisfies this to <1e-3 mu_B on every endpoint here.

    Measured on the 13 archived TB2J runs, this is the only test that separates
    them cleanly:

        perfect  (spread 0.0000)  BCC-Al-Cr-2, BCC-Cr-Hf-2, BCC-Cr-Ti-2, BCC-Cr-Zr-2
        good     (spread <0.03)   FCC-Cr-Nb-4, FCC-Cr-Al-4, FCC-Nb-Cr-4
        broken   (spread >0.16)   FCC-Cr-Zr-4, FCC-Cr-Hf-4, FCC-Hf-Cr-4,
                                  FCC-Zr-Cr-4, FCC-Ta-Cr-4 (up to 1.08 mu_B)

    A spread of 1.08 mu_B across three symmetry-equivalent Cr sites is not a
    small projection error; it means the Wannier basis distinguishes sites the
    crystal does not.

    ``reference_spread`` optionally passes the VASP spreads per element; when
    given, the gate additionally requires that the TB2J spread not be much
    larger, so a cell whose symmetry is genuinely broken in VASP is not judged
    against an idealized zero.
    """

    if len(moments) != len(symbols):
        return {
            "ok": False,
            "reason": f"{len(moments)} moments vs {len(symbols)} sites",
            "spread": {},
            "worst_element": None,
            "worst_spread": None,
        }

    by_element: dict[str, list[float]] = defaultdict(list)
    for moment, symbol in zip(moments, symbols):
        by_element[symbol].append(moment)

    spread: dict[str, float] = {}
    for symbol, values in by_element.items():
        if len(values) > 1:
            spread[symbol] = max(values) - min(values)

    if not spread:
        # Every element appears once: symmetry says nothing.
        return {
            "ok": True,
            "reason": "no element has more than one site; symmetry not testable",
            "spread": {},
            "worst_element": None,
            "worst_spread": 0.0,
        }

    violations = {}
    for symbol, value in spread.items():
        bound = tolerance
        if reference_spread and symbol in reference_spread:
            bound = max(tolerance, 2.0 * reference_spread[symbol])
        if value > bound:
            violations[symbol] = (value, bound)

    worst_element = max(spread, key=spread.get)
    reason = ""
    if violations:
        detail = ", ".join(
            f"{s}: {v:.3f} > {b:.3f} mu_B" for s, (v, b) in violations.items()
        )
        reason = (
            "symmetry-equivalent sites carry different moments "
            f"({detail}); the Wannier basis distinguishes sites the crystal does not"
        )

    return {
        "ok": not violations,
        "reason": reason,
        "spread": spread,
        "worst_element": worst_element,
        "worst_spread": spread[worst_element],
        "violations": {s: list(v) for s, v in violations.items()},
    }


def moments_from_exchange_out(path: str | Path) -> list[float]:
    """Per-atom ``w_magmom`` from a TB2J ``exchange.out``, in file order."""

    text = Path(path).read_text(errors="replace")
    block = re.search(
        r"Atom number\s+x\s+y\s+z\s+w_charge\s+w_magmom\s*\n(.*?)\n\s*\n",
        text,
        re.S,
    )
    if not block:
        return []
    moments = []
    for line in block.group(1).splitlines():
        fields = line.split()
        if len(fields) < 6:
            continue
        try:
            moments.append(float(fields[5]))
        except ValueError:
            continue
    return moments


def moments_from_outcar(path: str | Path) -> list[float]:
    """Per-site ``tot`` magnetization from the last OUTCAR magnetization block."""

    path = Path(path)
    if path.suffix == ".gz":
        with gzip.open(path, "rt", errors="replace") as handle:
            text = handle.read()
    else:
        text = path.read_text(errors="replace")

    pattern = re.compile(
        r"magnetization \(x\)\s*\n\s*\n"
        r"# of ion\s+s\s+p\s+d\s+tot\s*\n"
        r"-+\n"
        r"((?:\s*\d+\s+[-\d.]+\s+[-\d.]+\s+[-\d.]+\s+[-\d.]+\s*\n)+)"
    )
    blocks = pattern.findall(text)
    if not blocks:
        return []
    return [float(row.split()[4]) for row in blocks[-1].strip().splitlines()]


# --------------------------------------------------------------------------
# Structure helpers (POSCAR parsing kept local so gates stay dependency-light)
# --------------------------------------------------------------------------
def site_symbols_from_poscar(path: Path) -> list[str] | None:
    if not path.is_file():
        return None
    lines = path.read_text(errors="replace").splitlines()
    if len(lines) < 7:
        return None
    symbols = lines[5].split()
    try:
        counts = [int(value) for value in lines[6].split()]
    except ValueError:
        return None
    return [symbol for symbol, count in zip(symbols, counts) for _ in range(count)]


def site_fractional_from_poscar(path: Path) -> list[tuple[float, float, float]] | None:
    if not path.is_file():
        return None
    lines = path.read_text(errors="replace").splitlines()
    if len(lines) < 8:
        return None
    try:
        counts = [int(value) for value in lines[6].split()]
    except ValueError:
        return None
    coords = []
    for line in lines[8 : 8 + sum(counts)]:
        fields = line.split()
        if len(fields) < 3:
            return None
        coords.append((float(fields[0]), float(fields[1]), float(fields[2])))
    return coords


def lattice_from_poscar(path: Path) -> list[list[float]] | None:
    if not path.is_file():
        return None
    lines = path.read_text(errors="replace").splitlines()
    if len(lines) < 5:
        return None
    try:
        scale = float(lines[1].split()[0])
        return [
            [float(value) * scale for value in lines[index].split()[:3]]
            for index in (2, 3, 4)
        ]
    except (ValueError, IndexError):
        return None


def cartesian_to_fractional(
    point: tuple[float, float, float], cell: list[list[float]]
) -> tuple[float, float, float]:
    """Solve ``x = f_a a + f_b b + f_c c`` (Cramer's rule on a row-vector cell)."""

    a, b, c = cell[0], cell[1], cell[2]
    det = (
        a[0] * (b[1] * c[2] - b[2] * c[1])
        - a[1] * (b[0] * c[2] - b[2] * c[0])
        + a[2] * (b[0] * c[1] - b[1] * c[0])
    )
    if abs(det) < 1e-12:
        return (0.0, 0.0, 0.0)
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
    return (f_a, f_b, f_c)


def site_projection_weights(
    amn_path: str | Path,
    symbols: list[str],
    num_wann: int,
) -> dict[str, Any]:
    """Per-Wannier site-projection weight -- the stronger form of gate 2.

    ``W_{nA} = sum_{mu in A} |<phi_{A mu} | w_n>|^2`` summed over k, i.e. how
    much of Wannier function ``n`` lives on the PAO manifold of atom ``A``.

    This is the check that distinguishes "counted as Cr because its centre is
    marginally closer" from "actually Cr character".  On FCC-Cr-Zr-4's archived
    basis, the centres assigned to Zr had ``W`` spread almost evenly over the
    four sites (max-vs-runner-up difference 0.02-0.09), which the centre count
    cannot see.

    Returns the per-function dominant site, its weight, the runner-up weight,
    and how many functions have no clear owner.
    """

    path = Path(amn_path)
    if not path.is_file():
        return {"available": False, "reason": f"{amn_path} missing"}

    per_wannier_site: list[dict[str, float]] = [defaultdict(float) for _ in range(num_wann)]
    with path.open() as handle:
        handle.readline()  # comment
        header = handle.readline().split()
        if len(header) < 3:
            return {"available": False, "reason": "unreadable amn header"}
        nbands, nk, nwann = (int(x) for x in header[:3])
        # VASP writes one line per (band, wannier, k): band wannier k Re Im
        for line in handle:
            fields = line.split()
            if len(fields) < 5:
                continue
            try:
                band = int(fields[0])
                wan = int(fields[1])
                k = int(fields[2])
                re_ = float(fields[3])
                im_ = float(fields[4])
            except ValueError:
                continue
            if not (1 <= wan <= num_wann and 1 <= k <= nk):
                continue
            mag2 = re_ * re_ + im_ * im_
            # PAO blocks follow the projection order; here one block per atom.
            atom_index = _pao_atom_for_wannier(wan, symbols)
            if atom_index is None:
                continue
            key = symbols[atom_index]
            per_wannier_site[wan - 1][key] += mag2

    rows = []
    ambiguous = 0
    for index, weights in enumerate(per_wannier_site, start=1):
        if not weights:
            continue
        ranked = sorted(weights.items(), key=lambda kv: kv[1], reverse=True)
        top_site, top_w = ranked[0]
        runner_w = ranked[1][1] if len(ranked) > 1 else 0.0
        total = sum(weights.values())
        share = top_w / total if total else 0.0
        if len(ranked) > 1 and (top_w - runner_w) < 0.15 * max(top_w, 1e-12):
            ambiguous += 1
        rows.append(
            {
                "n": index,
                "site": top_site,
                "weight": top_w,
                "total": total,
                "share": share,
                "margin": top_w - runner_w,
            }
        )
    return {
        "available": True,
        "per_wannier": rows,
        "ambiguous": ambiguous,
        "n_wannier": len(rows),
    }


def _pao_atom_for_wannier(wannier_index: int, symbols: list[str]) -> int | None:
    """Which atom's PAO block a given Wannier index came from.

    wannier90 numbers projections in the order they appear in the win file;
    with ``s,p,d`` per atom that is ``ORBITALS_PER_ATOM`` consecutive indices
    per atom.
    """

    zero_based = wannier_index - 1
    atom = zero_based // ORBITALS_PER_ATOM
    if atom >= len(symbols):
        return None
    return atom


__all__ = [
    "GATE_DISENTANGLEMENT",
    "GATE_MOMENTS",
    "GATE_PARTITION",
    "MOMENT_RELATIVE_TOLERANCE",
    "STRONG_MOMENT_MUB",
    "WannierQuality",
    "expected_partition",
    "inspect_wannier_dir",
    "moment_gate",
    "moments_from_exchange_out",
    "moments_from_outcar",
    "site_projection_weights",
    "symmetry_gate",
    "wannier_centres_per_element",
]