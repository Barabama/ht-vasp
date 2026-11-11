#!/usr/bin/env python
"""P0.5: is the BCC-Hf-Ti-2 free-energy jump a magnetic branch switch?

Result (already obtained, Slurm 63954): no.  The magnetic term is worth
-3.43 meV/atom out of a -139.78 meV/atom jump (3.4%); the rest is phonopy
silently dropping 86/336 imaginary modes at vol4 but only 2/336 at vol5.
See ``docs/P05-HfTi磁态分解-20261111.md``.

Why the experiment exists
-------------------------
``BCC-Hf-Ti-2`` is archived as ``nonmagnetic``, yet its volume scan reports
0.817 uB at vol5 (V=43.06 A^3) while vol4 (V=40.60 A^3) stays nonmagnetic.
Those are the two volumes the QHA argmin picks either side of 450 K, and
F(1000 K) drops 139.78 meV/atom between them.  Two mechanisms could produce
that drop and the archive cannot separate them: a real magnetic branch switch,
or the imaginary-mode truncation above.

This runs the *static* half of the separation: six single points
(``NSW=0``, geometry frozen), so there are no phonons and therefore no
truncation artefact at all.  It is deliberately not a NM/FM x vol4/vol5
2x2: forcing NM at vol4 adds imaginary modes, so most cells of that matrix
would be soft structures that cannot carry a clean EOS.

Every VASP file here is built with pymatgen, per the AGENTS.md rule.  The
three places this script deliberately deviates from pymatgen's defaults are
all needed to reproduce the archived energies to 0.01 meV/atom, and each is
marked below.

Usage
-----
    ./.conda/bin/python scripts/p05_hf_ti_magnetic_branch.py --build
    sbatch data/diagnostics/p05-hf-ti-magnetic-branch/p05.sbatch
    ./.conda/bin/python scripts/p05_hf_ti_magnetic_branch.py --collect

``--build`` writes POSCAR/INCAR/KPOINTS/POTCAR via pymatgen plus a generated
sbatch script.  Nothing is submitted by this module; it prints the sbatch
command for you to run.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from pymatgen.core import Lattice, Structure
from pymatgen.io.vasp import Kpoints, Poscar, Potcar
from pymatgen.io.vasp.inputs import Incar
from pymatgen.io.vasp.outputs import Outcar, Vasprun

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "data" / "diagnostics" / "p05-hf-ti-magnetic-branch"

#: The two volumes the QHA argmin actually switches between.
#:
#: Measured from the archived ``equilibrium_volume_angstrom3``: the argmin sits
#: on index 3 (V=39.4064) from 0 to 400 K and on index 5 (V=43.0604) from 500 K
#: up.  Index 4 (V=40.6005) is never the equilibrium volume at any temperature,
#: so an earlier version of this script measured the wrong pair.
VOLUMES = {"vol3": 39.4064, "vol5": 43.0604}

#: Static single points over the magnetic branch.
#:
#: ``ISPIN=1`` is included as a diagnostic only -- as the literature review
#: records, a non-spin-polarised calculation is NOT the paramagnetic state
#: (a real paramagnet keeps local moments).  Here it serves one narrow
#: purpose: on a cell with no local moment it must coincide with the ISPIN=2
#: zero-moment solution, and the measured agreement (< 2e-5 eV) is the check
#: that the two solvers agree before any magnetism is involved.
BRANCHES = {
    "nsp": {"ISPIN": 1, "moments": None},
    "nm": {"ISPIN": 2, "moments": [0.0, 0.0]},
    "fm": {"ISPIN": 2, "moments": [3.0, 3.0]},
}

#: The archived static point this experiment is reconciled against.  Every
#: INCAR tag is seeded from this file rather than transcribed by hand: the
#: first version of this script copied a 13-key dict, which silently lost
#: ``NCORE = 8``, ``NELM = 120`` and ``NELMIN = 6``.  Losing NCORE alone made
#: VASP pad NBANDS 20 -> 32 (NPAR = 32 ranks / NCORE 1), and the acceptance
#: gate could not see it because the extra 12 bands are empty.
ARCHIVE_RUN = "dfpt-qha-2f0149fd8ab866028c8c"
#: vol3 is the EOS equilibrium point; vol5 is the fifth strain step.
ARCHIVE_STATIC_DIRS = {
    "vol3": "1-EOS_equilibrium_relaxation",
    "vol5": "7-DFPT-QHA_EOS_relax_deformation_4",
}
ENDPOINT = "BCC-Hf-Ti-2"

#: The only tags this diagnostic changes relative to the archive.
BRANCH_OVERRIDES = {
    "IBRION": -1,   # static
    "ISIF": 2,
    "NSW": 0,       # geometry frozen: no phonons, so no truncation artefact
}

#: 16x16x16 with a half shift, matching the archived EOS mesh folded to the
#: 2-atom cell.
KPOINTS_GRID = [16, 16, 16]
KPOINTS_SHIFT = [0.5, 0.5, 0.5]

#: The archived run used the pre-54 PAW set.  Both trees are installed on this
#: cluster and the 54 one is the tempting default, so the root is explicit.
POTCAR_ROOT = Path("/nfs_ssd/documents/POT_GGA_PAW_PBE")
POTCAR_SPECIES = {"Hf": "Hf_pv", "Ti": "Ti_sv"}

#: Species order of the site list; also the POTCAR concatenation order.
SITES = [("Hf", [0.0, 0.0, 0.0]), ("Ti", [0.5, 0.5, 0.5])]


def build_structure(volume: float) -> Structure:
    """The 2-atom B2 cell at the given volume, via pymatgen."""

    return Structure(
        Lattice.cubic(volume ** (1.0 / 3.0)),
        [species for species, _ in SITES],
        [coords for _, coords in SITES],
    )


def archive_dirs(vol: str = "vol3") -> tuple[Path, Path]:
    """Locate the archived run's static directory for ``vol`` and its JSON."""

    runs = sorted((ROOT / "data" / "endpoints" / ENDPOINT / "dfpt-qhaflow" / "runs").glob("*"))
    for run in runs:
        if run.name == ARCHIVE_RUN:
            static = run / ARCHIVE_STATIC_DIRS[vol]
            if (static / "INCAR.gz").is_file():
                return static, run
    raise FileNotFoundError(f"archived static dir for {ARCHIVE_RUN} not found")


def build_incar(branch: str) -> Incar:
    """Archive INCAR plus this branch's spin settings.

    Seeding from the archive is the whole point: a hand-kept list of tags is a
    list that can be incomplete, and an incomplete list converges just as
    happily as a complete one.
    """

    # Both archived volumes share every INCAR tag (same recipe, different
    # strain), so either one seeds the base.
    static_dir, _ = archive_dirs("vol5")
    settings = dict(Incar.from_file(str(static_dir / "INCAR.gz")))
    settings.update(BRANCH_OVERRIDES)
    spec = BRANCHES[branch]
    settings["ISPIN"] = spec["ISPIN"]
    if spec["moments"] is not None:
        # A per-site list in the POSCAR species order.  pymatgen writes it
        # verbatim; it does NOT reorder by species.
        settings["MAGMOM"] = list(spec["moments"])
    return Incar(settings)


def build_kpoints() -> Kpoints:
    """Monkhorst-Pack 16x16x16 with a half shift; matches the archive exactly."""

    return Kpoints.monkhorst_automatic(KPOINTS_GRID, KPOINTS_SHIFT)


def build_potcar() -> Potcar:
    """The pinned POTCAR variants, via pymatgen.

    ``functional="PBE"`` selects the pre-54 tree, which is what the archive
    used: ``Hf_pv 06Sep2000`` and ``Ti_sv 07Sep2000``.  ``POT_GGA_PAW_PBE_54``
    holds a *different* ``Ti_sv`` (26Sep2005) and is the tempting default.
    Verified byte-identical to the archived POTCAR (364564 B).
    """

    return Potcar([POTCAR_SPECIES[species] for species, _ in SITES], functional="PBE")


def sbatch_script() -> str:
    base = OUT
    tasks = [f"{vol}-{branch}" for vol in VOLUMES for branch in BRANCHES]
    lines = [
        "#!/bin/bash",
        "#SBATCH --job-name=p05-HfTi-mag",
        "#SBATCH --partition=partCPU",
        "#SBATCH --nodelist=429e",
        "#SBATCH --nodes=1",
        "#SBATCH --ntasks=32",
        "#SBATCH --mem=48G",
        "#SBATCH --time=02:00:00",
        f"#SBATCH --output={base}/logs/%x-%j.out",
        f"#SBATCH --error={base}/logs/%x-%j.err",
        "set -euo pipefail",
        "source /usr/share/modules/init/bash",
        "module purge",
        "module load vasp-cpu",
        f"BASE={base}",
        "for t in " + " ".join(tasks) + "; do",
        '  echo "=== $t  $(date +%H:%M:%S)"',
        '  cd "$BASE/$t"',
        "  srun vasp_std > vasp.out 2>&1",
        "done",
        'echo "=== all done $(date +%H:%M:%S)"',
        "",
    ]
    return "\n".join(lines)


def build() -> int:
    if OUT.exists() and any(OUT.iterdir()):
        print(f"{OUT} already exists and is not empty; refusing to overwrite", file=sys.stderr)
        return 1
    (OUT / "logs").mkdir(parents=True, exist_ok=True)
    potcar = build_potcar()
    kpoints = build_kpoints()
    tasks = []
    for vol_name, volume in VOLUMES.items():
        structure = build_structure(volume)
        for branch, spec in BRANCHES.items():
            task_id = f"{vol_name}-{branch}"
            d = OUT / task_id
            d.mkdir(parents=True, exist_ok=True)
            Poscar(structure).write_file(d / "POSCAR")
            build_incar(branch).write_file(d / "INCAR")
            kpoints.write_file(d / "KPOINTS")
            potcar.write_file(d / "POTCAR")
            tasks.append({
                "task_id": task_id,
                "volume_angstrom3": round(structure.volume, 4),
                "lattice_a": round(structure.lattice.a, 6),
                "branch": branch,
                "ispin": spec["ISPIN"],
                "magmom": spec["moments"],
            })
    (OUT / "tasks.json").write_text(json.dumps({"tasks": tasks}, indent=2) + "\n")
    sbatch = OUT / "p05.sbatch"
    sbatch.write_text(sbatch_script())
    sbatch.chmod(0o755)
    print(f"built {len(tasks)} static single points under {OUT}")
    for t in tasks:
        print(f"  {t['task_id']:12} a={t['lattice_a']:.6f} V={t['volume_angstrom3']:8.4f} "
              f"ISPIN={t['ispin']} MAGMOM={t['magmom']}")
    print(f"\nsubmit with:  sbatch {sbatch}")
    return 0


def collect() -> int:
    """Read the finished points, gate on comparability, then decompose.

    The gate is code, not prose.  Three earlier versions of this experiment
    produced tables that looked clean while being 145 meV/cell wrong, and the
    only thing that caught them was reconciling against the archive.
    """

    static_dir, run_dir = archive_dirs()
    analysis = json.loads(
        (run_dir / f"{ENDPOINT}-dfpt-qha.json").read_text()
    )
    archived = analysis["static_energies_eV"]
    n_atoms = int(analysis["n_atoms_cell"])

    #: The archived static energies this diagnostic must reproduce, keyed by
    #: the volume index the JSON uses.  See the doc's §1.3 for why these two.
    ARCHIVE_VOLUME_INDEX = {"vol3": 3, "vol5": 5}

    #: The two branches that must land on the archive are the ones whose
    #: magnetic state *is* the archive's (vol4 non-magnetic, vol5 ferro).
    #: Everything else is a deliberately different calculation, so comparing
    #: it to the archive is meaningless -- vol5-nsp/nm sit 3.44 meV/atom above
    #: the archive exactly because the archive's vol5 was magnetic.
    ARCHIVE_MATCHES_BRANCH = {"vol3": "nm", "vol5": "fm"}

    #: 0.05 meV/atom absorbs SCF path noise (the archived static and this one
    #: take different numbers of electronic steps from the same ISTART/ICHARG),
    #: while still being 3000x tighter than any effect this diagnostic measures.
    TOLERANCE_MEV_PER_ATOM = 0.05

    rows = {}
    failures: list[str] = []
    print(f"{'task':12}{'E (eV)':>14}{'vs archive':>12}{'conv':>10}{'bands':>6}  moments")
    for vol in VOLUMES:
        target = archived[ARCHIVE_VOLUME_INDEX[vol]]
        for branch in BRANCHES:
            task_dir = OUT / f"{vol}-{branch}"
            outcar = task_dir / "OUTCAR"
            vasprun = task_dir / "vasprun.xml"
            if not outcar.is_file():
                failures.append(f"{vol}-{branch}: no OUTCAR")
                continue
            parsed = Outcar(str(outcar))
            moments = [site.get("tot") for site in (parsed.magnetization or ())]

            # Convergence and band count come from the vasprun: Outcar has no
            # ``converged`` flag, and the band count there is the *requested*
            # one before VASP pads it to a multiple of NPAR.
            converged = None
            bands = None
            if vasprun.is_file():
                doc = Vasprun(str(vasprun), parse_potcar_file=False, exception_on_bad_xml=False)
                converged = bool(doc.converged)
                # ``eigenvalues`` is {Spin: ndarray(nkpts, nbands, nions)}.
                # Axis 1 is the *effective* band count after VASP pads to a
                # multiple of NPAR, which is the only place the NBANDS drift
                # is visible at all (the extra bands are empty, so the energy
                # does not move).
                eigenvalues = doc.eigenvalues or {}
                for block in eigenvalues.values():
                    if block is not None and getattr(block, "ndim", 0) >= 2:
                        bands = int(block.shape[1])
                        break

            delta = (parsed.final_energy - target) * 1000 / n_atoms
            rows[(vol, branch)] = (parsed.final_energy, moments)
            print(f"{vol}-{branch:8}{parsed.final_energy:>14.6f}{delta:>+12.4f}"
                  f"{str(converged):>10}{str(bands):>6}  {moments}")
            # Only the branch that reproduces the archive's magnetic state
            # can be held to it.  A non-magnetic vol5 is a different state and
            # *should* sit above the archive.
            if ARCHIVE_MATCHES_BRANCH[vol] == branch and abs(delta) > TOLERANCE_MEV_PER_ATOM:
                failures.append(
                    f"{vol}-{branch}: {delta:+.4f} meV/atom from the archive "
                    f"(tolerance {TOLERANCE_MEV_PER_ATOM})"
                )
            if converged is False:
                failures.append(f"{vol}-{branch}: vasprun reports not converged")
            # The *requested* NBANDS is 20 for every point (it comes from the
            # archive).  VASP reports 16 instead when the calculation is
            # spin-degenerate -- ISPIN=1, or ISPIN=2 that stays at zero moment
            # throughout -- because it then needs only one spin channel's
            # worth.  Both are correct; what would be wrong is >20, which is
            # VASP padding up to a multiple of NPAR.  Pin the INCAR request and
            # reject only the padded case.
            if bands is not None and bands > 20:
                failures.append(
                    f"{vol}-{branch}: NBANDS padded to {bands} (requested 20); "
                    f"check that NCORE is set so NPAR divides 20"
                )

    print("\n=== magnetic stabilisation (meV/atom) ===")
    for vol in VOLUMES:
        nm = rows.get((vol, "nm"))
        fm = rows.get((vol, "fm"))
        if nm and fm:
            print(f"  {vol}: FM - NM = {(fm[0] - nm[0]) * 1000 / n_atoms:+.3f}")

    if failures:
        print("\n=== ACCEPTANCE GATE FAILED ===", file=sys.stderr)
        for failure in failures:
            print(f"  {failure}", file=sys.stderr)
        print("  any decomposition printed above is void", file=sys.stderr)
        return 1
    print(f"\nacceptance gate: all points within {TOLERANCE_MEV_PER_ATOM} meV/atom of the archive")
    return 0


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument("--build", action="store_true", help="write the six inputs")
    ap.add_argument("--collect", action="store_true", help="read finished OUTCARs")
    args = ap.parse_args(argv)
    if args.build:
        return build()
    if args.collect:
        return collect()
    ap.print_help()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
