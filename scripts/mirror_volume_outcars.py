#!/usr/bin/env python
"""Mirror the DFPT volume ``OUTCAR.gz`` files from another cluster.

``mirror_remote_artifacts.py`` copies the analysis JSON and the equilibrium
relaxation's ``OUTCAR.gz``.  That is enough to state the magnetic moment of the
cell the EOS was built from, but not to say anything about the six other
volumes the same QHA scan computed.  Each of those volumes is a separately
converged VASP run with its own converged magnetic moment, and the archive
holds them: ``<run>/<n>-DFPT_volume_<i>/<task>/OUTCAR.gz``.

This copies just those files (about 250 kB each, seven per endpoint) into the
same mirror layout, so ``extract_magnetic_state.py --volume-scan`` can read a
remote endpoint without a mounted filesystem.  Nothing else in the mirror is
touched and ``mirror.json`` is not rewritten -- that ledger belongs to
``mirror_remote_artifacts.py``.

Deliberately narrow:

* only the ``run_id`` that carries the endpoint's newest ``ok=True`` analysis
  is fetched, because a volume scan has to describe the same run as the
  equilibrium record;
* a file already present with the same size is skipped, so re-running is cheap
  and interruption-safe;
* the connection is the same paramiko ``connect()`` the artifact mirror uses
  (``SERVER_<CLUSTER>_IP/_USER/_PASS`` in the workspace ``.env``).

    ./.conda/bin/python scripts/mirror_volume_outcars.py --cluster B5070
    ./.conda/bin/python scripts/mirror_volume_outcars.py --cluster B5070 --dry-run
    ./.conda/bin/python scripts/mirror_volume_outcars.py --cluster B5070 -n FCC-Nb-Ti-4
"""

from __future__ import annotations

import argparse
import json
import posixpath
from pathlib import Path

from mirror_remote_artifacts import MIRROR_ROOT, REMOTE_ROOTS, connect

ROOT = Path(__file__).resolve().parent.parent
VOLUME_GLOB = "*-DFPT_volume_*/[0-9]*/OUTCAR.gz"


def analysis_runs(tree: Path) -> dict[str, str]:
    """``endpoint -> run_id`` for the newest ``ok=True`` analysis in a tree."""
    newest: dict[str, tuple[float, str]] = {}
    for analysis in tree.glob("*/dfpt-qhaflow/runs/*/*-dfpt-qha.json"):
        try:
            payload = json.loads(analysis.read_text())
        except (OSError, ValueError):
            continue
        if payload.get("ok") is not True:
            continue
        name = payload.get("endpoint") or analysis.name[: -len("-dfpt-qha.json")]
        stamp = analysis.stat().st_mtime
        run_id = analysis.parent.name
        if name not in newest or stamp > newest[name][0]:
            newest[name] = (stamp, run_id)
    return {name: run_id for name, (_, run_id) in newest.items()}


def list_remote_volumes(client, remote_root: str, name: str, run_id: str) -> list[str]:
    pattern = f"data/endpoints/{name}/dfpt-qhaflow/runs/{run_id}/{VOLUME_GLOB}"
    command = f"cd {remote_root} && ls {pattern} 2>/dev/null | sort"
    _, stdout, _ = client.exec_command(command, timeout=300)
    return [line.strip() for line in stdout.read().decode().splitlines() if line.strip()]


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cluster", required=True, choices=sorted(REMOTE_ROOTS))
    ap.add_argument("--remote-root", default=None, help="override the tracked root")
    ap.add_argument("--out", type=Path, default=None,
                    help="default data/remote/<cluster>")
    ap.add_argument("-n", "--name", action="append", default=[],
                    help="endpoint name; repeatable; default every mirrored endpoint")
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args(argv)

    out_root = args.out or (MIRROR_ROOT / args.cluster)
    remote_root = args.remote_root or REMOTE_ROOTS[args.cluster]
    mirrored = analysis_runs(out_root / "data" / "endpoints")
    if not mirrored:
        print(f"no mirrored analysis under {out_root}; run "
              "mirror_remote_artifacts.py --cluster "
              f"{args.cluster} first", flush=True)
        return 1
    names = args.name or sorted(mirrored)
    unknown = [n for n in names if n not in mirrored]
    if unknown:
        print(f"not mirrored, so no run to follow: {', '.join(unknown)}")
        names = [n for n in names if n in mirrored]

    client = connect(args.cluster)
    fetched = 0
    skipped = 0
    conflicts: list[str] = []
    missing: list[str] = []
    try:
        sftp = client.open_sftp()
        try:
            for name in names:
                run_id = mirrored[name]
                relpaths = list_remote_volumes(client, remote_root, name, run_id)
                if not relpaths:
                    missing.append(f"{name} ({run_id})")
                    continue
                for relpath in relpaths:
                    target = out_root / relpath
                    remote = posixpath.join(remote_root, relpath)
                    size = sftp.stat(remote).st_size
                    if target.is_file():
                        if target.stat().st_size == size:
                            skipped += 1
                        else:
                            # Never overwrite: a size mismatch is either a
                            # truncated earlier copy or a changed run, and both
                            # need a human, not a silent replace.
                            conflicts.append(str(target.relative_to(out_root)))
                        continue
                    if args.dry_run:
                        fetched += 1
                        continue
                    target.parent.mkdir(parents=True, exist_ok=True)
                    with sftp.open(remote, "rb") as handle:
                        payload = handle.read()
                    if len(payload) != size:
                        raise RuntimeError(
                            f"{remote}: read {len(payload)} of {size} bytes")
                    target.write_bytes(payload)
                    fetched += 1
        finally:
            sftp.close()
    finally:
        client.close()

    verb = "would fetch" if args.dry_run else "fetched"
    print(f"{verb} {fetched} volume OUTCARs, {skipped} already present, "
          f"{len(missing)} endpoints without any, "
          f"{len(conflicts)} size conflicts")
    for item in missing:
        print(f"  no volume OUTCAR: {item}")
    for item in conflicts:
        print(f"  size conflict, left untouched: {item}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
