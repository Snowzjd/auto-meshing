"""Read-only identity audit of the frozen public mesh baselines."""

import argparse
from pathlib import Path

from am05_engine import publish, read_json
from am05_native import protected
from am05_runtime import identity, require, verify


def same(path, expected_sha, expected_bytes=None):
    actual = identity(path, allow_empty=expected_bytes == 0)
    require(actual["sha256"] == expected_sha
            and (expected_bytes is None or actual["bytes"] == expected_bytes),
            "baseline", f"Protected file changed: {path}")


def audit(repo):
    acceptance = protected(repo)
    official = read_json(verify(acceptance))
    baseline = read_json(verify(official["prior_baseline_identity"]))
    frozen_start = read_json(verify(baseline["baseline_at_start"]))
    rectify = baseline["rectangular"]["inventories"]
    manifest, snapshots, lock = [read_json(verify(ref)) for ref in rectify]
    verify(frozen_start["cht_acceptance"])
    verify(frozen_start["curved_acceptance"])
    # These two manifest identities are recorded in the verified start-of-stage receipt.
    manifests = {
        "AM-04-01": manifest,
        "AM-04-02": read_json(verify(frozen_start["cht_inventory"][0])),
        "AM-04-03": read_json(verify(frozen_start["curved_inventory"][0])),
        "AM-04-04": read_json(verify(official["file_identity_manifest"])),
    }
    results = {}
    for source, inventory in manifests.items():
        for item in inventory["files"]:
            path = Path(item["path"])
            same(path if path.is_absolute() else repo / path, item["sha256"], item["bytes"])
        results[source] = len(inventory["files"])
    for ref in lock["original_files"]:
        same(repo / ref["path"], ref["sha256"], ref["bytes"])
    for name, digest in lock["execution_sources"].items():
        same(repo / "auto-meshing/scripts" / name, digest)
    results["AM-03"] = len(lock["original_files"]) + len(lock["execution_sources"]) + 1
    for row in snapshots["files"]:
        same(row["original_path"], row["original_sha256"], row["original_bytes"])
        same(row["snapshot_path"], row["snapshot_sha256"], row["snapshot_bytes"])
    results["source_snapshots_and_originals"] = 2 * len(snapshots["files"])
    return {"schema": "am05-baseline-audit/v1", "status": "matched", "counts": results,
            "prior_acceptance": acceptance, "scope": "file identities; no mesh generation"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--receipt", type=Path, required=True)
    args = parser.parse_args()
    result = audit(Path(__file__).resolve().parents[2])
    publish(args.receipt, result)
    print(result)


if __name__ == "__main__":
    main()
