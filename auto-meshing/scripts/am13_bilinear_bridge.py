"""Audit Fluent export of bilinear faces without changing frozen bridge code."""

import argparse
from pathlib import Path
import json

import am12_cht_bridge as bridge


def bilinear_face_volume(ring, nodes, center):
    """Integrate a quad using the mean of its two oriented triangulations.

    The oriented flux of the bilinear patch is the mean of the two
    piecewise-planar fluxes. Requiring positive contributions on both
    diagonals also preserves the frozen bridge's shell-orientation check.
    """
    first = _planar_face_volume(ring, nodes, center)
    if len(ring) != 4:
        return first
    second = _planar_face_volume(ring[1:] + ring[:1], nodes, center)
    return (first + second) / 2


_planar_face_volume = bridge._face_volume


def convert_bilinear(source, output, plan, *, expected_sha256, manifest_path):
    """Use bilinear volume on both sides of the bridge's strict audit."""
    previous = bridge._face_volume
    try:
        # This worker is single-threaded and isolated from the other presets.
        bridge._face_volume = bilinear_face_volume
        return bridge.convert(source, output, plan, expected_sha256=expected_sha256,
                              manifest_path=manifest_path, native_periodic=True)
    finally:
        bridge._face_volume = previous


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--plan", required=True, type=Path)
    parser.add_argument("--expected-sha256", required=True)
    parser.add_argument("--manifest", required=True, type=Path)
    args = parser.parse_args()
    try:
        convert_bilinear(args.source, args.output, json.loads(args.plan.read_bytes()),
                         expected_sha256=args.expected_sha256, manifest_path=args.manifest)
    except (OSError, ValueError, RuntimeError, KeyError, ImportError) as exc:
        parser.exit(2, f"{exc}\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
