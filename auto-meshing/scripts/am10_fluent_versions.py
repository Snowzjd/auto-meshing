"""Read-only Fluent release discovery and version-specific launch planning.

The capability matrix separates documented workflow candidates from the
small public V221 benchmark scope. Discovery inspects filesystem entries
only. A launch plan is data for a separately authorized runner.
"""

from collections.abc import Mapping
import os
from pathlib import Path
import re


MATRIX_SCHEMA = "am10-fluent-version-matrix/v1"
PLAN_SCHEMA = "am10-fluent-launch-plan/v1"
VERIFIED = "verified_limited_public_cases"
CANDIDATE = "unverified_adapter_candidate"
KNOWN_RELEASES = ("V221", "V222", "V231", "V232", "V241", "V242", "V251")
FUTURE_PROFILE = "V252+"
MESH_FAMILIES = ("hexcore", "poly_hexcore", "polyhedral", "tet")
MESH_FAMILY_SEMANTICS = {
    "hexcore": "A primarily hexahedral core with transition and near-wall families allowed.",
    "poly_hexcore": "A hexahedral core with polyhedral transitions and an optional near-wall stack.",
    "polyhedral": "A polyhedral volume route without a prescribed hexahedral core.",
    "tet": "A tetrahedral volume route that can include transition and inflation elements.",
}
DRIVERS = {
    "tui_journal": "fluent_tui_journal",
    "watertight_workflow": "fluent_watertight_journal",
    "pyfluent_grpc": "pyfluent_launch_fluent",
}
_EXECUTABLE_NAMES = ("fluent.exe", "fluent", "Fluent.exe")
_LAYOUTS = ((), ("fluent",), ("fluent", "bin"), ("fluent", "ntbin", "win64"),
            ("bin",), ("ntbin", "win64"))
_AWP_ROOT = re.compile(r"AWP_ROOT([0-9]{3})\Z", re.IGNORECASE)
_VERSION = re.compile(r"(?:V|AWP_ROOT)?([0-9]{3})\Z", re.IGNORECASE)
_PATH_VERSION = re.compile(r"(?:V|AWP_ROOT)([0-9]{3})\Z", re.IGNORECASE)
_YEAR_RELEASE = re.compile(r"(20[0-9]{2})[ ._-]*R([12])\Z", re.IGNORECASE)


def _version(value):
    if isinstance(value, str):
        token = value.strip().upper()
        if token == FUTURE_PROFILE:
            return token
        match = _VERSION.fullmatch(token)
        if match:
            return "V" + match[1]
        match = _YEAR_RELEASE.fullmatch(token)
        if match:
            return "V" + match[1][-2:] + match[2]
    raise ValueError("Fluent version must be a release such as V241 or 2024 R1")


def _profile(version):
    if version in KNOWN_RELEASES or version == FUTURE_PROFILE:
        return version
    if isinstance(version, str) and _PATH_VERSION.fullmatch(version) and int(version[1:]) >= 252:
        return FUTURE_PROFILE
    return None


def _release_metadata(version):
    if version == FUTURE_PROFILE:
        return "2025 R2 and later", None, None
    year, cycle = version[1:3], version[3]
    return f"20{year} R{cycle}", f"AWP_ROOT{version[1:]}", f"{year}.{cycle}.0"


def _interface_profiles(version):
    # PyFluent is a separate client dependency and must match the exact server
    # release. No gRPC combination has been exercised by AM-10.
    modes = ("tui_journal", "watertight_workflow") if version == "V221" else tuple(DRIVERS)
    profiles = {}
    for mode in modes:
        verified_families = ("hexcore", "poly_hexcore") if version == "V221" else ()
        profiles[mode] = {
            "driver": DRIVERS[mode],
            "verification_status": VERIFIED if verified_families else CANDIDATE,
            "mesh_family_status": {
                family: VERIFIED if family in verified_families else CANDIDATE
                for family in MESH_FAMILIES
            },
        }
    return profiles


def fluent_version_matrix():
    """Return the portable matrix of explicit release/profile capability claims."""
    rows = {}
    for version in (*KNOWN_RELEASES, FUTURE_PROFILE):
        release, root_var, pyfluent_token = _release_metadata(version)
        interfaces = _interface_profiles(version)
        rows[version] = {
            "release": release,
            "environment_variable": root_var,
            "environment_variable_pattern": "AWP_ROOT<number>" if root_var is None else root_var,
            "verification_status": VERIFIED if version == "V221" else CANDIDATE,
            "interfaces": list(interfaces),
            "interface_profiles": interfaces,
            "mesh_families": list(MESH_FAMILIES),
            "default_launch_parameters": {
                "tui_journal": ["3ddp", "-meshing", "-g", "-t{processors}", "-i", "{journal}"],
                "watertight_workflow": ["3ddp", "-meshing", "-g", "-t{processors}", "-i", "{journal}"],
                **({"pyfluent_grpc": {
                    "product_version": pyfluent_token if pyfluent_token is not None else "{detected_version}",
                    "mode": "meshing", "dimension": 3, "precision": "double",
                    "processor_count": "{processors}", "ui_mode": "no_gui",
                }} if "pyfluent_grpc" in interfaces else {}),
            },
            "validation_scope": (
                "Frozen public V221 hexcore and poly_hexcore fixtures, including selected Watertight journals."
                if version == "V221" else
                "Candidate argument template. Actual release, client compatibility and workflow need native verification."
            ),
        }
    return {"schema": MATRIX_SCHEMA, "versions": rows,
            "mesh_family_semantics": dict(MESH_FAMILY_SEMANTICS)}


def _path_versions(path):
    versions = set()
    for part in path.parts:
        match = _PATH_VERSION.fullmatch(part)
        if match:
            versions.add("V" + match[1])
            continue
        match = _YEAR_RELEASE.fullmatch(part)
        if match:
            versions.add("V" + match[1][-2:] + match[2])
    return versions


def _absolute(path):
    try:
        return path.resolve(strict=True)
    except (OSError, RuntimeError):
        return None


def _existing_executables(root):
    if root.is_file() and root.name.lower() in ("fluent.exe", "fluent"):
        yield root
    elif root.is_dir():
        for suffix in _LAYOUTS:
            for name in _EXECUTABLE_NAMES:
                candidate = root.joinpath(*suffix, name)
                if candidate.is_file():
                    yield candidate


def _extra_candidates(root):
    yield root
    if root.is_dir():
        try:
            children = sorted(root.iterdir(), key=lambda p: p.name.casefold())
        except OSError:
            return
        yield from (path for path in children if _path_versions(Path(path.name)) and path.is_dir())


def _as_path(value):
    if isinstance(value, (str, os.PathLike)):
        raw = os.fsdecode(value).strip().strip('"')
        if raw:
            return Path(raw)
    return None


def discover_fluent_installations(env=None, extra_roots=None):
    """Discover available binary paths from AWP_ROOT*, PATH and explicit roots.

    Results are ordered by discovery source. Duplicate resolved binaries are
    merged. Conflicting version hints are exposed without selecting a release.
    A discovered version or executable says nothing about licensing or launch.
    """
    environment = os.environ if env is None else env
    if not isinstance(environment, Mapping):
        raise TypeError("env must be a mapping")
    installations = {}

    def inspect(candidate, source, version_hint=None):
        resolved = _absolute(candidate)
        if resolved is None or not resolved.is_file():
            return
        key = os.path.normcase(str(resolved))
        row = installations.setdefault(key, {
            "executable": str(resolved), "source": source, "sources": [], "version_hints": set(),
        })
        if source not in row["sources"]:
            row["sources"].append(source)
        row["version_hints"].update(_path_versions(candidate) | _path_versions(resolved))
        if version_hint:
            row["version_hints"].add(version_hint)

    for key in sorted(environment, key=str):
        match = _AWP_ROOT.fullmatch(str(key))
        if match and (root := _as_path(environment[key])) is not None:
            for candidate in _existing_executables(root):
                inspect(candidate, str(key).upper(), "V" + match[1])
    for key, value in environment.items():
        if str(key).upper() == "PATH" and isinstance(value, str):
            for part in value.split(os.pathsep):
                root = _as_path(part)
                if root is not None and root.is_dir():
                    for name in _EXECUTABLE_NAMES:
                        inspect(root / name, "PATH")

    if isinstance(extra_roots, (str, os.PathLike)):
        extra_roots = (extra_roots,)
    for value in () if extra_roots is None else extra_roots:
        root = _as_path(value)
        if root is not None:
            for directory in _extra_candidates(root):
                for candidate in _existing_executables(directory):
                    inspect(candidate, "extra_roots")

    results = []
    for row in installations.values():
        hints = sorted(row.pop("version_hints"))
        version = hints[0] if len(hints) == 1 else None
        profile = _profile(version)
        results.append({
            **row, "version": version, "profile": profile, "executable_exists": True,
            "verification_status": VERIFIED if profile == "V221" else CANDIDATE,
            "capability_status": VERIFIED if profile == "V221" else "unverified",
            "version_resolution": "resolved" if version else ("conflicting_hints" if hints else "undetected"),
            "version_hints": hints,
        })
    return results


class FluentVersionAdapter:
    """Build a structured Fluent launch plan without loading a client or running it."""

    def __init__(self, version, executable=None):
        self.version = _version(version)
        self.profile = _profile(self.version)
        self.executable = os.fspath(executable) if executable is not None else None
        if self.executable is not None:
            _nonempty_argument(self.executable, "executable")

    def plan(self, journal=None, mode="tui_journal", mesh_family="poly_hexcore", processors=2,
             *, allow_unverified_version=False, meshing=True):
        """Return full argument data or a structured policy rejection."""
        if type(processors) is not int or processors < 1:
            raise ValueError("processors must be a positive integer")
        if type(allow_unverified_version) is not bool or type(meshing) is not bool:
            raise ValueError("allow_unverified_version and meshing must be booleans")
        if journal is not None:
            journal = os.fspath(journal)
            _nonempty_argument(journal, "journal")
        family = "tet" if mesh_family == "tetrahedral" else mesh_family
        row = fluent_version_matrix()["versions"].get(self.profile, {})
        modes = row.get("interface_profiles", {})
        route = modes.get(mode, {}) if isinstance(mode, str) else {}
        verified = route.get("mesh_family_status", {}).get(family) == VERIFIED if isinstance(family, str) else False
        warnings = []
        if not verified:
            warnings.append({
                "code": "unverified_fluent_capability",
                "detail": "This exact Fluent release, control interface and mesh family lack a native acceptance run.",
            })
        else:
            warnings.append({"code": "limited_fixture_scope", "detail": row["validation_scope"]})
        result = {
            "schema": PLAN_SCHEMA, "status": "rejected", "version": self.version,
            "profile": self.profile, "control_interface": mode, "mesh_family": family,
            "capability_status": VERIFIED if verified else "unverified",
            "verification_status": row.get("verification_status", CANDIDATE),
            "requires_allow_unverified_version": not verified, "warnings": warnings,
            "argv": None, "driver": route.get("driver"), "driver_parameters": None,
            "execution_mode": "plan_only", "process_started": False,
        }

        def reject(code, detail):
            return {**result, "reason": {"code": code, "detail": detail}}

        if not self.profile:
            return reject("unsupported_version_profile", "No candidate profile covers this installed release.")
        if not route:
            return reject("unsupported_control_interface", "This release profile does not model that interface.")
        if family not in MESH_FAMILIES:
            return reject("unsupported_mesh_family", "The Fluent adapter cannot promise this mesh family.")
        if mode == "watertight_workflow" and not meshing:
            return reject("workflow_requires_meshing_mode", "Watertight workflow requires the meshing process.")
        if not verified and not allow_unverified_version:
            return reject("unverified_version_requires_opt_in", "Explicitly supply --allow-unverified-version.")
        if self.profile == FUTURE_PROFILE and self.executable and self.version == FUTURE_PROFILE:
            return reject("concrete_version_required", "Name the exact discovered release to bind a binary.")
        if self.executable:
            hints = _path_versions(Path(self.executable))
            if hints and hints != {self.version}:
                return reject("executable_version_mismatch", "The executable path disagrees with the requested release.")
        if mode == "pyfluent_grpc":
            if journal is not None:
                return reject("grpc_requires_python_driver", "A TUI journal argument does not describe a gRPC driver.")
            result["driver_parameters"] = {
                "product_version": _release_metadata(self.version)[2] or "{detected_version}",
                "mode": "meshing" if meshing else "solver", "dimension": 3, "precision": "double",
                "processor_count": processors, "ui_mode": "no_gui",
            }
            if self.executable is not None:
                result["driver_parameters"]["fluent_path"] = self.executable
        else:
            result["argv"] = [self.executable or "{fluent_executable}", "3ddp",
                              *(["-meshing"] if meshing else []), "-g", f"-t{processors}", "-i",
                              journal or "{journal}"]
        return {**result, "status": "planned"}


def _nonempty_argument(value, name):
    if not isinstance(value, str) or not value.strip() or any(ord(char) < 32 for char in value):
        raise ValueError(f"{name} must be a nonempty Unicode argument without control characters")
