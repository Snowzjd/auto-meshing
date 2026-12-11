"""Render relative-path Fluent scripts and preserve AM-10 validation scope."""

import json
import math
import os
import re

from am10_fluent_versions import CANDIDATE, FUTURE_PROFILE, FluentVersionAdapter, fluent_version_matrix


SCHEMA = "am14-fluent-adapter/v1"
_VOLUME_FILL = {
    "hexcore": "hexcore",
    "poly_hexcore": "poly-hexcore",
    "polyhedral": "poly",
    "tetrahedral": "tet",
}
_PORTABLE_NAME = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.-]*\Z")
_RESERVED_NAME = re.compile(r"(?:CON|PRN|AUX|NUL|COM[0-9]|LPT[0-9])\Z", re.IGNORECASE)
_V221_EXPORT_QUIRK = (
    "V221 Solver TUI lacks /file/write-mesh. Export .msh.h5 in an independent Fluent Meshing session."
)
_CLIENT_QUIRK = "PyFluent requires a client compatible with the selected Fluent release and remains unverified."


def _quirks(version, interface=None):
    if version == "V221":
        return [_V221_EXPORT_QUIRK, "V221 does not have a modeled PyFluent gRPC route."]
    if interface in (None, "pyfluent_grpc"):
        return [_CLIENT_QUIRK]
    return []


def fluent_adapter_capabilities():
    """Return the inherited version/route matrix and public adapter differences."""
    matrix = fluent_version_matrix()
    for version, row in matrix["versions"].items():
        row["quirks"] = _quirks(version)
    return matrix


def _safe_name(value):
    return bool(isinstance(value, str) and _PORTABLE_NAME.fullmatch(value) and not value.endswith(".")
                and not _RESERVED_NAME.fullmatch(value.split(".")[0]))


def _relative_input(value):
    if isinstance(value, os.PathLike):
        value = os.fspath(value)
    if not isinstance(value, str) or not all(_safe_name(part) for part in value.split("/")):
        raise ValueError("input_mesh must be a portable relative path with forward separators")
    if not value.lower().endswith((".msh", ".msh.h5")):
        raise ValueError("input_mesh must name a Fluent mesh file")
    return value


def _positive_float(value, field):
    if type(value) not in (float, int) or not math.isfinite(value) or value <= 0:
        raise ValueError(f"{field} must be a finite positive number")
    return float(value)


def _scheme_command(value):
    return "(ti-menu-load-string " + json.dumps(value) + ")"


def _scheme_display(value):
    return "(display " + json.dumps(value) + ")"


def _meshing_journal(content):
    return "; Launch the selected Fluent version in an independent Meshing session.\n" + content + "\n/exit yes\n"


def _tui_journal(source, output):
    # This stage transfers an existing mesh with family and layers as caller declarations.
    read = _scheme_command('/file/read-mesh "' + source + '"')
    save = _scheme_command('/file/write-mesh "' + output + '"')
    return _meshing_journal(
        "; Read and check an existing mesh before exporting it.\n"
        f'(if (and (file-exists? "{source}") (not (file-exists? "{output}")))\n'
        "    (begin\n"
        f'      {read}\n'
        f'      {_scheme_command("/mesh/check-mesh")}\n'
        f'      {save})\n'
        f'    {_scheme_display("Error: Input mesh missing or output already exists.")})'
    )


def _workflow_program(source, family, layers, first_layer_mm, growth_rate):
    layer_arguments = {
        "AddChild": "yes", "BLControlName": "wall_layers", "OffsetMethodType": "uniform",
        "NumberOfLayers": layers, "FirstHeight": first_layer_mm, "Rate": growth_rate,
        "FaceScope": {"GrowOn": "only-walls", "RegionsType": "fluid-regions"},
    }
    volume_arguments = {"VolumeFill": _VOLUME_FILL[family], "MeshSolidRegions": False}
    if not layers:
        volume_arguments["PrismLayers"] = False
    return f'''def generate_volume(workflow):
    def execute(name, arguments=None):
        task = workflow.TaskObject[name]
        if arguments is not None:
            task.Arguments.setState(arguments)
        task.Execute()
        if task.Errors.getState() or task.State.getState() != "Up-to-date":
            raise RuntimeError("Fluent workflow task did not complete: " + name)

    workflow.InitializeWorkflow(WorkflowType="Watertight Geometry")
    execute("Import Geometry", {{"FileFormat": "Mesh", "MeshFileName": {source!r},
                                "MeshUnit": "m", "LengthUnit": "mm"}})
    execute("Add Local Sizing", {{"AddChild": "no"}})
    execute("Generate the Surface Mesh")
    geometry = workflow.TaskObject["Describe Geometry"]
    geometry.UpdateChildTasks(SetupTypeChanged=False)
    execute("Describe Geometry", {{"SetupType": "The geometry consists of only fluid regions with no voids",
                                  "CappingRequired": "No", "InvokeShareTopology": "No", "NonConformal": "No"}})
    geometry.UpdateChildTasks(SetupTypeChanged=True)
    execute("Update Boundaries")
    execute("Update Regions")
    if {layers!r}:
        layer_task = workflow.TaskObject["Add Boundary Layers"]
        layer_task.Arguments.setState({layer_arguments!r})
        layer_task.AddChildToTask()
        layer_task.InsertCompoundChildTask()
        execute("wall_layers")
    else:
        execute("Add Boundary Layers", {{"AddChild": "no"}})
    execute("Generate the Volume Mesh", {volume_arguments!r})

'''


def _watertight_journal(program, source, output, marker):
    # Restore the launch directory before the relative-path save. Some imports change it.
    driver = ("import os\n"
              + program
              + "launch_directory = os.getcwd()\n"
              + "try:\n    generate_volume(workflow)\n"
              + "finally:\n    os.chdir(launch_directory)\n"
              + f"with open({marker!r}, 'x') as ready:\n    ready.write('workflow completed')\n")
    expression = "exec(chr(10).join(" + repr(driver.splitlines()) + "))"
    python = "(%py-exec " + json.dumps(expression) + ")"
    save = _scheme_command('/file/write-mesh "' + output + '"')
    return _meshing_journal(
        "; Import a closed, named single-fluid surface mesh in metres.\n"
        f'(if (and (file-exists? "{source}") (not (file-exists? "{output}"))\n'
        f'         (not (file-exists? "{marker}")))\n'
        "    (begin\n"
        f'      {python}\n'
        f'      (if (file-exists? "{marker}")\n'
        f'          (begin {_scheme_command("/mesh/check-mesh")} {save})\n'
        f'          {_scheme_display("Error: Watertight workflow did not complete.")}))\n'
        f'    {_scheme_display("Error: Input mesh missing or output artifact already exists.")})'
    )


def _grpc_script(program, launch, source, output):
    if launch["product_version"] == "{detected_version}":
        product_version = '''
    import os
    import re

    release = os.environ.get("AM14_FLUENT_PRODUCT_VERSION", "")
    if (not re.fullmatch(r"[0-9]{2}[.][12][.]0", release)
            or tuple(map(int, release.split("."))) < (25, 2, 0)):
        raise ValueError("Set AM14_FLUENT_PRODUCT_VERSION to the exact installed release, 25.2.0 or later")
    options["product_version"] = release
'''
    else:
        product_version = ""
    return (
        '"""Run from the artifact directory with a release-compatible PyFluent client."""\n'
        "from pathlib import Path\n\n"
        + program
        + 'def main():\n'
        + '    from ansys.fluent.core import launch_fluent\n\n'
        + f'    if not Path({source!r}).is_file() or Path({output!r}).exists():\n'
        + '        raise ValueError("Input mesh missing or output already exists")\n'
        + f'    options = {launch!r}\n'
        + product_version
        + '    session = launch_fluent(**options)\n'
        + '    try:\n'
        + '        generate_volume(session.workflow)\n'
        + '        session.tui.mesh.check_mesh()\n'
        + f'        session.tui.file.write_mesh({output!r})\n'
        + '    finally:\n'
        + '        session.exit()\n\n\n'
        + 'if __name__ == "__main__":\n'
        + '    main()\n'
    )


def render_fluent_adapter(version, *, interface="tui_journal", mesh_family="hexcore", case_name="hx_case",
                          input_mesh="mesh.msh", processors=4, layers=6, first_layer_m=1e-4, growth_rate=1.2):
    """Return an offline artifact with the relevant AM-10 capability assessment."""
    if not _safe_name(case_name):
        raise ValueError("case_name must be a portable filename stem")
    source = _relative_input(input_mesh)
    if mesh_family == "tet":
        mesh_family = "tetrahedral"
    if not isinstance(mesh_family, str) or mesh_family not in _VOLUME_FILL:
        raise ValueError("Unsupported Fluent mesh family")
    if type(layers) is not int or layers < 0:
        raise ValueError("layers must be a nonnegative integer")
    first_layer_m = _positive_float(first_layer_m, "first_layer_m")
    first_layer_mm = _positive_float(first_layer_m * 1000.0, "FirstHeight in mm")
    growth_rate = _positive_float(growth_rate, "growth_rate")
    adapter = FluentVersionAdapter(version)
    if adapter.profile == FUTURE_PROFILE and adapter.version != FUTURE_PROFILE and adapter.version[-1] not in "12":
        raise ValueError("A concrete Fluent release must designate R1 or R2")
    suffix = "py" if interface == "pyfluent_grpc" else "jou"
    artifact_name = f"{case_name}.{suffix}"
    plan = adapter.plan(
        journal=artifact_name if suffix == "jou" else None,
        mode=interface, mesh_family=mesh_family, processors=processors,
        allow_unverified_version=True,
    )
    if plan["status"] != "planned":
        raise ValueError(f"{plan['reason']['code']}: {adapter.version} cannot render {interface}")
    output = f"{case_name}-output.msh.h5"
    if source.casefold() == output.casefold():
        raise ValueError("Input and output mesh names must differ")
    launch = {"argv": ["fluent", *plan["argv"][1:]]} if suffix == "jou" else plan["driver_parameters"]
    if interface == "tui_journal":
        content = _tui_journal(source, output)
        scope = "Existing Fluent mesh read, check and export. Mesh family and layering are input declarations."
    else:
        program = _workflow_program(source, mesh_family, layers, first_layer_mm, growth_rate)
        if interface == "watertight_workflow":
            content = _watertight_journal(program, source, output, f"{case_name}-workflow-complete")
        else:
            content = _grpc_script(program, launch, source, output)
        scope = "Watertight candidate for closed named single-fluid surface meshes imported in metres."
    return {
        "schema": SCHEMA, "version": adapter.version, "profile": adapter.profile,
        "interface": interface, "mesh_family": mesh_family,
        "verification_status": plan["capability_status"] if plan["capability_status"] != "unverified" else CANDIDATE,
        "quirks": _quirks(adapter.version, interface),
        "artifact_name": artifact_name, "artifact_content": content,
        "case_name": case_name, "input_mesh": source, "output_mesh": output,
        "processors": processors, "layers": layers, "first_layer_m": first_layer_m, "growth_rate": growth_rate,
        "layers_applied_by_artifact": interface != "tui_journal",
        "validation_scope": scope, "launch": launch,
        "verification_scope": plan["warnings"][0]["detail"],
        "execution_status": "not_run", "process_started": False,
    }
