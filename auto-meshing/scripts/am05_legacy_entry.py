"""Run a trusted legacy stage under the AM-05 process supervisor."""

import ast
import ntpath
import os
import runpy
import subprocess
import sys
from pathlib import Path


class ExternalCleanupRefused(RuntimeError):
    """Leave process cleanup to the enclosing Windows Job supervisor."""


def executable_name(value):
    return ntpath.basename(os.fsdecode(value)).lower().removesuffix(".exe")


RESTRICTED = {"taskkill", "tskill", "cmd", "powershell", "pwsh", "wmic"}


def audit_spawn(event, args):
    if event in {"os.system", "os.startfile", "os.startfile/2"}:
        raise ExternalCleanupRefused(f"{event} is unavailable in a supervised stage")
    if event == "subprocess.Popen" and args[0] is not None and executable_name(args[0]) in RESTRICTED:
        raise ExternalCleanupRefused("external process cleanup refused")


def supervised_command(argv, *, executable, launcher):
    """Preserve legacy interpreter flags and apply the guard to nested Python scripts."""
    if not isinstance(argv, (tuple, list)) or not argv:
        raise ExternalCleanupRefused("a supervised stage requires an argument list")
    binary = executable or argv[0]
    name = executable_name(binary)
    if name in RESTRICTED:
        raise ExternalCleanupRefused("external process cleanup refused")
    if name not in {"python", "python3", "pythonw", executable_name(sys.executable)}:
        return argv
    if Path(os.fsdecode(binary)).resolve() != Path(sys.executable).resolve():
        raise ExternalCleanupRefused("nested Python interpreter does not match the supervised runtime")
    index = 1
    while index < len(argv):
        option = os.fsdecode(argv[index])
        if option in {"-B", "-u", "-s", "-E", "-I", "-S"}:
            index += 1
        elif option == "-X" and index + 1 < len(argv):
            index += 2
        elif option.startswith("-X") and len(option) > 2:
            index += 1
        else:
            break
    if index == len(argv) or Path(os.fsdecode(argv[index])).suffix.lower() != ".py":
        raise ExternalCleanupRefused("nested Python must invoke an explicit script")
    if Path(os.fsdecode(argv[index])).resolve() == launcher:
        return argv
    return [*argv[:index], str(launcher), *argv[index:]]


OVERRIDE_STAGES = {
    "curved_cad.py", "curved_native.py", "complex_cad.py",
    "complex_native_stage.py", "complex_shell.py",
}
CHT_OVERRIDE_STAGES = {"shell_native_roundtrip_v2.py", "solver_quality_probe_v3.py"}


def execute_private_stage(script, output):
    if script.name not in OVERRIDE_STAGES | CHT_OVERRIDE_STAGES:
        raise ValueError("Unrecognized private output override")
    module = ast.parse(script.read_bytes(), filename=str(script))
    entry = module.body[-1]
    if not (isinstance(entry, ast.If) and "__name__" in ast.unparse(entry.test)
            and "__main__" in ast.unparse(entry.test)):
        raise ValueError("Pinned stage does not have the expected entry point")
    target = "SSD_TASK_ROOT" if script.name in CHT_OVERRIDE_STAGES else "SSD"
    module.body.insert(-1, ast.parse(f"{target} = __am05_output").body[0])
    run_globals = {"__name__": "__main__", "__file__": str(script), "__package__": None,
                   "__am05_output": Path(output).resolve(strict=True)}
    exec(compile(ast.fix_missing_locations(module), str(script), "exec"), run_globals)


def main():
    script = Path(sys.argv[1]).resolve(strict=True)
    launcher = Path(__file__).resolve()
    if script == launcher or script.suffix.lower() != ".py":
        raise ExternalCleanupRefused("supervised entry must name a different Python script")

    class SupervisedPopen(subprocess.Popen):
        def __init__(self, args, *positional, **options):
            if positional or options.get("shell"):
                raise ExternalCleanupRefused("unsupported legacy subprocess invocation")
            rewritten = supervised_command(args, executable=options.get("executable"), launcher=launcher)
            super().__init__(rewritten, **options)

    subprocess.Popen = SupervisedPopen
    sys.addaudithook(audit_spawn)
    sys.argv = [str(script), *sys.argv[2:]]
    sys.path[0] = str(script.parent)
    private_output = os.environ.pop("AM05_STAGE_SSD", None)
    if private_output:
        execute_private_stage(script, private_output)
    else:
        runpy.run_path(str(script), run_name="__main__")


if __name__ == "__main__":
    main()
