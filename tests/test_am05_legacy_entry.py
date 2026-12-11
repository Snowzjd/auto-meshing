import os
import sys
from pathlib import Path

SCRIPTS = Path(__file__).resolve().parents[1] / "auto-meshing" / "scripts"
sys.path.insert(0, str(SCRIPTS))
from am05_process import run_command


def test_nested_legacy_cleanup_deferred_to_owned_job(tmp_path):
    leaf = tmp_path / "leaf.py"
    leaf.write_text(
        "import subprocess\n"
        "subprocess.run(['taskkill', '/AM05-canary'], check=True)\n",
        encoding="utf-8",
    )
    parent = tmp_path / "parent.py"
    parent.write_text(
        "import subprocess, sys\n"
        "subprocess.run([sys.executable, '-B', '-X', 'utf8', sys.argv[1]], check=True)\n",
        encoding="utf-8",
    )
    log = tmp_path / "owned.log"
    with log.open("xb") as stream:
        result = run_command(
            [sys.executable, "-B", str(SCRIPTS / "am05_legacy_entry.py"),
             str(parent), str(leaf)],
            cwd=tmp_path, env=dict(os.environ), stdout=stream, stderr=stream,
            timeout_s=20,
        )
    assert result.status == "process_failed"
    assert result.cleanup_verified
    assert "ExternalCleanupRefused: external process cleanup refused" in log.read_text(encoding="utf-8")

def test_scoped_ssd_override_rebinds_only_the_private_child(tmp_path):
    script = tmp_path / "solver_quality_probe_v3.py"
    script.write_text(
        "import os, sys\n"
        "from pathlib import Path\n"
        "SSD_TASK_ROOT = Path('historical-root')\n"
        "def main():\n"
        "    assert 'AM05_STAGE_SSD' not in os.environ\n"
        "    Path(sys.argv[1]).write_text(str(SSD_TASK_ROOT), encoding='utf-8')\n"
        "if __name__ == '__main__':\n"
        "    main()\n",
        encoding="utf-8",
    )
    output = tmp_path / "output.txt"
    with (tmp_path / "native.log").open("xb") as stream:
        result = run_command(
            [sys.executable, "-B", str(SCRIPTS / "am05_legacy_entry.py"), str(script), str(output)],
            cwd=tmp_path, env={**os.environ, "AM05_STAGE_SSD": str(tmp_path)},
            stdout=stream, stderr=stream, timeout_s=20,
        )
    assert result.status == "completed" and result.cleanup_verified
    assert Path(output.read_text(encoding="utf-8")) == tmp_path
    assert "historical-root" in script.read_text(encoding="utf-8")
