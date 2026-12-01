import json
import os
from pathlib import Path
import subprocess
import sys
import time

import pytest

pytestmark = pytest.mark.skipif(os.name != "nt", reason="Windows Job Object tests")


@pytest.fixture
def supervisor(monkeypatch):
    scripts = Path(__file__).resolve().parents[1] / "auto-meshing" / "scripts"
    monkeypatch.syspath_prepend(str(scripts))
    import am05_process

    return am05_process


def run(supervisor, tmp_path, code, *, timeout_s=10, monitor=None, env=None):
    stdout, stderr = tmp_path / "stdout.log", tmp_path / "stderr.log"
    with stdout.open("wb") as out, stderr.open("wb") as err:
        result = supervisor.run_command(
            [sys.executable, "-B", "-c", code], cwd=tmp_path,
            env=env, stdout=out, stderr=err, timeout_s=timeout_s, monitor=monitor,
        )
    return result, stdout.read_text(encoding="utf-8"), stderr.read_text(encoding="utf-8")


def is_alive(identity):
    process = sys.modules["am05_process"]
    job = object.__new__(process.WindowsJob)
    job.api = process.ct.WinDLL("kernel32", use_last_error=True)
    job._bind_api()
    rights = process.PROCESS_QUERY_LIMITED_INFORMATION | process.SYNCHRONIZE
    handle = job.api.OpenProcess(rights, False, identity.pid)
    if not handle:
        error = process.ct.get_last_error()
        if error == 87:  # ERROR_INVALID_PARAMETER: the PID no longer exists.
            return False
        raise process.ct.WinError(error)
    try:
        if job._identity(identity.pid, handle) != identity:
            return False
        status = job.api.WaitForSingleObject(handle, 0)
        assert status in (0, process.WAIT_TIMEOUT)
        return status == process.WAIT_TIMEOUT
    finally:
        job.api.CloseHandle(handle)


def test_stdio_environment_and_exact_exit_code(supervisor, tmp_path):
    code = """
import os, pathlib, sys
print(pathlib.Path.cwd().name)
print(os.environ['AM05_CANARY'])
print('stderr canary', file=sys.stderr)
assert not sys.stdin.read()
raise SystemExit(259)
"""
    env = dict(os.environ, AM05_CANARY="custom canary environment")
    result, out, err = run(supervisor, tmp_path, code, env=env)
    assert result.status == "process_failed"
    assert result.returncode == 259
    assert result.cleanup_verified
    assert result.root in result.observed and not is_alive(result.root)
    assert out.splitlines() == [tmp_path.name, "custom canary environment"]
    assert err.splitlines() == ["stderr canary"]


def test_timeout_kills_nested_owned_processes_and_spares_unrelated(supervisor, tmp_path):
    unrelated = subprocess.Popen([sys.executable, "-B", "-c", "import time; time.sleep(60)"])
    try:
        grandchild = "import os, time; print(os.getpid(), flush=True); time.sleep(60)"
        child = (
            "import os, subprocess, sys, time; print(os.getpid(), flush=True); "
            f"subprocess.Popen([sys.executable, '-B', '-c', {grandchild!r}]); time.sleep(60)"
        )
        root = (
            "import os, subprocess, sys, time; print(os.getpid(), flush=True); "
            f"subprocess.Popen([sys.executable, '-B', '-c', {child!r}]); time.sleep(60)"
        )
        result, out, err = run(supervisor, tmp_path, root, timeout_s=2.5)
        pids = {int(pid) for pid in out.splitlines()}
        assert err == ""
        assert len(pids) == 3
        assert result.status == "timed_out"
        assert result.reason == "deadline_expired"
        assert result.cleanup_verified and not result.cleanup_error
        assert pids <= {identity.pid for identity in result.observed}
        assert unrelated.pid not in {identity.pid for identity in result.observed}
        assert all(not is_alive(identity) for identity in result.observed)
        assert unrelated.poll() is None
    finally:
        unrelated.terminate()
        unrelated.wait(timeout=5)


def test_no_breakaway_and_wait_for_child_after_successful_parent_exit(supervisor, tmp_path):
    child = "import time; time.sleep(.25); open('done', 'w').close()"
    code = f"""
import subprocess, sys
try:
    subprocess.Popen([sys.executable, '-B', '-c', 'pass'], creationflags=0x01000000)
except PermissionError as exc:
    assert exc.winerror == 5
else:
    raise AssertionError('breakaway permitted')
subprocess.Popen([sys.executable, '-B', '-c', {child!r}])
"""
    result, _, err = run(supervisor, tmp_path, code)
    assert result.status == "completed", err
    assert result.cleanup_verified
    assert len(result.observed) >= 2
    assert (tmp_path / "done").is_file()


def test_kernel_assignment_failure_never_creates_canary(supervisor, tmp_path, monkeypatch):
    create = supervisor.WindowsJob._create_suspended

    def invalid_job_attribute(job, *args):
        actual_handle = job.job
        job.job = None
        try:
            create(job, *args)
        finally:
            job.job = actual_handle

    monkeypatch.setattr(supervisor.WindowsJob, "_create_suspended", invalid_job_attribute)
    result, out, err = run(
        supervisor, tmp_path, "open('ran', 'w').close(); print('root executed')"
    )
    assert result.status == "launch_failed"
    assert "WinError" in result.reason
    assert result.cleanup_verified and result.root is None
    assert not (tmp_path / "ran").exists()
    assert out == err == ""


def test_local_resource_stop_and_monitor_exception_cleanup(supervisor, tmp_path):
    def monitor(elapsed_s, identities):
        if elapsed_s > 0.25 and identities:
            return "test_resource_floor"
        return None

    code = "import time; time.sleep(60)"
    result, _, _ = run(supervisor, tmp_path, code, monitor=monitor)
    assert result.status == "aborted"
    assert result.reason == "test_resource_floor"
    assert result.cleanup_verified and not is_alive(result.root)

    def bad_monitor(elapsed_s, identities):
        raise OSError("injected monitor failure")

    result, _, _ = run(supervisor, tmp_path, code, monitor=bad_monitor)
    assert result.status == "supervisor_error"
    assert result.reason == "OSError: injected monitor failure"
    assert result.cleanup_verified and not is_alive(result.root)


def test_single_native_slot_rejects_other_python_process(supervisor, tmp_path):
    script = """
import sys
sys.path.insert(0, sys.argv[1])
from am05_process import native_slot, NativeSlotUnavailable
try:
    with native_slot():
        print('acquired')
except NativeSlotUnavailable:
    print('blocked')
"""
    command = [sys.executable, "-B", "-c", script, str(Path(supervisor.__file__).parent)]
    with supervisor.native_slot():
        with pytest.raises(supervisor.NativeSlotUnavailable):
            with supervisor.native_slot():
                pytest.fail("reentrant second slot")
        blocked = subprocess.run(command, cwd=tmp_path, capture_output=True, timeout=5, check=True)
    acquired = subprocess.run(command, cwd=tmp_path, capture_output=True, timeout=5, check=True)
    assert blocked.stdout.strip() == b"blocked"
    assert acquired.stdout.strip() == b"acquired"


def test_abandoned_slot_requires_explicit_refusal(supervisor, tmp_path):
    api = supervisor.ct.WinDLL("kernel32", use_last_error=True)
    api.CreateMutexW.argtypes = (supervisor.ct.c_void_p, supervisor.wt.BOOL, supervisor.wt.LPCWSTR)
    api.CreateMutexW.restype = supervisor.wt.HANDLE
    api.CloseHandle.argtypes = (supervisor.wt.HANDLE,)
    api.CloseHandle.restype = supervisor.wt.BOOL
    keeper = api.CreateMutexW(None, False, supervisor._SLOT_NAME)
    assert keeper
    owner = None
    code = """
from pathlib import Path
import sys, time
sys.path.insert(0, sys.argv[1])
from am05_process import native_slot
with native_slot():
    Path('held').touch()
    time.sleep(60)
"""
    try:
        command = [sys.executable, "-B", "-c", code, str(Path(supervisor.__file__).parent)]
        owner = subprocess.Popen(command, cwd=tmp_path)
        held = tmp_path / "held"
        deadline = time.monotonic() + 6
        while not held.is_file() and owner.poll() is None and time.monotonic() < deadline:
            time.sleep(.05)
        assert held.is_file()
        owner.terminate()
        owner.wait(timeout=5)
        with pytest.raises(supervisor.NativeSlotUnavailable, match="Abandoned"):
            with supervisor.native_slot():
                pytest.fail("abandoned slot was used")
    finally:
        if owner is not None and owner.poll() is None:
            owner.terminate()
            owner.wait(timeout=5)
        api.CloseHandle(keeper)


def test_nonzero_root_exit_immediately_cleans_job_with_live_child(supervisor, tmp_path, monkeypatch):
    wait = supervisor.WindowsJob._wait
    delayed = set()
    verified = set()

    def observe_cleanup(job, handle, timeout_ms):
        exited = wait(job, handle, timeout_ms)
        if handle != job.process.hProcess and exited and not job.member_pids():
            if handle not in delayed:
                delayed.add(handle)
                return False
            verified.add(handle)
        return exited

    monkeypatch.setattr(supervisor.WindowsJob, "_wait", observe_cleanup)
    child = "import os, time; print(os.getpid(), flush=True); time.sleep(60)"
    code = f"""
import subprocess, sys, time
subprocess.Popen([sys.executable, '-B', '-c', {child!r}])
time.sleep(.4)
raise SystemExit(11)
"""
    result, out, err = run(supervisor, tmp_path, code, timeout_s=20)
    assert err == ""
    assert result.status == "process_failed" and result.returncode == 11
    assert result.elapsed_s < 4 and result.cleanup_verified
    assert int(out.strip()) in {identity.pid for identity in result.observed}
    assert delayed and verified == delayed
    assert all(not is_alive(identity) for identity in result.observed)


def test_supervisor_death_kills_job_via_handle_close(supervisor, tmp_path):
    child = "import os, time; print(os.getpid(), flush=True); time.sleep(60)"
    root = f"""
import os, subprocess, sys, time
print(os.getpid(), flush=True)
subprocess.Popen([sys.executable, '-B', '-c', {child!r}])
time.sleep(60)
"""
    helper = f"""
from dataclasses import asdict
import json, pathlib, sys
sys.path.insert(0, sys.argv[1])
from am05_process import run_command
def monitor(elapsed, members):
    pids = set(map(int, pathlib.Path('canary.out').read_text().splitlines()))
    if len(pids) == 2 and pids <= {{item.pid for item in members}}:
        pathlib.Path('observed.tmp').write_text(json.dumps([asdict(item) for item in members]))
        pathlib.Path('observed.tmp').replace('observed.json')
with open('canary.out', 'wb') as out, open('canary.err', 'wb') as err:
    run_command([sys.executable, '-B', '-c', {root!r}], cwd=pathlib.Path.cwd(),
                env=None, stdout=out, stderr=err, timeout_s=15, monitor=monitor)
"""
    command = [sys.executable, "-B", "-c", helper, str(Path(supervisor.__file__).parent)]
    proc = subprocess.Popen(command, cwd=tmp_path)
    try:
        observed = tmp_path / "observed.json"
        deadline = time.monotonic() + 6
        while not observed.is_file() and proc.poll() is None and time.monotonic() < deadline:
            time.sleep(.05)
        assert observed.is_file(), (tmp_path / "canary.err").read_text()
        members = [supervisor.ProcessIdentity(**row) for row in json.loads(observed.read_text())]
        canaries = set(map(int, (tmp_path / "canary.out").read_text().splitlines()))
        assert all(is_alive(item) for item in members if item.pid in canaries)
    finally:
        if proc.poll() is None:
            proc.terminate()
        proc.wait(timeout=5)
    deadline = time.monotonic() + 5
    while any(is_alive(item) for item in members) and time.monotonic() < deadline:
        time.sleep(.05)
    assert all(not is_alive(item) for item in members)


def test_supervisor_death_before_initial_thread_runs_still_cleans_job(supervisor, tmp_path):
    helper = """
from dataclasses import asdict
import json, pathlib, sys, time
sys.path.insert(0, sys.argv[1])
from am05_process import WindowsJob, run_command
create = WindowsJob._create_suspended
def pause_before_resume(job, *args):
    create(job, *args)
    identity = job._identity(job.process.dwProcessId, job.process.hProcess)
    pathlib.Path('suspended.tmp').write_text(json.dumps(asdict(identity)))
    pathlib.Path('suspended.tmp').replace('suspended.json')
    time.sleep(10)
WindowsJob._create_suspended = pause_before_resume
with open('out', 'wb') as out, open('err', 'wb') as err:
    run_command([sys.executable, '-B', '-c', "open('ran', 'w').close()"], cwd=pathlib.Path.cwd(),
                env=None, stdout=out, stderr=err, timeout_s=15)
"""
    command = [sys.executable, "-B", "-c", helper, str(Path(supervisor.__file__).parent)]
    proc = subprocess.Popen(command, cwd=tmp_path)
    try:
        observed = tmp_path / "suspended.json"
        deadline = time.monotonic() + 6
        while not observed.is_file() and proc.poll() is None and time.monotonic() < deadline:
            time.sleep(.05)
        assert observed.is_file()
        member = supervisor.ProcessIdentity(**json.loads(observed.read_text()))
        assert is_alive(member)
        assert not (tmp_path / "ran").exists()
    finally:
        if proc.poll() is None:
            proc.terminate()
        proc.wait(timeout=5)
    deadline = time.monotonic() + 5
    while is_alive(member) and time.monotonic() < deadline:
        time.sleep(.05)
    assert not is_alive(member)
    assert not (tmp_path / "ran").exists()
