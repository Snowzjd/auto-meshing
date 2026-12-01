"""Run a trusted native command inside a private Windows Job Object."""

from __future__ import annotations

from contextlib import contextmanager
import ctypes as ct
from ctypes import wintypes as wt
from dataclasses import dataclass
import math
import os
from pathlib import Path
import subprocess
import threading
import time


CREATE_SUSPENDED = 0x00000004
CREATE_UNICODE_ENVIRONMENT = 0x00000400
EXTENDED_STARTUPINFO_PRESENT = 0x00080000
CREATE_NO_WINDOW = 0x08000000
USE_STD_HANDLES = 0x100
HANDLE_LIST = 0x00020002
JOB_LIST = 0x0002000D
JOB_PROCESS_IDS = 3
JOB_EXTENDED_LIMITS = 9
KILL_ON_JOB_CLOSE = 0x2000
MORE_DATA = 234
WAIT_TIMEOUT = 258
WAIT_ABANDONED = 128
PROCESS_QUERY_LIMITED_INFORMATION = 0x1000
SYNCHRONIZE = 0x00100000
CLEANUP_EXIT_CODE = 125
_SLOT_NAME = r"Local\AutoMeshing.AM05.Fluent.V221.NativeSlot"
_SLOT_LOCK = threading.Lock()


class NativeSlotUnavailable(RuntimeError):
    """No exclusive native runner slot could be proved available."""


@contextmanager
def native_slot():
    """Hold the single AM-05 CAD/Fluent slot for this Windows session."""
    if os.name != "nt":
        raise OSError("The AM-05 native runner slot requires Windows")
    if not _SLOT_LOCK.acquire(blocking=False):
        raise NativeSlotUnavailable("Another AM-05 native run holds the session slot")
    handle, acquired = None, False
    try:
        api = ct.WinDLL("kernel32", use_last_error=True)
        api.CreateMutexW.argtypes = (ct.c_void_p, wt.BOOL, wt.LPCWSTR)
        api.CreateMutexW.restype = wt.HANDLE
        api.WaitForSingleObject.argtypes = (wt.HANDLE, wt.DWORD)
        api.WaitForSingleObject.restype = wt.DWORD
        api.ReleaseMutex.argtypes = (wt.HANDLE,)
        api.ReleaseMutex.restype = wt.BOOL
        api.CloseHandle.argtypes = (wt.HANDLE,)
        api.CloseHandle.restype = wt.BOOL
        handle = api.CreateMutexW(None, False, _SLOT_NAME)
        if not handle:
            raise ct.WinError(ct.get_last_error())
        result = api.WaitForSingleObject(handle, 0)
        acquired = result in (0, WAIT_ABANDONED)
        if result == WAIT_ABANDONED:
            raise NativeSlotUnavailable("Abandoned AM-05 native runner slot; verify previous cleanup first")
        if result == WAIT_TIMEOUT:
            raise NativeSlotUnavailable("Another AM-05 native run holds the session slot")
        if not acquired:
            raise ct.WinError(ct.get_last_error())
        yield
    finally:
        try:
            if acquired and not api.ReleaseMutex(handle):
                raise ct.WinError(ct.get_last_error())
        finally:
            if handle:
                api.CloseHandle(handle)
            _SLOT_LOCK.release()


class BasicLimits(ct.Structure):
    _fields_ = [
        ("PerProcessUserTimeLimit", ct.c_longlong),
        ("PerJobUserTimeLimit", ct.c_longlong),
        ("LimitFlags", wt.DWORD),
        ("MinimumWorkingSetSize", ct.c_size_t),
        ("MaximumWorkingSetSize", ct.c_size_t),
        ("ActiveProcessLimit", wt.DWORD),
        ("Affinity", ct.c_size_t),
        ("PriorityClass", wt.DWORD),
        ("SchedulingClass", wt.DWORD),
    ]


class ExtendedLimits(ct.Structure):
    _fields_ = [
        ("BasicLimitInformation", BasicLimits),
        ("IoInfo", ct.c_ulonglong * 6),
        ("ProcessMemoryLimit", ct.c_size_t),
        ("JobMemoryLimit", ct.c_size_t),
        ("PeakProcessMemoryUsed", ct.c_size_t),
        ("PeakJobMemoryUsed", ct.c_size_t),
    ]


class StartupInfo(ct.Structure):
    _fields_ = [
        ("cb", wt.DWORD),
        ("lpReserved", wt.LPWSTR),
        ("lpDesktop", wt.LPWSTR),
        ("lpTitle", wt.LPWSTR),
        *[(name, wt.DWORD) for name in (
            "dwX", "dwY", "dwXSize", "dwYSize", "dwXCountChars", "dwYCountChars",
            "dwFillAttribute", "dwFlags",
        )],
        ("wShowWindow", wt.WORD),
        ("cbReserved2", wt.WORD),
        ("lpReserved2", ct.c_void_p),
        ("hStdInput", wt.HANDLE),
        ("hStdOutput", wt.HANDLE),
        ("hStdError", wt.HANDLE),
    ]


class StartupInfoEx(ct.Structure):
    _fields_ = [("StartupInfo", StartupInfo), ("lpAttributeList", ct.c_void_p)]


class ProcessInformation(ct.Structure):
    _fields_ = [
        ("hProcess", wt.HANDLE), ("hThread", wt.HANDLE),
        ("dwProcessId", wt.DWORD), ("dwThreadId", wt.DWORD),
    ]


@dataclass(frozen=True, order=True)
class ProcessIdentity:
    pid: int
    creation_time_100ns: int


@dataclass(frozen=True)
class ProcessResult:
    status: str
    returncode: int | None
    reason: str | None
    elapsed_s: float
    root: ProcessIdentity | None
    observed: tuple[ProcessIdentity, ...]
    cleanup_verified: bool
    cleanup_error: str | None


class WindowsJob:
    def __init__(self):
        if os.name != "nt":
            raise OSError("Native AM-05 process containment requires Windows")
        self.api = ct.WinDLL("kernel32", use_last_error=True)
        self.job = None
        self.process = ProcessInformation()
        self.assigned = False
        self.root = None
        self.observed = {}
        self._bind_api()
        self.job = self._checked(self.api.CreateJobObjectW(None, None))
        try:
            limits = ExtendedLimits()
            limits.BasicLimitInformation.LimitFlags = KILL_ON_JOB_CLOSE
            self._checked(self.api.SetInformationJobObject(
                self.job, JOB_EXTENDED_LIMITS, ct.byref(limits), ct.sizeof(limits)
            ))
        except BaseException:
            self.close()
            raise

    def _bind_api(self):
        ptr, handle, dword, boolean = ct.c_void_p, wt.HANDLE, wt.DWORD, wt.BOOL
        functions = {
            "CreateJobObjectW": (handle, ptr, wt.LPCWSTR),
            "SetInformationJobObject": (boolean, handle, ct.c_int, ptr, dword),
            "QueryInformationJobObject": (boolean, handle, ct.c_int, ptr, dword, ptr),
            "TerminateJobObject": (boolean, handle, wt.UINT),
            "InitializeProcThreadAttributeList": (boolean, ptr, dword, dword, ptr),
            "UpdateProcThreadAttribute": (boolean, ptr, dword, ct.c_size_t, ptr, ct.c_size_t, ptr, ptr),
            "DeleteProcThreadAttributeList": (None, ptr),
            "GetCurrentProcess": (handle,),
            "DuplicateHandle": (boolean, handle, handle, handle, ptr, dword, boolean, dword),
            "CreateProcessW": (boolean, wt.LPCWSTR, wt.LPWSTR, ptr, ptr, boolean, dword,
                               ptr, wt.LPCWSTR, ptr, ptr),
            "GetProcessTimes": (boolean, handle, ptr, ptr, ptr, ptr),
            "OpenProcess": (handle, dword, boolean, dword),
            "IsProcessInJob": (boolean, handle, handle, ptr),
            "ResumeThread": (dword, handle),
            "TerminateProcess": (boolean, handle, wt.UINT),
            "WaitForSingleObject": (dword, handle, dword),
            "GetExitCodeProcess": (boolean, handle, ptr),
            "CloseHandle": (boolean, handle),
        }
        for name, (result, *arguments) in functions.items():
            method = getattr(self.api, name)
            method.restype = result
            method.argtypes = arguments

    @staticmethod
    def _checked(value):
        if not value:
            raise ct.WinError(ct.get_last_error())
        return value

    def _identity(self, pid, handle):
        times = (wt.FILETIME(), wt.FILETIME(), wt.FILETIME(), wt.FILETIME())
        self._checked(self.api.GetProcessTimes(handle, *(ct.byref(value) for value in times)))
        created = (times[0].dwHighDateTime << 32) | times[0].dwLowDateTime
        if created <= 0:
            raise OSError("Invalid process creation time")
        return ProcessIdentity(pid, created)

    def _duplicate_stream(self, stream):
        import msvcrt

        current = self.api.GetCurrentProcess()
        copy = wt.HANDLE()
        self._checked(self.api.DuplicateHandle(
            current, msvcrt.get_osfhandle(stream.fileno()), current, ct.byref(copy), 0, True, 2
        ))
        return copy.value

    def _create_suspended(self, argv, cwd, env, stdout, stderr):
        size = ct.c_size_t()
        attribute_count = 2
        self.api.InitializeProcThreadAttributeList(None, attribute_count, 0, ct.byref(size))
        if not size.value:
            raise ct.WinError(ct.get_last_error())
        attribute_list = ct.create_string_buffer(size.value)
        self._checked(self.api.InitializeProcThreadAttributeList(
            attribute_list, attribute_count, 0, ct.byref(size)
        ))
        duplicates = []
        try:
            with open(os.devnull, "rb") as stdin:
                for stream in (stdin, stdout, stderr):
                    duplicates.append(self._duplicate_stream(stream))
            handles = (wt.HANDLE * len(duplicates))(*duplicates)
            self._checked(self.api.UpdateProcThreadAttribute(
                attribute_list, 0, HANDLE_LIST, handles, ct.sizeof(handles), None, None
            ))
            # Assign at CreateProcessW, so even a hard supervisor exit before
            # the first instruction can only leave a process in the private Job.
            job_list = (wt.HANDLE * 1)(self.job)
            self._checked(self.api.UpdateProcThreadAttribute(
                attribute_list, 0, JOB_LIST, job_list, ct.sizeof(job_list), None, None
            ))
            startup = StartupInfoEx()
            startup.StartupInfo.cb = ct.sizeof(startup)
            startup.StartupInfo.dwFlags = USE_STD_HANDLES
            startup.StartupInfo.hStdInput, startup.StartupInfo.hStdOutput, startup.StartupInfo.hStdError = duplicates
            startup.lpAttributeList = ct.cast(attribute_list, ct.c_void_p)
            command = ct.create_unicode_buffer(subprocess.list2cmdline(argv))
            environment = None
            if env is not None:
                entries = [f"{key}={env[key]}" for key in sorted(env, key=str.casefold)]
                environment = ct.create_unicode_buffer("\0".join(entries) + "\0")
            flags = CREATE_SUSPENDED | CREATE_UNICODE_ENVIRONMENT | EXTENDED_STARTUPINFO_PRESENT | CREATE_NO_WINDOW
            self._checked(self.api.CreateProcessW(
                argv[0], command, None, None, True, flags, environment, str(cwd),
                ct.byref(startup), ct.byref(self.process),
            ))
        finally:
            for handle in duplicates:
                self.api.CloseHandle(handle)
            self.api.DeleteProcThreadAttributeList(attribute_list)

    def launch(self, argv, cwd, env, stdout, stderr):
        self._create_suspended(argv, cwd, env, stdout, stderr)
        owned = wt.BOOL()
        self._checked(self.api.IsProcessInJob(self.process.hProcess, self.job, ct.byref(owned)))
        if not owned.value:
            raise OSError("Suspended process is outside the private Job")
        self.assigned = True
        self.root = self._identity(self.process.dwProcessId, self.process.hProcess)
        self.observed[self.root] = self.process.hProcess
        if self.api.ResumeThread(self.process.hThread) != 1:
            raise OSError("Could not resume the owned suspended process")

    def member_pids(self):
        slots = 32
        while True:
            class ProcessList(ct.Structure):
                _fields_ = [
                    ("assigned", wt.DWORD), ("listed", wt.DWORD), ("pids", ct.c_size_t * slots),
                ]

            data = ProcessList()
            if self.api.QueryInformationJobObject(
                self.job, JOB_PROCESS_IDS, ct.byref(data), ct.sizeof(data), None
            ):
                return tuple(data.pids[:data.listed])
            if ct.get_last_error() != MORE_DATA:
                raise ct.WinError(ct.get_last_error())
            slots = max(slots * 2, data.assigned)

    def members(self, pids):
        identities = []
        for pid in pids:
            rights = PROCESS_QUERY_LIMITED_INFORMATION | SYNCHRONIZE
            handle = self.api.OpenProcess(rights, False, pid)
            if not handle:
                continue
            try:
                owned = wt.BOOL()
                self._checked(self.api.IsProcessInJob(handle, self.job, ct.byref(owned)))
                if owned.value:
                    identity = self._identity(pid, handle)
                    identities.append(identity)
                    if identity not in self.observed:
                        self.observed[identity] = handle
                        handle = None
            finally:
                if handle:
                    self.api.CloseHandle(handle)
        return tuple(sorted(identities))

    def _wait(self, handle, timeout_ms):
        status = self.api.WaitForSingleObject(handle, timeout_ms)
        if status not in (0, WAIT_TIMEOUT):
            raise ct.WinError(ct.get_last_error())
        return status == 0

    def returncode(self):
        if not self.process.hProcess or not self._wait(self.process.hProcess, 0):
            return None
        code = wt.DWORD()
        self._checked(self.api.GetExitCodeProcess(self.process.hProcess, ct.byref(code)))
        return code.value

    def cleanup(self, timeout_s=10):
        if not self.process.hProcess:
            return
        if self.assigned:
            pids = self.member_pids()
            self.members(pids)
            if pids:
                self._checked(self.api.TerminateJobObject(self.job, CLEANUP_EXIT_CODE))
        elif self.returncode() is None:
            # Membership verification failed before the initial thread could run.
            self._checked(self.api.TerminateProcess(self.process.hProcess, CLEANUP_EXIT_CODE))
        deadline = time.monotonic() + timeout_s
        while True:
            root_exited = self.returncode() is not None
            # Windows may remove a process from the Job's active list before
            # signaling the process object. Retained handles cannot alias a
            # reused PID and let us verify actual termination across that gap.
            observed_exited = all(self._wait(handle, 0) for handle in self.observed.values())
            if root_exited and observed_exited and (not self.assigned or not self.member_pids()):
                return
            if time.monotonic() >= deadline:
                raise OSError("Owned process exit and empty Job Object were not verified")
            time.sleep(0.05)

    def close(self):
        # The Job handle is not inherited. Its close also enforces kill-on-close.
        handles = dict.fromkeys((self.job, self.process.hThread, self.process.hProcess, *self.observed.values()))
        for handle in handles:
            if handle:
                self.api.CloseHandle(handle)


def run_command(argv, *, cwd, env, stdout, stderr, timeout_s, poll_interval_s=0.1, monitor=None):
    """Launch a trusted program, supervise its private job, and verify shutdown.

    The optional monitor accepts elapsed seconds and observed live identities.
    It can return a stop reason. Job membership also contains transient or
    unobservable children, so sampled identities are a partial inventory.
    """
    for seconds in (timeout_s, poll_interval_s):
        if type(seconds) not in (int, float) or not math.isfinite(seconds) or seconds <= 0:
            raise ValueError("Timeout and poll interval must be positive and finite")
    command = [os.fspath(arg) for arg in argv]
    if not command or not all(isinstance(arg, str) and "\0" not in arg for arg in command):
        raise ValueError("A nonempty Unicode argument list is required")
    executable = Path(command[0])
    if not executable.is_absolute() or not executable.is_file() or executable.suffix.lower() != ".exe":
        raise ValueError("An explicit absolute Windows executable path is required")
    cwd = Path(cwd).resolve(strict=True)
    if not cwd.is_dir():
        raise ValueError("Working directory must be a directory")
    if env is not None and any(
        not isinstance(key, str) or not isinstance(value, str) or not key
        or "=" in key or "\0" in key or "\0" in value for key, value in env.items()
    ):
        raise ValueError("Invalid Windows environment block")
    started = time.monotonic()
    job = None
    status, reason, code, cleanup_error = "launch_failed", None, None, None
    try:
        job = WindowsJob()
        job.launch(command, cwd, env, stdout, stderr)
        status = "supervisor_error"
        while True:
            pids = job.member_pids()
            identities = job.members(pids)
            code = job.returncode()
            elapsed = time.monotonic() - started
            if elapsed >= timeout_s:
                status, reason = "timed_out", "deadline_expired"
                break
            if code is not None and (code or not pids):
                status = "completed" if code == 0 else "process_failed"
                break
            reason = monitor(elapsed, identities) if monitor is not None else None
            if reason is not None:
                if not isinstance(reason, str) or not reason.strip():
                    raise ValueError("Monitor stop reason must be a nonempty string")
                status = "aborted"
                break
            remaining_s = timeout_s - (time.monotonic() - started)
            time.sleep(max(0, min(poll_interval_s, remaining_s)))
    except KeyboardInterrupt:
        status, reason = "aborted", "interrupted"
    except Exception as exc:
        reason = f"{type(exc).__name__}: {exc}"
    finally:
        if job is not None:
            try:
                job.cleanup()
                code = job.returncode()
            except (Exception, KeyboardInterrupt) as exc:
                cleanup_error = f"{type(exc).__name__}: {exc}"
                status = "cleanup_failed"
            finally:
                job.close()
    return ProcessResult(
        status, code, reason, time.monotonic() - started,
        job.root if job else None, tuple(sorted(job.observed)) if job else (),
        cleanup_error is None, cleanup_error,
    )
