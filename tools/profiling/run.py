"""Run one fixed benchmark per process; emit benchmark and OS measurements as JSONL."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import ctypes
import json
import math
import os
import pathlib
import signal
import subprocess
import sys
import tempfile
import threading
import time


def command_json(text):
    value = json.loads(text)
    if not isinstance(value, list) or not value or not all(isinstance(item, str) for item in value):
        raise ValueError("command must be a nonempty JSON array of strings")
    return value


def measure(command, input_text=None, timeout=None, wrapped=False):
    with tempfile.TemporaryFile() as output, tempfile.TemporaryFile() as errors, tempfile.TemporaryFile() as source:
        if input_text is not None:
            source.write(input_text.encode())
            source.seek(0)
        timed_out = False
        start = time.perf_counter()
        process = subprocess.Popen(command, stdin=source, stdout=output, stderr=errors,
            start_new_session=timeout is not None and os.name != "nt")
        remaining = None if timeout is None else max(0, timeout - (time.perf_counter() - start))
        if os.name == "nt":
            try:
                process.wait(timeout=remaining)
            except subprocess.TimeoutExpired:
                timed_out = True
                if wrapped:
                    subprocess.run(["taskkill", "/PID", str(process.pid), "/T", "/F"],
                        stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=False)
                process.kill()
                process.wait()
            wall = time.perf_counter() - start
            from ctypes import wintypes
            kernel = ctypes.WinDLL("kernel32", use_last_error=True)
            psapi = ctypes.WinDLL("psapi", use_last_error=True)
            kernel.GetProcessTimes.argtypes = [wintypes.HANDLE] + [ctypes.POINTER(wintypes.FILETIME)] * 4

            class Memory(ctypes.Structure):
                _fields_ = [("cb", wintypes.DWORD), ("PageFaultCount", wintypes.DWORD)] + [
                    (name, ctypes.c_size_t) for name in (
                        "PeakWorkingSetSize", "WorkingSetSize", "QuotaPeakPagedPoolUsage", "QuotaPagedPoolUsage",
                        "QuotaPeakNonPagedPoolUsage", "QuotaNonPagedPoolUsage", "PagefileUsage", "PeakPagefileUsage")]

            psapi.GetProcessMemoryInfo.argtypes = [wintypes.HANDLE, ctypes.POINTER(Memory), wintypes.DWORD]
            times = [wintypes.FILETIME() for _ in range(4)]
            handle = wintypes.HANDLE(int(process._handle))
            if not kernel.GetProcessTimes(handle, *[ctypes.byref(value) for value in times]):
                raise ctypes.WinError(ctypes.get_last_error())
            memory = Memory()
            memory.cb = ctypes.sizeof(memory)
            if not psapi.GetProcessMemoryInfo(handle, ctypes.byref(memory), memory.cb):
                raise ctypes.WinError(ctypes.get_last_error())
            cpu = sum((value.dwHighDateTime << 32) + value.dwLowDateTime for value in times[2:]) / 10_000_000
            peak = memory.PeakWorkingSetSize
            memory_kind = "peak_working_set_bytes"
        else:
            # wait4 must reap the child itself to retain this process's resource usage.
            def expire():
                nonlocal timed_out
                try:
                    os.killpg(process.pid, signal.SIGKILL)
                except ProcessLookupError:
                    return
                timed_out = True

            if remaining is not None:
                timer = threading.Timer(remaining, expire)
                timer.start()
            try:
                _, status, usage = os.wait4(process.pid, 0)
                wall = time.perf_counter() - start
            finally:
                if remaining is not None:
                    timer.cancel()
                    timer.join()
            process.returncode = os.waitstatus_to_exitcode(status)
            cpu = usage.ru_utime + usage.ru_stime
            peak = usage.ru_maxrss * (1 if sys.platform == "darwin" else 1024)
            memory_kind = "peak_rss_bytes"
        output.seek(0)
        errors.seek(0)
        stdout = output.read().decode(errors="replace" if timed_out else "strict")
        return process.returncode, stdout, errors.read().decode(errors="replace"), {
            "wall_seconds": wall, "cpu_seconds": cpu, memory_kind: peak,
            "timeout_seconds": timeout, "timed_out": timed_out,
            "measurement_scope": "process" if os.name == "nt" else "process_and_waited_children",
        }


def records(text):
    rows = []
    for line in text.splitlines():
        value = json.loads(line)
        if not isinstance(value, dict) or not isinstance(value.get("case"), str):
            raise ValueError("expected benchmark JSON object")
        if value.get("phase") == "stage":
            if not value.get("stage") or value.get("status") not in ("VALUE", "NOT_APPLICABLE"):
                raise ValueError("invalid benchmark stage")
        elif value.get("phase") != "production" or value.get("status") not in (
                "VALUE", "CONDITIONAL", "UNEVALUATED", "PROOF", "COMPLETE", "INCOMPLETE", "ERROR"):
            raise ValueError("unknown benchmark phase or status")
        rows.append(value)
    if not rows:
        raise ValueError("benchmark produced no records")
    return rows


def positive(text):
    value = int(text)
    if value <= 0:
        raise argparse.ArgumentTypeError("expected positive integer")
    return value


def samples(args, cases):
    def sample(case):
        command = (args.wrapper_json or []) + [str(args.executable.resolve()), "--case", case,
            "--precision", str(args.precision), "--steps", str(args.steps), "--repeat", str(args.inner_repeat)]
        if args.levels is not None:
            command.extend(["--levels", str(args.levels)])
        if args.core_check:
            command.append("--core-check")
        if args.algorithm:
            command.extend(["--algorithm", args.algorithm])
        if args.basis_only:
            command.append("--basis-only")
        if args.solve_only:
            command.append("--solve-only")
        return case, command, measure(command, timeout=args.timeout, wrapped=bool(args.wrapper_json))

    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        for repetition in range(args.repetitions):
            for case, command, result in pool.map(sample, cases):
                yield repetition, case, command, result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=pathlib.Path)
    selection = parser.add_mutually_exclusive_group(required=True)
    selection.add_argument("--case", action="append", help="fixture ID; repeat to run multiple cases")
    selection.add_argument("--suite", choices=("g09", "i05"), help="all matching fixtures, including controls")
    parser.add_argument("--algorithm", choices=("buchberger", "f5", "f4", "modular"))
    parser.add_argument("--basis-only", action="store_true", help="stop after g09 basis construction")
    parser.add_argument("--solve-only", action="store_true", help="measure g09 end-to-end solve without diagnostic stages")
    parser.add_argument("--timeout", type=float, help="external wall deadline in seconds per fresh case process")
    parser.add_argument("--jobs", type=positive, default=1, help="number of simultaneous case processes")
    parser.add_argument("--repetitions", type=positive, default=3)
    parser.add_argument("--inner-repeat", type=positive, default=1)
    parser.add_argument("--precision", type=positive, default=34)
    parser.add_argument("--levels", type=positive, help="number of shared DAG recurrence steps")
    parser.add_argument("--core-check", action="store_true", help="optional separate core arithmetic diagnostic")
    parser.add_argument("--steps", type=int, default=0, help="step budget; 0 uses the kernel's unlimited default")
    parser.add_argument("--wrapper-json", type=command_json)
    parser.add_argument("--verify-command-json", type=command_json)
    args = parser.parse_args()
    if args.steps < 0:
        parser.error("steps must be nonnegative")
    if args.timeout is not None and (not math.isfinite(args.timeout) or args.timeout <= 0):
        parser.error("timeout must be positive and finite")
    cases = args.case
    if args.suite:
        listed = subprocess.run([str(args.executable.resolve()), "--list"], capture_output=True, text=True, check=False)
        if listed.returncode:
            parser.error(listed.stderr or "could not list benchmarks")
        cases = [case for case in listed.stdout.splitlines() if case.startswith(args.suite + "_")]
        if not cases:
            parser.error("no fixtures in requested suite")
    result = 0
    for repetition, case, command, (code, stdout, stderr, metrics) in samples(args, cases):
        if stderr:
            sys.stderr.write(stderr)
        timed_out = metrics["timed_out"]
        print(json.dumps(dict(phase="process", case=case, repetition=repetition, command=command, exit_code=code,
            status="TIMEOUT" if timed_out else "EXIT", jobs=args.jobs, wrapped=bool(args.wrapper_json), **metrics)), flush=True)
        if timed_out:
            result = result or 124
            # The last line may have been cut off. Preserve complete stage measurements.
            stdout = stdout.rpartition("\n")[0]
            if not stdout:
                continue
        try:
            rows = records(stdout)
            completed = sum(row["phase"] == "production" or
                            (args.basis_only and row.get("stage") == "basis") for row in rows)
            if (not timed_out and completed != args.inner_repeat) or any(row["case"] != case for row in rows):
                raise ValueError("benchmark record count or case mismatch")
        except ValueError as error:
            print(json.dumps(dict(phase="runner_error", case=case, repetition=repetition, error=str(error), stdout=stdout)), flush=True)
            result = result or 2
            rows = []
        for row in rows:
            row["process_repetition"] = repetition
            print(json.dumps(row), flush=True)
            if args.verify_command_json and row.get("status") != "ERROR" and (
                    row["phase"] == "production" or (args.basis_only and row.get("stage") == "basis")):
                verify_code, verified, verify_stderr, verify_metrics = measure(
                    args.verify_command_json, json.dumps(row) + "\n")
                if verify_stderr:
                    sys.stderr.write(verify_stderr)
                try:
                    verification = json.loads(verified)
                    if not isinstance(verification, dict) or verification.get("status") not in (
                            "EXACT", "SAMPLED", "UNRESOLVED", "MISMATCH", "ERROR"):
                        raise ValueError("unknown verification status")
                except ValueError as error:
                    verification = dict(status="ERROR", error=str(error), stdout=verified)
                    verify_code = verify_code or 2
                if verification["status"] in ("MISMATCH", "ERROR"):
                    verify_code = verify_code or 1
                print(json.dumps(dict(phase="verification", case=case, repetition=repetition,
                    inner_repetition=row.get("repetition"), exit_code=verify_code,
                    result=verification, **verify_metrics)), flush=True)
                result = result or (verify_code if verify_code > 0 else 1 if verify_code else 0)
        result = result or (code if code > 0 else 1 if code else 0)
    return result


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (OSError, ValueError) as error:
        print(str(error), file=sys.stderr)
        sys.exit(2)
