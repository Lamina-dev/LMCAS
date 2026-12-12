"""Run one fixed benchmark per process; emit benchmark and OS measurements as JSONL."""

import argparse
import ctypes
import json
import os
import pathlib
import subprocess
import sys
import tempfile
import time


def command_json(text):
    value = json.loads(text)
    if not isinstance(value, list) or not value or not all(isinstance(item, str) for item in value):
        raise ValueError("command must be a nonempty JSON array of strings")
    return value


def measure(command, input_text=None):
    with tempfile.TemporaryFile() as output, tempfile.TemporaryFile() as errors, tempfile.TemporaryFile() as source:
        if input_text is not None:
            source.write(input_text.encode())
            source.seek(0)
        start = time.perf_counter()
        process = subprocess.Popen(command, stdin=source, stdout=output, stderr=errors)
        if os.name == "nt":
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
            _, status, usage = os.wait4(process.pid, 0)
            wall = time.perf_counter() - start
            process.returncode = os.waitstatus_to_exitcode(status)
            cpu = usage.ru_utime + usage.ru_stime
            peak = usage.ru_maxrss * (1 if sys.platform == "darwin" else 1024)
            memory_kind = "peak_rss_bytes"
        output.seek(0)
        errors.seek(0)
        return process.returncode, output.read().decode(), errors.read().decode(errors="replace"), {
            "wall_seconds": wall, "cpu_seconds": cpu, memory_kind: peak,
            "measurement_scope": "process" if os.name == "nt" else "process_and_waited_children",
        }


def records(text):
    rows = []
    for line in text.splitlines():
        value = json.loads(line)
        if not isinstance(value, dict) or value.get("phase") != "production" or not isinstance(value.get("case"), str):
            raise ValueError("expected benchmark production JSON object")
        if value.get("status") not in ("VALUE", "CONDITIONAL", "UNEVALUATED", "PROOF", "COMPLETE", "INCOMPLETE", "ERROR"):
            raise ValueError("unknown benchmark status")
        rows.append(value)
    if not rows:
        raise ValueError("benchmark produced no records")
    return rows


def positive(text):
    value = int(text)
    if value <= 0:
        raise argparse.ArgumentTypeError("expected positive integer")
    return value


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=pathlib.Path)
    parser.add_argument("--case", required=True)
    parser.add_argument("--repetitions", type=positive, default=3)
    parser.add_argument("--inner-repeat", type=positive, default=1)
    parser.add_argument("--precision", type=positive, default=34)
    parser.add_argument("--core-check", action="store_true", help="optional separate core arithmetic diagnostic")
    parser.add_argument("--steps", type=int, default=0, help="step budget; 0 uses the kernel's unlimited default")
    parser.add_argument("--wrapper-json", type=command_json)
    parser.add_argument("--verify-command-json", type=command_json)
    args = parser.parse_args()
    if args.steps < 0:
        parser.error("steps must be nonnegative")
    command = (args.wrapper_json or []) + [str(args.executable.resolve()), "--case", args.case,
        "--precision", str(args.precision), "--steps", str(args.steps), "--repeat", str(args.inner_repeat)]
    if args.core_check:
        command.append("--core-check")
    result = 0
    for repetition in range(args.repetitions):
        code, stdout, stderr, metrics = measure(command)
        if stderr:
            sys.stderr.write(stderr)
        print(json.dumps(dict(phase="process", repetition=repetition, command=command, exit_code=code,
            wrapped=bool(args.wrapper_json), **metrics)), flush=True)
        try:
            rows = records(stdout)
            if len(rows) != args.inner_repeat or any(row["case"] != args.case for row in rows):
                raise ValueError("benchmark record count or case mismatch")
        except ValueError as error:
            print(json.dumps(dict(phase="runner_error", repetition=repetition, error=str(error), stdout=stdout)), flush=True)
            result = result or 2
            rows = []
        for row in rows:
            row["process_repetition"] = repetition
            print(json.dumps(row), flush=True)
            if args.verify_command_json and row.get("status") != "ERROR":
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
                print(json.dumps(dict(phase="verification", case=args.case, repetition=repetition,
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
