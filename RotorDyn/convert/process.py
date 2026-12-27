# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026 RotorDyn Studio contributors
"""Start of the programs that the converter uses (gmsh, CalculiX) at the full speed of the computer.

Windows 11 runs a program without a window on the slow cores of the processor and at a low clock to save power
(PROCESS_POWER_THROTTLING_EXECUTION_SPEED). rotordyn switches this off for itself; gmsh and CalculiX do not, so the
converter does it for them and for its own process.
"""
import ctypes
import os
import subprocess


class _Throttling(ctypes.Structure):         # PROCESS_POWER_THROTTLING_STATE
    _fields_ = [("Version", ctypes.c_ulong), ("ControlMask", ctypes.c_ulong), ("StateMask", ctypes.c_ulong)]


def _power_throttling(function, access, pid, state):
    """Calls SetProcessInformation or GetProcessInformation for the property ProcessPowerThrottling; True on success."""
    k = ctypes.WinDLL("kernel32")
    k.OpenProcess.restype = ctypes.c_void_p
    k.OpenProcess.argtypes = [ctypes.c_ulong, ctypes.c_int, ctypes.c_ulong]
    k.CloseHandle.argtypes = [ctypes.c_void_p]
    f = getattr(k, function)
    f.argtypes = [ctypes.c_void_p, ctypes.c_int, ctypes.c_void_p, ctypes.c_ulong]
    h = k.OpenProcess(access, 0, pid)
    if not h:
        return False
    try:
        return bool(f(h, 4, ctypes.byref(state), ctypes.sizeof(state)))
    finally:
        k.CloseHandle(h)


def full_speed(pid=None):
    """Switches the power throttling off for the process `pid` (default: this process). Returns True when Windows has
    accepted it; on other systems nothing changes."""
    return os.name == "nt" and _power_throttling("SetProcessInformation", 0x0200, pid or os.getpid(),
                                                 _Throttling(1, 1, 0))


def throttling(pid=None):
    """(ControlMask, StateMask) of a process: (1, 0) after full_speed, (0, 0) when Windows decides; None elsewhere."""
    s = _Throttling(1, 0, 0)
    if os.name != "nt" or not _power_throttling("GetProcessInformation", 0x0400, pid or os.getpid(), s):
        return None
    return s.ControlMask, s.StateMask


def run(cmd, timeout=None, **options):
    """subprocess.run(cmd, capture_output=True) without input, at full speed."""
    with subprocess.Popen(cmd, stdin=subprocess.DEVNULL, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                          **options) as p:
        full_speed(p.pid)
        try:
            out, err = p.communicate(timeout=timeout)
        except BaseException:
            p.kill()
            p.communicate()
            raise
    return subprocess.CompletedProcess(cmd, p.returncode, out, err)
