"""Precedence for the threads that must keep up with the HackRF (macOS).

Other programs under full load push a thread of normal priority onto the efficiency cores;
tracking then falls behind and signal is lost (live, 23 Dec 2026: three times more than
25 s). The class "user interactive" is not enough: windows, emulators and virtual
machines have it too. The time-constraint class, meant for audio and measuring, comes
before all of these; it needs no special rights. Elsewhere nothing happens.

App Nap takes all of this away again: macOS puts every thread of a program whose window is
covered or in the background at the lowest priority, with its child processes. Activity()
tells the system that the reception is time-critical.
"""

from __future__ import annotations

import ctypes
import sys
import threading
from typing import Optional

# mach/thread_policy.h
THREAD_STANDARD_POLICY, THREAD_TIME_CONSTRAINT_POLICY, THREAD_PRECEDENCE_POLICY = 1, 2, 3
WINDOW_IMPORTANCE = 15                # 31 + 15 = 46: priority of a window's thread
# the HackRF delivers a block every 50 ms: in each such period up to 30 ms of computing
PERIOD_S, COMPUTATION_S, CONSTRAINT_S = 0.050, 0.030, 0.050


class _Timebase(ctypes.Structure):
    _fields_ = [("numer", ctypes.c_uint32), ("denom", ctypes.c_uint32)]


class _TimeConstraint(ctypes.Structure):
    _fields_ = [("period", ctypes.c_uint32), ("computation", ctypes.c_uint32),
                ("constraint", ctypes.c_uint32), ("preemptible", ctypes.c_int)]


def _set_policy(flavor: int, policy: ctypes.Structure, ident: Optional[int] = None,
                port: Optional[int] = None) -> bool:
    """thread_policy_set() for the calling thread, the Python thread `ident` or the
    Mach thread `port`."""
    lib = ctypes.CDLL(None)
    if port is None:
        lib.pthread_self.restype = ctypes.c_void_p
        lib.pthread_mach_thread_np.argtypes = [ctypes.c_void_p]
        lib.pthread_mach_thread_np.restype = ctypes.c_uint32
        port = lib.pthread_mach_thread_np(ident or lib.pthread_self())
    thread = ctypes.c_uint32(port)
    return lib.thread_policy_set(thread, flavor, ctypes.byref(policy),
                                 ctypes.sizeof(policy) // 4) == 0


def _time_constraint() -> _TimeConstraint:
    base = _Timebase()
    ctypes.CDLL(None).mach_timebase_info(ctypes.byref(base))
    ticks = [int(t * 1e9 * base.denom / base.numer)
             for t in (PERIOD_S, COMPUTATION_S, CONSTRAINT_S)]
    return _TimeConstraint(*ticks, 1)


def prefer(ident: Optional[int] = None) -> bool:
    """Gives the calling thread (or the Python thread `ident`) precedence over other
    programs. True if it was accepted."""
    if sys.platform != "darwin":
        return False
    try:
        return _set_policy(THREAD_TIME_CONSTRAINT_POLICY, _time_constraint(), ident)
    except (OSError, AttributeError, ZeroDivisionError):
        return False


def prefer_all() -> int:
    """The same for every thread of this process, also those that libraries started; the
    number of threads. For the process that reads the HackRF: libusb takes the finished
    transfers with a thread of its own, at normal priority. When that got no core, the
    HackRF lost samples although our own threads were in time."""
    if sys.platform != "darwin":
        return 0
    try:
        lib = ctypes.CDLL(None)
        task = ctypes.c_uint32.in_dll(lib, "mach_task_self_")
        ports, n = ctypes.POINTER(ctypes.c_uint32)(), ctypes.c_uint32()
        if lib.task_threads(task, ctypes.byref(ports), ctypes.byref(n)) != 0:
            return 0
        policy, done = _time_constraint(), 0
        for k in range(n.value):
            done += _set_policy(THREAD_TIME_CONSTRAINT_POLICY, policy, port=ports[k])
            lib.mach_port_deallocate(task, ctypes.c_uint32(ports[k]))
        lib.mach_vm_deallocate(task, ctypes.c_uint64(ctypes.cast(ports, ctypes.c_void_p).value),
                               ctypes.c_uint64(4 * n.value))
        return done
    except (OSError, AttributeError, ValueError, ZeroDivisionError):
        return 0


def release(ident: Optional[int] = None) -> bool:
    """Back to normal time sharing, at the priority of a window. The quality-of-service
    class that a thread had before cannot be set again after the time-constraint class."""
    if sys.platform != "darwin":
        return False
    try:
        return (_set_policy(THREAD_STANDARD_POLICY, ctypes.c_int(0), ident)
                and _set_policy(THREAD_PRECEDENCE_POLICY, ctypes.c_int(WINDOW_IMPORTANCE), ident))
    except (OSError, AttributeError):
        return False


class Activity:
    """Keeps App Nap away from this process and its children from begin() to end()."""

    # NSProcessInfo.h: NSActivityUserInitiatedAllowingIdleSystemSleep, NSActivityLatencyCritical
    OPTIONS = (0x00FFFFFF & ~(1 << 20)) | 0xFF00000000

    def __init__(self):
        self._token = None

    def begin(self) -> bool:
        """True if the system accepted it."""
        if sys.platform != "darwin" or self._token:
            return bool(self._token)
        try:
            ctypes.CDLL("/System/Library/Frameworks/Foundation.framework/Foundation")
            text = _objc("NSString", "stringWithUTF8String:", (ctypes.c_char_p, b"HackRF reception"))
            token = _objc(_objc("NSProcessInfo", "processInfo"),
                          "beginActivityWithOptions:reason:",
                          (ctypes.c_uint64, self.OPTIONS), (ctypes.c_void_p, text))
            self._token = _objc(token, "retain") if token else None
        except (OSError, AttributeError):
            self._token = None
        return bool(self._token)

    def end(self) -> None:
        if self._token:
            token, self._token = self._token, None
            _objc(_objc("NSProcessInfo", "processInfo"), "endActivity:", (ctypes.c_void_p, token))
            _objc(token, "release")


def _objc(target, selector: str, *args):
    """Sends an Objective-C message; target: class name or object, args: (type, value)."""
    lib = ctypes.CDLL("/usr/lib/libobjc.A.dylib")
    lib.objc_getClass.restype = lib.sel_registerName.restype = ctypes.c_void_p
    lib.objc_getClass.argtypes = lib.sel_registerName.argtypes = [ctypes.c_char_p]
    if isinstance(target, str):
        target = lib.objc_getClass(target.encode())
    send = ctypes.CFUNCTYPE(ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p,
                            *(t for t, _ in args))(("objc_msgSend", lib))
    return send(target, lib.sel_registerName(selector.encode()), *(v for _, v in args))


def prefer_threads(done: set) -> None:
    """The same for all Python threads of this process: the window and the helpers (queues
    between processes, search, messages). Whoever holds Python's interpreter lock and gets
    no core stops the tracking as well (window covered by another one, all fast cores
    busy: it stood still for up to 2.6 s).
    done: threads already treated; call it again from time to time for new ones."""
    for t in threading.enumerate():
        if t.ident and t.ident not in done:
            prefer(t.ident)
            done.add(t.ident)
