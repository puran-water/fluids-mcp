"""How a long-lived engine server asks an optional host memory start check at each job's start
(``suite_lock.ENGINE_JOB_RULE``, HOUSE-LAPTOP-ENGINE-JOBS-AND-RO-OPTIONS-START-CHECK-REFUSAL-NAMES-OCI-20261120).

The check, where a host provides it, is ``process_sizing/suite_lock.py`` beside this module, standard library only,
loaded by path here once (not through its package, so a server about to be refused does not import the sizing package
first). The public package ships no such module, so every job starts.

Nothing is decided in this module. Where the lock module cannot be loaded or asked, the answer is None: the server
starts its job as it always has (a check that cannot be made never stops a job).
"""
from __future__ import annotations
import importlib.util
from pathlib import Path
LOCK_FILE = Path(__file__).resolve().parent / 'process_sizing' / 'suite_lock.py'
_LOADED: list = []

def lock_module():
    """``suite_lock``, loaded by path once; None where it cannot be loaded."""
    if not _LOADED:
        module = None
        try:
            spec = importlib.util.spec_from_file_location('_engine_job_start_suite_lock', LOCK_FILE)
            module = importlib.util.module_from_spec(spec)
            spec.loader.exec_module(module)
        except Exception:
            module = None
        _LOADED.append(module)
    return _LOADED[0]

def refusal(server: str, what: str, *, laptop_only: bool=False) -> dict | None:
    """``suite_lock.engine_job_refusal(server, what)``: None when the job may start (a host without the check, and
    wherever the check cannot be made); else the answer for the agent that asked. Made at each job's
    start: nothing here remembers that an earlier job passed.

    ``laptop_only``: a job that runs on this host only (``suite_lock.LAPTOP_ONLY_JOB_RULE``,
    HOUSE-LAPTOP-ENGINE-START-CHECK-NO-OCI-ROUTE-WAVE-AND-IX-JOBS-CHECKED-20261121). The same check; the refusal names
    this host and no other machine."""
    lock = lock_module()
    if lock is None or not hasattr(lock, 'engine_job_refusal'):
        return None
    try:
        return lock.engine_job_refusal(server, what, laptop_only=True) if laptop_only else lock.engine_job_refusal(server, what)
    except Exception:
        return None
