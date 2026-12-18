"""The long-run lease for a process a manager spawns (an engine job): a held file lock a deployment drain can read to
wait for live jobs (HOUSE-DEPLOY-DRAIN-WAITS-FOR-LONG-WORKFLOWS-20261119).

``child_lease(name, run_id)`` locks a file and renames it into place, then returns its descriptor. The manager passes
the descriptor to the child (``pass_fds``) and closes its own copy, so the lock lives exactly as long as the child: the
drain sees a live job while the job process lives, and nothing once it dies, whoever killed it. ``release(path)``
removes the file when the manager sees the job end. Standard library only; never raises (a lease that cannot be taken
is logged, and the job runs unleased).
"""
from __future__ import annotations
import contextlib
import fcntl
import json
import logging
import os
import re
import socket
import time
from pathlib import Path
logger = logging.getLogger(__name__)
LEASE_DIR_ENV = 'PURAN_MCP_LONG_RUN_DIR'
LEASE_SUFFIX = '.lease'

def lease_dir() -> Path:
    return Path(os.environ.get(LEASE_DIR_ENV) or Path.home() / '.local/state/puran-mcp/long-runs')

def _safe(text: str) -> str:
    return re.sub('[^A-Za-z0-9_-]', '_', str(text))[:80] or 'run'

def _prune_stale(directory: Path, name: str) -> None:
    """Unlink ``name``'s leases whose lock no live process holds (a job killed before its manager saw it end)."""
    for path in directory.glob(f'{name}.*{LEASE_SUFFIX}'):
        try:
            fd = os.open(path, os.O_RDONLY)
        except OSError:
            continue
        try:
            fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except OSError:
            continue
        else:
            with contextlib.suppress(OSError):
                path.unlink()
        finally:
            os.close(fd)

def child_lease(name: str, run_id: str, *, directory: Path | None=None) -> tuple[int | None, Path | None]:
    """(descriptor, path) of a fresh held lease for ``name``'s run ``run_id``; (None, None) when it cannot be taken."""
    directory = Path(directory) if directory is not None else lease_dir()
    fd, tmp = (None, None)
    try:
        directory.mkdir(parents=True, exist_ok=True)
        _prune_stale(directory, name)
        path = directory / f'{name}.{_safe(run_id)}{LEASE_SUFFIX}'
        tmp = directory / f'.{name}.{_safe(run_id)}.{os.getpid()}.tmp'
        fd = os.open(tmp, os.O_RDWR | os.O_CREAT | os.O_TRUNC, 420)
        fcntl.flock(fd, fcntl.LOCK_EX)
        os.write(fd, json.dumps({'workflow': name, 'run_id': run_id, 'pid': os.getpid(), 'host': socket.gethostname(), 'started_at': time.time()}).encode())
        os.replace(tmp, path)
        return (fd, path)
    except OSError as exc:
        logger.warning('long-run lease for %s %s not taken (%s); a deploy will not wait for it', name, run_id, exc)
        if fd is not None:
            os.close(fd)
        if tmp is not None:
            with contextlib.suppress(OSError):
                tmp.unlink()
        return (None, None)

def note_pid(fd: int | None, pid: int) -> None:
    """Record the child's pid in its lease (the drain names it); the lock is untouched."""
    if fd is None:
        return
    with contextlib.suppress(OSError, ValueError):
        meta = json.loads(os.pread(fd, 65536, 0) or b'{}')
        meta['pid'] = pid
        data = json.dumps(meta).encode()
        os.ftruncate(fd, 0)
        os.pwrite(fd, data, 0)

def release(path: Path | None) -> None:
    if path is not None:
        with contextlib.suppress(OSError):
            Path(path).unlink()
