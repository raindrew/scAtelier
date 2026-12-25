"""Reentrant local project locks and atomic, revision-checked metadata writes."""

from contextlib import contextmanager
import json
import os
import errno
import threading
from pathlib import Path
from uuid import uuid4

from scatelier.engine.shared.i18n import t


class ProjectConflictError(RuntimeError):
    """An operation cannot own the project's current state."""


class ProjectBusyError(ProjectConflictError):
    pass


class StaleProjectError(ProjectConflictError):
    pass


_held_locks = threading.local()


@contextmanager
def project_lock(directory):
    path = Path(directory).resolve() / ".scatelier.lock"
    owner_pid = os.getpid()
    held = getattr(_held_locks, "paths", None)
    if held is None or getattr(_held_locks, "pid", None) != owner_pid:
        _held_locks.paths = held = set()
        _held_locks.pid = owner_pid
    if path in held:
        yield
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("a+b") as handle:
        try:
            if os.name == "nt":
                import msvcrt
                handle.seek(0)
                if not handle.read(1):
                    handle.write(b"0")
                    handle.flush()
                handle.seek(0)
                msvcrt.locking(handle.fileno(), msvcrt.LK_NBLCK, 1)
            else:
                import fcntl
                fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except OSError as exc:
            if exc.errno in {errno.EACCES, errno.EAGAIN, errno.EWOULDBLOCK}:
                raise ProjectBusyError(t("This project is busy in another window. Wait for it to finish, then reopen the project before running again.")) from exc
            raise
        held.add(path)
        try:
            yield
        finally:
            held.remove(path)
            # A forked child must not unlock the parent's inherited file description.
            if os.getpid() == owner_pid:
                if os.name == "nt":
                    handle.seek(0)
                    msvcrt.locking(handle.fileno(), msvcrt.LK_UNLCK, 1)
                else:
                    fcntl.flock(handle, fcntl.LOCK_UN)


def check_revision(directory, expected_revision):
    """Check under project_lock, before writing any analysis output."""
    path = Path(directory) / "project.scatelier"
    if path.exists():
        current = json.loads(path.read_text(encoding="utf-8"))
        if current.get("revision", "") != expected_revision:
            raise StaleProjectError(t("This project was changed in another window. Reopen it before saving; existing results were preserved."))
    elif expected_revision:
        raise StaleProjectError(t("The project manifest was removed. Reopen the project before saving."))


@contextmanager
def project_operation(directory, expected_revision):
    with project_lock(directory):
        check_revision(directory, expected_revision)
        yield


def write_manifest(directory, payload, expected_revision):
    path = Path(directory) / "project.scatelier"
    with project_lock(directory):
        check_revision(directory, expected_revision)
        payload = {**payload, "revision": uuid4().hex}
        temporary = path.with_name(f".project-{uuid4().hex}.tmp")
        try:
            with temporary.open("w", encoding="utf-8") as handle:
                json.dump(payload, handle, indent=2, ensure_ascii=False, allow_nan=False)
                handle.flush()
                os.fsync(handle.fileno())
            os.replace(temporary, path)
        finally:
            temporary.unlink(missing_ok=True)
    return payload
