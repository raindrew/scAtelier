"""Bounded, disposable gene-vector cache; source matrices are never rewritten."""

import hashlib
import os
import tempfile
from pathlib import Path
from zipfile import BadZipFile, ZipFile

import numpy as np


class GeneVectorCache:
    def __init__(self, directory, max_bytes=64 * 1024**2):
        self.directory = Path(directory)
        self.max_bytes = int(max_bytes)

    @staticmethod
    def token(source_identity, layer, index):
        return hashlib.sha256(f"gene-cache-v1:{source_identity}:{layer}:{index}".encode()).hexdigest()

    def get(self, token, n_cells):
        path = self.directory / f"gene-{token}.npz"
        try:
            if not path.is_file() or path.stat().st_size > self.max_bytes:
                return None
            with ZipFile(path) as archive:
                if archive.getinfo("values.npy").file_size > n_cells * 4 + 4096:
                    return None
            with np.load(path, allow_pickle=False) as saved:
                if str(saved["key"].item()) != token:
                    return None
                vector = saved["values"]
            if vector.shape != (n_cells,) or vector.dtype != np.dtype("float32"):
                return None
            try:
                path.touch()
            except OSError:
                pass
            return vector
        except (OSError, ValueError, KeyError, EOFError, BadZipFile):
            return None

    def put(self, token, values):
        if values.nbytes > self.max_bytes:
            return
        temporary = None
        try:
            self.directory.mkdir(parents=True, exist_ok=True)
            with tempfile.NamedTemporaryFile(dir=self.directory, suffix=".tmp", delete=False) as handle:
                temporary = Path(handle.name)
                np.savez_compressed(handle, values=np.asarray(values, dtype="<f4"), key=np.array(token))
                handle.flush()
                os.fsync(handle.fileno())
            os.replace(temporary, self.directory / f"gene-{token}.npz")
            entries = [(path, path.stat()) for path in self.directory.glob("gene-*.npz")]
            total = sum(stat.st_size for _, stat in entries)
            for path, stat in sorted(entries, key=lambda item: item[1].st_mtime_ns):
                if total <= self.max_bytes:
                    break
                path.unlink(missing_ok=True)
                total -= stat.st_size
        except OSError:
            # A full/read-only cache must never prevent reading the actual data.
            pass
        finally:
            if temporary is not None:
                try:
                    temporary.unlink(missing_ok=True)
                except OSError:
                    pass
