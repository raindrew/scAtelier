from contextlib import contextmanager
from types import SimpleNamespace

import pytest

from scatelier.engine.shared import scanpy_inputs


@pytest.fixture
def scanpy_jobs():
    @contextmanager
    def temporary(jobs):
        settings = scanpy_inputs.sc.settings
        saved = settings.n_jobs
        try:
            settings.n_jobs = jobs
            yield
        finally:
            settings.n_jobs = saved
    return temporary


@pytest.mark.parametrize("jobs", [1, 2, 4, -1])
@pytest.mark.parametrize("fail", [True, False])
def test_seeded_graph_uses_one_job_and_restores_settings(monkeypatch, jobs, fail, scanpy_jobs):
    sc = scanpy_inputs.sc
    data = object()

    def check(adata, *, use_rep, random_state):
        assert adata is data and use_rep == "X_pca" and random_state == 12
        assert sc.settings.n_jobs == 1
        if fail:
            raise ValueError("graph failed")
        return "done"

    monkeypatch.setattr(sc.pp, "neighbors", check)
    with scanpy_jobs(jobs):
        if fail:
            with pytest.raises(ValueError, match="graph failed"):
                scanpy_inputs.compute_neighbors(data, use_rep="X_pca", random_state=12)
        else:
            assert scanpy_inputs.compute_neighbors(data, use_rep="X_pca", random_state=12) == "done"
        assert sc.settings.n_jobs == jobs


def test_legacy_settings_restored_on_failure(monkeypatch):
    settings = SimpleNamespace(n_jobs=4)
    monkeypatch.setattr(scanpy_inputs.sc, "settings", settings)

    def check(data):
        assert settings.n_jobs == 1
        raise RuntimeError("stop")

    monkeypatch.setattr(scanpy_inputs.sc.pp, "neighbors", check)
    with pytest.raises(RuntimeError, match="stop"):
        scanpy_inputs.compute_neighbors(None)
    assert settings.n_jobs == 4
