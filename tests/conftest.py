import os

# The solver otherwise starts one thread per core for grids too small to benefit.
os.environ.setdefault("OMP_NUM_THREADS", "1")

import pytest  # noqa: E402

from tests import reference  # noqa: E402


@pytest.fixture
def coulomb(monkeypatch):
    """Replace the PB solver by a closed-form one; returns the solved systems.

    Only works with ncpus=1, worker processes would not see the replacement.
    """
    solved = []

    def get_backend(config):
        return reference.CoulombBackend(config, solved)

    monkeypatch.setattr("pypka.concurrency.get_backend", get_backend)
    monkeypatch.setattr("pypka.tautomer.get_backend", get_backend)
    return solved


@pytest.fixture
def tripeptide(tmp_path, monkeypatch):
    """Titrate the KTP tripeptide, optionally moved inside a periodic box."""
    monkeypatch.chdir(tmp_path)
    return reference.titrate_tripeptide
