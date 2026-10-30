import shutil
from pathlib import Path

import pytest

DATA = Path(__file__).resolve().parent / "data"

#: Hydrogen-free ABodyBuilder2 models, as TAP makes them.  ABodyBuilder2 is not
#: deterministic, so regression values are tested on these fixed models.
MODELS = DATA / "models"


@pytest.fixture
def fv_model(tmp_path, monkeypatch):
    """Copy an Fv model into a temporary working directory.

    TAP writes its outputs beside its inputs and into the working directory.
    """
    monkeypatch.chdir(tmp_path)

    def copy(name):
        return Path(shutil.copy(MODELS / f"{name}.pdb", tmp_path))

    return copy


def pytest_addoption(parser):
    parser.addoption(
        "--runslow", action="store_true", default=False, help="run slow tests"
    )


def pytest_collection_modifyitems(config, items):
    if config.getoption("--runslow"):
        return
    skip_slow = pytest.mark.skip(reason="need --runslow option to run")
    for item in items:
        if "slow" in item.keywords:
            item.add_marker(skip_slow)
