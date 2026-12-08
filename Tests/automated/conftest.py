"""Read-only scientific inputs and temporary test resources."""
from pathlib import Path
import shutil
import sys

import pytest

from core.paths import DATA_DIR


@pytest.fixture
def data_dir():
    return DATA_DIR


@pytest.fixture
def cyclohexane(data_dir):
    return data_dir / "cyclohexane_single_frame.xyz"


@pytest.fixture
def amber_7tim(data_dir):
    return data_dir / "7tim.top", data_dir / "7tim.crd"


@pytest.fixture
def fixtures_dir():
    return Path(__file__).with_name("fixtures")


@pytest.fixture
def fake_executable(tmp_path):
    def create(source, name="fake backend"):
        path = tmp_path / name
        path.write_text(f"#!{sys.executable}\n{source}\n", encoding="utf-8")
        path.chmod(0o755)
        return path
    return create


@pytest.fixture
def packmol_executable():
    executable = shutil.which("packmol")
    if executable is None:
        pytest.skip("Packmol executable is unavailable")
    return executable


@pytest.fixture
def pdynamo():
    import importlib.util

    if importlib.util.find_spec("pCore") is None:
        pytest.skip("pDynamo3 modules are unavailable")
    import pCore
    return pCore
