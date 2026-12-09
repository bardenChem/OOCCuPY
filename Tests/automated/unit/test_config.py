import pytest

from config import OOCCuPYConfig, find_data_file, get_config
from core.exceptions import ConfigurationError
from core.paths import DATA_DIR, input_path


def test_data_resolution(cyclohexane):
    assert input_path("@OOCCUPY_ROOT@/data/cyclohexane_single_frame.xyz") == cyclohexane
    assert find_data_file(cyclohexane.name) == cyclohexane
    assert cyclohexane.parent == DATA_DIR
    with pytest.raises(ConfigurationError, match="does not exist"):
        input_path(DATA_DIR / "missing")


def test_config_is_read_only_until_explicit_change(tmp_path):
    first = get_config(tmp_path / "first")
    second = get_config(tmp_path / "second")
    assert first is not second
    assert not first.config_dir.exists()
    first.set("general.log_level", "DEBUG")
    assert OOCCuPYConfig(first.config_dir).get("general.log_level") == "DEBUG"
    assert second.get("general.log_level") == "INFO"
    first.config_file.write_text("paths: [invalid")
    with pytest.raises(ConfigurationError):
        OOCCuPYConfig(first.config_dir)
