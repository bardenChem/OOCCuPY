"""OOCCuPY user configuration and resource discovery."""
from copy import deepcopy
import logging
import os
from pathlib import Path
from tempfile import NamedTemporaryFile

import yaml

from core.exceptions import ConfigurationError
from core.paths import DATA_DIR, PACKAGE_ROOT

LOGGER = logging.getLogger(__name__)


class OOCCuPYConfig:
    """Load user settings on request. Save only through explicit operations."""

    def __init__(self, config_dir: Path | None = None) -> None:
        selected = config_dir or os.getenv("OOCCUPY_CONFIG_DIR") or Path.home() / ".ooccupy"
        self.config_dir = Path(selected).expanduser().resolve()
        self.dirs = {
            name: self.config_dir / name
            for name in ("data", "Tests", "Examples", "logs", "cache", "temp")
        }
        self.config_file = self.config_dir / "config.yaml"
        self.default_config = {
            "general": {
                "verbose": True, "log_level": "INFO", "log_to_file": True,
                "use_cache": True, "cache_size": 1000,
            },
            "computational": {
                "default_method": "DFT", "default_basis": "6-31G*", "max_memory": "4GB",
                "n_cores": "auto", "scratch_dir": "/tmp/ooccupy",
            },
            "paths": {
                "pdynamo_path": os.getenv("PDYNAMO3_HOME", os.getenv("PDYNAMO_PATH", "")),
                "test_data_path": str(self.dirs["Tests"]),
                "examples_path": str(self.dirs["Examples"]),
                "user_config_dir": str(self.config_dir),
            },
            "modules": {
                "pDynamoWrapper": {
                    "enabled": True,
                    "test_data_path": str(self.dirs["Tests"] / "pDynamoWrapper"),
                    "examples_path": str(self.dirs["Examples"] / "pDynamoWrapper"),
                },
                **{name: {"enabled": True} for name in ("QM_inputs", "MD_tools", "Structure")},
            },
        }
        self.config = deepcopy(self.default_config)
        if self.config_file.exists():
            try:
                settings = yaml.safe_load(self.config_file.read_text(encoding="utf-8"))
                if not isinstance(settings, dict):
                    raise ConfigurationError(f"Expected a mapping in {self.config_file}")
                for key, value in settings.items():
                    if key in self.config:
                        if not isinstance(value, dict):
                            raise ConfigurationError(f"Expected a mapping for {key} in {self.config_file}")
                        self.config[key].update(value)
                    else:
                        self.config[key] = value
            except (OSError, UnicodeError, yaml.YAMLError) as exc:
                raise ConfigurationError(f"Could not read {self.config_file}: {exc}") from exc
        self.config["paths"].update(
            package_root=str(PACKAGE_ROOT), package_tests=str(PACKAGE_ROOT / "Tests"),
            package_examples=str(PACKAGE_ROOT / "Examples"),
        )

    def _save_config(self) -> None:
        temporary = None
        try:
            self.config_dir.mkdir(parents=True, exist_ok=True)
            with NamedTemporaryFile(mode="w", encoding="utf-8", dir=self.config_dir,
                                    delete=False) as handle:
                temporary = Path(handle.name)
                yaml.safe_dump(self.config, handle)
            temporary.replace(self.config_file)
            LOGGER.info("Saved configuration to %s", self.config_file)
        except (OSError, yaml.YAMLError) as exc:
            raise ConfigurationError(f"Could not write {self.config_file}: {exc}") from exc
        finally:
            if temporary is not None:
                temporary.unlink(missing_ok=True)

    def get(self, key: str, default=None):
        value = self.config
        for component in key.split("."):
            if not isinstance(value, dict) or component not in value:
                return default
            value = value[component]
        return value

    def set(self, key: str, value) -> None:
        old = deepcopy(self.config)
        try:
            parent = self.config
            *keys, final = key.split(".")
            for component in keys:
                parent = parent.setdefault(component, {})
                if not isinstance(parent, dict):
                    raise ConfigurationError(f"Configuration key is not a mapping: {component}")
            parent[final] = value
            self._save_config()
        except ConfigurationError:
            self.config = old
            raise

    def get_package_root(self) -> Path:
        return PACKAGE_ROOT

    def get_ooccupy_root(self) -> Path:
        override = os.getenv("OOCCUPY_WORK_ROOT")
        return Path(override).resolve() if override else self.get_package_root()

    def get_relative_path(self, relative_path: str) -> Path:
        return self.get_ooccupy_root() / relative_path

    def _resource_dir(self, name: str, setting: str, module: str) -> Path:
        user = Path(self.get(f"paths.{setting}", self.dirs[name])).expanduser() / module
        packaged = self.get_package_root() / name / module
        return user if user.is_dir() or not packaged.is_dir() else packaged

    def get_test_data_path(self, module: str = "") -> Path:
        return self._resource_dir("Tests", "test_data_path", module)

    def get_examples_path(self, module: str = "") -> Path:
        return self._resource_dir("Examples", "examples_path", module)

    def show(self) -> None:
        print(yaml.safe_dump(self.config), end="")

    def setup(self) -> None:
        try:
            for directory in self.dirs.values():
                directory.mkdir(parents=True, exist_ok=True)
        except OSError as exc:
            raise ConfigurationError(f"Could not create configuration directories: {exc}") from exc
        if not self.config_file.exists():
            self._save_config()


_configs: dict[Path, OOCCuPYConfig] = {}


def get_config(config_dir: Path | None = None) -> OOCCuPYConfig:
    selected = config_dir or os.getenv("OOCCUPY_CONFIG_DIR") or Path.home() / ".ooccupy"
    path = Path(selected).expanduser().resolve()
    if path not in _configs:
        _configs[path] = OOCCuPYConfig(path)
    return _configs[path]


def setup_environment() -> OOCCuPYConfig:
    config = get_config()
    config.setup()
    return config


def find_data_file(filename: str, module: str = "") -> Path | None:
    config = get_config()
    candidates = (
        config.get_test_data_path(module), config.get_examples_path(module),
        PACKAGE_ROOT / "Tests" / module, PACKAGE_ROOT / "Examples" / module,
        config.dirs["data"] / module, DATA_DIR / module, DATA_DIR,
    )
    return next((folder / filename for folder in candidates if (folder / filename).is_file()), None)
