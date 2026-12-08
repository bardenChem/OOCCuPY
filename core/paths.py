"""Resolution of installed resources and per-run paths."""
from dataclasses import dataclass
from hashlib import file_digest
from pathlib import Path
from tempfile import mkdtemp

from .exceptions import ConfigurationError

PACKAGE_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = PACKAGE_ROOT / "data"


def input_path(value: str | Path, base: Path | None = None) -> Path:
    path = Path(str(value).replace("@OOCCUPY_ROOT@", str(PACKAGE_ROOT))).expanduser()
    if base is not None:
        path = base / path
    path = path.resolve()
    if not path.is_file():
        raise ConfigurationError(f"Input file does not exist: {path}")
    return path


def executable_setting(value: str, base: Path) -> str:
    """Keep PATH names or resolve an explicit location against its input file."""
    if "/" in value or "\\" in value:
        return str((base / Path(value).expanduser()).resolve())
    return value


def sha256(path: Path) -> str:
    with path.open("rb") as source:
        return file_digest(source, "sha256").hexdigest()


@dataclass(frozen=True)
class ProjectLayout:
    """Create an independent attempt under a caller-selected project directory."""

    root: Path

    def new_attempt(self, label: str = "attempt") -> Path:
        self.root.mkdir(parents=True, exist_ok=True)
        return Path(mkdtemp(prefix=f"{label}-", dir=self.root))
