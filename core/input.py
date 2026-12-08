"""Tokenization for the new wrappers' OOCCuPY directive files."""
import shlex
from pathlib import Path
from collections.abc import Iterator

from .exceptions import ConfigurationError


def directives(path: Path, *, content: bytes | None = None) -> Iterator[tuple[int, str, list[str]]]:
    try:
        source = (path.read_bytes() if content is None else content).decode("utf-8")
    except (OSError, UnicodeError) as exc:
        raise ConfigurationError(f"Could not read {path}: {exc}") from exc
    for number, raw in enumerate(source.splitlines(), 1):
        line = raw.strip()
        if not line or line.startswith(("##", "# ", ";")) or line == "#":
            continue
        try:
            tokens = shlex.split(line)
        except ValueError as exc:
            raise ConfigurationError(f"{path}:{number}: {exc}") from exc
        if not tokens[0].startswith("#"):
            raise ConfigurationError(f"{path}:{number}: expected a #DIRECTIVE")
        yield number, tokens[0][1:].upper(), tokens[1:]
