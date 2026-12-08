"""Run external programs with native logs and bounded in-memory capture."""
from contextlib import ExitStack
from dataclasses import dataclass
from datetime import datetime, timezone
import codecs
import logging
import math
import os
from pathlib import Path
import shutil
import signal
import subprocess
from tempfile import NamedTemporaryFile, TemporaryFile
from time import monotonic
from typing import BinaryIO, Mapping, Sequence

from .exceptions import BackendUnavailableError, ConfigurationError, ExecutionError

LOGGER = logging.getLogger(__name__)
_CAPTURE_BYTES = 64 * 1024


@dataclass(frozen=True)
class ExecutionResult:
    command: tuple[str, ...]
    returncode: int
    workdir: Path
    stdout_path: Path | None
    stderr_path: Path | None
    elapsed_seconds: float
    started_at: datetime
    finished_at: datetime
    stdout: str
    stderr: str
    timed_out: bool = False


class ProcessRunner:
    """Execute argument vectors with an explicit working directory and environment."""

    def __init__(
        self, workdir: str | Path, timeout: float | None = None, *,
        env: Mapping[str, str] | None = None, logger=LOGGER,
    ) -> None:
        self.workdir = Path(workdir).expanduser().resolve()
        if timeout is not None and (not math.isfinite(timeout) or timeout <= 0):
            raise ConfigurationError("Process timeout must be finite and positive")
        self.timeout = timeout
        self.env = dict(env or {})
        self.logger = logger

    def _environment(self) -> dict[str, str]:
        environment = {**os.environ, **self.env}
        # A relative PATH entry is interpreted in the child's working directory.
        environment["PATH"] = os.pathsep.join(
            str(self.workdir / part)
            for part in environment.get("PATH", os.defpath).split(os.pathsep)
        )
        return environment

    def Discover(self, executable: str) -> str:
        """Resolve a command using the same directory and PATH as execution."""
        executable = os.fspath(executable)
        if os.path.dirname(executable):
            executable = str(self.workdir / Path(executable).expanduser())
        resolved = shutil.which(executable, path=self._environment()["PATH"])
        if resolved is None:
            raise BackendUnavailableError(f"Executable unavailable: {executable}")
        return resolved

    def _path(self, value: str | Path | None) -> Path | None:
        return (self.workdir / value).resolve() if value is not None else None

    def Run(
        self, command: Sequence[str | Path], *, stdin: str | bytes | None = None,
        stdout_path: str | Path | None = None, stderr_path: str | Path | None = None,
        stream: bool = False, check: bool = True,
    ) -> ExecutionResult:
        """Save complete native logs if requested, and return up to 64 KiB per stream."""
        if isinstance(command, (str, bytes)) or not command:
            raise ConfigurationError("Provide a nonempty argument sequence")
        if not self.workdir.is_dir():
            raise ConfigurationError(f"Working directory does not exist: {self.workdir}")
        args = (self.Discover(command[0]), *(os.fspath(part) for part in command[1:]))
        paths = (self._path(stdout_path), self._path(stderr_path))
        if paths[0] is not None and paths[0] == paths[1]:
            raise ConfigurationError("stdout and stderr must use separate paths")
        self.logger.debug("Running %r in %s", args, self.workdir)
        clock = monotonic()
        start = datetime.now(timezone.utc)
        timed_out = False
        try:
            with ExitStack() as stack:
                output = [self._output(stack, path) for path in paths]
                source = subprocess.DEVNULL
                if stdin is not None:
                    source = stack.enter_context(TemporaryFile())
                    source.write(stdin.encode("utf-8") if isinstance(stdin, str) else stdin)
                    source.seek(0)
                process = subprocess.Popen(
                    args, cwd=self.workdir, env=self._environment(), stdin=source,
                    stdout=output[0][0], stderr=output[1][0], start_new_session=os.name == "posix",
                )
                try:
                    self._wait(process, [pair[1] for pair in output], clock, stream)
                except subprocess.TimeoutExpired:
                    timed_out = True
                    self._terminate(process)
                except BaseException:
                    self._terminate(process)
                    raise
                captures = [self._tail(reader) for _, reader in output]
        except FileNotFoundError as exc:
            if not Path(args[0]).exists():
                raise BackendUnavailableError(f"Executable unavailable: {args[0]}") from exc
            raise ExecutionError(f"Could not start or capture {args[0]}: {exc}") from exc
        except (OSError, ValueError) as exc:
            raise ExecutionError(f"Could not start or capture {args[0]}: {exc}") from exc

        result = ExecutionResult(args, process.returncode, self.workdir, *paths,
                                 monotonic() - clock, start, datetime.now(timezone.utc),
                                 *captures, timed_out)
        if timed_out:
            raise ExecutionError(f"Process exceeded {self.timeout:g} s ({args[0]})", result)
        if check and process.returncode:
            detail = next(iter(reversed(result.stderr.splitlines())), "")
            raise ExecutionError(f"Process exited with {process.returncode} ({args[0]})"
                                 + (f": {detail}" if detail else ""), result)
        return result

    @staticmethod
    def _output(stack: ExitStack, path: Path | None) -> tuple[BinaryIO, BinaryIO]:
        if path is None:
            # Use independently opened descriptors for the child writer and parent reader.
            writer = stack.enter_context(NamedTemporaryFile())
            return writer, stack.enter_context(open(writer.name, "rb"))
        writer = stack.enter_context(path.open("xb"))
        return writer, stack.enter_context(path.open("rb"))

    def _wait(self, process, readers: list[BinaryIO], start: float, stream: bool) -> None:
        if not stream:
            remaining = None if self.timeout is None else max(0, self.timeout - (monotonic() - start))
            process.wait(timeout=remaining)
            return
        decoders = [codecs.getincrementaldecoder("utf-8")(errors="replace") for _ in readers]
        offsets = [0] * len(readers)
        final_sizes = None
        while True:
            done = process.poll() is not None
            if done and final_sizes is None:
                final_sizes = [os.fstat(reader.fileno()).st_size for reader in readers]
            for index, (reader, decoder) in enumerate(zip(readers, decoders)):
                # Bound each poll so continuous output cannot starve timeout checks.
                limit = _CAPTURE_BYTES
                if final_sizes is not None:
                    limit = min(limit, max(0, final_sizes[index] - offsets[index]))
                chunk = reader.read(limit)
                offsets[index] += len(chunk)
                end = final_sizes is not None and offsets[index] >= final_sizes[index]
                message = decoder.decode(chunk, final=end)
                if message.strip():
                    self.logger.info("%s", message.rstrip())
            if final_sizes is not None and all(a >= b for a, b in zip(offsets, final_sizes)):
                return
            if not done:
                remaining = None if self.timeout is None else self.timeout - (monotonic() - start)
                if remaining is not None and remaining <= 0:
                    raise subprocess.TimeoutExpired(process.args, self.timeout)
                try:
                    process.wait(timeout=0.05 if remaining is None else min(0.05, remaining))
                except subprocess.TimeoutExpired:
                    continue

    @staticmethod
    def _tail(reader: BinaryIO) -> str:
        size = reader.seek(0, os.SEEK_END)
        reader.seek(max(0, size - _CAPTURE_BYTES))
        return reader.read(_CAPTURE_BYTES).decode("utf-8", errors="replace")

    @staticmethod
    def _terminate(process) -> None:
        if os.name == "posix":
            try:
                os.killpg(process.pid, signal.SIGKILL)
            except ProcessLookupError:
                pass
        elif process.poll() is None:
            process.kill()
        process.wait()
