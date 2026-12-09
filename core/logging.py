"""Operational logging with scoped handlers and per-run context."""
import logging
from contextlib import ExitStack
from pathlib import Path

FORMAT = "%(asctime)s [%(levelname)s] [%(name)s] [%(backend)s/%(project)s/%(task)s] %(message)s"


class LogManager:
    """Attach and close our own handlers without modifying the root logger."""

    def __init__(
        self, directory: Path | None = None, *, console_level: int = logging.INFO,
        debug: bool = False, filename: str | Path = "ooccupy.log",
        backend: str = "-", project: str = "-", task: str = "-",
        component: str = "ooccupy",
    ) -> None:
        self.directory = directory
        self.console_level = console_level
        self.debug = debug
        self.filename = filename
        self.context = {"backend": backend, "project": project, "task": task}
        self.logger = logging.Logger(component)
        self.logger.setLevel(logging.DEBUG if debug else min(logging.INFO, console_level))
        self.logger.propagate = False
        self._stack: ExitStack | None = None

    def __enter__(self) -> logging.LoggerAdapter:
        if self._stack is not None:
            raise RuntimeError("LogManager already active")
        with ExitStack() as stack:
            formatter = logging.Formatter(FORMAT, defaults=self.context)

            def attach(handler: logging.Handler, level: int) -> None:
                handler.setLevel(level)
                handler.setFormatter(formatter)
                self.logger.addHandler(handler)
                stack.callback(handler.close)
                stack.callback(self.logger.removeHandler, handler)

            attach(logging.StreamHandler(), self.console_level)
            if self.directory is not None:
                self.directory.mkdir(parents=True, exist_ok=True)
                path = self.directory / self.filename
                if self.debug and path.resolve() == (self.directory / "debug.log").resolve():
                    raise ValueError("Operational and debug logs must use separate paths")
                attach(logging.FileHandler(path, encoding="utf-8"), logging.INFO)
                if self.debug:
                    attach(logging.FileHandler(self.directory / "debug.log", encoding="utf-8"),
                           logging.DEBUG)
            self._stack = stack.pop_all()
        return logging.LoggerAdapter(self.logger, self.context)

    def __exit__(self, *exc) -> None:
        if self._stack is not None:
            self._stack.close()
            self._stack = None
