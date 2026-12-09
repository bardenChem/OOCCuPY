"""Operational logging with scoped handlers and per-run context."""
import logging
from contextlib import ExitStack, contextmanager
from contextvars import ContextVar
from pathlib import Path
from threading import Lock

FORMAT = "%(asctime)s [%(levelname)s] [%(name)s] [%(backend)s/%(project)s/%(task)s] %(message)s"

# These are the import roots used by OOCCuPY's own module loggers.
_MODULES = (
    "core", "config", "OOCCuPY", "install_ooccupy", "pDynamoWrapper",
    "PackmolWrapper", "xTBWrapper", "Structure", "MD_tools", "QM_inputs",
)
_active: ContextVar["LogManager | None"] = ContextVar("ooccupy_log_context", default=None)
_capture_lock = Lock()
_capture_users = 0
_original_levels: dict[logging.Logger, int] = {}


class _RouteModuleRecords(logging.Handler):
    def emit(self, record: logging.LogRecord) -> None:
        scope = _active.get()
        if scope is not None and record.levelno >= scope.logger.level:
            scope.logger.handle(record)


_router = _RouteModuleRecords()


@contextmanager
def _capture_module_records():
    """Share one router across nested scopes and concurrent projects."""
    global _capture_users
    with _capture_lock:
        if not _capture_users:
            loggers = [logging.getLogger(name) for name in _MODULES]
            for logger in loggers:
                if logger.getEffectiveLevel() > logging.DEBUG:
                    _original_levels[logger] = logger.level
                    logger.setLevel(logging.DEBUG)
                logger.addHandler(_router)
        _capture_users += 1
    try:
        yield
    finally:
        with _capture_lock:
            _capture_users -= 1
            if not _capture_users:
                for name in _MODULES:
                    logging.getLogger(name).removeHandler(_router)
                for logger, level in _original_levels.items():
                    if logger.level == logging.DEBUG:
                        logger.setLevel(level)
                _original_levels.clear()


def project_logger(project: Path, *, backend: str, debug: bool = False) -> logging.Logger | None:
    """Return the active logger when the requested project matches its scope."""
    scope = _active.get()
    if (scope is not None and scope.context["backend"] == backend
            and (not debug or scope._debug_active)
            and scope.context["project"] != "-" and _project_path(scope) == project.resolve()):
        return scope.logger
    return None


def _project_path(scope: "LogManager") -> Path:
    return Path(scope.context["project"]).expanduser().resolve()


class LogManager:
    """Attach and close our own handlers without modifying the root logger."""

    def __init__(
        self, directory: Path | None = None, *, console_level: int = logging.INFO,
        debug: bool = False, filename: str | Path = "ooccupy.log",
        backend: str = "-", project: str = "-", task: str = "-",
        component: str = "ooccupy", backend_attempt: bool = False,
    ) -> None:
        self.directory = directory
        self.console_level = console_level
        self.debug = debug
        self.filename = filename
        self.context = {"backend": backend, "project": project, "task": task}
        self.logger = logging.Logger(component)
        self.logger.propagate = False
        self.backend_attempt = backend_attempt
        self._stack: ExitStack | None = None
        self._debug_active = False

    def __enter__(self) -> logging.LoggerAdapter:
        if self._stack is not None:
            raise RuntimeError("LogManager already active")
        parent = _active.get()
        nested_attempt = (
            self.backend_attempt and parent is not None
            and parent.context["backend"] == self.context["backend"]
            and (parent.context["project"] == "-" or _project_path(parent) == _project_path(self))
        )
        self._debug_active = self.debug or bool(nested_attempt and parent._debug_active)
        verbose_attempt = bool(nested_attempt and parent.console_level <= logging.DEBUG)
        level = logging.DEBUG if self._debug_active or verbose_attempt else min(logging.INFO, self.console_level)
        self.logger.setLevel(level)
        with ExitStack() as stack:
            formatter = logging.Formatter(FORMAT, defaults=self.context)

            def attach(handler: logging.Handler, level: int) -> None:
                handler.setLevel(level)
                handler.setFormatter(formatter)
                self.logger.addHandler(handler)
                stack.callback(handler.close)
                stack.callback(self.logger.removeHandler, handler)

            if verbose_attempt:
                console = logging.StreamHandler()
                console.addFilter(lambda record: record.levelno < logging.ERROR)
                attach(console, logging.DEBUG)
            elif not nested_attempt:
                attach(logging.StreamHandler(), self.console_level)
            if self.directory is not None:
                self.directory.mkdir(parents=True, exist_ok=True)
                path = self.directory / self.filename
                if self._debug_active and path.resolve() == (self.directory / "debug.log").resolve():
                    raise ValueError("Operational and debug logs must use separate paths")
                attach(logging.FileHandler(path, encoding="utf-8"), logging.INFO)
                if self._debug_active:
                    attach(logging.FileHandler(self.directory / "debug.log", encoding="utf-8"),
                           logging.DEBUG)
            stack.enter_context(_capture_module_records())
            stack.callback(_active.reset, _active.set(self))
            self._stack = stack.pop_all()
        return logging.LoggerAdapter(self.logger, self.context)

    def __exit__(self, *exc) -> None:
        if self._stack is not None:
            self._stack.close()
            self._stack = None
