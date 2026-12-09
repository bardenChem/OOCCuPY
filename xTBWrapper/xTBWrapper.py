"""Infrastructure for future xTB protocols."""
from dataclasses import asdict, dataclass
import logging
from pathlib import Path
import re

from core.exceptions import ConfigurationError, ParsingError, UnsupportedOperationError
from core.execution import ProcessRunner
from core.input import directives
from core.logging import LogManager
from core.paths import ProjectLayout, executable_setting, input_path

from .SimulationSystem import SimulationSystem
from .XTBInput import XTBInput

LOGGER = logging.getLogger(__name__)
_VERSION = re.compile(r"\bxtb\s+version\s+([\w.\-]+)", re.IGNORECASE)


@dataclass(frozen=True)
class Preparation:
    command: tuple[str, ...]
    environment: dict[str, str]
    directory: Path | None


class Wrapper:
    """Load a system, prepare arguments, and probe xTB without running chemistry."""

    def __init__(self, project_folder="xtb_project", *, runner_factory=ProcessRunner):
        self.layout = ProjectLayout(Path(project_folder).expanduser().resolve())
        self.settings = XTBInput()
        self.system: SimulationSystem | None = None
        self.runner_factory = runner_factory
        self._original_input: bytes | None = None
        self._xcontrol_content: bytes | None = None

    def Set_System(self, parameters: dict) -> None:
        self.system = SimulationSystem.From_Parameters(parameters)
        LOGGER.debug("Loaded %s atoms from %s", len(self.system.geometry.atoms), self.system.coordinate_file)

    def Set_Parameters(self, parameters: dict) -> None:
        if not isinstance(parameters, dict):
            raise ConfigurationError("Provide a settings dictionary")
        settings = XTBInput.From_Parameters({**asdict(self.settings), **parameters})
        control = settings.xcontrol.read_bytes() if settings.xcontrol is not None else None
        self.settings = settings
        self._xcontrol_content = control

    @classmethod
    def From_Input(cls, filename, project_folder=None, **kwargs) -> "Wrapper":
        path = input_path(filename)
        content = path.read_bytes()
        system = {}
        settings = {}
        project = None
        seen = set()
        for number, name, arguments in directives(path, content=content):
            try:
                if name in ("RUN_SIMULATION", "RUN_ANALYSIS", "HAMILTONIAN", "METHOD"):
                    raise UnsupportedOperationError("Scientific protocols are not implemented in xTBWrapper")
                if name in seen:
                    raise ConfigurationError(f"Duplicate #{name}")
                seen.add(name)
                if name == "INPUT_TYPE":
                    kind, filename = arguments
                    system.update(Input_Type=kind, crd_file=input_path(filename, path.parent))
                elif name == "PROJECT":
                    (value,) = arguments
                    project = path.parent / value
                elif name in ("CHARGE", "UNPAIRED_ELECTRONS"):
                    (value,) = arguments
                    system[name.lower()] = int(value)
                elif name in ("THREADS", "TIMEOUT"):
                    (value,) = arguments
                    settings[name.lower()] = int(value) if name == "THREADS" else float(value)
                elif name == "XCONTROL":
                    (value,) = arguments
                    settings["xcontrol"] = input_path(value, path.parent)
                elif name == "EXECUTABLE":
                    (value,) = arguments
                    settings["executable"] = executable_setting(value, path.parent)
                else:
                    raise ConfigurationError(f"Unknown directive #{name}")
            except UnsupportedOperationError as exc:
                raise UnsupportedOperationError(f"{path}:{number}: {exc}") from exc
            except (ConfigurationError, ValueError) as exc:
                raise ConfigurationError(f"{path}:{number}: {exc}") from exc
        wrapper = cls(project_folder or project or Path.cwd() / (path.stem + "_xtb"), **kwargs)
        wrapper._original_input = content
        wrapper.Set_System(system)
        wrapper.Set_Parameters(settings)
        return wrapper

    def Prepare(self, *, write: bool = False) -> Preparation:
        if self.system is None:
            raise ConfigurationError("Set a geometry and electronic state before preparation")
        coordinate = self.system.coordinate_file
        control = self.settings.xcontrol
        directory = None
        if write:
            directory = self.layout.new_attempt("prepare")
            inputs = directory / "input"
            inputs.mkdir()
            coordinate = inputs / f"geometry.{self.system.geometry.format}"
            coordinate.write_bytes(self.system.content)
            if self._xcontrol_content is not None:
                control = inputs / "xcontrol"
                control.write_bytes(self._xcontrol_content)
            if self._original_input is not None:
                (inputs / "original.input").write_bytes(self._original_input)
            with LogManager(directory, console_level=logging.WARNING, backend="xTB",
                            project=str(self.layout.root), task="prepare", backend_attempt=True):
                LOGGER.debug("Prepared geometry from %s", self.system.coordinate_file)
                LOGGER.info("Prepared %s atoms, charge %d and %d unpaired electrons",
                            len(self.system.geometry.atoms), self.system.charge,
                            self.system.unpaired_electrons)
        return Preparation(self.settings.Command(self.system, coordinate, control),
                           self.settings.Environment(), directory)

    def Discover(self) -> str:
        runner = self.runner_factory(Path.cwd(), timeout=self.settings.timeout,
                                     env=self.settings.Environment())
        return runner.Discover(self.settings.executable)

    def Probe_Version(self) -> str:
        directory = self.layout.new_attempt("version")
        logs = directory / "logs"
        logs.mkdir()
        with LogManager(logs, console_level=logging.WARNING, backend="xTB",
                        project=str(self.layout.root), task="version", backend_attempt=True) as logger:
            runner = self.runner_factory(directory, timeout=self.settings.timeout,
                                         env=self.settings.Environment(), logger=logger)
            result = runner.Run([self.settings.executable, "--version"],
                                stdout_path=logs / "xtb.out", stderr_path=logs / "xtb.err")
            match = _VERSION.search(result.stdout + "\n" + result.stderr)
            if match is None:
                raise ParsingError("xTB version could not be identified")
            logger.info("Detected xTB version %s", match[1])
            return match[1]

    def Run_Simulation(self, parameters=None):
        raise UnsupportedOperationError("xTB scientific protocols are not implemented. Use Prepare().")

    def Run_Analysis(self, parameters=None):
        raise UnsupportedOperationError("xTB analysis is not implemented")

    def SaveSystem(self):
        raise UnsupportedOperationError("Use Prepare(write=True) to archive xTB inputs")
