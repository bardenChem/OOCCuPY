"""Project settings and infrastructure-only xTB command plans."""
from dataclasses import dataclass
from math import isfinite
from pathlib import Path

from core.exceptions import ConfigurationError
from core.paths import input_path

from .SimulationSystem import SimulationSystem


@dataclass(frozen=True)
class XTBInput:
    executable: str = "xtb"
    threads: int = 1
    timeout: float = 60.0
    xcontrol: Path | None = None

    @classmethod
    def From_Parameters(cls, parameters: dict) -> "XTBInput":
        if not isinstance(parameters, dict) or parameters.keys() - cls.__dataclass_fields__.keys():
            raise ConfigurationError("Expected executable, threads, timeout or xcontrol settings")
        settings = cls(**parameters)
        if not isinstance(settings.executable, (str, Path)) or not str(settings.executable).strip():
            raise ConfigurationError("Provide an xTB executable name or path")
        executable = str(settings.executable)
        if "/" in executable:
            executable = str(Path(executable).expanduser().resolve())
        if type(settings.threads) is not int or settings.threads < 1:
            raise ConfigurationError("xTB thread count must be a positive integer")
        if (type(settings.timeout) not in (int, float) or not isfinite(settings.timeout)
                or settings.timeout <= 0):
            raise ConfigurationError("xTB timeout must be finite and positive")
        control = input_path(settings.xcontrol) if settings.xcontrol is not None else None
        return cls(executable, settings.threads, settings.timeout, control)

    def Command(self, system: SimulationSystem, coordinate: Path, control: Path | None) -> tuple[str, ...]:
        args = (self.executable, str(coordinate), "--chrg", str(system.charge),
                "--uhf", str(system.unpaired_electrons), "--parallel", str(self.threads))
        return (*args, "--input", str(control)) if control is not None else args

    def Environment(self) -> dict[str, str]:
        return {"OMP_NUM_THREADS": str(self.threads), "MKL_NUM_THREADS": str(self.threads)}
