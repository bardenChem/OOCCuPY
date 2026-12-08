"""Explicit xTB molecular system and electronic-state inputs."""
from dataclasses import dataclass
from pathlib import Path

from core.exceptions import ConfigurationError
from core.paths import input_path
from Structure.geometry import Geometry


@dataclass(frozen=True)
class SimulationSystem:
    coordinate_file: Path
    charge: int
    unpaired_electrons: int
    geometry: Geometry
    content: bytes

    @classmethod
    def From_Parameters(cls, parameters: dict) -> "SimulationSystem":
        if not isinstance(parameters, dict):
            raise ConfigurationError("Provide a system parameter dictionary")
        required = {"crd_file", "charge", "unpaired_electrons"}
        unknown = parameters.keys() - (required | {"Input_Type"})
        if unknown or required - parameters.keys():
            raise ConfigurationError(
                f"Unknown system parameters {sorted(unknown, key=str)}, "
                f"missing {sorted(required - parameters.keys())}"
            )
        if parameters.get("Input_Type", "geometry") != "geometry":
            raise ConfigurationError("xTB preparation requires Input_Type geometry")
        charge, uhf = parameters["charge"], parameters["unpaired_electrons"]
        if type(charge) is not int or type(uhf) is not int or uhf < 0:
            raise ConfigurationError("Charge must be an integer and unpaired electrons a nonnegative integer")
        path = input_path(parameters["crd_file"])
        content = path.read_bytes()
        structure = Geometry.Parse(content, path.suffix[1:].lower(), str(path))
        return cls(path, charge, uhf, structure, content)
