"""Validated Packmol configuration and native input generation."""
from dataclasses import dataclass
from hashlib import sha256
from math import dist, isfinite
from pathlib import Path

from core.exceptions import ConfigurationError
from core.paths import input_path
from Structure.geometry import Geometry, Point, point


def integer(value, label: str, minimum: int = 1) -> int:
    if type(value) is not int or value < minimum or value > 2**31 - 1:
        raise ConfigurationError(f"{label} must be an integer from {minimum} to 2147483647")
    return value


def finite(value, label: str, minimum: float = 0, *, inclusive: bool = False) -> float:
    try:
        number = float(value)
    except (TypeError, ValueError) as exc:
        raise ConfigurationError(f"Invalid {label}: {value}") from exc
    if isinstance(value, bool) or not isfinite(number) or number < minimum or (
        not inclusive and number == minimum
    ):
        raise ConfigurationError(f"Invalid {label}: {value}")
    return number


def coordinates(values) -> Point:
    try:
        return point(values)
    except (TypeError, ValueError) as exc:
        raise ConfigurationError(f"Invalid coordinates: {values}") from exc


def keys(mapping, allowed: set[str], required: set[str] = frozenset()) -> None:
    if not isinstance(mapping, dict):
        raise ConfigurationError("Expected a parameter dictionary")
    unknown, missing = mapping.keys() - allowed, required - mapping.keys()
    if unknown or missing:
        raise ConfigurationError(f"Unknown parameters {sorted(unknown, key=str)}, missing {sorted(missing)}")


@dataclass(frozen=True)
class Template:
    path: Path
    content: bytes
    geometry: Geometry

    @classmethod
    def Read(cls, source) -> "Template":
        path = input_path(source)
        content = path.read_bytes()
        return cls(path, content, Geometry.Parse(content, path.suffix[1:].lower(), str(path)))

    def With_Geometry(self, geometry: Geometry) -> "Template":
        content = geometry.Render().encode("utf-8")
        return Template(self.path, content, Geometry.Parse(content, geometry.format, str(self.path)))

    @property
    def digest(self) -> str:
        return sha256(self.content).hexdigest()


@dataclass(frozen=True)
class Constraint:
    kind: str
    values: tuple[float, ...]
    ordinals: tuple[int, ...] = ()

    @classmethod
    def From_Parameters(cls, parameters: dict, atom_count: int) -> "Constraint":
        keys(parameters, {"kind", "values", "atoms"}, {"kind", "values"})
        kind = parameters["kind"]
        if kind not in ("inside sphere", "outside sphere", "inside box"):
            raise ConfigurationError(f"Unsupported restriction: {kind}")
        values = parameters["values"]
        if not isinstance(values, (list, tuple)) or len(values) != (6 if kind == "inside box" else 4):
            raise ConfigurationError(f"Wrong number of coordinates for {kind}")
        origin = coordinates(values[:3])
        if kind == "inside box":
            upper = coordinates(values[3:])
            if any(left >= right for left, right in zip(origin, upper)):
                raise ConfigurationError("Each box upper coordinate must exceed its lower coordinate")
            bounds = origin + upper
        else:
            bounds = (*origin, finite(values[3], "radius"))
        atoms = parameters.get("atoms", ())
        if not isinstance(atoms, (tuple, list)):
            raise ConfigurationError("Constraint atoms must be one-based ordinals")
        ordinals = tuple(integer(value, "atom ordinal") for value in atoms)
        if any(i > atom_count for i in ordinals) or len(set(ordinals)) != len(ordinals):
            raise ConfigurationError("Constraint atom ordinals are repeated or outside the template")
        if "atoms" in parameters and not ordinals:
            raise ConfigurationError("An explicit atom selection must be nonempty")
        return cls(kind, bounds, ordinals)

    def Native(self) -> list[str]:
        # A decimal representation avoids Fortran list-directed integer/real ambiguity.
        directive = f"{self.kind} " + " ".join(str(value) for value in self.values)
        if self.ordinals:
            selection = " ".join(map(str, self.ordinals))
            return [f"  atoms {selection}", f"    {directive}", "  end atoms"]
        return [f"  {directive}"]

    def Violation(self, xyz: Point) -> float:
        if self.kind == "inside box":
            return max(0.0, *(lo - value for lo, value in zip(self.values, xyz)),
                       *(value - hi for hi, value in zip(self.values[3:], xyz)))
        deviation = dist(self.values[:3], xyz) - self.values[3]
        return max(0.0, deviation if self.kind == "inside sphere" else -deviation)


@dataclass(frozen=True)
class Species:
    template: Template
    number: int
    constraints: tuple[Constraint, ...] = ()
    fixed: bool = False
    role: str = "molecule"


@dataclass(frozen=True)
class Settings:
    tolerance: float = 2.0
    seed: int = 271828
    filetype: str = "pdb"
    output: str | None = None
    executable: str = "packmol"
    timeout: float = 300.0
    replicas: int = 1
    precision: float = 1e-10

    @classmethod
    def From_Parameters(cls, parameters: dict) -> "Settings":
        keys(parameters, set(cls.__dataclass_fields__))
        settings = cls(**parameters)
        if settings.filetype not in ("pdb", "xyz"):
            raise ConfigurationError("Packmol filetype must be pdb or xyz")
        output = settings.output if settings.output is not None else f"packed.{settings.filetype}"
        if (not isinstance(output, str) or not output.endswith(f".{settings.filetype}")
                or Path(output).name != output or output.startswith(".")
                or not all(c.isascii() and (c.isalnum() or c in "._-") for c in output)):
            raise ConfigurationError("Output must be a plain filename with the selected format suffix")
        if not isinstance(settings.executable, (str, Path)) or not str(settings.executable).strip():
            raise ConfigurationError("Provide a Packmol executable")
        seed = integer(settings.seed, "seed")
        replicas = integer(settings.replicas, "replicas")
        integer(seed + replicas - 1, "last replica seed")
        return cls(finite(settings.tolerance, "tolerance"), seed, settings.filetype, output,
                   str(settings.executable), finite(settings.timeout, "timeout"), replicas,
                   finite(settings.precision, "solver precision"))


@dataclass(frozen=True)
class PackingInput:
    settings: Settings
    species: tuple[Species, ...]

    def Check(self) -> None:
        if not self.species:
            raise ConfigurationError("Add at least one structure")
        if any(item.template.geometry.format != self.settings.filetype for item in self.species):
            raise ConfigurationError("All structures must use the selected filetype")

    def Template_Name(self, index: int) -> str:
        return f"input/template_{index:03d}.{self.settings.filetype}"

    def Render(self, seed: int) -> str:
        self.Check()
        settings = self.settings
        lines = [f"tolerance {settings.tolerance}", f"filetype {settings.filetype}",
                 f"output results/{settings.output}", f"seed {seed}",
                 f"precision {settings.precision}"]
        for i, item in enumerate(self.species, 1):
            lines.extend(("", f"structure {self.Template_Name(i)}", f"  number {item.number}"))
            if item.fixed:
                lines.append("  fixed 0. 0. 0. 0. 0. 0.")
            for restriction in item.constraints:
                lines.extend(restriction.Native())
            lines.append("end structure")
        return "\n".join(lines) + "\n"
