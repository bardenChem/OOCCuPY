"""Strict, order-preserving single-frame geometries for the new wrappers."""
from dataclasses import dataclass, replace
from math import isfinite
from pathlib import Path
from typing import Iterable

from core.exceptions import ConfigurationError, ParsingError
from core.paths import input_path

Point = tuple[float, float, float]
_ELEMENTS = frozenset("""
H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge
As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm
Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U
Np Pu Am Cm Bk Cf Es Fm Md No Lr Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og
""".split())


def element(value: str) -> str:
    symbol = value.strip().capitalize()
    if symbol not in _ELEMENTS:
        raise ValueError(f"Unknown or missing element {value!r}")
    return symbol


def point(values: Iterable[float]) -> Point:
    x, y, z = map(float, values)
    if not all(map(isfinite, (x, y, z))):
        raise ValueError("Coordinates must be finite")
    return x, y, z


@dataclass(frozen=True)
class Atom:
    element: str
    xyz: Point
    serial: int | None = None
    # Chain, residue number (with insertion code separately), name.
    residue: tuple[str, str, str, str] | None = None
    name: str | None = None
    record: str = ""


@dataclass(frozen=True)
class Geometry:
    format: str
    atoms: tuple[Atom, ...]
    title: str = ""

    @classmethod
    def Read(cls, path: Path | str) -> "Geometry":
        path = input_path(path)
        return cls.Parse(path.read_bytes(), path.suffix[1:].lower(), str(path))

    @classmethod
    def Parse(cls, content: bytes, format: str, source: str = "geometry") -> "Geometry":
        try:
            lines = content.decode("utf-8").splitlines()
            if format == "xyz":
                if len(lines) < 2:
                    raise ValueError("Missing XYZ header")
                count = int(lines[0])
                records = [line.split() for line in lines[2:] if line.strip()]
                if count < 1 or count != len(records) or any(len(row) != 4 for row in records):
                    raise ValueError("Expected exactly one XYZ frame with the declared atom count")
                return cls(format, tuple(Atom(element(row[0]), point(row[1:])) for row in records),
                           lines[1])
            if format != "pdb":
                raise ValueError(f"Unsupported geometry format {format}")
            if sum(line.startswith("MODEL ") for line in lines) > 1:
                raise ValueError("Expected one PDB model")
            atoms = []
            for line in lines:
                if line[:6].strip() not in {"ATOM", "HETATM"}:
                    continue
                if line[16:17] not in ("", " "):
                    raise ValueError("Resolve alternate atom locations before packing")
                atoms.append(Atom(
                    element(line[76:78]), point((line[30:38], line[38:46], line[46:54])),
                    int(line[6:11]), (line[21:22].strip(), line[22:26].strip(),
                                      line[26:27].strip(), line[17:20].strip()),
                    line[12:16].strip(), line,
                ))
            if not atoms:
                raise ValueError("Missing PDB atoms")
            return cls(format, tuple(atoms))
        except (ValueError, UnicodeError) as exc:
            raise ParsingError(f"{source}: {exc}") from exc

    def Select(self, kind: str, value) -> tuple[int, ...]:
        """Return zero-based indexes for an explicit atom or residue selector."""
        if kind in {"index", "ordinal", "serial"}:
            if type(value) is not int:
                raise ConfigurationError(f"{kind} must be an integer")
            if kind == "serial":
                matches = tuple(i for i, atom in enumerate(self.atoms) if atom.serial == value)
                if len(matches) == 1:
                    return matches
                raise ConfigurationError(f"PDB serial {value} is absent or ambiguous")
            index = value - (kind == "ordinal")
            if 0 <= index < len(self.atoms):
                return (index,)
        elif kind == "residue":
            if self.format != "pdb" or not isinstance(value, (tuple, list)) or len(value) != 4:
                raise ConfigurationError("Residue selection requires (chain, number, insertion, name) in PDB")
            key = tuple(str(item) for item in value)
            matches = tuple(i for i, atom in enumerate(self.atoms) if atom.residue == key)
            if matches and matches == tuple(range(matches[0], matches[-1] + 1)):
                return matches
        raise ConfigurationError(f"Invalid or ambiguous {kind} selection: {value}")

    def Translated(self, shift: Point) -> "Geometry":
        return replace(self, atoms=tuple(
            replace(atom, xyz=point(a + b for a, b in zip(atom.xyz, shift)))
            for atom in self.atoms
        ))

    def Render(self) -> str:
        if self.format == "xyz":
            coords = [f"{atom.element} " + " ".join(map(str, atom.xyz)) for atom in self.atoms]
            return "\n".join([str(len(coords)), self.title, *coords, ""])
        records = []
        for atom in self.atoms:
            columns = [f"{value:8.3f}" for value in atom.xyz]
            if any(len(column) != 8 for column in columns):
                raise ConfigurationError("Coordinates exceed PDB field width")
            records.append(atom.record[:30] + "".join(columns) + atom.record[54:])
        return "\n".join([*records, "END", ""])
