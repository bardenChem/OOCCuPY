"""Independent checks of Packmol geometric outputs."""
from dataclasses import dataclass
from itertools import combinations, product
import logging
from math import dist, floor
from pathlib import Path

from core.exceptions import ParsingError, ScientificValidationError
from Structure.geometry import Geometry

from .PackingInput import PackingInput

# Covers coordinate serialization of PDB to 0.001 Å. The tighter XYZ
# check still covers Packmol's output precision and rotation rounding.
_PRECISION = {"pdb": 0.002, "xyz": 0.0001}
LOGGER = logging.getLogger(__name__)
_NEIGHBORS = tuple(product((-1, 0, 1), repeat=3))


@dataclass(frozen=True)
class ValidationResult:
    atom_count: int
    molecules: tuple[int, ...]
    maximum_fixed_displacement_A: float
    minimum_neighbor_distance_A: float | None
    maximum_constraint_violation_A: float
    distance_tolerance_A: float


class PackingValidation:
    def __init__(self, plan: PackingInput):
        self.plan = plan

    def Validate(self, output: Path) -> ValidationResult:
        if not output.is_file():
            raise ScientificValidationError(f"Packmol did not produce {output}")
        try:
            geometry = Geometry.Read(output)
        except ParsingError as exc:
            raise ScientificValidationError(f"Invalid Packmol structure: {exc}") from exc
        if geometry.format != self.plan.settings.filetype:
            raise ScientificValidationError("Output format differs from the packing plan")
        count = sum(len(item.template.geometry.atoms) * item.number for item in self.plan.species)
        if len(geometry.atoms) != count:
            raise ScientificValidationError(f"Expected {count} atoms, found {len(geometry.atoms)}")

        epsilon = _PRECISION[geometry.format]
        tolerance = self.plan.settings.tolerance
        # Search neighboring cells up to the Packmol separation scale.
        cell_size = tolerance + epsilon
        cells = {}
        index = 0
        fixed_max = 0.0
        violation_max = 0.0
        nearest = None
        for item in self.plan.species:
            original = item.template.geometry.atoms
            original_ids = tuple((atom.element, atom.name) for atom in original)
            pairs = [] if item.fixed else [
                (a, b, dist(original[a].xyz, original[b].xyz))
                for a, b in combinations(range(len(original)), 2)
            ]
            for _ in range(item.number):
                atoms = geometry.atoms[index:index + len(original)]
                if tuple((atom.element, atom.name) for atom in atoms) != original_ids:
                    raise ScientificValidationError(f"Atom identity or order differs at ordinal {index + 1}")
                if item.fixed:
                    displacement = max(dist(a.xyz, b.xyz) for a, b in zip(atoms, original))
                    fixed_max = max(fixed_max, displacement)
                    if displacement > epsilon:
                        raise ScientificValidationError(f"Fixed structure moved by {displacement:.6g} Å")
                for a, b, distance in pairs:
                    if abs(dist(atoms[a].xyz, atoms[b].xyz) - distance) > 2 * epsilon:
                        raise ScientificValidationError(f"Template geometry changed at ordinal {index + 1}")
                for rule in item.constraints:
                    selected = (atoms[i - 1] for i in rule.ordinals) if rule.ordinals else atoms
                    violation = max(rule.Violation(atom.xyz) for atom in selected)
                    violation_max = max(violation_max, violation)
                    if violation > epsilon:
                        raise ScientificValidationError(
                            f"{rule.kind} violated by {violation:.6g} Å ({item.role}, ordinal {index + 1})"
                        )
                new_cells = []
                for atom in atoms:
                    xyz = atom.xyz
                    cell = tuple(floor(value / cell_size) for value in xyz)
                    for delta in _NEIGHBORS:
                        neighbor = tuple(a + b for a, b in zip(cell, delta))
                        for other, is_fixed in cells.get(neighbor, ()):
                            if item.fixed and is_fixed:
                                continue
                            separation = dist(xyz, other)
                            if separation < tolerance - epsilon:
                                raise ScientificValidationError(
                                    f"Intermolecular separation {separation:.6g} Å below {tolerance:g} Å"
                                )
                            if separation <= cell_size:
                                nearest = separation if nearest is None else min(nearest, separation)
                    new_cells.append((cell, xyz))
                for cell, xyz in new_cells:
                    cells.setdefault(cell, []).append((xyz, item.fixed))
                index += len(atoms)
        LOGGER.info("Validated %d atoms", count)
        return ValidationResult(count, tuple(item.number for item in self.plan.species),
                                fixed_max, nearest, violation_max, epsilon)
