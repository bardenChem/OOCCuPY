"""Geometry-only recipes for explicit solvent and molecule placement."""
from dataclasses import asdict, replace
from math import dist, pi

from core.exceptions import ConfigurationError

from .PackingInput import (
    Constraint, Species, Template, coordinates, finite, integer, keys,
)

_AVOGADRO = 6.02214076e23  # mol^-1, exact SI value.
_ANGSTROM_CUBED_TO_CM_CUBED = 1e-24
_MOLAR_MASSES = {
    "H": 1.008, "C": 12.011, "N": 14.007, "O": 15.999, "F": 18.998,
    "Na": 22.990, "Mg": 24.305, "P": 30.974, "S": 32.06, "Cl": 35.45,
    "K": 39.098, "Ca": 40.078, "Zn": 65.38, "Br": 79.904, "I": 126.904,
}


def _mass(template: Template, supplied, label: str) -> float:
    if supplied is not None:
        return finite(supplied, f"{label} molar mass (g/mol)")
    try:
        return sum(_MOLAR_MASSES[atom.element] for atom in template.geometry.atoms)
    except KeyError as exc:
        raise ConfigurationError(f"Provide {label}_molar_mass for element {exc.args[0]}") from exc


class PackingSystem:
    """Accumulate fixed and free structures without mutating caller parameters."""

    def __init__(self):
        self.fixed: list[Species] = []
        self.free: list[Species] = []
        self.original: Template | None = None
        self.transform = None
        self.density = None

    @property
    def species(self) -> tuple[Species, ...]:
        return (*self.fixed, *self.free)

    def Set_System(self, parameters: dict) -> None:
        if self.density is not None:
            raise ConfigurationError("Set the source before estimating solvent count")
        keys(parameters, {"Input_Type", "pdb_file", "crd_file", "center"})
        if parameters.get("Input_Type", "geometry") != "geometry":
            raise ConfigurationError("Packmol requires a geometry system")
        paths = [parameters[key] for key in ("pdb_file", "crd_file") if key in parameters]
        if len(paths) != 1:
            raise ConfigurationError("Provide one solute geometry via pdb_file or crd_file")
        template = Template.Read(paths[0])
        effective = template
        transform = None
        if "center" in parameters:
            center = coordinates(parameters["center"])
            effective, shift = self._center(template, center)
            transform = {"translation_A": shift}
        self.fixed = [Species(effective, 1, fixed=True, role="source")]
        self.original = template
        self.transform = transform

    def Add_Molecule(self, parameters: dict) -> None:
        if self.density is not None:
            raise ConfigurationError("A density-estimated droplet only supports one solvent species")
        keys(parameters, {"template", "number", "geometry", "radius", "center", "constraints"},
             {"template", "number"})
        template = Template.Read(parameters["template"])
        number = integer(parameters["number"], "molecule count")
        geometry = parameters.get("geometry")
        rules = list(parameters.get("constraints", ())) if isinstance(
            parameters.get("constraints", ()), (list, tuple)
        ) else None
        if rules is None:
            raise ConfigurationError("constraints must be a list of dictionaries")
        if geometry == "fixed":
            if number != 1 or rules or {"radius", "center"} & parameters.keys():
                raise ConfigurationError("A fixed template requires one copy in its original coordinates")
            self.fixed.append(Species(template, 1, fixed=True))
            return
        if geometry == "sphere":
            if "radius" not in parameters:
                raise ConfigurationError("A sphere requires a radius")
            center = coordinates(parameters.get("center", (0, 0, 0)))
            rules.append({"kind": "inside sphere", "values": (*center, parameters["radius"])})
        elif geometry is not None or {"radius", "center"} & parameters.keys():
            raise ConfigurationError("Use sphere, fixed, or explicit constraints")
        if not rules:
            raise ConfigurationError("A free template requires geometric restrictions")
        constraints = tuple(Constraint.From_Parameters(rule, len(template.geometry.atoms)) for rule in rules)
        self.free.append(Species(template, number, constraints))

    def Add_Droplet(self, parameters: dict) -> None:
        if self.density is not None:
            raise ConfigurationError("A density-estimated droplet only supports one solvent species")
        keys(parameters, {"template", "number", "radius", "center", "density",
                          "solute_molar_mass", "solvent_molar_mass"}, {"template", "radius"})
        template = Template.Read(parameters["template"])
        radius = finite(parameters["radius"], "droplet radius")
        center = coordinates(parameters.get("center", (0, 0, 0)))
        if ("number" in parameters) == ("density" in parameters):
            raise ConfigurationError("Provide either an explicit molecule count or a target density")
        if "number" in parameters:
            if {"solute_molar_mass", "solvent_molar_mass"} & parameters.keys():
                raise ConfigurationError("Molar masses are used only with a target density")
            number = integer(parameters["number"], "solvent count")
        else:
            if self.free or len(self.fixed) > 1:
                raise ConfigurationError("Density estimation requires a single solvent and at most one solute")
            density = finite(parameters["density"], "target density (g/cm³)")
            if not self.fixed and "solute_molar_mass" in parameters:
                raise ConfigurationError("Set a solute before specifying its molar mass")
            solute_mass = _mass(self.fixed[0].template, parameters.get("solute_molar_mass"),
                                "solute") if self.fixed else 0.0
            solvent_mass = _mass(template, parameters.get("solvent_molar_mass"), "solvent")
            target = density * (4 * pi / 3) * radius ** 3 * _ANGSTROM_CUBED_TO_CM_CUBED * _AVOGADRO
            if not target > solute_mass:
                raise ConfigurationError("Target mass must exceed the solute mass")
            count = (target - solute_mass) / solvent_mass
            if not count <= 2**31 - 1:
                raise ConfigurationError("Estimated solvent count exceeds the supported range")
            number = integer(round(count), "estimated solvent count")
            self.density = {"density_g_cm3": density, "solute_g_mol": solute_mass,
                            "solvent_g_mol": solvent_mass, "radius_A": radius}
        rule = Constraint("inside sphere", (*center, radius))
        self.free.append(Species(template, number, (rule,), role="solvent"))

    def _reference(self, selector, *, original: bool = False) -> tuple[int, tuple]:
        if not self.fixed:
            raise ConfigurationError("Set a source structure for atom references")
        template = self.original if original else self.fixed[0].template
        if template is None:
            raise ConfigurationError("Set a source structure for atom references")
        if not isinstance(selector, (list, tuple)) or len(selector) != 2:
            raise ConfigurationError("Atom reference requires (kind, value)")
        indexes = template.geometry.Select(*selector)
        if len(indexes) != 1:
            raise ConfigurationError("An atom reference must identify one atom")
        return indexes[0], template.geometry.atoms[indexes[0]].xyz

    @staticmethod
    def _shell(center, radii, ordinal: int) -> tuple[Constraint, ...]:
        if not isinstance(radii, (list, tuple)) or len(radii) != 2:
            raise ConfigurationError("Shell requires inner and outer radii")
        inner = finite(radii[0], "inner radius", inclusive=True)
        outer = finite(radii[1], "outer radius")
        if outer <= inner:
            raise ConfigurationError("Outer radius must exceed inner radius")
        rules = (Constraint("inside sphere", (*center, outer), (ordinal,)),)
        if inner > 0:
            rules = (Constraint("outside sphere", (*center, inner), (ordinal,)), *rules)
        return rules

    @staticmethod
    def _placement(parameters: dict) -> tuple[Template, int, int]:
        template = Template.Read(parameters["template"])
        number = integer(parameters.get("number", 1), "molecule count")
        ordinal = integer(parameters["atom"], "template atom ordinal")
        template.geometry.Select("ordinal", ordinal)
        return template, number, ordinal

    def Add_Shell(self, parameters: dict) -> None:
        if self.density is not None:
            raise ConfigurationError("A density-estimated droplet only supports one solvent species")
        keys(parameters, {"template", "number", "atom", "reference", "center", "radii"},
             {"template", "atom", "radii"})
        if ("reference" in parameters) == ("center" in parameters):
            raise ConfigurationError("Provide either a shell center or an atom reference")
        center = (self._reference(parameters["reference"])[1] if "reference" in parameters
                  else coordinates(parameters["center"]))
        template, number, ordinal = self._placement(parameters)
        self.free.append(Species(template, number, self._shell(center, parameters["radii"], ordinal),
                                 role="shell"))

    def _targeted(self, parameters, target, anchor) -> tuple[Species, ...]:
        template, number, ordinal = self._placement(parameters)
        target_radius = finite(parameters["target_radius"], "target radius")
        shell = self._shell(anchor, parameters["radii"], ordinal) if "radii" in parameters else ()
        if number > 1 and not shell:
            raise ConfigurationError("Background copies require an explicit shell")
        target_rule = Constraint("inside sphere", (*target, target_radius), (ordinal,))
        result = (Species(template, 1, (*shell, target_rule), role="target"),)
        if number > 1:
            result += (Species(template, number - 1, shell, role="background"),)
        return result

    def Add_Directed(self, parameters: dict) -> None:
        if self.density is not None:
            raise ConfigurationError("A density-estimated droplet only supports one solvent species")
        keys(parameters, {"template", "number", "atom", "anchor", "direction_atom", "vector",
                          "distance", "target_radius", "radii"},
             {"template", "atom", "anchor", "distance", "target_radius"})
        if ("direction_atom" in parameters) == ("vector" in parameters):
            raise ConfigurationError("Provide either a direction atom or a vector")
        anchor = self._reference(parameters["anchor"])[1]
        if "direction_atom" in parameters:
            point = self._reference(parameters["direction_atom"])[1]
            vector = tuple(end - start for end, start in zip(point, anchor))
        else:
            vector = coordinates(parameters["vector"])
        norm = dist(vector, (0, 0, 0))
        if norm <= 1e-6:
            raise ConfigurationError("Direction vector has no usable length")
        distance = finite(parameters["distance"], "target distance")
        target = coordinates(a + distance * (v / norm) for a, v in zip(anchor, vector))
        self.free.extend(self._targeted(parameters, target, anchor))

    @staticmethod
    def _center(template: Template, center) -> tuple[Template, tuple]:
        atoms = template.geometry.atoms
        centroid = tuple(sum(atom.xyz[i] for atom in atoms) / len(atoms) for i in range(3))
        shift = tuple(a - b for a, b in zip(center, centroid))
        return template.With_Geometry(template.geometry.Translated(shift)), shift

    def Replace_Molecule(self, parameters: dict) -> None:
        keys(parameters, {"template", "number", "atom", "remove", "cavity_atom", "anchor",
                          "radii", "target_radius", "center", "expected_elements"},
             {"template", "atom", "remove", "cavity_atom", "target_radius"})
        if self.original is None or self.transform is not None or len(self.fixed) != 1 or self.free:
            raise ConfigurationError("Replacement requires one original source before any packing or translation")
        original = self.original
        selector = parameters["remove"]
        if not isinstance(selector, (list, tuple)) or len(selector) != 2:
            raise ConfigurationError("Removal requires (kind, value)")
        kind, value = selector
        if kind == "residue":
            removed = original.geometry.Select(kind, value)
        else:
            if not isinstance(value, (list, tuple)) or not value:
                raise ConfigurationError("Removal requires a nonempty list of explicit atom identifiers")
            removed = tuple(original.geometry.Select(kind, item)[0] for item in value)
        if len(set(removed)) != len(removed) or len(removed) == len(original.geometry.atoms):
            raise ConfigurationError("Removal has repeated atoms or would leave an empty source")
        if "expected_elements" in parameters:
            from Structure.geometry import element
            try:
                expected = sorted(element(value) for value in parameters["expected_elements"])
            except (AttributeError, TypeError, ValueError) as exc:
                raise ConfigurationError("Invalid expected replacement elements") from exc
            if expected != sorted(original.geometry.atoms[i].element for i in removed):
                raise ConfigurationError("Removed fragment elements do not match expected composition")
        cavity_index, cavity = self._reference(parameters["cavity_atom"], original=True)
        if cavity_index not in removed:
            raise ConfigurationError("Cavity atom must be part of the removed fragment")
        if ("anchor" in parameters) != ("radii" in parameters):
            raise ConfigurationError("Specify both anchor and radii for a replacement shell")
        keep = tuple(i for i in range(len(original.geometry.atoms)) if i not in removed)
        reduced = original.With_Geometry(replace(
            original.geometry, atoms=tuple(original.geometry.atoms[i] for i in keep),
        ))
        shift = (0.0, 0.0, 0.0)
        if "center" in parameters:
            reduced, shift = self._center(reduced, coordinates(parameters["center"]))
        target = coordinates(a + b for a, b in zip(cavity, shift))
        anchor = None
        if "anchor" in parameters:
            index, _ = self._reference(parameters["anchor"], original=True)
            if index not in keep:
                raise ConfigurationError("Shell anchor cannot be part of the removed fragment")
            anchor = reduced.geometry.atoms[keep.index(index)].xyz
        inserted = self._targeted(parameters, target, anchor)
        self.fixed = [Species(reduced, 1, fixed=True, role="replacement source")]
        self.free.extend(inserted)
        self.transform = {
            "translation_A": shift, "removed_original_ordinals": tuple(i + 1 for i in removed),
            "kept_original_ordinals": tuple(i + 1 for i in keep), "cavity_center_A": target,
        }

    def Provenance(self) -> dict:
        return {
            "source": {"path": str(self.original.path), "sha256": self.original.digest}
            if self.original else None,
            "transform": self.transform,
            "density_estimate": self.density,
            "species": [
                {"source": str(item.template.path), "sha256": item.template.digest,
                 "atom_count": len(item.template.geometry.atoms), "number": item.number,
                 "role": item.role, "fixed": item.fixed,
                 "constraints": [asdict(rule) for rule in item.constraints]}
                for item in self.species
            ],
        }
