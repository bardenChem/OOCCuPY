from math import pi
from pathlib import Path

import pytest

from core.exceptions import ConfigurationError, ParsingError
from core.paths import PACKAGE_ROOT
from PackmolWrapper import Wrapper
from Structure.geometry import Geometry

EXAMPLES = PACKAGE_ROOT / "Examples" / "PackmolWrapper"


def test_sphere_box_and_specific_atoms(tmp_path):
    wrapper = Wrapper(tmp_path)
    parameters = {"template": EXAMPLES / "water.pdb", "number": 2, "constraints": [
        {"kind": "inside box", "values": [-5, -5, -5, 5, 5, 5]},
        {"kind": "inside sphere", "values": [0, 0, 0, 4], "atoms": [1, 3]},
    ]}
    wrapper.Add_Molecule(parameters)
    settings = {"seed": 11, "replicas": 3, "output": "solute.pdb"}
    wrapper.Set_Parameters(settings)
    assert wrapper.Render_Input(2).splitlines()[:4] == [
        "tolerance 2.0", "filetype pdb", "output results/solute.pdb", "seed 13",
    ]
    assert "inside box -5.0 -5.0 -5.0 5.0 5.0 5.0" in wrapper.Render_Input()
    assert "atoms 1 3\n    inside sphere 0.0 0.0 0.0 4.0" in wrapper.Render_Input()
    assert parameters["constraints"][1]["atoms"] == [1, 3]
    assert settings["seed"] == 11
    with pytest.raises(ConfigurationError):
        wrapper.Render_Input(3)


def test_density_and_invalid_composition(tmp_path):
    wrapper = Wrapper(tmp_path)
    wrapper.Set_System({"pdb_file": EXAMPLES / "solute.pdb"})
    wrapper.Add_Droplet({"template": EXAMPLES / "water.pdb", "radius": 8, "density": 1})
    expected = round(((4 * pi / 3) * 8 ** 3 * 0.602214076 - (65.38 + 14.007)) / 18.015)
    assert f"number {expected}" in wrapper.Render_Input()
    with pytest.raises(ConfigurationError, match="one solvent"):
        wrapper.Add_Droplet({"template": EXAMPLES / "co2.pdb", "radius": 8, "number": 2})
    bad = Wrapper(tmp_path)
    bad.Set_System({"pdb_file": EXAMPLES / "solute.pdb"})
    with pytest.raises(ConfigurationError, match="Target mass"):
        bad.Add_Droplet({"template": EXAMPLES / "water.pdb", "radius": 0.1, "density": 1})


@pytest.mark.parametrize("radius", [(-1, 4), (4, 4), (9, 5), (0, float("nan"))])
def test_invalid_shell(radius, tmp_path):
    wrapper = Wrapper(tmp_path)
    options = {"template": EXAMPLES / "co2.pdb", "radii": radius, "center": (0, 0, 0), "atom": 2}
    with pytest.raises(ConfigurationError):
        wrapper.Add_Shell(options)


def test_directed_target_and_background_separate(tmp_path):
    wrapper = Wrapper(tmp_path)
    wrapper.Set_System({"pdb_file": EXAMPLES / "solute.pdb"})
    opts = {"template": EXAMPLES / "co2.pdb", "number": 3, "anchor": ("serial", 10),
            "direction_atom": ("ordinal", 2), "atom": 2, "radii": (4, 8), "distance": 6,
            "target_radius": 1}
    wrapper.Add_Directed(opts)
    native = wrapper.Render_Input()
    assert native.count("inside sphere 0.0 6.0 0.0 1.0") == 1
    assert native.count("outside sphere 0.0 0.0 0.0 4.0") == 2
    assert "number 2" in native
    with pytest.raises(ConfigurationError, match="Direction vector"):
        wrapper.Add_Directed({**opts, "direction_atom": ("index", 0)})
    with pytest.raises(ConfigurationError, match="serial"):
        wrapper.Add_Directed({**opts, "anchor": ("serial", 1)})
    with pytest.raises(ConfigurationError, match="ordinal"):
        wrapper.Add_Directed({**opts, "atom": 4})


def test_replacement_keeps_coordinates_and_transforms_cavity(tmp_path):
    wrapper = Wrapper(tmp_path)
    source = EXAMPLES / "source_with_water.pdb"
    wrapper.Set_System({"pdb_file": source})
    wrapper.Replace_Molecule({
        "template": EXAMPLES / "co2.pdb", "remove": ("residue", ("A", "8", "", "HOH")),
        "cavity_atom": ("serial", 28), "expected_elements": ["O", "H", "H"],
        "anchor": ("ordinal", 1), "radii": (4, 8), "target_radius": 1, "atom": 2,
        "center": (10, 0, 0),
    })
    prepared = wrapper.Write_Input()
    inputs = prepared.input_path.parent
    assert (inputs / "source_original.pdb").read_bytes() == source.read_bytes()
    effective = Geometry.Read(inputs / "template_001.pdb")
    assert [atom.serial for atom in effective.atoms] == [10, 15]
    assert [atom.xyz for atom in effective.atoms] == [(10, -1, 0), (10, 1, 0)]
    native = prepared.input_path.read_text()
    assert "inside sphere 15.5 -1.0 0.0 1.0" in native
    assert "outside sphere 10.0 -1.0 0.0 4.0" in native
    assert wrapper.system.transform["removed_original_ordinals"] == (3, 4, 5)


@pytest.mark.parametrize("overrides", [
    {"remove": ("serial", (28, 28))}, {"remove": ("residue", ("B", "8", "", "HOH"))},
    {"remove": ("ordinal", (1, 2, 3, 4, 5))}, {"cavity_atom": ("index", 0)},
    {"expected_elements": ["Cl", "H", "H"]}, {"anchor": ("index", 2), "radii": (4, 8)},
])
def test_invalid_replacement_is_atomic(tmp_path, overrides):
    wrapper = Wrapper(tmp_path)
    original = EXAMPLES / "source_with_water.pdb"
    wrapper.Set_System({"pdb_file": original})
    params = {"template": EXAMPLES / "co2.pdb", "remove": ("serial", (28, 30, 32)),
              "cavity_atom": ("serial", 28), "target_radius": 1, "atom": 2}
    with pytest.raises(ConfigurationError):
        wrapper.Replace_Molecule({**params, **overrides})
    assert wrapper.system.transform is None
    assert wrapper.system.species[0].template.content == original.read_bytes()


def test_prepare_without_overwriting_and_input_errors(tmp_path):
    example = EXAMPLES / "Example_03_shell_placement.input"
    wrapper = Wrapper.From_Input(example, tmp_path)
    a, b = wrapper.Write_Input(), wrapper.Write_Input()
    assert a.directory != b.directory
    assert a.input_path.read_bytes() == b.input_path.read_bytes()
    assert (b.input_path.parent / "original.input").read_bytes() == example.read_bytes()
    bad = tmp_path / "bad.input"
    bad.write_text("#TYPO 1\n")
    with pytest.raises(ConfigurationError, match="Unknown directive"):
        Wrapper.From_Input(bad)
    broken_xyz = tmp_path / "bad.xyz"
    broken_xyz.write_text("1\n\nC nan 0 0\n")
    with pytest.raises(ParsingError, match="finite"):
        Geometry.Read(broken_xyz)
