"""Synthetic regression of successful and rejected shell constraints."""
import pytest

from core.exceptions import ScientificValidationError
from core.paths import PACKAGE_ROOT
from PackmolWrapper import Wrapper
from Structure.geometry import Geometry

pytestmark = pytest.mark.regression
EXAMPLES = PACKAGE_ROOT / "Examples" / "PackmolWrapper"


def _packing(tmp_path):
    wrapper = Wrapper(tmp_path)
    wrapper.Set_System({"pdb_file": EXAMPLES / "solute.pdb"})
    wrapper.Add_Shell({"template": EXAMPLES / "co2.pdb", "number": 2, "atom": 2,
                       "reference": ("serial", 10), "radii": (4, 8)})
    return wrapper


def _output(tmp_path, *, second=7, moved=0, swap=False, distorted=False):
    fixed = Geometry.Read(EXAMPLES / "solute.pdb").Translated((0, 0, moved))
    guest = Geometry.Read(EXAMPLES / "co2.pdb")
    first = guest.Translated((5.5, 0, 0))
    another = guest.Translated((-second, 0, 0))
    if swap:
        atoms = (first.atoms[1], first.atoms[0], first.atoms[2])
    elif distorted:
        atoms = (first.atoms[0], first.atoms[1], another.atoms[2])
    else:
        atoms = first.atoms
    content = Geometry("pdb", fixed.atoms + atoms + another.atoms).Render()
    path = tmp_path / "packed.pdb"
    path.write_text(content)
    return path


def test_valid_shell_accepts_symbol_case_and_preserves_order(tmp_path):
    result = _packing(tmp_path).Validate(_output(tmp_path))
    assert result.atom_count == 8
    assert result.molecules == (1, 2)
    assert result.maximum_fixed_displacement_A == 0
    assert result.maximum_constraint_violation_A == 0


@pytest.mark.parametrize("kwargs, pattern", [
    ({"second": 8.062}, "inside sphere"),
    ({"second": 3.9}, "outside sphere"),
    ({"moved": 0.01}, "Fixed structure moved"),
    ({"swap": True}, "identity or order"),
    ({"distorted": True}, "Template geometry changed"),
])
def test_reject_bad_result(tmp_path, kwargs, pattern):
    with pytest.raises(ScientificValidationError, match=pattern):
        _packing(tmp_path).Validate(_output(tmp_path, **kwargs))
