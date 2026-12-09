import json
from pathlib import Path

import pytest

from core.exceptions import ExecutionError, ScientificValidationError
from core.paths import PACKAGE_ROOT
from PackmolWrapper import Wrapper

EXAMPLES = PACKAGE_ROOT / "Examples" / "PackmolWrapper"


def _pack(tmp_path, executable):
    template = tmp_path / "guest.xyz"
    template.write_text("1\nGuest\nHe 0 0 0\n")
    wrapper = Wrapper(tmp_path / "project")
    wrapper.Set_Parameters({"filetype": "xyz", "executable": executable})
    wrapper.Add_Molecule({"template": template, "number": 1, "geometry": "sphere", "radius": 4})
    return wrapper


def test_native_execution_provenance_and_reuse(tmp_path, fake_executable):
    executable = fake_executable(
        "import sys\n"
        "from pathlib import Path\n"
        "assert 'inside sphere' in sys.stdin.read()\n"
        "Path('results/packed.xyz').write_text('1\\nOutput\\nHe 2 0 0\\n')\n"
        "print('Packmol Version 20.14.0')"
    )
    wrapper = _pack(tmp_path, executable)
    prepared = wrapper.Write_Input()
    result = wrapper.Run()
    assert result.prepared == prepared
    assert result.validation.atom_count == 1
    operational = (prepared.directory / "logs" / "ooccupy.log").read_text()
    assert "[PackmolWrapper.PackingValidation]" in operational
    assert operational.count("Validated 1 atoms") == 1
    manifest = json.loads(result.manifest.read_text())
    assert manifest["status"] == "validated"
    assert manifest["execution"]["version"] == "20.14.0"
    assert manifest["execution"]["returncode"] == 0
    assert "input/packmol.inp" in manifest["artifacts"]
    reused = wrapper.Run(reuse=prepared.directory)
    assert reused.execution is None
    assert reused.output_path == result.output_path
    result.output_path.write_text("1\nChanged\nHe 1 1 0\n")
    with pytest.raises(ScientificValidationError, match="artifact changed"):
        wrapper.Run(reuse=prepared.directory)


def test_failure_status_and_retries_are_preserved(tmp_path, fake_executable):
    executable = fake_executable("import sys; print('native failure', file=sys.stderr); sys.exit(9)")
    wrapper = _pack(tmp_path, executable)
    first = wrapper.Write_Input()
    with pytest.raises(ExecutionError):
        wrapper.Run()
    manifest = json.loads((first.directory / "packing_manifest.json").read_text())
    assert manifest["status"] == "failed"
    assert manifest["execution"]["returncode"] == 9
    assert (first.directory / "logs" / "packmol.err").read_text() == "native failure\n"
    wrapper.Set_Parameters({"executable": fake_executable("print('Success!')", "no-output")})
    with pytest.raises(ScientificValidationError, match="did not produce"):
        wrapper.Run()
    assert len(list(first.directory.parent.glob("replica-*"))) == 2


@pytest.mark.requires_packmol
@pytest.mark.integration
@pytest.mark.parametrize("number,count", [(1, 32), (2, 29), (3, 8), (4, 8), (5, 5)])
def test_real_example(tmp_path, packmol_executable, number, count):
    [source] = EXAMPLES.glob(f"Example_{number:02d}*.input")
    wrapper = Wrapper.From_Input(source, tmp_path / "examples with spaces")
    wrapper.Set_Parameters({"executable": packmol_executable})
    result = wrapper.Run()
    assert result.validation.atom_count == count
    assert result.validation.maximum_fixed_displacement_A == 0
    assert Path(result.execution.stdout_path).is_file()
