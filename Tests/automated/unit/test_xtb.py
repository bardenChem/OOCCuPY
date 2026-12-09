from pathlib import Path

import pytest

from core.exceptions import BackendUnavailableError, ConfigurationError, ParsingError, UnsupportedOperationError
from xTBWrapper import Wrapper


def test_prepare_system_and_control(cyclohexane, tmp_path):
    control = tmp_path / "user.xcontrol"
    control.write_text("$end\n")
    project = tmp_path / "xtb work"
    wrapper = Wrapper(project)
    parameters = {"crd_file": cyclohexane, "charge": 0, "unpaired_electrons": 0}
    wrapper.Set_System(parameters)
    wrapper.Set_Parameters({"xcontrol": control, "threads": 2})
    assert parameters == {"crd_file": cyclohexane, "charge": 0, "unpaired_electrons": 0}
    assert not project.exists()
    dry = wrapper.Prepare()
    assert dry.directory is None
    assert dry.command[1] == str(cyclohexane)
    assert dry.environment == {"OMP_NUM_THREADS": "2", "MKL_NUM_THREADS": "2"}
    wrote = wrapper.Prepare(write=True)
    assert wrote.command[2:8] == ("--chrg", "0", "--uhf", "0", "--parallel", "2")
    assert Path(wrote.command[1]).read_bytes() == cyclohexane.read_bytes()
    assert Path(wrote.command[-1]).read_text() == "$end\n"
    assert (wrote.directory / "ooccupy.log").is_file()
    assert wrapper.Prepare(write=True).directory != wrote.directory


@pytest.mark.parametrize("parameters", [{"charge": 0}, {"unpaired_electrons": -1},
                                        {"charge": True}, {"charge": 1.25}])
def test_charge_and_spin_are_explicit(parameters, cyclohexane):
    fields = {"crd_file": cyclohexane}
    if len(parameters) == 1 and "charge" in parameters and parameters["charge"] != 0:
        fields["unpaired_electrons"] = 0
    with pytest.raises(ConfigurationError):
        Wrapper().Set_System({**fields, **parameters})


def test_input_rejects_unknown_directives_and_protocols(tmp_path):
    source = tmp_path / "bad.input"
    source.write_text("#TYPO 5\n")
    with pytest.raises(ConfigurationError, match=":1:"):
        Wrapper.From_Input(source)
    source.write_text("#RUN_SIMULATION MD\n")
    with pytest.raises(UnsupportedOperationError, match="Scientific protocols"):
        Wrapper.From_Input(source)
    with pytest.raises(UnsupportedOperationError):
        Wrapper().Run_Analysis({})


def test_executable_version_and_failures(tmp_path, fake_executable):
    native = fake_executable(
        "import os, sys; assert sys.argv[1:] == ['--version']; "
        "assert os.environ['OMP_NUM_THREADS'] == '2'; print('* xtb version 6.7.1 *')"
    )
    wrapper = Wrapper(tmp_path / "probe")
    wrapper.Set_Parameters({"executable": native, "threads": 2})
    assert wrapper.Discover() == str(native)
    assert wrapper.Probe_Version() == "6.7.1"
    assert len(list((tmp_path / "probe").glob("version-*/logs/xtb.out"))) == 1
    wrapper.Set_Parameters({"executable": fake_executable("print('unexpected banner')", "bad")})
    with pytest.raises(ParsingError):
        wrapper.Probe_Version()
    wrapper.Set_Parameters({"executable": "xTB-missing-for-ooccupy-test"})
    with pytest.raises(BackendUnavailableError):
        wrapper.Discover()


@pytest.mark.requires_xtb
def test_real_version_probe(tmp_path):
    import shutil

    executable = shutil.which("xtb")
    if executable is None:
        pytest.skip("xTB executable is unavailable")
    wrapper = Wrapper(tmp_path)
    wrapper.Set_Parameters({"executable": executable})
    assert wrapper.Probe_Version()[0].isdigit()
