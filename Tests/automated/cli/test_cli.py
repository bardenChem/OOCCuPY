import os
from pathlib import Path
import subprocess
import sys

import pytest

import OOCCuPY
from core.exceptions import ExecutionError, ParsingError, ScientificValidationError
from core.paths import PACKAGE_ROOT

CLI = PACKAGE_ROOT / "OOCCuPY.py"


def invoke(tmp_path, *args, env=None):
    return subprocess.run([sys.executable, CLI, *args], cwd=tmp_path, text=True,
                          capture_output=True, env=env, timeout=20)


@pytest.mark.parametrize("args", [("--help",), ("--version",), ("config", "--help"),
                                  ("pDynamo", "--help"), ("xTB", "--help"), ("Packmol", "--help")])
@pytest.mark.smoke
def test_help_and_version_in_clean_directory(tmp_path, args):
    result = invoke(tmp_path, *args)
    assert result.returncode == 0, result.stderr
    assert "pDynamo" in result.stdout or "usage:" in result.stdout or "1.0.0" in result.stdout
    assert not list(tmp_path.iterdir())


@pytest.mark.parametrize("args", [(), ("unknown",), ("pDynamo",), ("pDynamo", "--test", "0"),
                                  ("Packmol", "--tests", "--dry-run")])
def test_invalid_cli_arguments(tmp_path, args):
    result = invoke(tmp_path, *args)
    assert result.returncode == 2
    assert "Traceback" not in result.stderr


def test_input_path_and_unavailable_pdynamo(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    source = tmp_path / "existing.input"
    source.write_text("#INPUT_TYPE geometry fixture.xyz\n")
    assert OOCCuPY.main(["pDynamo", "--input", "missing.input"]) == 2

    def missing(name):
        raise ModuleNotFoundError("No module named pCore")

    monkeypatch.setattr(OOCCuPY, "import_module", missing)
    assert OOCCuPY.main(["pDynamo", "--input", str(source)]) == 3
    assert "Could not load pDynamo3" in (tmp_path / "ooccupy.log").read_text()


def test_cli_pdynamo_forwarding(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    source = tmp_path / "run.input"
    source.write_text("#INPUT_TYPE geometry fixture.xyz\n")

    class Fake:
        @staticmethod
        def From_Input(filename, project):
            assert filename == str(source)
            assert project == "legacy project"

    monkeypatch.setattr(OOCCuPY, "pdynamo_wrapper", lambda: Fake)
    assert OOCCuPY.main(["pDynamo", "--input", str(source), "--proj_folder", "legacy project"]) == 0


@pytest.mark.parametrize("exception,code", [(ExecutionError, 4), (ParsingError, 5),
                                            (ScientificValidationError, 6), (RuntimeError, 1)])
def test_status_and_debug_traceback(tmp_path, monkeypatch, capsys, exception, code):
    monkeypatch.chdir(tmp_path)
    source = tmp_path / "run.input"
    source.write_text("#INPUT_TYPE geometry fixture.xyz\n")

    class Fake:
        @staticmethod
        def From_Input(*args):
            raise exception("failure")

    monkeypatch.setattr(OOCCuPY, "pdynamo_wrapper", lambda: Fake)
    assert OOCCuPY.main(["pDynamo", "--input", str(source)]) == code
    assert "Traceback" not in capsys.readouterr().err
    assert OOCCuPY.main(["-v", "--debug-log", "pDynamo", "--input", str(source)]) == code
    assert "Traceback" in capsys.readouterr().err
    assert "failure" in (tmp_path / "debug.log").read_text()


def test_cli_xtb_preparation_and_numbered_execution(tmp_path):
    source = PACKAGE_ROOT / "Examples/xTBWrapper/Example_01_cyclohexane_prepare.input"
    dry = invoke(tmp_path, "xTB", "--input", source, "--dry-run")
    assert dry.returncode == 0 and "--chrg 0 --uhf 0" in dry.stdout
    assert not list(tmp_path.iterdir())
    rejected = invoke(tmp_path, "xTB", "--input", source)
    assert rejected.returncode == 2 and "not implemented" in rejected.stderr
    env = {**os.environ, "OOCCUPY_CONFIG_DIR": str(tmp_path / "unused-config")}
    demo = invoke(tmp_path, "xTB", "--test", "1", env=env)
    assert demo.returncode == 0, demo.stderr
    workdir = tmp_path / "ooccupy-tests" / "xTBWrapper"
    assert len(list(workdir.glob("cyclohexane_preparation/prepare-*/input/geometry.xyz"))) == 1
    assert len(list(workdir.glob("logs/test_01*/stdout.log"))) == 1


def test_packmol_cli_dry_run_prepare_and_mocked_execute(tmp_path, fake_executable):
    guest = tmp_path / "guest.xyz"
    guest.write_text("1\n\nHe 0 0 0\n")
    executable = fake_executable(
        "import sys\nfrom pathlib import Path\n"
        "assert 'seed 42' in sys.stdin.read()\n"
        "Path('results/packed.xyz').write_text('1\\n\\nHe 1 0 0\\n')\n"
        "print('Version 20.14.0')"
    )
    source = tmp_path / "sample.input"
    source.write_text(
        f'#FILETYPE xyz\n#EXECUTABLE "{executable}"\n#SEED 42\n'
        '#DROPLET "guest.xyz" number 1 5\n'
    )
    dry = invoke(tmp_path, "Packmol", "--input", source, "--dry-run")
    assert dry.returncode == 0 and "seed 42" in dry.stdout
    assert not (tmp_path / "sample_packing").exists()
    prepared = invoke(tmp_path, "Packmol", "--input", source, "--prepare")
    assert prepared.returncode == 0 and Path(prepared.stdout.strip()).is_file()
    run = invoke(tmp_path, "-o", tmp_path / "cli.log", "Packmol", "--input", source)
    assert run.returncode == 0, run.stderr
    assert Path(run.stdout.strip()).read_text() == "1\n\nHe 1 0 0\n"
    assert (tmp_path / "cli.log").is_file()


@pytest.mark.parametrize("option", ["--debug-log", "-v"])
def test_xtb_prepare_captures_module_messages_and_debug(tmp_path, option):
    source = PACKAGE_ROOT / "Examples/xTBWrapper/Example_01_cyclohexane_prepare.input"
    project = tmp_path / "xtb-project"
    result = invoke(tmp_path, option, "xTB", "--input", source, "--prepare",
                    "--project", project)
    assert result.returncode == 0, result.stderr
    [attempt] = project.glob("prepare-*")
    operational = (attempt / "ooccupy.log").read_text()
    assert "[xTBWrapper.xTBWrapper]" in operational
    assert operational.count("Prepared 18 atoms") == 1
    assert "Prepared geometry from" not in operational
    if option == "--debug-log":
        assert (attempt / "debug.log").read_text().count("Prepared geometry from") == 1
        assert "Prepared geometry from" not in result.stderr
    else:
        assert result.stderr.count("Prepared geometry from") == 1
        assert not (attempt / "debug.log").exists()
    assert (project / "ooccupy.log").is_file()


def test_pdynamo_module_message_is_written_once_to_project_log(tmp_path, monkeypatch, capsys):
    import logging

    monkeypatch.chdir(tmp_path)
    source = tmp_path / "example.input"
    source.write_text("#INPUT_TYPE geometry fixture.xyz\n")
    project = tmp_path / "pDynamo-project"

    class Fake:
        @staticmethod
        def From_Input(*args):
            logging.getLogger("pDynamoWrapper.Simulation").info("pDynamo internal message")

    monkeypatch.setattr(OOCCuPY, "pdynamo_wrapper", lambda: Fake)
    assert OOCCuPY.main(["pDynamo", "--project", str(project), "--input", str(source)]) == 0
    operational = (project / "ooccupy.log").read_text()
    assert operational.count("pDynamo internal message") == 1
    assert "[pDynamoWrapper.Simulation]" in operational
    assert capsys.readouterr().err.count("pDynamo internal message") == 1


def test_packmol_failure_is_reported_once_on_console(tmp_path, fake_executable):
    guest = tmp_path / "guest.xyz"
    guest.write_text("1\n\nHe 0 0 0\n")
    executable = fake_executable("import sys; sys.exit(6)", "fake-packmol")
    source = tmp_path / "packing.input"
    source.write_text(
        f'#FILETYPE xyz\n#EXECUTABLE "{executable}"\n#DROPLET guest.xyz number 1 5\n'
    )
    result = invoke(tmp_path, "-v", "Packmol", "--input", source,
                    "--project", tmp_path / "packmol-project")
    assert result.returncode == 4, result.stderr
    errors = [line for line in result.stderr.splitlines() if "[ERROR]" in line]
    assert len(errors) == 1
    [attempt_log] = (tmp_path / "packmol-project").glob("replica-*/logs/ooccupy.log")
    assert attempt_log.read_text().count("[ERROR]") == 1
