import logging
import os
import sys

import pytest

from core.exceptions import BackendUnavailableError, ExecutionError
from core.execution import ProcessRunner


@pytest.mark.integration
def test_run_with_stdin_environment_and_native_logs(tmp_path, caplog):
    workdir = tmp_path / "work with spaces"
    workdir.mkdir()
    result = ProcessRunner(workdir, env={"OCC_TEST": "value"}).Run(
        [sys.executable, "-c",
         "import os,sys; print(os.getcwd(),os.getenv('OCC_TEST'),input()); print('native error',file=sys.stderr)"],
        stdin="hello\n", stdout_path="stdout", stderr_path="stderr", stream=True,
    )
    assert result.returncode == 0
    assert result.workdir == workdir
    assert result.stdout == f"{workdir} value hello\n"
    assert result.stderr_path.read_text() == "native error\n"
    assert result.stdout_path.read_text() == result.stdout
    assert result.elapsed_seconds >= 0


@pytest.mark.integration
def test_failures_and_timeout_keep_logs(tmp_path):
    runner = ProcessRunner(tmp_path)
    with pytest.raises(BackendUnavailableError):
        runner.Run(["no-ooccupy-backend-available"])
    command = [sys.executable, "-c", "import sys; print('failure',file=sys.stderr); sys.exit(11)"]
    with pytest.raises(ExecutionError) as error:
        runner.Run(command, stderr_path="failure")
    assert error.value.result.returncode == 11
    assert (tmp_path / "failure").read_text() == "failure\n"
    assert runner.Run(command, check=False).returncode == 11
    with pytest.raises(ExecutionError, match="exceeded") as failure:
        ProcessRunner(tmp_path, timeout=0.5).Run(
            [sys.executable, "-uc", "import time; print('started'); time.sleep(10)"],
            stdout_path="timeout")
    assert failure.value.result.timed_out
    assert (tmp_path / "timeout").read_text() == "started\n"


@pytest.mark.integration
def test_capture_is_bounded_and_log_is_complete(tmp_path, caplog):
    with caplog.at_level(logging.INFO):
        result = ProcessRunner(tmp_path).Run(
            [sys.executable, "-c", "print('x' * 140000)"], stdout_path="full", stream=True)
    assert result.stdout_path.stat().st_size == 140001
    assert len(result.stdout) == 64 * 1024
    assert caplog.records
    with pytest.raises(ExecutionError):
        ProcessRunner(tmp_path).Run([sys.executable, "-c", "pass"], stdout_path="full")
    assert result.stdout_path.stat().st_size == 140001


def test_independent_runs_and_relative_executable(tmp_path, fake_executable):
    fake_executable("print('in path')", "tool")
    runner = ProcessRunner(tmp_path, env={"PATH": "."})
    assert runner.Run(["tool"]).stdout == "in path\n"
    assert runner.Run(["./tool"]).stdout == "in path\n"
    assert os.environ.get("PATH") != "."


@pytest.mark.integration
def test_runner_default_logger_reaches_project_files(tmp_path):
    from core.logging import LogManager

    with LogManager(tmp_path, debug=True):
        result = ProcessRunner(tmp_path).Run(
            [sys.executable, "-c", "print('program message')"], stream=True,
        )
    operational = (tmp_path / "ooccupy.log").read_text()
    debug = (tmp_path / "debug.log").read_text()
    assert result.stdout == "program message\n"
    assert operational.count("[core.execution]") == 1
    assert operational.count("program message") == 1
    assert "Running " not in operational
    assert "[DEBUG] [core.execution]" in debug
