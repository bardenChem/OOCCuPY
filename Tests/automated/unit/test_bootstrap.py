import json
from pathlib import Path
from types import SimpleNamespace

import pytest

import install_ooccupy
from core.exceptions import ExecutionError
from install_ooccupy import Bootstrap, OFFICIAL, REVISION


class FakeRunner:
    def __init__(self, state, directory, *, env=None, **kwargs):
        self.state = state
        self.directory = directory
        self.env = env or {}

    def Discover(self, command):
        return command

    def Run(self, command, **kwargs):
        self.state["commands"].append(tuple(map(str, command)))
        if "-m" in command and "venv" in command:
            path = Path(command[-1]) / "bin" / "python"
            path.parent.mkdir(parents=True)
            path.touch()
        if command[0:2] == ["git", "init"]:
            (Path(command[-1]) / "installation").mkdir(parents=True)
        if "Install.py" in command and self.state.get("fail"):
            raise ExecutionError("compiler failed")
        stdout = json.dumps(self.env["PDYNAMO3_HOME"]) if kwargs["stdout_path"].name == "probe.out" else ""
        return SimpleNamespace(stdout=stdout, returncode=0)


@pytest.fixture
def fake_bootstrap(tmp_path, monkeypatch):
    state = {"commands": []}
    (tmp_path / "Python.h").touch()
    monkeypatch.setattr(install_ooccupy.sysconfig, "get_path", lambda name: str(tmp_path))
    return Bootstrap(tmp_path / "prefix", runner_factory=lambda *a, **k: FakeRunner(state, *a, **k)), state


def test_official_pinned_install_then_reuse(fake_bootstrap):
    bootstrap, state = fake_bootstrap
    first = bootstrap.Install()
    assert first.revision == REVISION
    assert ("git", "fetch", "--depth", "1", OFFICIAL, REVISION) in state["commands"]
    assert any(command[-2:] == ("Install.py", "-f") for command in state["commands"])
    assert first.activation.is_file()
    assert "PDYNAMO3_PARAMETERS" in first.activation.read_text()
    before = len(state["commands"])
    assert bootstrap.Install() == first
    assert len(state["commands"]) == before + 1


def test_failure_does_not_publish_installation(fake_bootstrap):
    bootstrap, state = fake_bootstrap
    state["fail"] = True
    with pytest.raises(ExecutionError, match="compiler failed"):
        bootstrap.Install()
    assert not (bootstrap.prefix / "installation.json").exists()
    state["fail"] = False
    result = bootstrap.Install()
    assert result.revision == REVISION
    assert len(list(bootstrap.prefix.glob("install-*"))) == 2


def test_existing_alternative_is_verified_without_build(fake_bootstrap, tmp_path):
    bootstrap, state = fake_bootstrap
    alternative = tmp_path / "my pDynamo"
    (alternative / "pCore").mkdir(parents=True)
    (alternative / "pCore" / "__init__.py").touch()
    result = bootstrap.Install(alternative=alternative)
    assert result.pdynamo == alternative
    assert result.revision is None
    assert not any(command[0] == "git" for command in state["commands"])
    assert bootstrap.Install(alternative=alternative) == result
