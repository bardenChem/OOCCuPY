"""Opt-in installation of OOCCuPY and official pDynamo3 into a private prefix."""
import argparse
from dataclasses import dataclass
import json
import logging
import os
from pathlib import Path
import shlex
import sys
import sysconfig

from core.exceptions import ConfigurationError, ExecutionError, OOCCuPYError
from core.execution import ProcessRunner
from core.logging import LogManager
from core.paths import PACKAGE_ROOT, ProjectLayout

OFFICIAL = "https://github.com/pdynamo/pDynamo3.git"
REVISION = "6b28dd8958e1a705fcdca130f4ab862a8af8de82"
_IMPORTS = (
    "import json,pCore,pBabel,pMolecule,pScientific,pSimulation; "
    "from pMolecule.QCModel import QCModelMNDO; "
    "from pathlib import Path; print(json.dumps(str(Path(pCore.__file__).resolve().parents[1])))"
)


@dataclass(frozen=True)
class Installation:
    root: Path
    pdynamo: Path
    revision: str | None
    activation: Path
    python: Path


class Bootstrap:
    """Compile, verify and record an installation after all checks succeed."""

    def __init__(self, prefix, *, project=PACKAGE_ROOT, runner_factory=ProcessRunner, logger=None):
        self.prefix = Path(prefix).expanduser().resolve()
        self.project = Path(project).resolve()
        self.runner_factory = runner_factory
        self.logger = logger or logging.getLogger(__name__)

    def _run(self, name, command, *, cwd, logs, env=None, timeout=1200, check=True):
        self.logger.info("Starting %s", name)
        runner = self.runner_factory(cwd, timeout=timeout, env=env, logger=self.logger)
        return runner.Run(command, check=check, stream=name not in {"probe", "compile"},
                          stdout_path=logs / f"{name}.out", stderr_path=logs / f"{name}.err")

    @staticmethod
    def Environment(source: Path, scratch: Path) -> dict[str, str]:
        return {
            "PYTHONPATH": str(source),
            "PDYNAMO3_HOME": str(source),
            "PDYNAMO3_PARAMETERS": str(source / "parameters"),
            "PDYNAMO3_SCRATCH": str(scratch),
            "PDYNAMO3_STYLE": str(source / "parameters/ccsStyleSheets/defaultStyle.css"),
        }

    def _probe(self, python, source, scratch, logs) -> None:
        result = self._run("probe", [python, "-c", _IMPORTS], cwd=self.prefix, logs=logs,
                           env=self.Environment(source, scratch))
        try:
            loaded = Path(json.loads(result.stdout.splitlines()[-1])).resolve()
        except (IndexError, ValueError, TypeError) as exc:
            raise ExecutionError(f"Could not verify the loaded pDynamo3 source, see {logs}") from exc
        if loaded != source:
            raise ExecutionError(f"Expected pDynamo3 from {source}, loaded {loaded}")

    def Install(self, *, alternative=None) -> Installation:
        if os.name != "posix":
            raise ConfigurationError("This bootstrap requires a POSIX environment")
        if not (self.project / "pyproject.toml").is_file():
            raise ConfigurationError("Run the full installer from an OOCCuPY source checkout")
        existing = self.prefix / "installation.json"
        alternative = Path(alternative).expanduser().resolve() if alternative is not None else None
        if alternative is not None and not (alternative / "pCore" / "__init__.py").is_file():
            raise ConfigurationError(f"No pDynamo3 source tree at {alternative}")
        self.prefix.mkdir(parents=True, exist_ok=True)
        if existing.is_file():
            try:
                record = json.loads(existing.read_text(encoding="utf-8"))
                root = Path(record["root"])
                source = Path(record["pdynamo"])
                python = Path(record["python"])
                activation = Path(record["activation"])
                desired = source == alternative if alternative else (
                    record["origin"] == OFFICIAL and record["revision"] == REVISION
                )
            except (OSError, ValueError, KeyError, TypeError) as exc:
                raise ConfigurationError(f"Invalid installation record at {existing}") from exc
            if desired and python.is_file() and activation.is_file():
                probe = ProjectLayout(root / "logs").new_attempt("verify")
                try:
                    self._probe(python, source, root / "scratch", probe)
                except ExecutionError:
                    self.logger.warning("Existing installation failed verification, preserving it at %s", root)
                else:
                    return Installation(root, source, record["revision"], activation, python)
        if alternative is None:
            configured = os.getenv("PDYNAMO3_HOME")
            if configured and (Path(configured) / "pCore" / "__init__.py").is_file():
                self.logger.info("Detected pDynamo3 at %s. Use --pdynamo-path to select it.", configured)
            runner = self.runner_factory(self.prefix)
            runner.Discover("git")
            compiler = shlex.split(os.getenv("CC") or sysconfig.get_config_var("CC") or "cc")[0]
            runner.Discover(compiler)
            header = Path(sysconfig.get_path("include")) / "Python.h"
            if not header.is_file():
                raise ConfigurationError(f"Install Python development headers (missing {header})")

        root = ProjectLayout(self.prefix).new_attempt("install")
        logs = root / "logs"
        scratch = root / "scratch"
        logs.mkdir()
        scratch.mkdir()
        python = root / "venv/bin/python"
        source = alternative or (root / "pDynamo3")
        self._run("venv", [sys.executable, "-m", "venv", root / "venv"], cwd=root, logs=logs)
        requirements = [f"{self.project}[pdynamo]"]
        if alternative is None:
            requirements.extend(("Cython>=0.29.36,<3", "setuptools<81"))
        self._run("pip", [python, "-m", "pip", "install", *requirements], cwd=root, logs=logs)
        if alternative is None:
            self._run("clone", ["git", "init", source], cwd=root, logs=logs)
            self._run("fetch", ["git", "fetch", "--depth", "1", OFFICIAL, REVISION],
                      cwd=source, logs=logs)
            self._run("checkout", ["git", "checkout", "--detach", REVISION], cwd=source, logs=logs)
            self._run("compile", [python, "Install.py", "-f"], cwd=source / "installation", logs=logs,
                      env=self.Environment(source, scratch))
        self._probe(python, source, scratch, logs)
        self._run("wrapper", [python, "-c", "from pDynamoWrapper import Wrapper"], cwd=root,
                  logs=logs, env={**self.Environment(source, scratch), "MPLCONFIGDIR": str(scratch)})
        activation = root / "activate.sh"
        exports = self.Environment(source, scratch)
        exports.pop("PYTHONPATH")
        exports["PDYNAMO3_PYTHONCOMMAND"] = str(python)
        lines = [f"export {key}={shlex.quote(value)}" for key, value in exports.items()]
        lines.extend((
            f"export PYTHONPATH={shlex.quote(str(source))}${{PYTHONPATH:+:$PYTHONPATH}}",
            f'export PATH={shlex.quote(str(python.parent))}:"$PATH"',
        ))
        activation.write_text("\n".join(lines) + "\n", encoding="utf-8")
        revision = None if alternative else REVISION
        origin = OFFICIAL if alternative is None else "existing installation"
        record = dict(root=str(root), pdynamo=str(source), python=str(python),
                      activation=str(activation), revision=revision, origin=origin)
        candidate = root / "installation.json"
        candidate.write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")
        temporary = self.prefix / f".{root.name}.json"
        temporary.write_bytes(candidate.read_bytes())
        temporary.replace(existing)
        return Installation(root, source, revision, activation, python)


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prefix", type=Path, default=Path.cwd() / ".ooccupy-full")
    parser.add_argument("--pdynamo-path", type=Path, help="Use an existing compiled pDynamo3")
    args = parser.parse_args(argv)
    try:
        with LogManager(args.prefix, backend="pDynamo", task="install") as logger:
            installation = Bootstrap(args.prefix, logger=logger).Install(alternative=args.pdynamo_path)
        print(f"source {shlex.quote(str(installation.activation))}")
    except (OOCCuPYError, OSError) as exc:
        print(f"Installation failed: {exc}", file=sys.stderr)
        return getattr(exc, "exit_code", 4)
    return 0


if __name__ == "__main__":
    sys.exit(main())
