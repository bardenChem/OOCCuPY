"""Object-oriented preparation, execution and validation of Packmol runs."""
from dataclasses import asdict, dataclass
from hashlib import sha256 as digest
import json
import logging
from pathlib import Path
import re

from core.exceptions import ConfigurationError, ExecutionError, OOCCuPYError, ScientificValidationError
from core.execution import ExecutionResult, ProcessRunner
from core.logging import LogManager
from core.paths import ProjectLayout, input_path, sha256

from .PackingInput import PackingInput, Settings, integer
from .PackingSystem import PackingSystem
from .PackingValidation import PackingValidation, ValidationResult

LOGGER = logging.getLogger(__name__)
_VERSION = re.compile(r"\bVersion\s+([\w.\-]+)", re.IGNORECASE)


@dataclass(frozen=True)
class PreparedPacking:
    directory: Path
    input_path: Path
    output_path: Path
    seed: int


@dataclass(frozen=True)
class PackingResult:
    prepared: PreparedPacking
    validation: ValidationResult
    manifest: Path
    execution: ExecutionResult | None

    @property
    def output_path(self) -> Path:
        return self.prepared.output_path


class Wrapper:
    """Build a packing plan from programmatic dictionaries or an OOCCuPY input."""

    def __init__(self, project_folder="packing_project", *, runner_factory=ProcessRunner):
        self.layout = ProjectLayout(Path(project_folder).expanduser().resolve())
        self.system = PackingSystem()
        self.settings = Settings.From_Parameters({})
        self.runner_factory = runner_factory
        self._input_content: bytes | None = None
        self._input_source: Path | None = None
        self._prepared: dict[int, PreparedPacking] = {}
        self._results: dict[int, PackingResult] = {}

    @classmethod
    def From_Input(cls, filename, project_folder=None, **kwargs) -> "Wrapper":
        from .directives import load
        return load(cls, filename, project_folder, **kwargs)

    def Set_System(self, parameters: dict) -> None:
        self.system.Set_System(parameters)

    def Set_Parameters(self, parameters: dict) -> None:
        if not isinstance(parameters, dict):
            raise ConfigurationError("Provide a settings dictionary")
        merged = {**asdict(self.settings), **parameters}
        if parameters.get("filetype", self.settings.filetype) != self.settings.filetype and "output" not in parameters:
            merged["output"] = None
        self.settings = Settings.From_Parameters(merged)

    def Add_Molecule(self, parameters: dict) -> None:
        self.system.Add_Molecule(parameters)

    def Add_Droplet(self, parameters: dict) -> None:
        self.system.Add_Droplet(parameters)

    def Add_Shell(self, parameters: dict) -> None:
        self.system.Add_Shell(parameters)

    def Add_Directed(self, parameters: dict) -> None:
        self.system.Add_Directed(parameters)

    def Replace_Molecule(self, parameters: dict) -> None:
        self.system.Replace_Molecule(parameters)

    def _plan(self) -> PackingInput:
        plan = PackingInput(self.settings, self.system.species)
        plan.Check()
        return plan

    def _seed(self, replica: int) -> int:
        integer(replica, "replica index", minimum=0)
        if replica >= self.settings.replicas:
            raise ConfigurationError("Replica index exceeds the configured number")
        return self.settings.seed + replica

    def Render_Input(self, replica: int = 0) -> str:
        return self._plan().Render(self._seed(replica))

    def _signature(self, plan: PackingInput, seed: int) -> str:
        parameters = {"native_input": plan.Render(seed), "system": self.system.Provenance(),
                      "executable": plan.settings.executable,
                      "original_input_sha256": digest(self._input_content).hexdigest()
                      if self._input_content is not None else None}
        return digest(json.dumps(parameters, sort_keys=True).encode("utf-8")).hexdigest()

    @staticmethod
    def _write_manifest(path: Path, data: dict) -> None:
        temporary = path.with_suffix(".tmp")
        temporary.write_text(json.dumps(data, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        temporary.replace(path)

    def Write_Input(self, replica: int = 0) -> PreparedPacking:
        plan = self._plan()
        seed = self._seed(replica)
        directory = self.layout.new_attempt(f"replica-{replica + 1:02d}")
        for name in ("input", "results", "logs"):
            (directory / name).mkdir()
        path = directory / "input" / "packmol.inp"
        native = plan.Render(seed)
        path.write_text(native, encoding="utf-8")
        artifacts = [path]
        for index, item in enumerate(plan.species, 1):
            template = directory / plan.Template_Name(index)
            template.write_bytes(item.template.content)
            artifacts.append(template)
        if self.system.original is not None:
            source = directory / "input" / f"source_original.{self.system.original.geometry.format}"
            source.write_bytes(self.system.original.content)
            artifacts.append(source)
        if self._input_content is not None:
            source = directory / "input" / "original.input"
            source.write_bytes(self._input_content)
            artifacts.append(source)
        prepared = PreparedPacking(directory, path, directory / "results" / plan.settings.output, seed)
        self._write_manifest(directory / "packing_manifest.json", {
            "schema": 1, "status": "prepared", "signature": self._signature(plan, seed),
            "seed": seed, "replica": replica, "system": self.system.Provenance(),
            "tolerance_A": plan.settings.tolerance, "output": plan.settings.output,
            "input_source": str(self._input_source) if self._input_source else None,
            "artifacts": {str(file.relative_to(directory)): sha256(file) for file in artifacts},
        })
        self._prepared[replica] = prepared
        return prepared

    def _manifest(self, directory: Path, replica: int, plan: PackingInput) -> tuple[Path, dict]:
        path = directory / "packing_manifest.json"
        try:
            manifest = json.loads(path.read_text(encoding="utf-8"))
            if manifest["schema"] != 1 or manifest["signature"] != self._signature(plan, self._seed(replica)):
                raise ScientificValidationError("Packing attempt does not match the current plan")
            names = {plan.Template_Name(i) for i in range(1, len(plan.species) + 1)} | {"input/packmol.inp"}
            if self.system.original:
                names.add(f"input/source_original.{self.system.original.geometry.format}")
            if self._input_content is not None:
                names.add("input/original.input")
            if manifest["status"] == "validated":
                names.update(("logs/packmol.out", "logs/packmol.err", f"results/{plan.settings.output}"))
            if set(manifest["artifacts"]) != names:
                raise ScientificValidationError("Packing attempt artifact list is incomplete")
            expected = {
                "input/packmol.inp": digest(plan.Render(self._seed(replica)).encode("utf-8")).hexdigest(),
                **{plan.Template_Name(i): species.template.digest
                   for i, species in enumerate(plan.species, 1)},
            }
            if self.system.original is not None:
                expected[f"input/source_original.{self.system.original.geometry.format}"] = self.system.original.digest
            if self._input_content is not None:
                expected["input/original.input"] = digest(self._input_content).hexdigest()
            for name in names:
                saved = manifest["artifacts"][name]
                if sha256(directory / name) != saved or expected.get(name, saved) != saved:
                    raise ScientificValidationError(f"Packing attempt artifact changed: {name}")
        except (OSError, ValueError, KeyError, TypeError) as exc:
            raise ScientificValidationError(f"Packing attempt has invalid provenance: {path}") from exc
        return path, manifest

    def Run(self, replica: int = 0, *, reuse: Path | str | None = None) -> PackingResult:
        plan = self._plan()
        seed = self._seed(replica)
        if reuse is not None:
            directory = Path(reuse).expanduser().resolve()
            path, manifest = self._manifest(directory, replica, plan)
            if manifest["status"] != "validated" or manifest.get("execution", {}).get("returncode") != 0:
                raise ScientificValidationError("Only successful validated attempts can be reused")
            prepared = PreparedPacking(directory, directory / "input" / "packmol.inp",
                                       directory / "results" / plan.settings.output, seed)
            validation = PackingValidation(plan).Validate(prepared.output_path)
            LOGGER.info("Reusing verified Packmol attempt %s", directory)
            result = PackingResult(prepared, validation, path, None)
        else:
            if replica not in self._prepared:
                self.Write_Input(replica)
            prepared = self._prepared.pop(replica)
            result = self._execute(prepared, replica, plan)
        self._results[replica] = result
        return result

    def _execute(self, prepared: PreparedPacking, replica: int, plan: PackingInput) -> PackingResult:
        directory = prepared.directory
        path, manifest = self._manifest(directory, replica, plan)
        if manifest["status"] != "prepared" or prepared.output_path.exists():
            raise ScientificValidationError("Packing output already exists or attempt is consumed")
        try:
            # The exclusive claim prevents parallel invocations from sharing an attempt.
            with (directory / ".execution").open("x", encoding="utf-8"):
                pass
        except FileExistsError as exc:
            raise ExecutionError(f"Packing attempt already claimed: {directory}") from exc
        manifest["status"] = "running"
        self._write_manifest(path, manifest)
        execution = None
        stdout = directory / "logs" / "packmol.out"
        stderr = directory / "logs" / "packmol.err"
        with LogManager(directory / "logs", console_level=logging.WARNING, backend="Packmol",
                        project=str(self.layout.root), task=f"replica-{replica + 1}") as logger:
            logger.info("Packing with seed %s", prepared.seed)
            runner = self.runner_factory(directory, timeout=plan.settings.timeout, logger=logger)
            try:
                # Resolve explicit executable paths against the API caller's working directory.
                executable = plan.settings.executable
                if "/" in executable:
                    executable = str(Path(executable).expanduser().resolve())
                execution = runner.Run([executable], stdin=prepared.input_path.read_bytes(),
                                       stdout_path=stdout, stderr_path=stderr)
                if execution.returncode:
                    raise ExecutionError("Packmol returned a failure status", execution)
                validation = PackingValidation(plan).Validate(prepared.output_path)
                for file in (stdout, stderr, prepared.output_path):
                    manifest["artifacts"][str(file.relative_to(directory))] = sha256(file)
                manifest.update(status="validated", validation=asdict(validation))
                logger.info("Validated %s atoms", validation.atom_count)
            except (OOCCuPYError, OSError, KeyboardInterrupt) as exc:
                if isinstance(exc, ExecutionError) and exc.result is not None:
                    execution = exc.result
                manifest.update(status="failed", error=str(exc) or type(exc).__name__)
                logger.error("%s", manifest["error"])
                raise
            finally:
                if execution is not None:
                    version = None
                    if stdout.is_file():
                        with stdout.open(encoding="utf-8", errors="replace") as log:
                            match = _VERSION.search(log.read(8192))
                            version = match[1] if match else None
                    manifest["execution"] = {
                        "command": execution.command, "returncode": execution.returncode,
                        "elapsed_seconds": execution.elapsed_seconds, "timed_out": execution.timed_out,
                        "started_at": execution.started_at.isoformat(),
                        "finished_at": execution.finished_at.isoformat(), "version": version,
                    }
                self._write_manifest(path, manifest)
        return PackingResult(prepared, validation, path, execution)

    def Run_Replicas(self) -> tuple[PackingResult, ...]:
        return tuple(self.Run(i) for i in range(self.settings.replicas))

    def Validate(self, output=None, *, replica: int = 0) -> ValidationResult:
        if output is None:
            if replica not in self._results:
                raise ConfigurationError("Provide an output file or first run Packmol")
            output = self._results[replica].output_path
        return PackingValidation(self._plan()).Validate(Path(output))
