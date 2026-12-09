#!/usr/bin/env python3
"""Backend-independent command line for OOCCuPY."""
import argparse
from importlib import import_module
import logging
import os
from pathlib import Path
import shlex
import shutil
import sys

from core import __version__
from core.exceptions import (
    BackendUnavailableError, ConfigurationError, OOCCuPYError, ParsingError,
    UnsupportedOperationError,
)
from core.execution import ProcessRunner
from core.logging import LogManager
from core.paths import DATA_DIR, PACKAGE_ROOT, ProjectLayout, input_path

_WRAPPERS = {"pDynamo": "pDynamoWrapper", "xTB": "xTBWrapper", "Packmol": "PackmolWrapper"}


def pdynamo_wrapper():
    """Import the existing pDynamo adapter only when a workflow needs it."""
    try:
        return import_module("pDynamoWrapper").Wrapper
    except (ImportError, KeyError) as exc:
        raise BackendUnavailableError(
            f"Could not load pDynamo3 and its OOCCuPY dependencies: {exc}. "
            "Activate a configured pDynamo3 installation and install ooccupy[pdynamo]."
        ) from exc

def __getattr__(name):
    if name == "Wrapper":
        return pdynamo_wrapper()
    raise AttributeError(name)


class Interface:
    def __init__(self, args: argparse.Namespace, logger: logging.LoggerAdapter) -> None:
        self.args = args
        self.logger = logger

    def _run_subprocess_real_time(self, cmd, *, workdir: Path, logs: Path, env=None):
        return ProcessRunner(workdir, env=env, logger=self.logger).Run(
            cmd, stream=True, stdout_path=logs / "stdout.log", stderr_path=logs / "stderr.log",
        )

    def _tests(self, module: str) -> None:
        from config import get_config

        packaged = PACKAGE_ROOT / "Tests" / module
        preferred = get_config().get_test_data_path(module)
        prefix = f"test_{self.args.test_number:02d}_" if self.args.test_number else "test_"
        scripts = []
        for folder in dict.fromkeys((preferred, packaged)):
            scripts = sorted(path for path in folder.glob(f"{prefix}*.py")
                             if not path.stem.endswith("_with_logging"))
            if scripts:
                break
        if not scripts:
            raise ConfigurationError(f"No matching numbered scripts in {module}")
        if self.args.test_number and len(scripts) > 1:
            raise ConfigurationError(f"More than one script matches test {self.args.test_number}")
        if module == "pDynamoWrapper":
            pdynamo_wrapper()

        root = Path(self.args.proj_folder or f"ooccupy-tests/{module}").expanduser().resolve()
        root.mkdir(parents=True, exist_ok=True)
        if module == "pDynamoWrapper" and not (root / "data").exists():
            shutil.copytree(DATA_DIR, root / "data")
        env = {
            "PYTHONPATH": os.pathsep.join(filter(None, (str(PACKAGE_ROOT), os.getenv("PYTHONPATH")))),
            "OOCCUPY_WORK_ROOT": str(root),
        }
        for script in scripts:
            run_logs = ProjectLayout(root / "logs").new_attempt(script.stem)
            self.logger.info("Running %s", script.name)
            self._run_subprocess_real_time([sys.executable, "-u", script], workdir=root,
                                           logs=run_logs, env=env)

    def pDynamoWrapper_handler(self) -> None:
        path = input_path(self.args.inp_file)
        try:
            lines = path.read_text(encoding="utf-8").splitlines()
        except (UnicodeError, OSError) as exc:
            raise ParsingError(f"Could not read pDynamo input {path}: {exc}") from exc
        if not any(line.split(maxsplit=1)[:1] == ["#INPUT_TYPE"] for line in lines):
            raise ConfigurationError(f"Expected a #INPUT_TYPE directive in {path}")
        self.logger.info("Running pDynamo input %s", path)
        try:
            pdynamo_wrapper().From_Input(str(path), self.args.proj_folder)
        except FileNotFoundError as exc:
            raise ConfigurationError(str(exc)) from exc
        except (IndexError, ValueError) as exc:
            traceback = exc.__traceback__
            while traceback.tb_next is not None:
                traceback = traceback.tb_next
            if traceback.tb_frame.f_code.co_name == "From_Input":
                directive = traceback.tb_frame.f_locals.get("line", "").strip()
                raise ParsingError(f"Invalid pDynamo input {path}: {directive}: {exc}") from exc
            raise

    def MD_prep_handler(self) -> None:
        raise UnsupportedOperationError("The mdtools CLI workflow is not implemented")

    def QM_input_handler(self) -> None:
        raise UnsupportedOperationError("The QM_inputs CLI workflow is not implemented")

    def run(self) -> None:
        command = self.args.command
        if command in _WRAPPERS:
            module = _WRAPPERS[command]
            if self.args.test_number or self.args.tests:
                self._tests(module)
            elif command == "pDynamo":
                self.pDynamoWrapper_handler()
            else:
                wrapper = import_module(module).Wrapper.From_Input(
                    self.args.inp_file, self.args.proj_folder,
                )
                if command == "xTB":
                    if self.args.dry_run or self.args.prepare:
                        plan = wrapper.Prepare(write=self.args.prepare)
                        print(shlex.join(plan.command))
                        if plan.directory:
                            print(plan.directory)
                    else:
                        wrapper.Run_Simulation()
                elif self.args.dry_run:
                    for replica in range(wrapper.settings.replicas):
                        if replica:
                            print()
                        print(wrapper.Render_Input(replica), end="")
                elif self.args.prepare:
                    for replica in range(wrapper.settings.replicas):
                        print(wrapper.Write_Input(replica).input_path)
                else:
                    for result in wrapper.Run_Replicas():
                        print(result.output_path)
        elif command == "mdtools":
            self.MD_prep_handler()
        elif command == "QM_inputs":
            self.QM_input_handler()
        else:
            from config import get_config
            config = get_config(self.args.config_dir)
            if self.args.setup:
                config.setup()
                self.logger.info("Configuration available in %s", config.config_dir)
            elif self.args.paths:
                print(f"Config: {config.config_dir}\nTests: {config.get_test_data_path()}\n"
                      f"Examples: {config.get_examples_path()}\nData: {DATA_DIR}")
            else:
                config.show()


def _positive_int(value: str) -> int:
    number = int(value)
    if number <= 0:
        raise argparse.ArgumentTypeError("test number must be positive")
    return number


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="ooccupy", description="Object-oriented computational chemistry")
    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    parser.add_argument("-o", "--output", type=Path, help="Operational log file (default: ooccupy.log in the selected project)")
    parser.add_argument("-v", "--verbose", action="store_true", help="Show DEBUG messages and tracebacks")
    parser.add_argument("--debug-log", action="store_true", help="Also save debug.log")
    subparsers = parser.add_subparsers(dest="command", required=True)
    for command in _WRAPPERS:
        backend = subparsers.add_parser(command)
        selection = backend.add_mutually_exclusive_group(required=True)
        selection.add_argument("--input", dest="inp_file", type=Path)
        selection.add_argument("--test", dest="test_number", type=_positive_int)
        selection.add_argument("--tests", action="store_true", help="Run all numbered scripts")
        backend.add_argument("--proj_folder", "--project", dest="proj_folder")
        if command != "pDynamo":
            prepare = backend.add_mutually_exclusive_group()
            prepare.add_argument("--dry-run", action="store_true", help="Validate and show the plan")
            prepare.add_argument("--prepare", action="store_true", help="Write inputs without running the backend")
    subparsers.add_parser("mdtools", help="Reserved CLI")
    subparsers.add_parser("QM_inputs", help="Reserved CLI")
    configuration = subparsers.add_parser("config", help="Read or initialize settings")
    configuration.add_argument("--config-dir", type=Path)
    mode = configuration.add_mutually_exclusive_group()
    mode.add_argument("--show", action="store_true")
    mode.add_argument("--paths", action="store_true")
    mode.add_argument("--setup", action="store_true")
    args = parser.parse_args(argv)
    if getattr(args, "inp_file", None) is None and (getattr(args, "prepare", False)
                                                   or getattr(args, "dry_run", False)):
        parser.error("--prepare and --dry-run require --input")

    level = logging.DEBUG if args.verbose else logging.INFO
    try:
        project = getattr(args, "proj_folder", None)
        if project is None and args.command == "pDynamo" and args.inp_file is not None:
            project = str(Path.cwd())
        output = args.output or Path(project or ".").expanduser() / "ooccupy.log"
        console_only = getattr(args, "dry_run", False) and args.output is None and not args.debug_log
        if (not console_only and getattr(args, "inp_file", None) is not None
                and output.resolve() == args.inp_file.resolve()):
            raise ConfigurationError("Operational log must use a different path from the input")
        with LogManager(None if console_only else output.parent, filename=output.name,
                        debug=args.debug_log,
                        console_level=level, backend=args.command,
                        project=project or "-") as logger:
            try:
                Interface(args, logger).run()
            except OOCCuPYError as exc:
                logger.error("%s", exc, exc_info=args.verbose)
                return exc.exit_code
            except Exception as exc:
                logger.error("Unexpected error: %s", exc, exc_info=args.verbose)
                return 1
    except (OOCCuPYError, OSError, ValueError) as exc:
        print(f"ooccupy: {exc}", file=sys.stderr)
        return 2
    except KeyboardInterrupt:
        print("ooccupy: interrupted", file=sys.stderr)
        return 130
    return 0


if __name__ == "__main__":
    sys.exit(main())
