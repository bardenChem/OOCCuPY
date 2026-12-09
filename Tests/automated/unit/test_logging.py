import logging
import sys

from core.logging import LogManager


def test_context_isolation_and_lifecycle(tmp_path, capsys, caplog):
    original = sys.stdout
    with LogManager(tmp_path / "a", debug=True, backend="Packmol") as first:
        handlers = list(first.logger.handlers)
        with LogManager(tmp_path / "b", console_level=logging.WARNING) as second:
            first.debug("only debug")
            first.info("only first")
            second.info("only second")
    assert sys.stdout is original
    assert "only debug" in (tmp_path / "a" / "debug.log").read_text()
    assert "only debug" not in capsys.readouterr().err
    assert "only second" not in (tmp_path / "a" / "ooccupy.log").read_text()
    assert "only second" in (tmp_path / "b" / "ooccupy.log").read_text()
    assert first.logger.handlers == []
    assert all(handler.stream is None for handler in handlers[1:])
    with caplog.at_level(logging.INFO):
        logging.getLogger("ooccupy.api").info("library")
    assert "library" in caplog.text


def test_reenter_after_cleanup_and_keep_native_files(tmp_path):
    native = tmp_path / "logOpt"
    native.write_bytes(b"native pDynamo\n")
    manager = LogManager(tmp_path)
    for i in range(2):
        with manager as log:
            log.info("message %s", i)
    assert native.read_bytes() == b"native pDynamo\n"
    assert (tmp_path / "ooccupy.log").read_text().count("message") == 2


def test_module_logs_follow_the_innermost_project(tmp_path, capsys):
    library = logging.getLogger("PackmolWrapper.PackingValidation")
    namespace = logging.getLogger("PackmolWrapper")
    original_level = namespace.level
    original_handlers = list(namespace.handlers)
    with LogManager(tmp_path / "first", debug=True):
        library.debug("debug only in first")
        library.info("before nested project")
        with LogManager(tmp_path / "second"):
            library.debug("no debug in second")
            library.warning("inside second project")
        library.info("after nested project")

    primary = (tmp_path / "first" / "ooccupy.log").read_text()
    debug = (tmp_path / "first" / "debug.log").read_text()
    secondary = (tmp_path / "second" / "ooccupy.log").read_text()
    for message in ("before nested project", "after nested project"):
        assert primary.count(message) == debug.count(message) == 1
    assert "debug only in first" in debug and "debug only in first" not in primary
    assert "inside second project" not in primary
    assert secondary.count("inside second project") == 1
    assert "no debug in second" not in secondary
    assert capsys.readouterr().err.count("inside second project") == 1
    assert namespace.level == original_level
    assert namespace.handlers == original_handlers


def test_concurrent_module_logs_keep_their_project(tmp_path):
    from concurrent.futures import ThreadPoolExecutor
    from threading import Barrier

    barrier = Barrier(2)
    library = logging.getLogger("core.execution")

    def write(name):
        with LogManager(tmp_path / name):
            barrier.wait(timeout=5)
            library.info("record for %s", name)
            barrier.wait(timeout=5)

    with ThreadPoolExecutor(max_workers=2) as workers:
        list(workers.map(write, ("alpha", "beta")))
    for name, other in (("alpha", "beta"), ("beta", "alpha")):
        logfile = (tmp_path / name / "ooccupy.log").read_text()
        assert logfile.count(f"record for {name}") == 1
        assert f"record for {other}" not in logfile


def test_pdynamo_compatibility_routes_to_selected_log(tmp_path):
    from importlib.util import module_from_spec, spec_from_file_location

    from core.paths import PACKAGE_ROOT

    spec = spec_from_file_location("legacy_logging_test", PACKAGE_ROOT / "pDynamoWrapper/logging_config.py")
    compatibility = module_from_spec(spec)
    spec.loader.exec_module(compatibility)
    legacy = compatibility.get_logger("GeometrySearcher", tmp_path)
    with LogManager(tmp_path, filename="cli.log", debug=True, backend="pDynamo",
                    project=str(tmp_path)):
        legacy.info("legacy project message")
        legacy.debug("legacy diagnostic")
    assert (tmp_path / "cli.log").read_text().count("legacy project message") == 1
    assert "legacy diagnostic" in (tmp_path / "debug.log").read_text()
    assert not (tmp_path / "ooccupy.log").exists()
    legacy.info("library usage outside CLI")
    assert "library usage outside CLI" in (tmp_path / "ooccupy.log").read_text()
