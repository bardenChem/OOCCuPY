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
