"""Run a numbered Packmol example in a caller-controlled project directory."""
import argparse
from pathlib import Path

from core.paths import PACKAGE_ROOT
from PackmolWrapper import Wrapper


def run(number: int, title: str) -> None:
    parser = argparse.ArgumentParser(description=title)
    parser.add_argument("--project", type=Path, default=Path.cwd() / f"example_{number:02d}")
    parser.add_argument("--prepare", action="store_true")
    options = parser.parse_args()
    source = PACKAGE_ROOT / "Examples" / "PackmolWrapper" / f"Example_{number:02d}_{title}.input"
    wrapper = Wrapper.From_Input(source, options.project)
    result = wrapper.Write_Input().input_path if options.prepare else wrapper.Run().output_path
    print(result)
