"""Demonstrate the preparation-only public xTB API."""
from core.paths import PACKAGE_ROOT
from xTBWrapper import Wrapper


def Run_Test() -> None:
    source = PACKAGE_ROOT / "Examples" / "xTBWrapper" / "Example_01_cyclohexane_prepare.input"
    wrapper = Wrapper.From_Input(source, "cyclohexane_preparation")
    print(wrapper.Prepare(write=True).directory)


if __name__ == "__main__":
    Run_Test()
