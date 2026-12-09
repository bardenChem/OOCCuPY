from importlib import import_module

from core.paths import DATA_DIR, PACKAGE_ROOT


def test_installable_backend_independent_modules_and_data():
    for name in ("core.execution", "Structure.geometry", "Structure.xyz_class",
                 "Structure.pdb_class", "PackmolWrapper", "xTBWrapper"):
        assert import_module(name) is not None
    assert (PACKAGE_ROOT / "Tests" / "pDynamoWrapper" / "Run_All.py").is_file()
    assert len(list((PACKAGE_ROOT / "Examples" / "PackmolWrapper").glob("*.input"))) == 5
    assert (DATA_DIR / "1l2y.pdb").is_file()
