"""Use structural checks, live API comparisons, and approved baselines only."""
import json
from math import dist, isfinite

import pytest

from core.paths import sha256
from Structure.geometry import Geometry

pytestmark = pytest.mark.regression


def _coords(system):
    return [(system.coordinates3[i, 0], system.coordinates3[i, 1], system.coordinates3[i, 2])
            for i in range(len(system.atoms))]


def _am1(cyclohexane, tmp_path):
    from pDynamoWrapper import Wrapper

    wrapper = Wrapper(tmp_path)
    wrapper.Set_System({"Input_Type": "geometry", "crd_file": str(cyclohexane),
                        "set_energy_model": "QM", "method_class": "SMO",
                        "Hamiltonian": "am1", "QCcharge": 0, "multiplicity": 1})
    return wrapper.activeSystem


def _direct_am1(cyclohexane):
    from pBabel import ImportSystem
    from pMolecule.QCModel import DIISSCFConverger, ElectronicState, QCModelMNDO

    system = ImportSystem(str(cyclohexane), log=None)
    system.electronicState = ElectronicState.WithOptions(charge=0, multiplicity=1)
    converger = DIISSCFConverger.WithOptions(energyTolerance=3e-4, densityTolerance=1e-8,
                                            maximumIterations=1000)
    system.DefineQCModel(QCModelMNDO.WithOptions(hamiltonian="am1", converger=converger))
    return system


def test_reg01_cyclohexane_file_and_roundtrip(cyclohexane, fixtures_dir):
    reference = json.loads((fixtures_dir / "cyclohexane_input.json").read_text())
    geometry = Geometry.Read(cyclohexane)
    assert len(geometry.atoms) == 18
    assert [[atom.element, *atom.xyz] for atom in geometry.atoms] == reference["atoms"]
    assert sha256(cyclohexane) == reference["sha256"]
    assert Geometry.Parse(geometry.Render().encode(), "xyz") == geometry


@pytest.mark.requires_pdynamo
def test_reg01_pdynamo_preserves_geometry(cyclohexane, pdynamo):
    from pDynamoWrapper.SimulationSystem import SimulationSystem

    geometry = Geometry.Read(cyclohexane)
    system = SimulationSystem.From_Coordinates(str(cyclohexane)).system
    atomic_numbers = {"C": 6, "H": 1}
    assert [atom.atomicNumber for atom in system.atoms] == [
        atomic_numbers[atom.element] for atom in geometry.atoms]
    assert _coords(system) == [atom.xyz for atom in geometry.atoms]


@pytest.mark.requires_pdynamo
def test_reg02_am1_matches_direct_backend(cyclohexane, pdynamo, tmp_path):
    wrapper = _am1(cyclohexane, tmp_path)
    direct = _direct_am1(cyclohexane)
    assert wrapper.system.electronicState.charge == 0
    assert wrapper.system.electronicState.multiplicity == 1
    assert wrapper.system.qcModel.hamiltonian == "am1"
    assert isfinite(wrapper.refEnergy)
    # Live comparison with identical SCF settings and the same backend build.
    assert wrapper.refEnergy == pytest.approx(direct.Energy(log=None), abs=1e-4, rel=0)


@pytest.fixture
def amber(amber_7tim, pdynamo):
    from pDynamoWrapper.SimulationSystem import SimulationSystem
    return SimulationSystem.From_AMBER(*map(str, amber_7tim))


@pytest.mark.requires_pdynamo
def test_reg03_7tim_topology_coordinates_and_residues(amber, amber_7tim):
    from pBabel import ImportCoordinates3, ImportSystem
    from pMolecule.NBModel import NBModelCutOff

    topology, coordinates = map(str, amber_7tim)
    direct = ImportSystem(topology, log=None)
    direct.coordinates3 = ImportCoordinates3(coordinates, log=None)
    direct.DefineNBModel(NBModelCutOff.WithDefaults())
    system = amber.system
    assert len(system.atoms) == system.coordinates3.rows == 26110
    assert sum(len(chain.children) for chain in system.sequence.children) == 7687
    assert [(a.atomicNumber, a.path) for a in system.atoms] == [
        (a.atomicNumber, a.path) for a in direct.atoms]
    assert _coords(system) == _coords(direct)
    assert system.Energy(log=None) == pytest.approx(direct.Energy(log=None), abs=1e-4, rel=0)


@pytest.mark.requires_pdynamo
def test_reg04_pruning_and_selection_mapping(amber):
    from pMolecule import AtomSelection

    original = amber.system
    center_pattern = "*:LIG.248:C02"
    xyz = _coords(original)
    [center] = AtomSelection.FromAtomPattern(original, center_pattern)
    assert original.atoms[center].path == ":LIG.248:C02"
    selected_residues = {atom.parent.label for atom in original.atoms
                         if dist(xyz[atom.index], xyz[center]) <= 25.0}
    mapping = [atom.index for atom in original.atoms if atom.parent.label in selected_residues]
    amber.Spherical_Pruning(center_pattern, 25.0)
    assert [a.path for a in amber.system.atoms] == [original.atoms[i].path for i in mapping]
    assert _coords(amber.system) == [xyz[i] for i in mapping]
    amber.Set_QCMM_Region(["*:LIG.248:*"], 0.0)
    [qm] = amber.quantumRegion
    assert list(qm) == [a.index for a in amber.system.atoms if a.parent.label == "LIG.248"]
    assert len(qm) == 15


@pytest.mark.requires_pdynamo
def test_reg05_short_optimization_matches_direct_backend(cyclohexane, pdynamo, tmp_path, monkeypatch):
    import numpy as np
    from importlib import import_module
    from pSimulation import ConjugateGradientMinimize_SystemGeometry

    wrapper = _am1(cyclohexane, tmp_path)
    direct = _direct_am1(cyclohexane)
    direct.Energy(log=None)
    search = import_module("pDynamoWrapper.GeometrySearcher")
    wrapper_reports = []

    def capture_report(system, **parameters):
        report = ConjugateGradientMinimize_SystemGeometry(system, **parameters)
        wrapper_reports.append(report)
        return report

    monkeypatch.setattr(search, "ConjugateGradientMinimize_SystemGeometry", capture_report)
    minimizer = search.GeometrySearcher(wrapper.system, tmp_path)
    minimizer.ChangeDefaultParameters({"maxIterations": 5, "rmsGradient": 0.1})
    minimizer.RunConjugatedGrad()
    report = ConjugateGradientMinimize_SystemGeometry(direct, log=None, maximumIterations=5,
                                                      rmsGradientTolerance=0.1)
    [wrapped_report] = wrapper_reports
    assert type(report["Converged"]) is bool
    assert wrapped_report["Converged"] is report["Converged"]
    assert wrapped_report["Iterations"] == report["Iterations"]
    assert report["Iterations"] <= 5
    final = wrapper.system.Energy(log=None)
    assert isfinite(final)
    assert final == pytest.approx(direct.Energy(log=None), abs=1e-4, rel=0)
    np.testing.assert_allclose(_coords(wrapper.system), _coords(direct), atol=1e-5, rtol=0)


@pytest.mark.requires_pdynamo
def test_reg02_approved_energy_if_available(cyclohexane, pdynamo, fixtures_dir, tmp_path):
    reference = json.loads((fixtures_dir / "pdynamo_candidates.json").read_text())["REG-02"]
    if reference["reference_status"] != "approved":
        pytest.skip("REG-02 candidate energy awaits scientific approval")
    assert sha256(cyclohexane) == reference["input_sha256"][cyclohexane.name]
    assert _am1(cyclohexane, tmp_path).refEnergy == pytest.approx(
        reference["energy_kj_mol"], abs=reference["absolute_tolerance_kj_mol"], rel=0)
