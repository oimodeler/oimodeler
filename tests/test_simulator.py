"""Tests for the data/model comparison."""

from pathlib import Path

import numpy as np
import pytest

from oimodeler import oimModel, oimPt, oimSimulator


@pytest.fixture
def sim(test_data_dir: Path) -> oimSimulator:
    data = test_data_dir / "basic_components" / "Aspro2_disk_d10.fits"
    return oimSimulator(data=data, model=oimModel(oimPt()))


@pytest.mark.parametrize("observable", ["VIS2DATA", "T3PHI"])
def test_invalid_model_chi2(sim, observable, monkeypatch):
    """An undefined model is not a perfect fit to an observed channel."""
    flux = np.full_like(sim.vcompl, np.nan)
    monkeypatch.setattr(sim.model, "getComplexCoherentFlux", lambda *args: flux)
    with np.errstate(invalid="ignore"):
        sim.compute(computeChi2=True, dataTypes=[observable])
    assert sim.nelChi2_0 > 0
    assert np.isposinf(sim.chi2)
    assert np.isposinf(sim.chi2r)


@pytest.mark.parametrize("exclude", ["flag", "zero_error", "missing", "missing_error"])
def test_excluded_channel_chi2(sim, exclude, monkeypatch):
    """An invalid model in an excluded channel must not penalize the fit."""
    data = sim.data
    index = data.struct_arrType[0].index("OI_VIS2")
    if exclude == "flag":
        data.struct_flag[0][index][0][:, 0] = True
    elif exclude == "zero_error":
        data.struct_err[0][index][0][:, 0] = 0.0
    elif exclude == "missing_error":
        data.struct_err[0][index][0][:, 0] = np.nan
    else:
        data.struct_val[0][index][0][:, 0] = np.nan

    sim.compute(computeChi2=True, dataTypes=["VIS2DATA"])
    expected = sim.chi2
    assert sim.nelChi2_0 == np.sum(~data.struct_flag[0][index][0][:, 1:])
    flux = sim.vcompl.copy()
    flux[data.vect_wl == data.vect_wl[0]] = np.nan
    monkeypatch.setattr(sim.model, "getComplexCoherentFlux", lambda *args: flux)
    with np.errstate(invalid="ignore"):
        sim.compute(computeChi2=True, dataTypes=["VIS2DATA"])
    assert np.isfinite(expected)
    assert sim.chi2 == pytest.approx(expected)


def test_invalid_model_negative_dof(sim, monkeypatch):
    """An underdetermined fit cannot turn a penalty into negative infinity."""
    index = sim.data.struct_arrType[0].index("OI_VIS2")
    flags = sim.data.struct_flag[0][index][0]
    flags[:] = True
    flags[0, 0] = False
    monkeypatch.setattr(sim.model, "getFreeParameters", lambda: ["a", "b"])
    flux = np.full_like(sim.vcompl, np.nan)
    monkeypatch.setattr(sim.model, "getComplexCoherentFlux", lambda *args: flux)
    with np.errstate(invalid="ignore"):
        sim.compute(computeChi2=True, dataTypes=["VIS2DATA"])
    assert sim.degFree == -1
    assert np.isposinf(sim.chi2r_0)
    assert np.isposinf(sim.chi2r)
