"""Species provenance for the native MSD calculation; no downloaded fixtures."""

import json

import h5py
import numpy as np
import pytest

from vachoppy.einstein import MSDCalculator


def _trajectory(tmp_path, stored_symbol=None):
    path = tmp_path / "traj.h5"
    # Atom counts intentionally describe the source system, not the split file.
    metadata = {
        "nsw": 3,
        "dt": 1000.0,
        "temperature": 600,
        "atom_counts": {"Li": 1, "O": 1},
        "lattice": (10 * np.eye(3)).tolist(),
    }
    li = np.array([[[0.0, 0.0, 0.0]], [[0.01, 0.0, 0.0]], [[0.02, 0.0, 0.0]]])
    oxygen = 2 * li
    if stored_symbol is None:
        positions = np.concatenate([li, oxygen], axis=1)
    else:
        metadata["symbol"] = stored_symbol
        positions = oxygen if stored_symbol == "O" else li
    with h5py.File(path, "w") as file:
        file.attrs["metadata"] = json.dumps(metadata)
        file["positions"] = positions
    return str(path)


def test_split_file_does_not_silently_report_another_species(tmp_path):
    path = _trajectory(tmp_path, stored_symbol="O")
    with pytest.raises(ValueError, match="O.*Li"):
        MSDCalculator(path, "Li", start=0, verbose=False).calculate()


def test_split_file_retains_requested_species_msd_and_diffusivity(tmp_path):
    path = _trajectory(tmp_path, stored_symbol="O")
    calc = MSDCalculator(path, "O", start=0, verbose=False).calculate()
    np.testing.assert_allclose(calc.msd, [0, 0.04, 0.16])
    assert calc.diffusivity == pytest.approx((0.16 / 2000) * 1e-5 / 6, abs=1e-20)


@pytest.mark.parametrize(("requested", "expected"), [
    ("Li", [0, 0.01, 0.04]),
    ("O", [0, 0.04, 0.16]),
])
def test_legacy_combined_file_still_selects_species(tmp_path, requested, expected):
    path = _trajectory(tmp_path)
    calc = MSDCalculator(path, requested, start=0, verbose=False).calculate()
    np.testing.assert_allclose(calc.msd, expected)
