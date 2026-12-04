"""
Tests for the oimodeler.oimModel module.
"""

import copy
import json
import pickle
from pathlib import Path

import pytest

from oimodeler.oimBasicFourierComponents import oimIRing, oimPt
from oimodeler.oimModel import oimModel

from .helpers import assert_model_equal


class TestSerialisation:
    """Test serialisation of oimModel."""

    @pytest.fixture(scope="module")
    def model(self) -> oimModel:
        """A simple model."""
        return oimModel([oimPt(), oimIRing(d=2)])

    def test_roundtrip(self, model: oimModel, cycles: int = 5) -> None:
        """Tests serialisation and deserialisation of the same object
        for multiple cycles."""
        current = model
        for _ in range(cycles):
            state = current.serialize()
            assert_model_equal(current, oimModel.deserialize(state))

    def test_deepcopy(self, model: oimModel) -> None:
        """Tests serialisation of a deepcopy."""
        state = model.serialize()
        state["components"][0][1]["params"]["x"]["value"] = 999
        assert model.components[0].x.value != 999

    def test_shallow_copy(self, model: oimModel) -> None:
        """Tests serialisation of a shallow copy."""
        tmp_model = copy.deepcopy(model)
        state = tmp_model.serialize(skip_copy=True)
        state["components"][0][1]["params"]["x"]["value"] = 999
        assert tmp_model.components[0].x.value == 999

    def test_pickle(self, model: oimModel, tmp_path_factory: Path) -> None:
        """Test pickle serialisation."""
        tmp_dir = tmp_path_factory.mktemp("data")
        pkl_path = tmp_dir / "serialised.pkl"

        with open(pkl_path, "wb") as f:
            pickle.dump(model, f)

        with open(pkl_path, "rb") as f:
            restored = pickle.load(f)

        assert_model_equal(model, restored)

    def test_json(self, model: oimModel, tmp_path_factory: Path) -> None:
        """Tests JSON serialisation."""
        tmp_dir = tmp_path_factory.mktemp("data")
        json_path = tmp_dir / "serialised.json"

        state = model.serialize()
        with open(json_path, "w") as f:
            json.dump(state, f)

        with open(json_path, "r") as f:
            restored = json.load(f)

        assert restored == state
        assert_model_equal(model, oimModel.deserialize(restored))
