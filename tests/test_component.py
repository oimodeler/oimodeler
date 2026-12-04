"""
Tests for the oimodeler.oimComponent module.
"""

import json
import pickle
from pathlib import Path

import numpy as np
import pytest
from scipy.integrate import simpson
from scipy.special import j0

import oimodeler as oim
from oimodeler.oimComponent import oimComponent, oimComponentFourier
from oimodeler.oimExtinction import extlaw_FitzIndeb
from oimodeler.oimParam import oimInterp, oimParam, oimParamInterpolator

from .helpers import assert_component_equal


@pytest.mark.skip(reason="Test not yet implemented.")
def test_getFourierComponents(): ...


class TestOimComponent:
    """Test base components and their functionality."""

    @pytest.fixture(scope="module")
    def component(self) -> oimComponent:
        """oimComponent with some values."""
        return oimComponent(x=5, y=10, f=0.5)

    @pytest.fixture(scope="module")
    def fourier_component(self) -> oimComponentFourier:
        """oimFourierComponent with oimParam adding kwarg."""
        return oimComponentFourier(elliptic=True, extincted=True, A_V=0.9)

    class TestEval:
        """Test the oimComponent's __init__ and _eval method."""

        def test_base(self, component: oimComponent) -> None:
            """Test simple __init__/_eval."""
            assert "x" in component.params
            assert "y" in component.params
            assert "f" in component.params
            assert component.params["f"].free

            assert isinstance(component.params["x"], oimParam)
            assert isinstance(component.params["y"], oimParam)
            assert component.params["x"].value == 5
            assert component.params["y"].value == 10
            assert component.params["f"].value == 0.5

            assert component.x == component.params["x"]
            assert component.y == component.params["y"]
            assert component.f == component.params["f"]

            component.x.value = 10
            assert component.params["x"].value == 10

            component.params["x"].value = 5
            assert component.x.value == 5

        def test_param_setting_kwargs(
            self, fourier_component: oimComponentFourier
        ) -> None:
            """Test __init__/_eval with oimFourierComponent for an oimParam setting kwarg."""
            assert fourier_component.elliptic
            assert "pa" in fourier_component.params
            assert "elong" in fourier_component.params

            assert fourier_component.extincted
            assert hasattr(fourier_component, "extargs")
            assert hasattr(fourier_component, "extlaw")
            assert "A_V" in fourier_component.params
            assert fourier_component.A_V.value == pytest.approx(0.9)
            assert fourier_component.extlaw == extlaw_FitzIndeb

        def test_interpolator(self) -> None:
            """Test __init__/_eval with oimInterp for an oimParam value."""
            keyframes, keyvalues = [3e-6, 3.5e-6, 4e-6], [0.9, 0.85, 0.8]
            intp = oimInterp("wl", wl=keyframes, values=keyvalues)
            assert isinstance(intp, oimInterp)
            assert not isinstance(intp, oimParamInterpolator)

            component = oimComponent(f=intp)
            assert component.f == component.params["f"]
            assert isinstance(component.f, oimParamInterpolator)

            for expected, restored in zip(keyframes, component.f.keyframes):
                assert expected == restored.value

            for expected, restored in zip(keyvalues, component.f.keyvalues):
                assert expected == restored.value

    def test_paramstr(self, component: oimComponent) -> None:
        """Test oimComponent's paramstr function."""
        expected = f"x={component.x.value:.2f} y={component.y.value:.2f} f={component.f.value:.2f}"
        assert component._paramstr() == expected

    # TODO: Is this test needed?
    def test_str(self, component: oimComponent) -> None:
        """Test oimComponent's string representation."""
        expected = f"{component.name}: {component._paramstr()}"
        assert component.__str__() == expected

    # TODO: Is this test needed?
    def test_repr(self, component: oimComponent) -> None:
        """Test oimComponent's console representation."""
        expected = f"{component.__class__.__name__} at {hex(id(component))}: {component._paramstr()}"
        assert component.__repr__() == expected

    def test_directTranslate(self, component: oimComponent) -> None:
        """Test oimComponent's image space spatial translation."""
        assert component._directTranslate(10, 10, wl=None, t=None) == (5, 0)
        assert component._directTranslate(0, 0, wl=None, t=None) == (-5, -10)

    @pytest.mark.skip(reason="Test not yet implemented.")
    def test_ftTranslateFactor(self, component: oimComponent) -> None:
        """Test oimComponent's fourier space spatial translation."""

    @pytest.mark.skip(reason="Test not yet implemented.")
    def test_getComplexCoherentFlux(self, component: oimComponent) -> None:
        """Test oimComponent's complex coherent flux calculation."""

    @pytest.mark.skip(reason="Test not yet implemented.")
    def test_getImage(self, component: oimComponent) -> None:
        """Test oimComponent class."""

    class TestSerialisation:
        """Test serialisation of oimComponent."""

        def test_roundtrip(
            self, fourier_component: oimComponentFourier, cycles: int = 5
        ) -> None:
            """Tests serialisation and deserialisation of the same object
            for multiple cycles."""
            current = fourier_component
            for _ in range(cycles):
                state = current.serialize()
                current = oimComponent.deserialize(state)
                assert_component_equal(fourier_component, current)

        def test_deepcopy(self, fourier_component: oimComponent) -> None:
            """Tests serialisation of a deepcopy."""
            state = fourier_component.serialize()
            state["params"]["x"]["value"] = 999
            assert fourier_component.x.value != 999

            # NOTE: Currently "other" contains only shallow copies
            state["other"]["elliptic"] = False
            assert fourier_component.elliptic

        def test_shallow_copy(self, fourier_component: oimComponent) -> None:
            """Tests serialisation of a shallow copy."""
            state = fourier_component.serialize(skip_copy=True)
            state["params"]["x"]["value"] = 999
            assert fourier_component.x.value == 999

            # NOTE: Currently "other" contains only shallow copies
            state["other"]["elliptic"] = False
            assert fourier_component.elliptic

        @pytest.mark.skip(reason="Implement this test.")
        def test_pickle(
            self, fourier_component: oimComponent, tmp_path_factory: Path
        ) -> None:
            """Test pickle serialisation."""
            tmp_dir = tmp_path_factory.mktemp("data")
            pkl_path = tmp_dir / "serialised.pkl"

            with open(pkl_path, "wb") as f:
                pickle.dump(fourier_component, f)

            with open(pkl_path, "rb") as f:
                restored = pickle.load(f)

            assert_component_equal(fourier_component, restored)

        @pytest.mark.skip(reason="Implement this test.")
        def test_json(
            self, fourier_component: oimComponent, tmp_path_factory: Path
        ) -> None:
            """Tests JSON serialisation."""
            tmp_dir = tmp_path_factory.mktemp("data")
            json_path = tmp_dir / "serialised.json"

            state = fourier_component.serialize()
            with open(json_path, "w") as f:
                json.dump(state, f)

            with open(json_path, "r") as f:
                restored = json.load(f)

            assert restored == state
            assert_component_equal(
                fourier_component, oimComponent.deserialize(restored)
            )


class TestOimComponentRadialProfile:
    """Test the ``oimComponentRadialProfile``."""

    class GaussianTestRing(oim.oimComponentRadialProfile):
        """Helper class."""

        def __init__(self, **kwargs):
            super().__init__(**kwargs)
            self._r = np.linspace(0.01, 5.0, 256)

        def _radialProfileFunction(self, r, wl, t):
            return np.exp(-0.5 * ((r - 2.0) / 0.4) ** 2)

    def test_asymmetry_initialization(self) -> None:
        """Check skew parameters and default values."""
        ring = self.GaussianTestRing(
            asymmetric=True, modulation=2, skw1=0.3, skwPa1=30.0
        )

        assert ring.asymmetric
        assert ring.modulation == 2

        assert ring.skw1.value == 0.3
        assert ring.skwPa1.value == 30.0

        assert ring.skw2.value == 0.0

        assert ring.skw1.name == "skw1"
        assert ring.skwPa1.name == "skwPa1"

    def test_rigid_rotation(self) -> None:
        """Check that the image repeats after one rotation."""
        ring = self.GaussianTestRing(
            asymmetric=True,
            modulation=1,
            skw1=0.4,
            skwPa1=30.0,
            rotPeriod=20.0,
            rotT0=60000.0,
        )

        images = ring.getImage(
            dim=80,
            pixSize=0.1,
            wl=np.array([3.5e-6]),
            t=np.array([60000.0, 60010.0, 60020.0]),
        )

        # NOTE: Same image after one period
        np.testing.assert_allclose(
            images[0],
            images[2],
            rtol=0,
            atol=1e-12,
        )

        # NOTE: Different image after half a period
        assert not np.allclose(images[0], images[1])

    def test_invalid_rotation_parameters(self) -> None:
        """Check that invalid rotation settings give an error."""

        with pytest.raises(ValueError):
            self.GaussianTestRing(
                asymmetric=True,
                rotPeriod=0.0,
                rotT0=60000.0,
            )

        with pytest.raises(ValueError):
            self.GaussianTestRing(
                asymmetric=True,
                rotPeriod=20.0,
            )

        with pytest.raises(ValueError):
            self.GaussianTestRing(
                asymmetric=False,
                rotPeriod=20.0,
                rotT0=60000.0,
            )

    def test_asymmetric_fourier_against_direct_integration(self) -> None:
        """Compare the first harmonic with a direct Fourier integral."""

        ring = self.GaussianTestRing(
            asymmetric=True,
            modulation=1,
            skw1=0.4,
            skwPa1=30.0,
            rotPeriod=20.0,
            rotT0=60000.0,
        )

        # NOTE: Spatial frequencies in cycles/rad
        ucoord = np.array([0.0, 1e7, 2e7, -3e7, 4e7])
        vcoord = np.array([0.0, 2e7, -1e7, 2e7, -3e7])

        wavelength, epoch = 3.5e-6, 60005.0
        wl = np.full(len(ucoord), wavelength)
        t = np.full(len(ucoord), epoch)

        # NOTE: OImodeler result
        native = ring.getComplexCoherentFlux(ucoord, vcoord, wl, t)

        # NOTE: Direct Fourier integral
        r_rad, dr_rad = ring.r * oim.MAS2RAD, ring.dr * oim.MAS2RAD

        phi = np.linspace(0, 2 * np.pi, 720, endpoint=False)
        dphi = 2 * np.pi / len(phi)

        # NOTE: Gaussian profile
        radial = np.exp(-0.5 * ((ring.r - 2.0) / 0.4) ** 2)

        # NOTE: Skew term
        phase = np.deg2rad(30.0) + 2 * np.pi * (epoch - 60000.0) / 20.0
        modulation = 1.0 + 0.4 * np.cos(phi - phase)

        reference = []
        for uu, vv in zip(ucoord, vcoord):
            exponent = (
                -2j
                * np.pi
                * r_rad[:, None]
                * (uu * np.cos(phi)[None, :] + vv * np.sin(phi)[None, :])
            )

            integrand = (
                radial[:, None]
                * modulation[None, :]
                * np.exp(exponent)
                * r_rad[:, None]
                * dr_rad[:, None]
            )

            reference.append(np.sum(integrand) * dphi)

        reference = np.asarray(reference)

        # NOTE: Compare normalized results
        native = native / native[0]
        reference = reference / reference[0]

        np.testing.assert_allclose(
            native,
            reference,
            rtol=1e-4,
            atol=1e-6,
        )

    @pytest.mark.parametrize("order", [2, 3])
    def test_multiple_harmonics_fourier(self, order: int) -> None:
        """Compare higher harmonics with a direct Fourier integral."""
        amplitudes = [0.25, 0.12, 0.08]
        phases = [30.0, 75.0, -40.0]

        params = {
            "asymmetric": True,
            "modulation": order,
        }

        for m in range(1, order + 1):
            params[f"skw{m}"] = amplitudes[m - 1]
            params[f"skwPa{m}"] = phases[m - 1]

        ring = self.GaussianTestRing(**params)

        ucoord = np.array([0.0, 1e7, 2e7, -3e7, 4e7])
        vcoord = np.array([0.0, 2e7, -1e7, 2e7, -3e7])

        wl = np.full(len(ucoord), 3.5e-6)
        t = np.full(len(ucoord), 60000.0)

        native = ring.getComplexCoherentFlux(ucoord, vcoord, wl, t)
        r_rad, dr_rad = ring.r * oim.MAS2RAD, ring.dr * oim.MAS2RAD

        phi = np.linspace(0, 2 * np.pi, 1024, endpoint=False)
        dphi = 2 * np.pi / len(phi)

        radial = np.exp(-0.5 * ((ring.r - 2.0) / 0.4) ** 2)

        modulation = np.ones_like(phi)
        for m in range(1, order + 1):
            modulation += amplitudes[m - 1] * np.cos(
                m * (phi - np.deg2rad(phases[m - 1]))
            )

        reference = []
        for uu, vv in zip(ucoord, vcoord):
            exponent = (
                -2j
                * np.pi
                * r_rad[:, None]
                * (uu * np.cos(phi)[None, :] + vv * np.sin(phi)[None, :])
            )

            integrand = (
                radial[:, None]
                * modulation[None, :]
                * np.exp(exponent)
                * r_rad[:, None]
                * dr_rad[:, None]
            )

            reference.append(np.sum(integrand) * dphi)

        reference = np.asarray(reference)

        native /= native[0]
        reference /= reference[0]
        np.testing.assert_allclose(
            native,
            reference,
            rtol=1e-4,
            atol=1e-6,
        )

    def test_wavelength_and_time_dependent_asymmetry(self) -> None:
        """Check skew parameters that change with wavelength and time."""
        wavelengths = np.array([3.0e-6, 4.0e-6])
        epochs = np.array([60000.0, 60010.0])

        amplitudes = [0.1, 0.4]
        phases = [20.0, 100.0]

        ring = self.GaussianTestRing(
            asymmetric=True,
            modulation=1,
            skw1=oim.oimInterp("wl", wl=wavelengths, values=amplitudes),
            skwPa1=oim.oimInterp("time", mjd=epochs, values=phases),
        )

        ucoord = np.array([1e7, 2e7, -3e7, 4e7, -2e7, 3e7])
        vcoord = np.array([2e7, -1e7, 2e7, -3e7, 4e7, -4e7])

        # NOTE: Include points between the given values
        wl = np.array([3e-6, 4e-6, 3e-6, 4e-6, 3.5e-6, 3.5e-6])
        t = np.array([60000.0, 60000.0, 60010.0, 60010.0, 60005.0, 60000.0])

        # NOTE: All points at once
        combined = ring.getComplexCoherentFlux(ucoord, vcoord, wl, t)

        # NOTE: One model for each point
        reference = []
        for uu, vv, wli, ti in zip(ucoord, vcoord, wl, t):
            amp = np.interp(wli, wavelengths, amplitudes)
            phase = np.interp(ti, epochs, phases)

            static_ring = self.GaussianTestRing(
                asymmetric=True, modulation=1, skw1=float(amp), skwPa1=float(phase)
            )

            flux = static_ring.getComplexCoherentFlux(
                np.array([uu]),
                np.array([vv]),
                np.array([wli]),
                np.array([ti]),
            )
            reference.append(flux[0])

        np.testing.assert_allclose(
            combined,
            np.asarray(reference),
            rtol=1e-10,
            atol=1e-10,
        )

    # TODO: This test could be moved from here and implemented more
    # generally.
    def test_hermitian_symmetry(self) -> None:
        """Check the Fourier values at opposite spatial frequencies."""
        ring = self.GaussianTestRing(
            asymmetric=True,
            modulation=2,
            skw1=0.3,
            skwPa1=45.0,
            skw2=0.2,
            skwPa2=-30.0,
            rotPeriod=20.0,
            rotT0=60000.0,
        )

        u = np.array([1e7, 2e7, -3e7])
        v = np.array([2e7, -1e7, 4e7])
        wl = np.full(3, 3.5e-6)
        t = np.full(3, 60005.0)

        positive = ring.getComplexCoherentFlux(u, v, wl, t)
        negative = ring.getComplexCoherentFlux(-u, -v, wl, t)
        np.testing.assert_allclose(
            negative,
            np.conj(positive),
            rtol=1e-12,
            atol=1e-12,
        )

    def test_zero_baseline_flux(self) -> None:
        """Check that skew does not change the total flux."""
        symmetric = self.GaussianTestRing(asymmetric=False)
        asymmetric = self.GaussianTestRing(
            asymmetric=True,
            modulation=2,
            skw1=0.4,
            skwPa1=30.0,
            skw2=0.2,
            skwPa2=60.0,
        )

        u, v = np.array([0.0]), np.array([0.0])
        wl, t = np.array([3.5e-6]), np.array([60000.0])

        f_sym = symmetric.getComplexCoherentFlux(u, v, wl, t)
        f_asym = asymmetric.getComplexCoherentFlux(u, v, wl, t)
        np.testing.assert_allclose(
            f_sym,
            f_asym,
            rtol=1e-12,
            atol=1e-12,
        )

    @pytest.mark.parametrize(
        "period, expected_phase",
        [(20.0, 120.0), (-20.0, -60.0)],
    )
    def test_rotation_direction(self, period: float, expected_phase: float) -> None:
        """Check the direction of rotation for both period signs."""

        rotating = self.GaussianTestRing(
            asymmetric=True,
            skw1=0.4,
            skwPa1=30.0,
            rotPeriod=period,
            rotT0=60000.0,
        )

        static = self.GaussianTestRing(
            asymmetric=True,
            skw1=0.4,
            skwPa1=expected_phase,
        )

        u, v = np.array([1e7, 2e7, -3e7]), np.array([2e7, -1e7, 4e7])
        wl, t = np.full(3, 3.5e-6), np.full(3, 60005.0)

        f_rot = rotating.getComplexCoherentFlux(u, v, wl, t)
        f_static = static.getComplexCoherentFlux(u, v, wl, t)
        np.testing.assert_allclose(
            f_rot,
            f_static,
            rtol=1e-12,
            atol=1e-12,
        )

    def test_symmetric_fourier_regression(self) -> None:
        """Compare symmetric models with a direct radial integral."""
        symmetric = self.GaussianTestRing(asymmetric=False)
        zero_skew = self.GaussianTestRing(
            asymmetric=True, modulation=1, skw1=0.0, skwPa1=73.0
        )

        u = np.array([0.0, 1e7, 2e7, -3e7, 4e7])
        v = np.array([0.0, 2e7, -1e7, 4e7, -3e7])
        wl, t = np.full(u.size, 3.5e-6), np.full(u.size, 60000.0)

        native = symmetric.getComplexCoherentFlux(u, v, wl, t)
        zero_amp = zero_skew.getComplexCoherentFlux(u, v, wl, t)
        np.testing.assert_allclose(zero_amp, native, rtol=1e-12, atol=1e-12)

        # NOTE: Finer radial grid.
        r_mas = np.linspace(0.0, 6.0, 6001)
        r_rad = r_mas * oim.MAS2RAD
        intensity = np.exp(-0.5 * ((r_mas - 2.0) / 0.4) ** 2)
        spatial_frequency = np.hypot(u, v)
        integrand = (
            2.0
            * np.pi
            * r_rad[:, None]
            * intensity[:, None]
            * j0(2.0 * np.pi * r_rad[:, None] * spatial_frequency[None, :])
        )
        # NOTE: Convert to Jy.
        reference = 1e23 * simpson(integrand, x=r_rad, axis=0)

        np.testing.assert_allclose(native.real, reference, rtol=2e-4, atol=1e-6)
        np.testing.assert_allclose(native.imag, 0.0, rtol=0, atol=1e-6)

    def test_image_fourier_consistency(self) -> None:
        """Compare the Fourier result with the model image."""
        ring = self.GaussianTestRing(
            asymmetric=True,
            modulation=2,
            skw1=0.3,
            skwPa1=35.0,
            skw2=0.12,
            skwPa2=-28.0,
            rotPeriod=20.0,
            rotT0=60000.0,
            elong=1.25,
            pa=32.0,
            x=0.24,
            y=-0.18,
        )
        dim = 256
        pix_mas = 0.05
        wavelength = 3.5e-6
        epoch = 60005.0

        frame = ring.getImage(
            dim=dim,
            pixSize=pix_mas,
            wl=np.array([wavelength]),
            t=np.array([epoch]),
        )[0, 0]

        mas_to_rad = np.pi / (180.0 * 3600.0 * 1000.0)
        coords = (np.arange(dim) - dim // 2) * pix_mas * mas_to_rad
        xx, yy = np.meshgrid(coords, coords)
        x_flat, y_flat = xx.ravel(), yy.ravel()
        flux_flat = frame.ravel()

        u = np.array([0.0, 1e7, 2e7, -3e7, 4e7])
        v = np.array([0.0, 2e7, -1e7, 4e7, -3e7])
        wl = np.full(u.size, wavelength)
        t = np.full(u.size, epoch)

        direct_image_ft = np.array(
            [
                np.sum(flux_flat * np.exp(-2j * np.pi * (uu * x_flat + vv * y_flat)))
                for uu, vv in zip(u, v)
            ]
        )
        direct_image_ft /= np.sum(flux_flat)

        native = ring.getComplexCoherentFlux(u, v, wl, t)
        native /= native[0]

        np.testing.assert_allclose(
            direct_image_ft,
            native,
            rtol=2e-3,
            atol=5e-4,
        )

    def test_parameter_updates_after_initialization(self) -> None:
        """Check the results after changing model parameters."""
        kwargs = {
            "asymmetric": True,
            "modulation": 1,
            "skw1": 0.2,
            "skwPa1": 25.0,
            "rotPeriod": 20.0,
            "rotT0": 60000.0,
        }
        ring = self.GaussianTestRing(**kwargs)

        u = np.array([1e7, 2e7, -3e7])
        v = np.array([2e7, -1e7, 4e7])
        wl = np.full(u.size, 3.5e-6)
        t = np.full(u.size, 60005.0)

        def evaluate(component):
            fourier = component.getComplexCoherentFlux(u, v, wl, t)
            image = component.getImage(
                dim=96,
                pixSize=0.1,
                wl=np.array([3.5e-6]),
                t=np.array([60005.0]),
            )[0, 0]
            return fourier, image

        previous_flux, previous_image = evaluate(ring)

        for param, value in [("skw1", 0.5), ("skwPa1", 75.0), ("rotPeriod", -20.0)]:
            ring.params[param].value = value
            kwargs[param] = value
            fresh_ring = self.GaussianTestRing(**kwargs)

            flux, image = evaluate(ring)
            fresh_flux, fresh_image = evaluate(fresh_ring)

            np.testing.assert_allclose(flux, fresh_flux, rtol=1e-12, atol=1e-8)
            np.testing.assert_allclose(image, fresh_image, rtol=1e-12, atol=1e-12)
            assert not np.allclose(flux, previous_flux, rtol=1e-5, atol=1e-8)
            assert not np.allclose(image, previous_image, rtol=1e-5, atol=1e-8)

            previous_flux, previous_image = flux, image

    def test_tempgrad_asymmetry_and_rotation(self) -> None:
        """Test skew and rotation with oimTempGrad in L and N bands."""
        kwargs = {
            "rin": 0.15,
            "rout": 1.5,
            "r0": 1.0,
            "T0": 600.0,
            "q": -0.5,
            "p": -0.5,
            "log_sigma0": -3.0,
            "compute_sigma0": False,
            "kappa_abs": 300.0,
            "dist": 154.1,
            "dim": 256,
            "elong": 1.25,
            "pa": 108.0,
        }

        rotating = oim.oimTempGrad(
            **kwargs,
            asymmetric=True,
            modulation=1,
            skw1=0.35,
            skwPa1=30.0,
            rotPeriod=20.0,
            rotT0=60000.0,
        )

        # NOTE: Five days gives a 90 degree turn.
        static = oim.oimTempGrad(
            **kwargs,
            asymmetric=True,
            modulation=1,
            skw1=0.35,
            skwPa1=120.0,
        )

        symmetric = oim.oimTempGrad(
            **kwargs,
            asymmetric=False,
        )

        u = np.array([0.0, 1e7, 2e7, -3e7])
        v = np.array([0.0, 2e7, -1e7, 2e7])

        epoch = 60005.0

        # NOTE: L and N bands.
        for wavelength in [3.5e-6, 10.0e-6]:
            wl = np.full(u.size, wavelength)
            t = np.full(u.size, epoch)

            f_rot = rotating.getComplexCoherentFlux(u, v, wl, t)
            f_static = static.getComplexCoherentFlux(u, v, wl, t)
            f_sym = symmetric.getComplexCoherentFlux(u, v, wl, t)

            assert np.all(np.isfinite(f_rot))
            assert np.abs(f_rot[0]) > 0

            # NOTE: Same phase, same result.
            np.testing.assert_allclose(
                f_rot,
                f_static,
                rtol=1e-11,
                atol=1e-10,
            )

            # NOTE: Same total flux.
            np.testing.assert_allclose(
                f_rot[0],
                f_sym[0],
                rtol=1e-12,
                atol=0,
            )

            # NOTE: Skew changes the visibility.
            v_rot = f_rot / f_rot[0]
            v_sym = f_sym / f_sym[0]
            assert np.max(np.abs(v_rot[1:] - v_sym[1:])) > 1e-4

            # NOTE: Compare images.
            def image(component):
                return component.getImage(
                    dim=161,
                    pixSize=0.16,
                    wl=np.array([wavelength]),
                    t=np.array([epoch]),
                )[0, 0]

            im_rot = image(rotating)
            im_static = image(static)
            im_sym = image(symmetric)

            assert np.all(np.isfinite(im_rot))
            assert np.all(np.isfinite(im_static))
            assert np.all(np.isfinite(im_sym))

            assert np.all(np.isfinite(f_rot))
            assert np.all(np.isfinite(f_static))
            assert np.all(np.isfinite(f_sym))

            np.testing.assert_allclose(
                im_rot,
                im_static,
                rtol=1e-12,
                atol=1e-12,
            )
            assert np.max(np.abs(im_rot - im_sym)) > 1e-8
