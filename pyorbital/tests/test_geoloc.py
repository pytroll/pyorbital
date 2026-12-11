"""Test the geoloc module."""


import contextlib
import datetime as dt
import warnings
from dataclasses import replace
from unittest import mock

import numpy as np
import pytest

from pyorbital import geoloc
from pyorbital.config import config
from pyorbital.geoloc import (
    ScanGeometry,
    compute_pixels,
    geodetic_lat,
    geolocate,
    qrotate,
    subpoint,
)
from pyorbital.geoloc_avhrr import (
    compute_avhrr_gcps_lonlatalt,
    estimate_time_and_attitude_deviations,
    estimate_time_offset,
)
from pyorbital.geoloc_instrument_definitions import (
    FocalPlaneWhiskbroomScan,
    MultiLineWhiskbroomScan,
    PushbroomSwath,
    SingleLinePushbroomScan,
    amsua,
    ascat,
    atms,
    avhrr,
    avhrr_from_times,
    avhrr_gac_from_times,
    hirs4,
    mhs,
    mwhs2,
    olci,
    slstr_nadir,
    viirs,
)
from pyorbital.orbital import Orbital

# For tests whose assertions are convention-invariant (shapes, finiteness, or two
# code paths agreeing): the checks must hold whichever convention is selected.
# Both conventions are named explicitly.  The default is deliberately *not* one of
# these cases: it resolves to "legacy", so including it would re-run an identical
# computation, and the two facts that make it distinct -- that the default is the
# legacy convention, and that relying on it warns -- are asserted once each in
# test_local_frame_defaults_to_the_released_nadir_convention and
# test_local_frame_explicit_legacy_choice_does_not_warn, and once per public entry
# point in test_public_entry_points_honour_the_nadir_convention.
NADIR_CONVENTION_CASES = [
    pytest.param({"nadir_convention": "legacy"}, id="legacy"),
    pytest.param({"nadir_convention": "geocentric"}, id="geocentric"),
]

# For tests that reach the geolocation through APIs which take no convention
# argument (geoloc_avhrr, bounding_box): the choice can only be made
# process-wide, which is precisely what the config exists for.  As above, the
# unset default is left out: it is the legacy case under another name.
NADIR_CONFIG_CASES = [
    pytest.param("legacy", id="config-legacy"),
    pytest.param("geocentric", id="config-geocentric"),
]


_NUMBA_AVAILABLE = geoloc._HAS_NUMBA
# numba refuses to import against an unsupported numpy, raising a plain ImportError
# rather than ModuleNotFoundError, which pytest.importorskip no longer skips on.
requires_numba = pytest.mark.skipif(not _NUMBA_AVAILABLE, reason="numba is not available")
@pytest.fixture(params=[pytest.param(True, id="numba"), pytest.param(False, id="array")])
def numba_path(request):
    """Run the test on both the numba kernel and the array reference path.

    The kernels are optimisations that must not change the answer, but each one
    duplicates the local-frame and rotation logic.  A test that exercises only
    whichever path happens to be available cannot see the two drifting apart --
    which is exactly how a nadir orthogonalised the wrong way survived in the
    geocentric kernel while the array path was correct.
    """
    with mock.patch.object(geoloc, "_HAS_NUMBA", request.param and _NUMBA_AVAILABLE):
        yield request.param


def _expect_convention_warning(warns):
    """Return a context asserting the legacy-convention deprecation fires, or does not.

    Matching on the message keeps the assertion specific: an unrelated
    DeprecationWarning from elsewhere must not satisfy these tests.
    """
    if warns:
        return pytest.warns(DeprecationWarning, match="legacy nadir convention")
    return contextlib.nullcontext()


def _inclined_orbit_state():
    """A satellite position and a matching inclined-orbit velocity.

    The velocity must not be coplanar with the meridian: the local frame
    re-orthogonalises the nadir against it, and in the coplanar case that
    projects every convention onto -pos/|pos|, making them indistinguishable.
    """
    pos = np.array([[4507.0], [0.0], [5000.0]])
    orbit_normal = np.array([0.0, -np.sin(np.deg2rad(98.7)), np.cos(np.deg2rad(98.7))])
    vel = np.cross(orbit_normal, pos[:, 0]).reshape(3, 1)
    return pos, vel / np.sqrt((vel**2).sum()) * 7.5



def test_qrotate():
    """Test quaternion rotation."""
    vector = np.array([[1, 0, 0]]).T
    axis = np.array([[0, 1, 0]]).T
    angle = np.deg2rad(90)

    result = qrotate(vector, axis, angle)[:, 0]
    expected = np.array([0, 0, 1])
    np.testing.assert_allclose(result, expected, rtol=1e-8, atol=1e-8)

    axis = np.array([0, 1, 0])
    result = qrotate(vector, axis, angle)
    expected = np.array([[0, 0, 1]]).T
    np.testing.assert_allclose(result, expected, rtol=1e-8, atol=1e-8)

    vector = np.array([[1, 0, 0],
                       [0, 0, 1]]).T
    axis = np.array([0, 1, 0])
    angle = np.deg2rad(90)
    result = qrotate(vector, axis, angle)
    expected = np.array([[0, 0, 1],
                         [-1, 0, 0]]).T

    np.testing.assert_allclose(result, expected, rtol=1e-8, atol=1e-8)

    axis = np.array([[0, 1, 0]]).T
    result = qrotate(vector, axis, angle)
    expected = np.array([[0, 0, 1],
                         [-1, 0, 0]]).T

    np.testing.assert_allclose(result, expected, rtol=1e-8, atol=1e-8)


class TestGeoloc:
    """Test for the core computing part."""

    @pytest.mark.parametrize("kwargs", NADIR_CONVENTION_CASES)
    def test_scan_geometry(self, kwargs):
        """Test the ScanGeometry object."""
        scans_nb = 1

        xy = np.vstack((np.deg2rad(np.array([10, 0, -10])),
                        np.array([0, 0, 0])))
        xy = np.tile(xy[:, np.newaxis, :], [1, np.int32(scans_nb), 1])

        times = np.tile([-0.1, 0, 0.1], [np.int32(scans_nb), 1])

        instrument = ScanGeometry(xy, times)

        np.testing.assert_allclose(np.rad2deg(instrument.fovs[0]), np.array([[10, 0, -10]]))

        # Test vectors
        pos = np.rollaxis(np.tile(np.array([0, 0, 7000]), [3, 1, 1]), 2)
        vel = np.rollaxis(np.tile(np.array([1, 0, 0]), [3, 1, 1]), 2)
        pos = np.stack([np.array([0, 0, 7000])] * 3, 1)[:, np.newaxis, :]
        vel = np.stack([np.array([1, 0, 0])] * 3, 1)[:, np.newaxis, :]

        vec = instrument.vectors(pos, vel, **kwargs)

        result = vec[:, 0, 1]
        expected = np.array([0.0, 0.0, -1.0])
        np.testing.assert_allclose(result, expected, rtol=1e-8, atol=1e-8)

        # Check if we can pass an array for yaw
        vec = instrument.vectors(pos, vel, yaw=[0], **kwargs)

        result = vec[:, 0, 1]
        expected = np.array([0.0, 0.0, -1.0])
        np.testing.assert_allclose(result, expected, rtol=1e-8, atol=1e-8)


        # minus sin because we use trigonometrical direction of angles
        result = vec[:, 0, 0]
        expected = np.array([0, -np.sin(np.deg2rad(10)), -np.cos(np.deg2rad(10))])
        np.testing.assert_allclose(result, expected, rtol=1e-7, atol=1e-7)

        result = vec[:, 0, 2]
        expected = np.array([0, -np.sin(np.deg2rad(-10)), -np.cos(np.deg2rad(-10))])
        np.testing.assert_allclose(result, expected, rtol=1e-7, atol=1e-7)

        # Test times

        start_of_scan = np.datetime64(dt.datetime(2014, 1, 8, 11, 30))
        times = instrument.times(start_of_scan)

        assert times[0, 1] == start_of_scan
        assert times[0, 0] == start_of_scan - np.timedelta64(100, "ms")
        assert times[0, 2] == start_of_scan + np.timedelta64(100, "ms")

    def test_geodetic_lat(self):
        """Test the determination of the geodetic latitude."""
        point = np.array([[7000, 0, 7000]]).T
        np.testing.assert_allclose(geodetic_lat(point),
                                   np.array([0.78755832699854733]), rtol=1e-8, atol=1e-8)

        points = np.array([[7000, 0, 7000],
                           [7000, 0, 7000]]).T
        result = geodetic_lat(points)
        expected = np.array([0.78755832699854733, 0.78755832699854733])
        np.testing.assert_allclose(result, expected, rtol=1e-8, atol=1e-8)

    def test_the_geodetic_lat_of_an_unknown_point_is_unknown(self):
        """A point with no position must come back as NaN, not keep the iteration waiting for it."""
        points = np.array([[7000, 0, 7000],
                           [np.nan, np.nan, np.nan]]).T

        result = geodetic_lat(points)

        np.testing.assert_allclose(result[0], 0.78755832699854733, rtol=1e-8)
        assert np.isnan(result[1])

    def test_subpoint(self):
        """Test nadir determination."""
        a = 6378.137  # km
        b = 6356.75231414  # km, GRS80
        point = np.array([0, 0, 7000])
        nadir = subpoint(point, a, b)
        np.testing.assert_allclose(nadir, np.array([0, 0, b]), rtol=1e-7, atol=1e-7)

        point = np.array([7000, 0, 7000])
        nadir = subpoint(point, a, b)
        np.testing.assert_allclose(nadir,
                                   np.array([4507.85431429,
                                             0,
                                             4497.06396339]), rtol=1e-8, atol=1e-8)
        points = np.array([[7000, 0, 7000],
                           [7000, 0, 7000]]).T
        nadir = subpoint(points, a, b)
        np.testing.assert_allclose(nadir[:, 0],
                                   np.array([4507.85431429,
                                             0,
                                             4497.06396339]), rtol=1e-8, atol=1e-8)
        np.testing.assert_allclose(nadir[:, 1],
                                   np.array([4507.85431429,
                                             0,
                                             4497.06396339]), rtol=1e-8, atol=1e-8)


def test_local_frame_nadir_is_perpendicular_to_ellipsoid():
    """_local_frame nadir must point from satellite to geodetic sub-satellite point.

    For a satellite over 45°N: the true geodetic nadir direction is the inward
    normal to the WGS84 ellipsoid, which differs from the geocentric direction
    (pos / |pos|) by up to ~0.2° due to Earth's oblateness.  The test checks
    that the nadir vector is anti-parallel to the outward ellipsoid normal at the
    sub-satellite point, to within 0.01° (a geocentric approximation would fail
    this check at the ~0.19° level).
    """
    from pyorbital.geoloc import _local_frame

    e2 = 0.00669437999014  # WGS84 first eccentricity squared
    a = 6378.137
    phi = np.deg2rad(45.0)
    n = a / np.sqrt(1 - e2 * np.sin(phi) ** 2)
    r_surface = np.array([n * np.cos(phi), 0.0, (1 - e2) * n * np.sin(phi)])
    # Add altitude along the outward ellipsoid normal (not the geocentric radial)
    outward_normal = np.array([np.cos(phi), 0.0, np.sin(phi)])
    pos = (r_surface + outward_normal * 883.0).reshape(3, 1)
    vel = np.array([[-np.sin(phi)], [0.0], [np.cos(phi)]]) * 7.5  # km/s southward

    nadir, _, _ = _local_frame(pos, vel, nadir_convention="geodetic")

    # Outward ellipsoid normal at geodetic lat 45° is exactly (cos45, 0, sin45)
    outward_normal = np.array([np.cos(phi), 0.0, np.sin(phi)])
    dot = float(np.dot(nadir[:, 0], outward_normal))
    angle_deg = np.degrees(np.arccos(np.clip(-dot, -1, 1)))
    assert angle_deg < 0.01, f"nadir deviates {angle_deg:.4f}° from geodetic normal (should be < 0.01°)"


@pytest.mark.parametrize("convention", NADIR_CONFIG_CASES)
def test_arbitrary_point_geoloc(convention, numba_path):
    """Test geolocating an arbitrary point in the swath."""
    with config.set(nadir_convention=convention):
        from pyorbital.geoloc_avhrr import compute_avhrr_gcps_lonlatalt

        # Couple of example Two Line Elements
        tle1 = "1 33591U 09005A   12345.45213434  .00000391  00000-0  24004-3 0  6113"
        tle2 = "2 33591 098.8821 283.2036 0013384 242.4835 117.4960 14.11432063197875"

        # Choosing a specific time, this should be relatively close to the issue date of the TLE
        t = dt.datetime(2012, 12, 12, 4, 16, 1, 575000)
        rpy = (0, 0, 0)

        max_scan_angle = 55.37

        gcps = np.array([[2, 500], [1500, 700], [20, 1000]])

        lons, lats, alts = compute_avhrr_gcps_lonlatalt(gcps, max_scan_angle, rpy, t, (tle1, tle2))

        # Each convention pins its own ground solution.  The legacy and
        # geocentric answers differ by ~0.002 degrees here (about 200 m), which is
        # the effect this parametrisation exists to keep visible.
        expected = {
            # the legacy values are those released pyorbital produces: the
            # pre-0abe19f revision of this test asserted -34.69996894 / 56.69799502
            "legacy": ((-34.6999689108117, 56.6979949863614),
                       (-27.5730527370977, 55.6267408763376)),
            "geocentric": ((-34.6988836623391, 56.6948898583210),
                           (-27.5730297181214, 55.6238075773936)),
        }[convention or "legacy"]
        assert lons[0] == pytest.approx(expected[0][0])
        assert lats[0] == pytest.approx(expected[0][1])

        assert lons[2] == pytest.approx(expected[1][0])
        assert lats[2] == pytest.approx(expected[1][1])


@pytest.mark.filterwarnings("ignore:estimate_time_and_attitude_deviations is deprecated")
@pytest.mark.parametrize("convention", NADIR_CONFIG_CASES)
def test_minimize_geoloc_error(convention):
    """Test minimizing the distance to a set of gcps."""
    # these exercise a non-zero pitch, so pin the rotation order and let the
    # parametrisation vary only the nadir convention
    with config.set(nadir_convention=convention, rotation_order="legacy"):
        # Couple of example Two Line Elements
        tle1 = "1 33591U 09005A   12345.45213434  .00000391  00000-0  24004-3 0  6113"
        tle2 = "2 33591 098.8821 283.2036 0013384 242.4835 117.4960 14.11432063197875"
        tle = (tle1, tle2)

        # Choosing a specific time, this should be relatively close to the issue date of the TLE
        t = dt.datetime(2012, 12, 12, 4, 16, 1, 575000)

        ref_time_displacement = 0.51
        ref_time = t + dt.timedelta(seconds=ref_time_displacement)
        ref_yaw = 0.1
        rpy = (0, 0, ref_yaw)
        max_scan_angle = 55.37
        # gcps are line/col
        gcps = np.array([[2, 500], [1500, 700], [20, 1000], [500, 1100], [100, 2000]])
        ref_lons, ref_lats, _ = compute_avhrr_gcps_lonlatalt(gcps, max_scan_angle, rpy, ref_time, tle)
        time_diff, (roll, pitch, yaw), (do, dm) = estimate_time_and_attitude_deviations(gcps, ref_lons, ref_lats, t,
                                                                                        tle, max_scan_angle)
        assert time_diff == pytest.approx(ref_time_displacement, abs=1e-2)
        assert yaw == pytest.approx(ref_yaw, abs=1e-2)
        assert min(do) > max(dm)


@pytest.mark.filterwarnings("ignore:estimate_time_and_attitude_deviations is deprecated")
def test_minimize_geoloc_error_beyond_the_bound_when_told_where_to_look():
    """A time offset outside the search box is found when a guess centres the box on it."""
    with config.set(nadir_convention="geodetic", rotation_order="legacy"):
        tle = ("1 33591U 09005A   12345.45213434  .00000391  00000-0  24004-3 0  6113",
               "2 33591 098.8821 283.2036 0013384 242.4835 117.4960 14.11432063197875")
        t = dt.datetime(2012, 12, 12, 4, 16, 1, 575000)
        ref_time_displacement = 25.0
        max_scan_angle = 55.37
        gcps = np.array([[2, 500], [1500, 700], [20, 1000], [500, 1100], [100, 2000]])
        ref_lons, ref_lats, _ = compute_avhrr_gcps_lonlatalt(
            gcps, max_scan_angle, (0, 0, 0), t + dt.timedelta(seconds=ref_time_displacement), tle)

        time_diff, _, _ = estimate_time_and_attitude_deviations(
            gcps, ref_lons, ref_lats, t, tle, max_scan_angle, time_offset_guess=24.0)

        assert time_diff == pytest.approx(ref_time_displacement, abs=1e-2)


@pytest.mark.filterwarnings("ignore:estimate_time_and_attitude_deviations is deprecated")
def test_a_time_offset_resting_on_its_bound_is_refused():
    """A time the data cannot pin down would be paid for in pitch, so refuse it instead."""
    with config.set(nadir_convention="geodetic", rotation_order="legacy"):
        tle = ("1 33591U 09005A   12345.45213434  .00000391  00000-0  24004-3 0  6113",
               "2 33591 098.8821 283.2036 0013384 242.4835 117.4960 14.11432063197875")
        t = dt.datetime(2012, 12, 12, 4, 16, 1, 575000)
        max_scan_angle = 55.37
        gcps = np.array([[2, 500], [1500, 700], [20, 1000], [500, 1100], [100, 2000]])
        ref_lons, ref_lats, _ = compute_avhrr_gcps_lonlatalt(
            gcps, max_scan_angle, (0, 0, 0), t + dt.timedelta(seconds=25.0), tle)

        with pytest.raises(RuntimeError, match="did not settle"):
            estimate_time_and_attitude_deviations(gcps, ref_lons, ref_lats, t, tle, max_scan_angle)


@pytest.mark.filterwarnings("ignore:estimate_time_and_attitude_deviations is deprecated")
def test_only_the_attitude_is_fitted_when_the_clock_is_trusted():
    """A disciplined clock leaves three parameters to find, not four.

    Time and pitch are all but the same observable, so solving for a time offset that
    is known to be zero spends the pitch on absorbing its noise.
    """
    with config.set(nadir_convention="geodetic", rotation_order="legacy"):
        tle = ("1 33591U 09005A   12345.45213434  .00000391  00000-0  24004-3 0  6113",
               "2 33591 098.8821 283.2036 0013384 242.4835 117.4960 14.11432063197875")
        t = dt.datetime(2012, 12, 12, 4, 16, 1, 575000)
        planted_yaw = 0.1
        max_scan_angle = 55.37
        gcps = np.array([[2, 500], [1500, 700], [20, 1000], [500, 1100], [100, 2000]])
        ref_lons, ref_lats, _ = compute_avhrr_gcps_lonlatalt(
            gcps, max_scan_angle, (0, 0, planted_yaw), t, tle)

        time_diff, (_, _, yaw), _ = estimate_time_and_attitude_deviations(
            gcps, ref_lons, ref_lats, t, tle, max_scan_angle, solve_for_time=False)

        assert time_diff == 0.0
        assert yaw == pytest.approx(planted_yaw, abs=1e-2)


@pytest.mark.parametrize("convention", NADIR_CONFIG_CASES)
def test_minimize_time_error(convention):
    """Test minimizing the distance to a set of gcps using only time offset."""
    # these exercise a non-zero pitch, so pin the rotation order and let the
    # parametrisation vary only the nadir convention
    with config.set(nadir_convention=convention, rotation_order="legacy"):
        # Couple of example Two Line Elements
        tle1 = "1 33591U 09005A   12345.45213434  .00000391  00000-0  24004-3 0  6113"
        tle2 = "2 33591 098.8821 283.2036 0013384 242.4835 117.4960 14.11432063197875"
        tle = (tle1, tle2)

        # Choosing a specific time, this should be relatively close to the issue date of the TLE
        t = dt.datetime(2012, 12, 12, 4, 16, 1, 575000)

        ref_time_displacement = 20
        ref_time = t + dt.timedelta(seconds=ref_time_displacement)
        rpy = (0, 0, 0)
        max_scan_angle = 55.37
        # gcps are line/col
        gcps = np.array([[2, 500], [1500, 700], [20, 1000], [500, 1100], [100, 2000]])
        ref_lons, ref_lats, _ = compute_avhrr_gcps_lonlatalt(gcps, max_scan_angle, rpy, ref_time, tle)
        time_diff, (do, dm) = estimate_time_offset(gcps, ref_lons, ref_lats, t,
                                                                          tle, max_scan_angle)
        assert time_diff == pytest.approx(ref_time_displacement, abs=1e-2)
        assert min(do) > max(dm)


class TestGeolocDefs:
        """Test the instrument definitions."""

        def test_avhrr(self):
            """Test the definition of the avhrr instrument."""
            avh = avhrr(1, np.array([0, 1023.5, 2047]))
            result = np.rad2deg(avh.fovs[0])
            expected = np.array([[55.37, 0, -55.37]])
            np.testing.assert_allclose(result, expected, rtol=1e-7, atol=1e-7)

            avh = avhrr(1, np.array([0, 1023.5, 2047]), 10)
            np.testing.assert_allclose(np.rad2deg(avh.fovs[0]),
                                       np.array([[10, 0, -10]]))

            # This is perhaps a bit odd, to require avhrr to accept floats for
            # the number of scans? FIXME!
            avh = avhrr(1.1, np.array([0, 1023.5, 2047]), 10)
            np.testing.assert_allclose(np.rad2deg(avh.fovs[0]),
                                       np.array([[10, 0, -10]]))

        def test_avhrr_from_times(self):
            """Test generating the avhrr from times."""
            avh = avhrr_from_times([dt.datetime(2000,1,1,0,0,0)], [0, 1023.5, 2047])
            result = np.rad2deg(avh.fovs[0])
            expected = np.array([[55.37, 0, -55.37]])
            np.testing.assert_allclose(result, expected, rtol=1e-7, atol=1e-7)
            result = avh.times(dt.date(2000,1,1))
            expected = ((np.array([[0, 1023.5, 2047]]) * 25000).astype("timedelta64[ns]")
                        + np.datetime64("2000-01-01T00:00:00"))
            np.testing.assert_equal(result, expected)

            avh = avhrr_from_times([dt.datetime(2000,1,1,0,0,0)], np.array([0, 1023.5, 2047]), 10)
            np.testing.assert_allclose(np.rad2deg(avh.fovs[0]),
                                       np.array([[10, 0, -10]]))

            avh = avhrr_from_times([dt.datetime(2000,1,1,0,0,0), dt.datetime(2000,1,1,0,1,0)],
                        [0, 2047])
            times = avh.times(dt.datetime(2001,1,1))
            expected = (np.array([[0,51175000],[60000000000, 60051175000]]).astype("timedelta64[ns]")
                        + np.datetime64("2001-01-01"))
            np.testing.assert_equal(times, expected)


        def test_avhrr_gac_from_times(self):
            """Test getting avhrr gac from times."""
            avh = avhrr_gac_from_times([dt.datetime(2000,1,1,0,0,0)], [0, 204, 408])
            result = np.rad2deg(avh.fovs[0])
            expected = np.array([[55.180655, 0, -55.180655]])
            np.testing.assert_allclose(result, expected, rtol=1e-7, atol=1e-7)
            result = avh.times(dt.date(2000,1,1))
            expected = ((np.array([[0, 204, 408]]) * 125000).astype("timedelta64[ns]")
                        + np.datetime64("2000-01-01T00:00:00"))
            np.testing.assert_equal(result, expected)

            avh = avhrr_gac_from_times([dt.datetime(2000,1,1,0,0,0)], np.array([0, 204, 408]), 10)
            np.testing.assert_allclose(np.rad2deg(avh.fovs[0]),
                                       np.array([[9.965804, 0, -9.965804]]))

            avh = avhrr_gac_from_times([dt.datetime(2000,1,1,0,0,0), dt.datetime(2000,1,1,0,1,0)],
                        [0, 408])
            times = avh.times(dt.datetime(2001,1,1))
            expected = (np.array([[0,51000000],[60000000000, 60051000000]]).astype("timedelta64[ns]")
                        + np.datetime64("2001-01-01"))
            np.testing.assert_equal(times, expected)


        def test_viirs(self):
            """Test the definition of the viirs instrument."""
            geom = viirs(1, np.array([0, 3200, 6399]))
            expected_fovs = np.array([
                np.tile(np.array([[0.98, -0., -0.98]]), [32, 1]),
                np.tile(np.array([[0., -0., 0]]), [32, 1])], dtype=np.float64)

            np.testing.assert_allclose(geom.fovs,
                                       expected_fovs, rtol=1e-2, atol=1e-2)

            geom = viirs(2, np.array([0, 3200, 6399]))
            expected_fovs = np.array([
                np.tile(np.array([[0.98, -0., -0.98]]), [32*2, 1]),
                np.tile(np.array([[0., -0., 0]]), [32*2, 1])], dtype=np.float64)

            np.testing.assert_allclose(geom.fovs,
                                       expected_fovs, rtol=1e-2, atol=1e-2)

        def test_viirs_defaults(self):
            """Test the definition of the viirs instrument with default slicing."""
            geom = viirs(1, chn_pixels=3)
            expected_fovs = np.array([
                np.tile(np.array([[0.98, -0., -0.98]]), [32, 1]),
                np.tile(np.array([[0., -0., 0]]), [32, 1])], dtype=np.float64)

            np.testing.assert_allclose(geom.fovs,
                                       expected_fovs, rtol=1e-2, atol=1e-2)

        def test_amsua(self):
            """Test the definition of the amsua instrument."""
            geom = amsua(1)
            expected_fovs = np.array([
                [[0.84, 0.78, 0.73, 0.67, 0.61, 0.55, 0.49, 0.44, 0.38,
                  0.32, 0.26, 0.2, 0.15, 0.09, 0.03, -0.03, -0.09, -0.15,
                  -0.2, -0.26, -0.32, -0.38, -0.44, -0.49, -0.55, -0.61, -0.67,
                  -0.73, -0.78, -0.84]],
                np.zeros((1, 30))], dtype=np.float64)
            np.testing.assert_allclose(geom.fovs, expected_fovs, rtol=1e-2, atol=1e-2)

        def test_mhs(self):
            """Test the definition of the mhs instrument."""
            geom = mhs(1)
            expected_fovs = np.array([
                [[0.86, 0.84, 0.82, 0.8, 0.79, 0.77, 0.75, 0.73, 0.71,
                  0.69, 0.67, 0.65, 0.63, 0.61, 0.59, 0.57, 0.55, 0.53,
                  0.51, 0.49, 0.48, 0.46, 0.44, 0.42, 0.4, 0.38, 0.36,
                  0.34, 0.32, 0.3, 0.28, 0.26, 0.24, 0.22, 0.2, 0.18,
                  0.16, 0.15, 0.13, 0.11, 0.09, 0.07, 0.05, 0.03, 0.01,
                  -0.01, -0.03, -0.05, -0.07, -0.09, -0.11, -0.13, -0.15, -0.16,
                  -0.18, -0.2, -0.22, -0.24, -0.26, -0.28, -0.3, -0.32, -0.34,
                  -0.36, -0.38, -0.4, -0.42, -0.44, -0.46, -0.48, -0.49, -0.51,
                  -0.53, -0.55, -0.57, -0.59, -0.61, -0.63, -0.65, -0.67, -0.69,
                  -0.71, -0.73, -0.75, -0.77, -0.79, -0.8, -0.82, -0.84, -0.86]],
                np.zeros((1, 90))], dtype=np.float64)
            np.testing.assert_allclose(geom.fovs,
                                       expected_fovs, rtol=1e-2, atol=1e-2)

        def test_hirs4(self):
            """Test the definition of the hirs4 instrument."""
            geom = hirs4(1)
            expected_fovs = np.array([
                [[0.86, 0.83, 0.8, 0.77, 0.74, 0.71, 0.68, 0.64, 0.61,
                  0.58, 0.55, 0.52, 0.49, 0.46, 0.42, 0.39, 0.36, 0.33,
                  0.3, 0.27, 0.24, 0.2, 0.17, 0.14, 0.11, 0.08, 0.05,
                  0.02, -0.02, -0.05, -0.08, -0.11, -0.14, -0.17, -0.2, -0.24,
                  -0.27, -0.3, -0.33, -0.36, -0.39, -0.42, -0.46, -0.49, -0.52,
                  -0.55, -0.58, -0.61, -0.64, -0.68, -0.71, -0.74, -0.77, -0.8,
                  -0.83, -0.86]],
                np.zeros((1, 56))], dtype=np.float64)
            np.testing.assert_allclose(geom.fovs,
                                       expected_fovs, rtol=1e-2, atol=1e-2)

        def test_atms(self):
            """Test the definition of the atms instrument."""
            geom = atms(1)
            expected_fovs = np.array([
                [[0.92, 0.9, 0.88, 0.86, 0.84, 0.82, 0.8, 0.78, 0.76,
                  0.75, 0.73, 0.71, 0.69, 0.67, 0.65, 0.63, 0.61, 0.59,
                  0.57, 0.55, 0.53, 0.51, 0.49, 0.47, 0.46, 0.44, 0.42,
                  0.4, 0.38, 0.36, 0.34, 0.32, 0.3, 0.28, 0.26, 0.24,
                  0.22, 0.2, 0.18, 0.16, 0.15, 0.13, 0.11, 0.09, 0.07,
                  0.05, 0.03, 0.01, -0.01, -0.03, -0.05, -0.07, -0.09, -0.11,
                  -0.13, -0.15, -0.16, -0.18, -0.2, -0.22, -0.24, -0.26, -0.28,
                  -0.3, -0.32, -0.34, -0.36, -0.38, -0.4, -0.42, -0.44, -0.46,
                  -0.47, -0.49, -0.51, -0.53, -0.55, -0.57, -0.59, -0.61, -0.63,
                  -0.65, -0.67, -0.69, -0.71, -0.73, -0.75, -0.76, -0.78, -0.8,
                  -0.82, -0.84, -0.86, -0.88, -0.9, -0.92]],
                np.zeros((1, 96))], dtype=np.float64)
            np.testing.assert_allclose(geom.fovs,
                                       expected_fovs, rtol=1e-2, atol=1e-2)

        def test_ascat(self):
            """Test the definition of the ASCAT instrument onboard Metop."""
            geom = ascat(1)
            expected_fovs = np.array([
                [[0.9250245, 0.90058989, 0.87615528, 0.85172067,
                  0.82728607, 0.80285146, 0.77841685, 0.75398224,
                  0.72954763, 0.70511302, 0.68067841, 0.6562438,
                  0.63180919, 0.60737458, 0.58293997, 0.55850536,
                  0.53407075, 0.50963614, 0.48520153, 0.46076692,
                  0.43633231, -0.43633231, -0.46076692, -0.48520153,
                  -0.50963614, -0.53407075, -0.55850536, -0.58293997,
                  -0.60737458, -0.63180919, -0.6562438, -0.68067841,
                  -0.70511302, -0.72954763, -0.75398224, -0.77841685,
                  -0.80285146, -0.82728607, -0.85172067, -0.87615528,
                  -0.90058989, -0.9250245]], np.zeros((1, 42))], dtype=np.float64)

            np.testing.assert_allclose(
                geom.fovs, expected_fovs, rtol=1e-2, atol=1e-2)
            geom = ascat(1, np.array([0, 41]))
            expected_fovs = np.array([[[0.9250245, -0.9250245]],
                                      [[0., 0.]]], dtype=np.float64)
            np.testing.assert_allclose(
                geom.fovs, expected_fovs, rtol=1e-2, atol=1e-2)

            geom = ascat(1, np.array([0, -1]))
            np.testing.assert_allclose(
                geom.fovs, expected_fovs, rtol=1e-2, atol=1e-2)

        def test_slstr_nadir(self):
            """Test the definition of the slstr instrument nadir view flying on Sentinel-3."""
            geom = slstr_nadir(1, [0, 1])

            expected_fovs = np.array([
                np.tile(np.array([[0.8115781, -0.38571776]]), [1, 1]),
                np.tile(np.array([[0., 0.]]), [1, 1])], dtype=np.float64)
            np.testing.assert_allclose(geom.fovs, expected_fovs, rtol=1e-2, atol=1e-2)

            geom = slstr_nadir(1, None)

            np.testing.assert_equal(geom.fovs.size, 6000)

        def test_one_line_pushbroom(self):
            """Test pushbroom swath geometry via PushbroomSwath class."""
            scan = SingleLinePushbroomScan(left_angle=46.5, right_angle=-22.1, pixels_per_scan=4865)
            time_sampling = np.timedelta64(44, "ms")
            swath = PushbroomSwath(scanline=scan, time_sampling=time_sampling)
            geom = swath.scan_geometry(scan_lines=slice(None, 11, 10), pixels=slice(None, None, 152))
            assert geom.fovs.shape == (2, 2, 33)
            assert geom.fovs[0, 0, 0] == pytest.approx(np.deg2rad(46.5))
            assert geom.fovs[0, 1, 0] == pytest.approx(np.deg2rad(46.5))
            assert geom.fovs[0, 0, -1] == pytest.approx(np.deg2rad(-22.1))
            assert geom.fovs[0, 1, -1] == pytest.approx(np.deg2rad(-22.1))
            assert geom.fovs[1, 0, 0] == 0
            assert geom._times.shape == (2, 33)
            assert geom._times[0, 0] == np.timedelta64(0, "ns")
            assert geom._times[0, -1] == np.timedelta64(0, "ns")
            assert geom._times[1, 0] == time_sampling * 10
            assert geom._times[1, -1] == time_sampling * 10
            assert geom._times.dtype == np.timedelta64(1, "ns").dtype


def test_single_line_pushbroom_scan():
    """Test the geometry of a single-line pushbroom scan."""
    pixels_per_scan = 4865
    left_angle = 46.5
    right_angle = -22.1
    forward_angle = 10
    scan = SingleLinePushbroomScan(left_angle, right_angle, pixels_per_scan, forward_angle=forward_angle)
    x_fovs, y_fovs = scan.angles()
    np.testing.assert_allclose(x_fovs, np.linspace(np.deg2rad(left_angle),
                                                   np.deg2rad(right_angle), pixels_per_scan))
    np.testing.assert_allclose(y_fovs, np.deg2rad(forward_angle))
    assert len(y_fovs) == len(x_fovs)

    step = 152
    pixel_numbers = slice(0, pixels_per_scan, step)
    reduced_x_fovs, y_fovs = scan.angles(pixel_numbers)
    np.testing.assert_allclose(y_fovs, np.deg2rad(forward_angle))
    np.testing.assert_allclose(reduced_x_fovs, x_fovs[pixel_numbers])

    pixel_numbers = slice(76, pixels_per_scan, step)
    reduced_x_fovs, y_fovs = scan.angles(pixel_numbers)
    np.testing.assert_allclose(y_fovs, np.deg2rad(forward_angle))
    np.testing.assert_allclose(reduced_x_fovs, x_fovs[pixel_numbers])

    pixel_numbers = [0, 2432, 4864]
    reduced_x_fovs, y_fovs = scan.angles(pixel_numbers)
    np.testing.assert_allclose(y_fovs, np.deg2rad(forward_angle))
    np.testing.assert_allclose(reduced_x_fovs, x_fovs[pixel_numbers])


def test_pushbroom_swath_generates_scan_geometry():
    """Test that PushbroomSwath produces a ScanGeometry with correct fovs and times."""
    scan = SingleLinePushbroomScan(left_angle=46.5, right_angle=-22.1, pixels_per_scan=4865)
    time_sampling = np.timedelta64(44, "ms")
    swath = PushbroomSwath(scanline=scan, time_sampling=time_sampling)
    geom = swath.scan_geometry(scan_lines=slice(None, 11, 10), pixels=slice(None, None, 152))
    assert isinstance(geom, ScanGeometry)
    assert geom.fovs.shape == (2, 2, 33)
    assert geom.fovs[0, 0, 0] == pytest.approx(np.deg2rad(46.5))
    assert geom.fovs[0, 0, -1] == pytest.approx(np.deg2rad(-22.1))
    assert geom.fovs[1, 0, 0] == 0
    zero = np.zeros((), dtype=geom._times.dtype)
    assert geom._times[0, 0] == zero
    assert geom._times[0, -1] == zero
    assert geom._times[1, 0] == time_sampling * 10
    assert geom._times[1, -1] == time_sampling * 10


@pytest.mark.parametrize("pixels", [
    [0, 100, 4864],
    [4864, 100, 0, 2432],
    [2432, 2432, 100],
    [100],
    [],
    slice(100, 100),
])
def test_pushbroom_pixel_selection_preserves_positions(pixels):
    """Selecting pixels must preserve their angles, order and scan times."""
    scan = SingleLinePushbroomScan(46.5, -22.1, 4865, forward_angle=10)
    swath = PushbroomSwath(scan, np.timedelta64(44, "ms"))
    full = swath.scan_geometry(slice(0, 3))
    subset = swath.scan_geometry(slice(0, 3), pixels=pixels)

    np.testing.assert_allclose(subset.fovs, full.fovs[:, :, pixels])
    np.testing.assert_array_equal(subset._times, full._times[:, pixels])


def test_olci_scan_step_scales_time_offsets():
    """Test that OLCI scan decimation preserves elapsed observation time."""
    from pyorbital.geoloc_instrument_definitions import olci

    geom = olci(2, scan_points=[0, 3999], scan_step=100)

    assert geom._times[1, 0] == np.timedelta64(4400, "ms")


@pytest.mark.parametrize("convention", NADIR_CONFIG_CASES)
def test_bounding_box_returns_closed_polygon(convention):
    """Test that bounding_box returns a closed polygon of lon/lat points."""
    with config.set(nadir_convention=convention):
        from pyorbital.geoloc import bounding_box
        from pyorbital.geoloc_instrument_definitions import OLCI_SWATH

        tle1 = "1 33591U 09005A   21355.91138073  .00000074  00000+0  65091-4 0  9998"
        tle2 = "2 33591  99.1688  21.1338 0013414 329.8936  30.1462 14.12516400663123"
        start_time = dt.datetime(2021, 12, 22, 12, 0, 0)
        end_time = start_time + dt.timedelta(seconds=44 * 0.044)

        lons, lats = bounding_box(OLCI_SWATH, start_time, end_time, (tle1, tle2),
                                  points_per_edge=5)
        # 5 points per edge, 4 edges sharing corners = 4*(5-1) + 1 closing = 17
        assert len(lons) == 17
        assert len(lats) == 17
        # polygon is closed
        assert lons[0] == lons[-1]
        assert lats[0] == lats[-1]
        # all values are finite
        assert np.all(np.isfinite(lons))
        assert np.all(np.isfinite(lats))


def test_yaw_steering_changes_vectors():
    """Test that yaw steering modifies the look vectors compared to no steering."""
    from pyorbital.geoloc import compute_yaw_steering

    # A satellite at ~7000km altitude, moving along x-axis, above the equator
    pos = np.array([[7000, 0, 0]]).T  # equatorial position
    vel = np.array([[0, 7.5, 0]]).T   # ~7.5 km/s orbital velocity

    yaw_angle = compute_yaw_steering(pos, vel)

    # At the equator, yaw steering should produce a non-zero angle
    assert yaw_angle != 0.0
    # The angle should be small (typically < 4 degrees for LEO)
    assert abs(yaw_angle) < np.deg2rad(4)


@pytest.mark.parametrize("kwargs", NADIR_CONVENTION_CASES)
def test_yaw_steering_applied_in_vectors(kwargs):
    """Test that vectors() applies yaw steering when enabled."""
    from pyorbital.geoloc import compute_yaw_steering

    xy = np.vstack((np.deg2rad(np.array([10, 0, -10])),
                    np.array([0, 0, 0])))
    xy = np.tile(xy[:, np.newaxis, :], [1, 1, 1])
    times = np.tile([0, 0, 0], [1, 1])
    instrument = ScanGeometry(xy, times)

    pos = np.array([[7000, 0, 0]]).T
    vel = np.array([[0, 7.5, 0]]).T
    pos = np.stack([pos[:, 0]] * 3, axis=1)[:, np.newaxis, :]
    vel = np.stack([vel[:, 0]] * 3, axis=1)[:, np.newaxis, :]

    vec_no_steering = instrument.vectors(pos, vel, **kwargs)
    vec_with_steering = instrument.vectors(pos, vel, yaw_steering=True, **kwargs)

    # Vectors should differ when yaw steering is applied
    assert not np.allclose(vec_no_steering, vec_with_steering)

    # Manually compute: yaw steering should add the computed yaw angle
    yaw_angle = compute_yaw_steering(pos, vel)
    vec_manual_yaw = instrument.vectors(pos, vel, yaw=yaw_angle, **kwargs)
    np.testing.assert_allclose(vec_with_steering, vec_manual_yaw)


@pytest.mark.parametrize("kwargs", NADIR_CONVENTION_CASES)
def test_compute_pixels_with_yaw_steering(kwargs, numba_path):
    """Test that compute_pixels passes yaw_steering through to vectors."""
    from pyorbital.geoloc import compute_pixels

    tle1 = "1 33591U 09005A   12345.45213434  .00000391  00000-0  24004-3 0  6113"
    tle2 = "2 33591 098.8821 283.2036 0013384 242.4835 117.4960 14.11432063197875"
    t = dt.datetime(2012, 12, 12, 4, 16, 1, 575000)

    # Create a simple 1D scan geometry (like compute_avhrr_gcps_lonlatalt does)
    scan_angles = np.array([np.deg2rad(-55.37), 0, np.deg2rad(55.37)])
    fovs = np.vstack((scan_angles, np.zeros(3)))
    times = np.array([0.0, 0.001, 0.002])
    sgeom = ScanGeometry(fovs, times)
    s_times = sgeom.times(t)

    pixels_no_yaw = compute_pixels((tle1, tle2), sgeom, s_times, **kwargs)
    pixels_yaw = compute_pixels((tle1, tle2), sgeom, s_times, yaw_steering=True, **kwargs)

    # The positions should differ with yaw steering
    assert not np.allclose(pixels_no_yaw, pixels_yaw)


@pytest.mark.parametrize("kwargs", NADIR_CONVENTION_CASES)
def test_compute_pixels_with_2d_scan_times(kwargs, numba_path):
    """Test that compute_pixels works with multi-scan 2D time arrays (avhrr-style).

    avhrr() produces fovs of shape (2, N_SCANS, N_PX) and times of shape
    (N_SCANS, N_PX). compute_pixels must handle this without crashing and
    return pixel positions of the correct shape.
    """
    from pyorbital.geoloc import compute_pixels, get_lonlatalt
    from pyorbital.geoloc_instrument_definitions import avhrr

    tle1 = "1 33591U 09005A   12345.45213434  .00000391  00000-0  24004-3 0  6113"
    tle2 = "2 33591 098.8821 283.2036 0013384 242.4835 117.4960 14.11432063197875"
    t = dt.datetime(2012, 12, 12, 4, 16, 1, 575000)

    n_scans, n_px = 5, 10
    sgeom = avhrr(n_scans, np.arange(n_px))
    s_times = sgeom.times(t)

    assert s_times.shape == (n_scans, n_px), "times should be 2D"

    pixels = compute_pixels((tle1, tle2), sgeom, s_times, **kwargs)
    lons, lats, alts = get_lonlatalt(pixels, s_times)

    assert pixels.shape == (3, n_scans * n_px)
    assert lons.shape == (n_scans * n_px,)
    assert np.all(np.isfinite(lons))
    assert np.all(np.abs(lats) <= 90)
    # Pixels are surface points: altitude should be within terrain range (not orbital altitude)
    assert np.all(np.abs(alts) < 10000)


@pytest.mark.parametrize("kwargs", NADIR_CONVENTION_CASES)
def test_compute_pixels_2d_matches_1d_reference(kwargs, numba_path):
    """Test that the 2D-times path gives the same result as the 1D reference path.

    The 1D reference path (flat ScanGeometry, per-pixel SGP4) is the
    original correct behaviour.  The 2D path uses per-scan SGP4 which
    is an approximation; the difference should be sub-pixel (< 0.01 deg).
    """
    from pyorbital.geoloc import compute_pixels, get_lonlatalt
    from pyorbital.geoloc_instrument_definitions import avhrr

    tle1 = "1 33591U 09005A   12345.45213434  .00000391  00000-0  24004-3 0  6113"
    tle2 = "2 33591 098.8821 283.2036 0013384 242.4835 117.4960 14.11432063197875"
    t = dt.datetime(2012, 12, 12, 4, 16, 1, 575000)

    scan_pts = np.arange(200)

    # Reference: flat 1D ScanGeometry (per-pixel SGP4)
    cross_angles = (scan_pts / 1023.5 - 1) * np.deg2rad(-55.37)
    fovs_flat = np.vstack([cross_angles, np.zeros(len(scan_pts))])
    t_float = scan_pts * 0.000025
    sgeom_ref = ScanGeometry(fovs_flat, t_float)
    s_times_ref = sgeom_ref.times(t)
    pix_ref = compute_pixels((tle1, tle2), sgeom_ref, s_times_ref, **kwargs)
    lons_ref, lats_ref, _ = get_lonlatalt(pix_ref, s_times_ref)

    # 2D path: avhrr(1, ...) with per-scan SGP4 approximation
    sgeom_2d = avhrr(1, scan_pts)
    s_times_2d = sgeom_2d.times(t)
    pix_2d = compute_pixels((tle1, tle2), sgeom_2d, s_times_2d, **kwargs)
    lons_2d, lats_2d, _ = get_lonlatalt(pix_2d, s_times_2d)

    # Per-scan SGP4 is an approximation; error < 0.01 deg for AVHRR scan rates
    np.testing.assert_allclose(lons_2d, lons_ref, atol=0.01)
    np.testing.assert_allclose(lats_2d, lats_ref, atol=0.01)


def _counting_orbit(epoch, max_states):
    """A stub orbit on a straight line that refuses to be asked for too many states."""
    class BoundedOrbit:
        def get_position(self, times, normalize=False):
            assert np.asarray(times).size <= max_states, "too many orbit states propagated at once"
            seconds = (np.asarray(times) - epoch) / np.timedelta64(1, "s")
            position = np.vstack([np.full_like(seconds, 7000.0), 7.5 * seconds, np.zeros_like(seconds)])
            velocity = np.vstack([np.zeros_like(seconds), np.full_like(seconds, 7.5), np.zeros_like(seconds)])
            return position, velocity

    return BoundedOrbit()


@pytest.mark.parametrize(("rows", "max_states"), [
    pytest.param(1, 2, id="single-scan-uses-endpoints"),
    pytest.param(100, 32, id="long-pass-stays-batched"),
])
def test_geolocate_does_not_propagate_one_orbit_state_per_pixel(rows, max_states):
    """Geolocating a scan must stay bounded in the number of orbit states it holds.

    The point of taking a whole scan at once is that the orbit is propagated for
    the scan, not for every pixel in it; a pass of a real instrument is millions
    of pixels, so propagating per pixel would exhaust memory rather than merely
    run slowly.  The stub orbit fails the test if it is ever handed more times
    than that.  The nadir convention has no bearing on the batching, so this is
    not parametrised over it.
    """
    from pyorbital.geoloc import ScanGeometry, geolocate

    epoch = np.datetime64("2020-01-01T00:00:00")
    pixel_offsets = np.linspace(0.0, 1.48, 17)
    offsets = np.arange(rows)[:, np.newaxis] * 1.5 + pixel_offsets
    geometry = ScanGeometry(np.zeros((2, rows, pixel_offsets.size)), offsets)

    lon, lat, alt = geolocate(_counting_orbit(epoch, max_states), geometry, geometry.times(epoch),
                              nadir_convention="geocentric")

    assert np.all(np.isfinite((lon, lat, alt)))


def test_get_sensor_angles_accepts_orbit_provider():
    """Sensor zenith and azimuth work with any public orbit provider."""
    from pyorbital.geoloc import get_sensor_angles
    from pyorbital.orbital import Orbital

    tle = (
        "1 33591U 09005A   12345.45213434  .00000391  00000-0  24004-3 0  6113",
        "2 33591 098.8821 283.2036 0013384 242.4835 117.4960 14.11432063197875",
    )
    time = np.datetime64("2012-12-12T04:16:01.575")
    orbit = Orbital("satellite", line1=tle[0], line2=tle[1])
    longitude = np.array([12.0])
    latitude = np.array([55.0])
    expected_azimuth, expected_elevation = orbit.get_observer_look(time, longitude, latitude, 0.0)

    zenith, azimuth = get_sensor_angles(orbit, time, longitude, latitude)

    np.testing.assert_allclose([zenith, azimuth], [90.0 - expected_elevation, expected_azimuth])


@pytest.mark.parametrize("kwargs", NADIR_CONVENTION_CASES)
def test_geolocate_accepts_per_scan_attitude(kwargs, numba_path):
    """Per-scan RPY arrays match independent single-scan geolocation."""
    from pyorbital.geoloc import geolocate
    from pyorbital.geoloc_instrument_definitions import MultiLineWhiskbroomScan

    tle = (
        "1 33591U 09005A   12345.45213434  .00000391  00000-0  24004-3 0  6113",
        "2 33591 098.8821 283.2036 0013384 242.4835 117.4960 14.11432063197875",
    )
    start = np.datetime64("2012-12-12T04:16:01.575")
    scan = MultiLineWhiskbroomScan(20, 55.0, 1.5, 0.001, 1, 1.0 / 830.0)
    attitudes = np.array([[0.001, 0.0, 0.0], [-0.001, 0.0, 0.0]])
    combined_geometry = scan.scan_geometry(2)

    combined = geolocate(tle, combined_geometry, combined_geometry.times(start), rpy=attitudes, **kwargs)
    independent = [
        geolocate(tle, geometry, geometry.times(start), rpy=attitude, **kwargs)
        for geometry, attitude in zip(
            [scan.scan_geometry(1, scan_offsets=[0.0]), scan.scan_geometry(1, scan_offsets=[1.5])],
            attitudes,
            strict=True,
        )
    ]

    np.testing.assert_allclose(combined[:2], [np.concatenate([part[i] for part in independent]) for i in range(2)])


# The scan constants replace the per-instrument functions released earlier.  What
# has to hold for every one of them is the same statement -- the constant builds
# the geometry the legacy function built -- so it is one test over the instruments
# rather than one test per instrument, and a failure names the instrument that
# broke instead of stopping at the first.
PUSHBROOM_CONSTANTS = [
    pytest.param("OLCI_SCAN", olci, np.timedelta64(44, "ms"), 1.0, id="olci"),
    pytest.param("SLSTR_NADIR_SCAN", slstr_nadir, np.timedelta64(0, "ms"), 0.0, id="slstr_nadir"),
]

WHISKBROOM_CONSTANTS = [
    pytest.param("AMSU_A_SCAN", amsua, id="amsua"),
    pytest.param("MHS_SCAN", mhs, id="mhs"),
    pytest.param("HIRS4_SCAN", hirs4, id="hirs4"),
    pytest.param("ATMS_SCAN", atms, id="atms"),
    pytest.param("MWHS2_SCAN", mwhs2, id="mwhs2"),
]


@pytest.mark.parametrize(("constant", "legacy_fn", "time_sampling", "time_atol"), PUSHBROOM_CONSTANTS)
def test_pushbroom_constants_match_the_legacy_functions(constant, legacy_fn, time_sampling, time_atol):
    """A pushbroom scan constant must build the geometry its legacy function built."""
    import pyorbital.geoloc_instrument_definitions as defs

    legacy_geom = legacy_fn(10)
    swath = PushbroomSwath(scanline=getattr(defs, constant), time_sampling=time_sampling)
    new_geom = swath.scan_geometry(scan_lines=slice(10))

    np.testing.assert_allclose(new_geom.fovs, legacy_geom.fovs)
    np.testing.assert_allclose(new_geom._times.astype(float), legacy_geom._times.astype(float),
                               atol=time_atol)


@pytest.mark.parametrize(("constant", "legacy_fn"), WHISKBROOM_CONSTANTS)
def test_whiskbroom_constants_match_the_legacy_functions(constant, legacy_fn):
    """A whiskbroom scan constant must build the geometry its legacy function built."""
    import pyorbital.geoloc_instrument_definitions as defs

    legacy_geom = legacy_fn(5)
    new_geom = getattr(defs, constant).scan_geometry(5)

    np.testing.assert_allclose(new_geom.fovs, legacy_geom.fovs, rtol=1e-6, atol=1e-6)
    np.testing.assert_allclose(new_geom._times.view(np.int64).astype(np.float64),
                               legacy_geom._times.view(np.int64).astype(np.float64),
                               rtol=1e-6, atol=1e-6)


def test_multiline_whiskbroom_fov_shape():
    """Test that MultiLineWhiskbroomScan produces (2, n_scans*lines_per_scan, n_pixels) fovs."""
    scan = MultiLineWhiskbroomScan(
        pixels_per_scan=10, scan_angle=55.0, scan_rate=1.5,
        pixel_dwell_time=1.48 / 10, lines_per_scan=4,
        along_track_step=np.deg2rad(0.067),
    )
    geom = scan.scan_geometry(n_scans=3)
    assert geom.fovs.shape == (2, 3 * 4, 10)
    assert geom._times.shape == (3 * 4, 10)
    assert geom.lines_per_scan == 4


def test_multiline_whiskbroom_along_track_angles():
    """Check that along-track angles span symmetrically around zero for each scan's detector rows."""
    lines_per_scan = 4
    step = 0.01
    scan = MultiLineWhiskbroomScan(
        pixels_per_scan=5, scan_angle=10.0, scan_rate=1.5,
        pixel_dwell_time=0.1, lines_per_scan=lines_per_scan,
        along_track_step=step,
    )
    geom = scan.scan_geometry(n_scans=2)
    # Along-track angles for the first scan's rows (uniform across pixels)
    at_angles = geom.fovs[1, :lines_per_scan, 0]
    expected = ((lines_per_scan - 1) / 2.0 - np.arange(lines_per_scan)) * step
    np.testing.assert_allclose(at_angles, expected, atol=1e-10)
    # All scan lines in a scan share the same pixel-level cross-track times
    scan_times = geom._times[:lines_per_scan, :]
    np.testing.assert_equal(scan_times[0], scan_times[1])


@pytest.mark.parametrize("kwargs", NADIR_CONVENTION_CASES)
def test_compute_pixels_lands_on_the_declared_ellipsoid(kwargs, monkeypatch):
    """Check that pixel positions satisfy the ellipsoid equation of the declared radii."""
    from pyorbital import geoloc
    from pyorbital.geoloc_instrument_definitions import avhrr

    declared_equatorial_radius = 6300.0
    declared_polar_radius = 6200.0
    monkeypatch.setattr(geoloc, "A", declared_equatorial_radius)
    monkeypatch.setattr(geoloc, "B", declared_polar_radius)
    tle1 = "1 33591U 09005A   12345.45213434  .00000391  00000-0  24004-3 0  6113"
    tle2 = "2 33591 098.8821 283.2036 0013384 242.4835 117.4960 14.11432063197875"
    sgeom = avhrr(5, np.arange(10))
    s_times = sgeom.times(dt.datetime(2012, 12, 12, 4, 16, 1, 575000))

    x, y, z = geoloc.compute_pixels((tle1, tle2), sgeom, s_times, **kwargs)

    on_ellipsoid = ((x / declared_equatorial_radius) ** 2
                    + (y / declared_equatorial_radius) ** 2
                    + (z / declared_polar_radius) ** 2)
    np.testing.assert_allclose(on_ellipsoid, 1.0, atol=1e-9)


def test_importing_geoloc_without_numba_is_silent():
    """Check that importing geoloc without numba emits no warning."""
    import pathlib
    import subprocess
    import sys

    repo_root = pathlib.Path(geoloc.__file__).resolve().parents[2]
    blocked = "import sys; sys.modules['numba'] = None; import pyorbital.geoloc"

    result = subprocess.run([sys.executable, "-W", "error", "-c", blocked],
                            capture_output=True, text=True, cwd=repo_root)

    assert result.returncode == 0, result.stderr


@requires_numba
def test_get_lonlatalt_recovers_points_on_the_wgs84_surface():
    """Check that both code paths recover the known lat/alt of WGS84 surface points."""
    from pyproj import Transformer

    rng = np.random.default_rng(0)
    known_lats = rng.uniform(-89, 89, 1000)
    to_ecef = Transformer.from_crs(dict(proj="latlong"), dict(proj="geocent"))
    on_the_surface = np.array(to_ecef.transform(rng.uniform(-179, 179, 1000),
                                                known_lats,
                                                np.zeros(1000))) / 1000
    utc_time = dt.datetime(2024, 1, 1, 12, 0)

    with mock.patch.object(geoloc, "_HAS_NUMBA", True):
        lon_nb, lat_nb, alt_nb = geoloc.get_lonlatalt(on_the_surface, utc_time)
    with mock.patch.object(geoloc, "_HAS_NUMBA", False):
        lon_ref, lat_ref, alt_ref = geoloc.get_lonlatalt(on_the_surface, utc_time)

    for lat, alt in ((lat_nb, alt_nb), (lat_ref, alt_ref)):
        np.testing.assert_allclose(lat, known_lats, atol=1e-6)
        np.testing.assert_allclose(alt, 0.0, atol=0.1)
    np.testing.assert_allclose(lon_nb, lon_ref, atol=1e-6)


@pytest.mark.parametrize("kwargs", NADIR_CONVENTION_CASES)
def test_compute_pixel_works(kwargs, numba_path):
    """Check that compute_pixels works for MultiLineWhiskbroomScan without OOM or crash."""
    # MERSI carries non-zero along-track detector angles, so the rotation order
    # is in play here too; pin it and vary only the nadir convention
    with config.set(rotation_order="legacy"):
        from pyorbital.geoloc import compute_pixels, get_lonlatalt
        from pyorbital.geoloc_instrument_definitions import MERSI_250M_SCAN

        tle1 = "1 33591U 09005A   21355.91138073  .00000074  00000+0  65091-4 0  9998"
        tle2 = "2 33591  99.1688  21.1338 0013414 329.8936  30.1462 14.12516400663123"
        t = dt.datetime(2021, 12, 21, 12, 0, 0)

        n_scans = 10
        sgeom = MERSI_250M_SCAN.scan_geometry(n_scans)
        assert sgeom.fovs.shape == (2, n_scans * 40, 8192)
        assert sgeom.lines_per_scan == 40

        s_times = sgeom.times(t)
        pixels = compute_pixels((tle1, tle2), sgeom, s_times, **kwargs)
        lons, lats, alts = get_lonlatalt(pixels, s_times)

        assert pixels.shape == (3, n_scans * 40 * 8192)
        assert np.all(np.isfinite(lons))
        assert np.all(np.abs(lats) <= 90)


@pytest.mark.parametrize("rotation_order", ["legacy", "pitch_first"])
@pytest.mark.parametrize("yaw_steering", [False, True], ids=["fixed-attitude", "yaw-steered"])
def test_geolocate_matches_per_pixel_propagation(rotation_order, yaw_steering, numba_path):
    """``geolocate`` must agree with propagating the orbit at every pixel.

    A scan geometry whose times are constant along a row is computed in closed
    form from a handful of orbit states rather than one per pixel.  That is an
    optimisation, so per-pixel propagation stays the reference and the two must
    agree -- for either rotation order, with or without yaw steering, and on the
    numba kernel as well as the array path.  MERSI carries real non-zero
    along-track detector angles, which is what makes the rotation order
    observable at all.
    """
    from pyorbital.geoloc import compute_pixels, geolocate, get_lonlatalt
    from pyorbital.geoloc_instrument_definitions import MERSI_1KM_SCAN

    tle = ("1 33591U 09005A   21355.91138073  .00000074  00000+0  65091-4 0  9998",
           "2 33591  99.1688  21.1338 0013414 329.8936  30.1462 14.12516400663123")
    t = dt.datetime(2021, 12, 21, 12, 0, 0)
    sgeom = MERSI_1KM_SCAN.scan_geometry(5)
    s_times = sgeom.times(t)
    kwargs = dict(nadir_convention="geocentric", rotation_order=rotation_order,
                  yaw_steering=yaw_steering)

    # Reference: full orbit propagation at every pixel acquisition time
    flat = ScanGeometry(sgeom.fovs.reshape(2, -1), s_times.reshape(-1) - s_times.reshape(-1)[0])
    pixels = compute_pixels(tle, flat, s_times.reshape(-1), **kwargs)
    lon_ref, lat_ref, alt_ref = get_lonlatalt(pixels, s_times.reshape(-1))

    lon, lat, alt = geolocate(tle, sgeom, s_times, **kwargs)

    assert lon.shape == lon_ref.shape
    np.testing.assert_allclose(lon, lon_ref, atol=9e-5, err_msg="lon disagrees with reference")
    np.testing.assert_allclose(lat, lat_ref, atol=1e-6, err_msg="lat disagrees with reference")
    np.testing.assert_allclose(alt, alt_ref, atol=1.0, err_msg="alt disagrees with reference")


# ---------------------------------------------------------------------------
# FocalPlaneWhiskbroomScan tests
# ---------------------------------------------------------------------------

def _fp_scan(lines_per_scan=4, altitude_km=830.0, det_position=(0.0, 0.0), boresight=None):
    """Helper: FocalPlaneWhiskbroomScan with focal_length=altitude_km, det_space=1.0."""
    return FocalPlaneWhiskbroomScan(
        pixels_per_scan=20,
        scan_angle=55.0,
        scan_rate=1.5,
        pixel_dwell_time=0.001,
        lines_per_scan=lines_per_scan,
        focal_length=altitude_km,
        det_space=1.0,
        det_position=det_position,
        boresight=boresight,
    )


@pytest.mark.parametrize("rotation_order", ["legacy", "pitch_first"])
def test_compact_geolocate_keeps_scan_pointing_offsets(numba_path, rotation_order):
    """A single selected detector column must retain each scan's LOS offset."""
    from pyorbital.geoloc_instrument_definitions import MERSI_1KM_SCAN

    geom = MERSI_1KM_SCAN.scan_geometry(
        2, scan_points=np.array([1024]),
        scan_los_offsets_rad=np.array([[0., 0.], [0.01, 0.002]]),
    )
    times = geom.times(np.datetime64("2012-12-12T04:16:01.575"))
    orb = Orbital(
        "NOAA-19",
        line1="1 33591U 09005A   12345.45213434  .00000391  00000-0  24004-3 0  6113",
        line2="2 33591 098.8821 283.2036 0013384 242.4835 117.4960 14.11432063197875",
    )
    flat = ScanGeometry(geom.fovs.reshape(2, -1), (times - times[0, 0]).reshape(-1))
    kwargs = dict(nadir_convention="geocentric", rotation_order=rotation_order)

    expected = geolocate(orb, flat, times.reshape(-1), **kwargs)
    actual = geolocate(orb, geom, times, **kwargs)

    np.testing.assert_allclose(actual, expected, rtol=0, atol=1e-7)


@pytest.mark.parametrize("correction", ["offsets", "slopes"])
@pytest.mark.parametrize("rotation_order", ["legacy", "pitch_first"])
def test_compact_vectors_keep_focal_plane_corrections(correction, rotation_order):
    """Compact vectors must retain detector offsets and scan-dependent slopes."""
    corrections = np.array([[0., 0.], [0.001, 0.002], [0.003, -0.001], [0.002, 0.003]])
    field = "detector_offsets_rad" if correction == "offsets" else "detector_scan_slopes_rad"
    scan = replace(_fp_scan(), **{field: corrections})
    geom = scan.scan_geometry(1, scan_points=np.array([0, 5, 19]))
    pos, vel = _inclined_orbit_state()
    pos = np.repeat(pos, 4, axis=1)
    vel = np.repeat(vel, 4, axis=1)
    flat = ScanGeometry(geom.fovs.reshape(2, -1), geom._times.reshape(-1))
    kwargs = dict(nadir_convention="geocentric", rotation_order=rotation_order)

    expected = flat.vectors(np.repeat(pos, 3, axis=1), np.repeat(vel, 3, axis=1), **kwargs)
    actual = geom.vectors(pos, vel, **kwargs)

    np.testing.assert_allclose(actual, expected, rtol=0, atol=1e-12)


def test_focal_plane_identity_matches_multiline_whiskbroom():
    """FocalPlaneWhiskbroomScan with identity boresight and zero offset matches MultiLineWhiskbroomScan."""
    altitude_km = 830.0
    lines_per_scan = 4
    fp = _fp_scan(lines_per_scan=lines_per_scan, altitude_km=altitude_km)
    ref = MultiLineWhiskbroomScan(
        pixels_per_scan=20,
        scan_angle=55.0,
        scan_rate=1.5,
        pixel_dwell_time=0.001,
        lines_per_scan=lines_per_scan,
        along_track_step=1.0 / altitude_km,
    )
    # FocalPlaneWhiskbroomScan uses exact arctan2; MultiLineWhiskbroomScan uses the
    # small-angle approximation tan(θ)≈θ.  Tolerance covers that ~nrad difference.
    np.testing.assert_allclose(fp.along_track_angles(), ref.along_track_angles(), atol=1e-7)
    np.testing.assert_allclose(fp.cross_track_angles(), ref.cross_track_angles(), atol=1e-10)


def test_focal_plane_det_position_y_shifts_along_track():
    """det_position y-offset shifts each row's along-track angle by the correct arctan amount."""
    altitude_km = 830.0
    y_offset_mm = 5.0
    lines_per_scan = 4
    fp_base = _fp_scan(lines_per_scan=lines_per_scan, altitude_km=altitude_km, det_position=(0.0, 0.0))
    fp_off = _fp_scan(lines_per_scan=lines_per_scan, altitude_km=altitude_km, det_position=(0.0, y_offset_mm))

    # Compute expected angles from first principles
    rows = np.arange(lines_per_scan, dtype=float)
    y_base = ((lines_per_scan - 1) / 2.0 - rows) * 1.0          # det_space=1.0
    y_off = y_base + y_offset_mm
    expected_base = np.arctan2(y_base, altitude_km)
    expected_off = np.arctan2(y_off, altitude_km)

    np.testing.assert_allclose(fp_base.along_track_angles(), expected_base, atol=1e-12)
    np.testing.assert_allclose(fp_off.along_track_angles(), expected_off, atol=1e-12)


def test_focal_plane_accepts_effective_detector_along_track_offsets():
    """Effective detector offsets augment nominal focal-plane angles."""
    base = _fp_scan(lines_per_scan=4)
    offsets = np.array([[0.0, -0.003], [0.0, -0.001], [0.0, 0.001], [0.0, 0.003]])
    corrected = replace(base, detector_offsets_rad=offsets)

    np.testing.assert_allclose(corrected.along_track_angles(), base.along_track_angles() + offsets[:, 1])
    np.testing.assert_allclose(corrected.scan_geometry(1).fovs[1], base.scan_geometry(1).fovs[1] + offsets[:, 1:])


def test_focal_plane_accepts_effective_detector_cross_track_offsets():
    """Cross-track detector offsets are retained in the generated geometry."""
    base = _fp_scan(lines_per_scan=4)
    offsets = np.array([[-0.003, 0.0], [-0.001, 0.0], [0.001, 0.0], [0.003, 0.0]])
    corrected = replace(base, detector_offsets_rad=offsets)
    expected = base.cross_track_angles()[np.newaxis, :] + offsets[:, :1]

    np.testing.assert_allclose(corrected.scan_geometry(1).fovs[0], expected)


def test_focal_plane_accepts_polynomial_scan_angle_corrections():
    """Odd and even scan-law corrections use normalized scan position."""
    base = _fp_scan()
    coefficients = (0.0, 0.002, 0.003)
    corrected = replace(base, scan_angle_correction_coefficients_rad=coefficients)
    scan_position = np.linspace(1.0, -1.0, base.pixels_per_scan)
    expected = base.cross_track_angles() + np.polynomial.polynomial.polyval(scan_position, coefficients)

    np.testing.assert_allclose(corrected.cross_track_angles(), expected)


def test_focal_plane_accepts_detector_scan_position_slopes():
    """Detector LOS slopes vary linearly across normalized scan position."""
    base = _fp_scan(lines_per_scan=4)
    slopes = np.array([[0.001, -0.002], [0.002, -0.001], [-0.001, 0.002], [-0.002, 0.001]])
    corrected = replace(base, detector_scan_slopes_rad=slopes)
    scan_position = np.linspace(1.0, -1.0, base.pixels_per_scan)
    expected = base.scan_geometry(1).fovs + np.stack(
        [slopes[:, :1] * scan_position, slopes[:, 1:] * scan_position],
    )

    np.testing.assert_allclose(corrected.scan_geometry(1).fovs, expected)


def test_focal_plane_scan_geometry_accepts_explicit_scan_offsets():
    """Telemetry-derived scan offsets replace nominal scan-rate spacing."""
    scan = _fp_scan(lines_per_scan=2)

    geometry = scan.scan_geometry(2, scan_offsets=np.array([0.25, 2.25]))

    np.testing.assert_allclose(
        geometry._times.astype("timedelta64[ns]").astype(float)[:, 0] / 1e9,
        [0.25, 0.25, 2.25, 2.25],
    )


def test_focal_plane_scan_geometry_accepts_per_scan_los_offsets():
    """Per-scan LOS offsets can represent mirror-side geometry."""
    scan = _fp_scan(lines_per_scan=2)
    los_offsets = np.array([[0.001, -0.002], [-0.003, 0.004]])
    base = scan.scan_geometry(2).fovs.reshape(2, 2, 2, scan.pixels_per_scan)

    corrected = scan.scan_geometry(2, scan_los_offsets_rad=los_offsets).fovs.reshape(base.shape)

    np.testing.assert_allclose(corrected - base, np.broadcast_to(los_offsets.T[:, :, None, None], base.shape))


def test_focal_plane_det_position_x_shifts_cross_track_uniformly():
    """det_position x-offset shifts all cross-track angles by the same amount."""
    altitude_km = 830.0
    x_offset_mm = 3.0
    fp_base = _fp_scan(altitude_km=altitude_km, det_position=(0.0, 0.0))
    fp_off = _fp_scan(altitude_km=altitude_km, det_position=(x_offset_mm, 0.0))

    delta = fp_off.cross_track_angles() - fp_base.cross_track_angles()
    np.testing.assert_allclose(delta, delta[0], atol=1e-12,
                               err_msg="cross-track shift is not uniform across pixels")
    expected = np.arctan2(x_offset_mm, altitude_km)
    np.testing.assert_allclose(delta[0], expected, atol=1e-10,
                               err_msg="cross-track shift magnitude is incorrect")


def test_focal_plane_pure_pitch_boresight_shifts_along_track():
    """A pure pitch rotation in the boresight shifts all along-track angles by that angle."""
    pitch_rad = np.deg2rad(0.05)
    R_pitch = np.array([
        [1.0, 0.0, 0.0],
        [0.0, np.cos(pitch_rad), -np.sin(pitch_rad)],
        [0.0, np.sin(pitch_rad), np.cos(pitch_rad)],
    ])
    fp_no = _fp_scan(boresight=None)
    fp_bs = _fp_scan(boresight=R_pitch)

    delta = fp_bs.along_track_angles() - fp_no.along_track_angles()
    # Rx(+θ) rotates the nadir direction toward −y, so the apparent along-track
    # angle of the boresight shifts by −θ (backward).
    np.testing.assert_allclose(delta, -pitch_rad, atol=1e-6,
                               err_msg="pitch boresight does not shift along-track angles correctly")


def test_focal_plane_scan_geometry_shape_and_times():
    """scan_geometry produces correctly shaped fovs and times arrays."""
    n_scans, L, N = 3, 4, 20
    fp = _fp_scan(lines_per_scan=L)
    geom = fp.scan_geometry(n_scans=n_scans)
    assert geom.fovs.shape == (2, n_scans * L, N)
    assert geom._times.shape == (n_scans * L, N)
    assert geom.lines_per_scan == L


def test_focal_plane_structural_invariants_preserved():
    """Cross-track angles are identical for all rows; along-track is constant across pixels."""
    fp = _fp_scan(lines_per_scan=4, det_position=(1.5, 2.0))
    geom = fp.scan_geometry(n_scans=2)
    # Cross-track: all rows in a scan must be the same
    for row in range(1, 4):
        np.testing.assert_array_equal(geom.fovs[0, 0, :], geom.fovs[0, row, :],
                                      err_msg=f"cross-track row {row} differs from row 0")
    # Along-track: constant across pixels within each row
    along = geom.fovs[1]         # (n_scans*L, N)
    assert np.all(along == along[:, 0:1]), "along-track angles vary across pixels"


@pytest.mark.parametrize("rotation_order", ["legacy", "pitch_first"])
def test_along_track_spacing_depends_on_the_rotation_order(rotation_order):
    """Along-track pixel spacing must not depend on the cross-track scan angle.

    Before the rotation-order fix, the along-track component of the pointing
    vector was compressed by cos(scan_angle), giving ~57% of the correct value
    at 55°.  After the fix, along_track · r == -sin(alpha) regardless of theta.

    Geometry: equatorial satellite above the x-axis with northward velocity.
    This gives a clean analytical frame:
        nadir       = [-1,  0,  0]
        along_track = [ 0,  1,  0]  (northward)
        cross_track = [ 0,  0, -1]
    so the expected along-track component is exactly -sin(alpha).

    Uses the 3-D broadcast path (fovs.shape = (2, n_rows, n_pixels)) so that
    along-track angles vary per row while cross-track angles vary per pixel.
    """
    with config.set(nadir_convention="geocentric"):
        alpha = 1.0 / 830.0        # typical MERSI along-track step (rad)
        theta = np.deg2rad(55.13)  # full-swath edge scan angle

        # 2 rows x 2 pixels:
        #   row 0: no along-track offset;  row 1: alpha offset
        #   col 0: nadir (theta=0);        col 1: swath edge (theta)
        fovs = np.array([
            [[0.0, theta], [0.0, theta]],  # fovs[0]: cross-track, same per row
            [[0.0, 0.0], [alpha, alpha]],  # fovs[1]: along-track, same per col
        ])  # shape (2, 2, 2)
        geom = ScanGeometry(fovs, np.zeros((2, 2)), lines_per_scan=2)

        # Equatorial satellite with northward velocity; use same position for both rows
        # (rows are separated by microseconds — no measurable orbital movement).
        R_orbit = 7208.0  # km (altitude ~830 km)
        pos = np.array([[R_orbit, R_orbit], [0.0, 0.0], [0.0, 0.0]])
        vel = np.array([[0.0, 0.0], [7.34, 7.34], [0.0, 0.0]])  # km/s, northward

        vectors = geom.vectors(pos, vel,
                               rotation_order=rotation_order)  # (3, 4): [r0-nadir, r0-edge, r1-nadir, r1-edge]

        # For this geometry, along_track = [0, 1, 0] analytically.
        along_track = np.array([0.0, 1.0, 0.0])

        at_r0_nadir = along_track @ vectors[:, 0]  # row 0, nadir:  expect ~0
        at_r1_nadir = along_track @ vectors[:, 2]  # row 1, nadir:  expect ~-sin(alpha)
        at_r1_edge = along_track @ vectors[:, 3]  # row 1, edge:   expect ~-sin(alpha)

        np.testing.assert_allclose(at_r0_nadir, 0.0, atol=1e-6,
                                   err_msg="row-0 nadir along-track component should be ~0")
        np.testing.assert_allclose(at_r1_nadir, -np.sin(alpha), rtol=1e-5,
                                   err_msg="row-1 nadir along-track component should be -sin(alpha)")
        # This is exactly where the two orders part company: applying the pitch
        # first leaves the along-track component untouched by the sweep, while
        # applying the roll first compresses it by cos(theta) -- 57% of the value
        # at 55 degrees, which is what the later order was introduced to avoid.
        expected_edge = (-np.sin(alpha) if rotation_order == "pitch_first"
                         else -np.cos(theta) * np.sin(alpha))
        np.testing.assert_allclose(at_r1_edge, expected_edge, rtol=1e-5,
                                   err_msg=f"swath-edge along-track component, {rotation_order}")


def test_local_frame_defaults_to_the_released_nadir_convention():
    """The default must stay the historical convention so existing products reproduce.

    Released pyorbital builds the nadir as the normalised position of the
    ellipsoid subpoint of the antipode.  Archives such as the reprocessed AVHRR
    record were produced with it, and their fitted attitude corrections absorbed
    whatever it implied, so changing the default silently would move every one of
    those products.  The corrected conventions are opt-in until a major release.
    """
    from pyorbital.geoloc import _local_frame

    pos, vel = _inclined_orbit_state()

    with _expect_convention_warning(warns=True):
        default_nadir, _, _ = _local_frame(pos, vel)
    legacy_nadir, _, _ = _local_frame(pos, vel, nadir_convention="legacy")
    geocentric_nadir, _, _ = _local_frame(pos, vel, nadir_convention="geocentric")

    np.testing.assert_allclose(default_nadir, legacy_nadir, rtol=1e-12, atol=1e-12)
    # and it is genuinely a different convention, not an alias of the corrected one
    assert not np.allclose(default_nadir, geocentric_nadir, atol=1e-9)


def test_local_frame_explicit_legacy_choice_does_not_warn():
    """Asking for the legacy convention on purpose is an informed choice, not a mistake.

    The DeprecationWarning exists to catch callers who are silently relying on the
    default.  Someone reprocessing an existing archive has to pin the old
    convention deliberately, and warning at them on every call would be noise --
    especially as the suite runs with ``filterwarnings = error``.
    """
    from pyorbital.geoloc import _local_frame

    pos = np.array([[4507.0], [0.0], [4497.0]])
    vel = np.array([[-4497.0], [0.0], [4507.0]])
    vel = vel / np.sqrt((vel**2).sum()) * 7.5

    with warnings.catch_warnings():
        warnings.simplefilter("error")
        _local_frame(pos, vel, nadir_convention="legacy")


# Each nadir convention, with whether relying on it raises the deprecation.
# Parametrising over these keeps every geometry test honest about which
def test_scan_geometry_vectors_honours_the_nadir_convention():
    """``ScanGeometry.vectors`` must forward the convention, not just ``_local_frame``.

    Callers reach the geometry through the public entry points, so the choice has
    to be selectable there; otherwise the only way to opt into the corrected
    computation is to monkeypatch an underscore-private function.
    """
    from pyorbital.geoloc import _local_frame

    scan_angles = np.deg2rad(np.array([-55.0, 0.0, 55.0]))
    geometry = ScanGeometry(
        np.vstack((scan_angles, np.zeros_like(scan_angles))),
        np.array([0.0, 0.1, 0.2]),
    )
    pos, vel = _inclined_orbit_state()
    # vectors() works per pixel, so the orbit state is repeated across the scan
    pos = np.repeat(pos, scan_angles.size, axis=1)
    vel = np.repeat(vel, scan_angles.size, axis=1)

    with _expect_convention_warning(warns=True):
        defaulted = geometry.vectors(pos, vel)

    # the centre pixel is at zero scan angle, so it must lie along the nadir of
    # whichever convention was selected
    for convention in ("legacy", "geocentric"):
        selected = geometry.vectors(pos, vel, nadir_convention=convention)
        expected_nadir, _, _ = _local_frame(pos, vel, nadir_convention=convention)
        np.testing.assert_allclose(selected[:, 1], expected_nadir[:, 1], rtol=1e-9, atol=1e-9)
        if convention == "legacy":
            np.testing.assert_allclose(defaulted, selected, rtol=1e-12, atol=1e-12)
        else:
            assert not np.allclose(defaulted, selected, atol=1e-6)


def _geolocate_lonlat(tle, geometry, times, **kwargs):
    """geolocate() reduced to the lon/lat pair, to match compute_pixels' shape."""
    lon, lat, _ = geolocate(Orbital("mysatellite", line1=tle[0], line2=tle[1]),
                            geometry, times, **kwargs)
    return np.vstack([lon, lat])


def _compute_pixels_lonlat(tle, geometry, times, **kwargs):
    """compute_pixels() as ECEF positions, which move iff the convention moves."""
    return compute_pixels(tle, geometry, times, **kwargs)


@pytest.mark.parametrize("entry_point", [
    pytest.param(_compute_pixels_lonlat, id="compute_pixels"),
    pytest.param(_geolocate_lonlat, id="geolocate"),
])
def test_public_entry_points_honour_the_nadir_convention(entry_point, numba_path):
    """Every public entry point must carry the convention through to the frame.

    pygac and other downstream users reach the geometry through ``compute_pixels``,
    and ``geolocate`` is the top-level call that dispatches to several internal
    routes; the choice has to survive whichever one is taken, and leaving it
    unset has to keep giving the released answer.
    """
    tle = ("1 33591U 09005A   12345.45213434  .00000391  00000-0  24004-3 0  6113",
           "2 33591 098.8821 283.2036 0013384 242.4835 117.4960 14.11432063197875")
    scan_angles = np.deg2rad(np.array([-55.0, 0.0, 55.0]))
    geometry = ScanGeometry(
        np.vstack((scan_angles, np.zeros_like(scan_angles))),
        np.array([0.0, 0.1, 0.2]),
    )
    times = geometry.times(dt.datetime(2012, 12, 12, 4, 16, 1, 575000))

    with _expect_convention_warning(warns=True):
        defaulted = entry_point(tle, geometry, times)
    legacy = entry_point(tle, geometry, times, nadir_convention="legacy")
    geocentric = entry_point(tle, geometry, times, nadir_convention="geocentric")

    np.testing.assert_allclose(defaulted, legacy, rtol=1e-12, atol=1e-12)
    assert not np.allclose(geocentric, legacy, atol=1e-6), "the convention made no difference"


def test_nadir_convention_can_be_set_through_the_config():
    """The convention must be selectable without touching every call site.

    Downstream libraries (pygac and the readers built on it) call into the
    geolocation without forwarding a convention argument, so an archive
    reprocessing has to be able to choose one process-wide.  Setting it through
    the config is a deliberate choice, so it must not warn.
    """
    from pyorbital.config import config
    from pyorbital.geoloc import _local_frame

    pos, vel = _inclined_orbit_state()

    with config.set(nadir_convention="geocentric"), warnings.catch_warnings():
        warnings.simplefilter("error")
        configured, _, _ = _local_frame(pos, vel)

    expected, _, _ = _local_frame(pos, vel, nadir_convention="geocentric")
    np.testing.assert_allclose(configured, expected, rtol=1e-12, atol=1e-12)


def test_explicit_nadir_convention_overrides_the_config():
    """An argument at the call site beats the process-wide setting.

    Comparing conventions against reference geolocation means running both in one
    process, so the explicit form has to win over whatever the config says.
    """
    from pyorbital.config import config
    from pyorbital.geoloc import _local_frame

    pos, vel = _inclined_orbit_state()

    with config.set(nadir_convention="geocentric"):
        overridden, _, _ = _local_frame(pos, vel, nadir_convention="legacy")

    expected, _, _ = _local_frame(pos, vel, nadir_convention="legacy")
    np.testing.assert_allclose(overridden, expected, rtol=1e-12, atol=1e-12)


ROTATION_ORDER_CASES = [
    pytest.param({}, True, id="default-warns"),
    pytest.param({"rotation_order": "legacy"}, False, id="explicit-legacy"),
    pytest.param({"rotation_order": "pitch_first"}, False, id="pitch-first"),
]


def _expect_rotation_warning(warns):
    """Return a context asserting the legacy rotation-order deprecation fires, or not."""
    if warns:
        return pytest.warns(DeprecationWarning, match="legacy rotation order")
    return contextlib.nullcontext()


@pytest.mark.parametrize(("kwargs", "warns"), ROTATION_ORDER_CASES)
def test_scan_geometry_vectors_honours_the_rotation_order(kwargs, warns):
    """Roll and pitch do not commute, so the order has to be selectable.

    The cross-track fov carries the whole scan angle while pitch is a small
    attitude bias, so the two orders diverge with scan angle: nothing at nadir,
    growing to ~1.8 km at the AVHRR swath edge for a 0.16 degree pitch.  The
    released order applies roll first; commit 0abe19f swapped it.
    """
    scan_angles = np.deg2rad(np.array([-55.0, 0.0, 55.0]))
    geometry = ScanGeometry(
        np.vstack((scan_angles, np.zeros_like(scan_angles))),
        np.array([0.0, 0.1, 0.2]),
    )
    pos, vel = _inclined_orbit_state()
    pos = np.repeat(pos, scan_angles.size, axis=1)
    vel = np.repeat(vel, scan_angles.size, axis=1)
    pitch = np.deg2rad(0.16)

    with _expect_rotation_warning(warns):
        vectors = geometry.vectors(pos, vel, 0.0, pitch, nadir_convention="geocentric", **kwargs)

    reference = geometry.vectors(pos, vel, 0.0, pitch, nadir_convention="geocentric",
                                 rotation_order=kwargs.get("rotation_order", "legacy"))
    np.testing.assert_allclose(vectors, reference, rtol=1e-12, atol=1e-12)

    # the two orders must genuinely differ, and only away from nadir
    legacy = geometry.vectors(pos, vel, 0.0, pitch, nadir_convention="geocentric",
                              rotation_order="legacy")
    pitch_first = geometry.vectors(pos, vel, 0.0, pitch, nadir_convention="geocentric",
                                   rotation_order="pitch_first")
    np.testing.assert_allclose(legacy[:, 1], pitch_first[:, 1], rtol=1e-9, atol=1e-9)
    assert not np.allclose(legacy[:, 0], pitch_first[:, 0], atol=1e-9)


def test_legacy_nadir_is_not_orthogonalised():
    """The legacy convention must reproduce released pyorbital exactly.

    Released pyorbital builds the triad without re-orthogonalising the nadir
    against the velocity.  The Gram-Schmidt step added later changes the ground
    solution by up to ~2.7 km once a pitch bias is involved -- more than either
    the nadir convention or the rotation order -- so "legacy" only means
    "as released" if the orthogonalisation is skipped too.
    """
    from pyorbital.geoloc import _local_frame, subpoint, vnorm

    pos, vel = _inclined_orbit_state()

    nadir, along, _ = _local_frame(pos, vel, nadir_convention="legacy")

    expected = subpoint(-pos)
    expected = expected / vnorm(expected)
    np.testing.assert_allclose(nadir, expected, rtol=1e-12, atol=1e-12)
    # released behaviour leaves the triad slightly non-orthogonal; that is the point
    assert abs(float(np.sum(nadir * along))) > 1e-6


def test_corrected_conventions_keep_an_orthonormal_frame():
    """The corrected conventions must stay orthonormal.

    The broadcast rotation relies on nadir being perpendicular to along_track,
    and rotating about a non-orthonormal triad is not well defined, so only the
    legacy reproduction path is allowed to skip it.
    """
    from pyorbital.geoloc import _local_frame

    pos, vel = _inclined_orbit_state()

    for convention in ("geocentric", "geodetic"):
        nadir, along, cross = _local_frame(pos, vel, nadir_convention=convention)
        assert abs(float(np.sum(nadir * along))) < 1e-12, convention
        assert abs(float(np.sum(nadir * cross))) < 1e-12, convention


# The conventions that matter here are the pairing, not the product: legacy nadir
# implies the released, non-orthogonal frame, and the corrected nadir is the one
# whose rotation order is selectable.
FRAME_AND_ORDER = [
    pytest.param("legacy", "legacy", id="legacy"),
    pytest.param("geocentric", "legacy", id="geocentric-roll-first"),
    pytest.param("geocentric", "pitch_first", id="geocentric-pitch-first"),
]


@pytest.mark.parametrize(("nadir_convention", "rotation_order"), FRAME_AND_ORDER)
def test_a_multiline_geometry_matches_its_flattened_equivalent(nadir_convention, rotation_order):
    """Grouping pixels into scan lines must not change where they point.

    A 3-D geometry with per-scan orbit state and a flat one listing the same
    pixels describe identical observations, so they have to give identical
    vectors under every convention -- including the legacy frame, which is
    deliberately not orthonormal and so cannot use the simplified rotation the
    orthonormal ones allow.
    """
    scan_angles = np.deg2rad(np.linspace(-50.0, 50.0, 7))
    rows = 3
    fovs = np.empty((2, rows, scan_angles.size))
    fovs[0] = scan_angles[np.newaxis, :]
    fovs[1] = np.deg2rad(np.linspace(-0.5, 0.5, rows))[:, np.newaxis]
    times = np.repeat(np.arange(rows) * 0.25, scan_angles.size).reshape(rows, scan_angles.size)
    geometry = ScanGeometry(fovs, times, lines_per_scan=1)

    pos, vel = _inclined_orbit_state()
    pos = np.repeat(pos, rows, axis=1)
    vel = np.repeat(vel, rows, axis=1)

    kwargs = dict(nadir_convention=nadir_convention, rotation_order=rotation_order)
    grouped = geometry.vectors(pos, vel, **kwargs)

    flat = ScanGeometry(fovs.reshape(2, -1), times.reshape(-1))
    reference = flat.vectors(np.repeat(pos, scan_angles.size, axis=1),
                             np.repeat(vel, scan_angles.size, axis=1), **kwargs)

    np.testing.assert_allclose(grouped, reference, rtol=1e-10, atol=1e-10)


def test_geocentric_nadir_stays_geocentric_when_velocity_is_not_perpendicular():
    """The geocentric nadir must point at the Earth centre for a *real* orbit.

    A real orbit is never exactly circular: the J2 short-period radial
    oscillation alone gives a flight-path angle of order 1e-3 rad, so the
    velocity is not perpendicular to the position.  Orthogonalising by rotating
    the nadir would then tilt it away from the Earth centre by that angle --
    about 1.1 km on the ground at 836 km, flipping sign between the ascending
    and descending legs.  The orthogonality has to be recovered by adjusting the
    along-track axis instead, leaving the requested nadir exactly as asked.
    """
    from pyorbital.geoloc import _local_frame, vnorm

    pos = np.array([[4507.0], [1200.0], [5000.0]])
    # a velocity with a deliberate radial component, as J2 produces
    perpendicular = np.cross(np.array([0.0, -0.99, 0.14]), pos[:, 0])
    perpendicular = perpendicular / np.sqrt((perpendicular**2).sum())
    radial = (pos[:, 0] / np.sqrt((pos[:, 0] ** 2).sum())) * 1.0e-3
    vel = ((perpendicular + radial) * 7.5).reshape(3, 1)

    nadir, along_track, cross_track = _local_frame(pos, vel, nadir_convention="geocentric")

    np.testing.assert_allclose(nadir, -pos / vnorm(pos), rtol=1e-12, atol=1e-12)
    # and the frame is still orthonormal, which the rotations require
    assert abs(float(np.sum(nadir * along_track))) < 1e-12
    assert abs(float(np.sum(nadir * cross_track))) < 1e-12


def test_yaw_steering_with_a_position_for_every_pixel():
    """Yaw steering must work when the caller gives a position per pixel.

    A caller holding a time for every pixel, as an AVHRR reader does, passes
    positions of shape (3, scans * pixels) rather than one per scan. The scan
    angles are then flattened to match, and the yaw has to be flattened with
    them.
    """
    scans, pixels = 4, 3
    across = np.deg2rad(np.array([10.0, 0.0, -10.0]))
    fovs = np.tile(np.vstack((across, np.zeros(pixels)))[:, np.newaxis, :],
                   [1, scans, 1])
    instrument = ScanGeometry(fovs, np.zeros((scans, pixels)))

    position = np.tile(np.array([[7000.0], [0.0], [0.0]]), (1, scans * pixels))
    velocity = np.tile(np.array([[0.0], [7.5], [0.0]]), (1, scans * pixels))

    steered = instrument.vectors(position, velocity, yaw_steering=True,
                                 nadir_convention="geocentric")

    assert steered.shape[-1] == scans * pixels
    assert np.all(np.isfinite(steered))


def test_yaw_steering_reverses_with_the_direction_of_travel():
    """The correction is opposite on the two legs of the orbit.

    Yaw steering compensates for the ground turning beneath the spacecraft. Seen
    from a southbound pass the ground runs the other way than from a northbound
    one, so the angle has to change sign with the direction of travel.
    """
    from pyorbital.geoloc import compute_yaw_steering

    position = np.array([[7000.0], [0.0], [0.0]])
    northbound = np.array([[0.0], [1.0], [7.4]])
    southbound = np.array([[0.0], [1.0], [-7.4]])

    going_up = compute_yaw_steering(position, northbound)
    going_down = compute_yaw_steering(position, southbound)

    assert np.sign(going_up) == -np.sign(going_down)


def test_a_steered_platform_lands_its_swath_elsewhere():
    """A platform that turns to hold its swath square to the ground track sees different ground."""
    tle1 = "1 33591U 09005A   12345.45213434  .00000391  00000-0  24004-3 0  6113"
    tle2 = "2 33591 098.8821 283.2036 0013384 242.4835 117.4960 14.11432063197875"
    when = dt.datetime(2012, 12, 12, 4, 16, 1, 575000)
    swath_edge = np.array([[100, 2047]])

    with config.set(nadir_convention="geocentric"):
        straight = compute_avhrr_gcps_lonlatalt(swath_edge, 55.37, (0, 0, 0), when, (tle1, tle2))
        turned = compute_avhrr_gcps_lonlatalt(swath_edge, 55.37, (0, 0, 0), when, (tle1, tle2),
                                              yaw_steering=True)

    moved = np.hypot(turned[0][0] - straight[0][0], turned[1][0] - straight[1][0])
    assert moved > 0.3


def test_steering_squares_the_swath_to_the_ground_track():
    """Steering holds the scan square to the track the platform draws over the turning Earth.

    Without it the scan stays square to the inertial track instead, which the
    ground sees as a swath skewed by the few degrees the Earth turns beneath.
    """
    from pyproj import Geod

    tle1 = "1 33591U 09005A   12345.45213434  .00000391  00000-0  24004-3 0  6113"
    tle2 = "2 33591 098.8821 283.2036 0013384 242.4835 117.4960 14.11432063197875"
    southbound = dt.datetime(2012, 12, 12, 4, 16, 1, 575000)
    northbound = southbound + dt.timedelta(minutes=51)
    either_side_of_nadir = np.array([[100, 1004], [100, 1044]])
    earth = Geod(ellps="WGS84")
    orbit = Orbital("", line1=tle1, line2=tle2)

    def out_of_square(when, steering):
        with config.set(nadir_convention="geocentric"):
            lon, lat, _ = compute_avhrr_gcps_lonlatalt(either_side_of_nadir, 55.37, (0, 0, 0),
                                                       when, (tle1, tle2), yaw_steering=steering)
        along_the_scan, _, _ = earth.inv(lon[0], lat[0], lon[1], lat[1])
        here = orbit.get_lonlatalt(when)
        ahead = orbit.get_lonlatalt(when + dt.timedelta(seconds=10))
        along_the_track, _, _ = earth.inv(here[0], here[1], ahead[0], ahead[1])
        return abs(abs((along_the_scan - along_the_track + 180) % 360 - 180) - 90)

    for when in (southbound, northbound):
        assert out_of_square(when, True) < 1.0
        assert out_of_square(when, True) < out_of_square(when, False)


@pytest.mark.filterwarnings("ignore:estimate_time_and_attitude_deviations is deprecated")
def test_a_steered_swath_is_fitted_by_a_model_that_turns_with_it():
    """A model that turns with the swath finds the attitude planted in it, and no more."""
    tle1 = "1 33591U 09005A   12345.45213434  .00000391  00000-0  24004-3 0  6113"
    tle2 = "2 33591 098.8821 283.2036 0013384 242.4835 117.4960 14.11432063197875"
    tle = (tle1, tle2)
    when = dt.datetime(2012, 12, 12, 4, 16, 1, 575000)
    gcps = np.array([[2, 500], [1500, 700], [20, 1000], [500, 1100], [100, 2000]])
    max_scan_angle = 55.37

    planted_yaw = 0.1

    with config.set(nadir_convention="geocentric", rotation_order="pitch_first"):
        ref_lons, ref_lats, _ = compute_avhrr_gcps_lonlatalt(gcps, max_scan_angle, (0, 0, planted_yaw),
                                                             when, tle, yaw_steering=True)
        _, (_, _, yaw), _ = estimate_time_and_attitude_deviations(gcps, ref_lons, ref_lats, when, tle,
                                                                  max_scan_angle, yaw_steering=True)

    assert yaw == pytest.approx(planted_yaw, abs=1e-2)


def test_the_steering_balances_the_spin_against_the_speed_over_the_ground():
    """The subpoint crosses the ground more slowly than the platform crosses space.

    The turn holds the swath square to the track drawn on the ground, so it
    balances the ground's eastward run against the speed of the subpoint, which
    is the platform's speed shrunk by the ratio of the two radii.
    """
    from pyorbital.geoloc import OMEGA_EARTH, A, compute_yaw_steering

    height = 817.0
    speed = 7.45
    above_the_equator = np.array([[A + height], [0.0], [0.0]])
    going_north = np.array([[0.0], [0.0], [speed]])

    turn = compute_yaw_steering(above_the_equator, going_north)

    subpoint_speed = speed * A / (A + height)
    assert turn[0] == pytest.approx(np.arctan2(OMEGA_EARTH * A, subpoint_speed))


def test_the_gcp_geolocation_takes_the_nadir_convention_it_is_given():
    """The model a correction fits must stand on the same nadir as the navigation it corrects."""
    tle1 = "1 33591U 09005A   12345.45213434  .00000391  00000-0  24004-3 0  6113"
    tle2 = "2 33591 098.8821 283.2036 0013384 242.4835 117.4960 14.11432063197875"
    when = dt.datetime(2012, 12, 12, 4, 16, 1, 575000)
    across_the_swath = np.array([[100, 0], [100, 1024], [100, 2047]])

    straight_down = compute_avhrr_gcps_lonlatalt(across_the_swath, 55.37, (0, 0, 0), when,
                                                 (tle1, tle2), nadir_convention="geocentric")
    along_the_normal = compute_avhrr_gcps_lonlatalt(across_the_swath, 55.37, (0, 0, 0), when,
                                                    (tle1, tle2), nadir_convention="geodetic")

    apart = np.hypot(np.asarray(along_the_normal[0]) - np.asarray(straight_down[0]),
                     np.asarray(along_the_normal[1]) - np.asarray(straight_down[1]))
    assert apart.max() > 0.01


@pytest.mark.filterwarnings("ignore:estimate_time_and_attitude_deviations is deprecated")
def test_the_attitude_fit_stands_on_the_nadir_it_is_given():
    """A fit told which nadir the navigation used finds the attitude planted in it."""
    tle1 = "1 33591U 09005A   12345.45213434  .00000391  00000-0  24004-3 0  6113"
    tle2 = "2 33591 098.8821 283.2036 0013384 242.4835 117.4960 14.11432063197875"
    tle = (tle1, tle2)
    when = dt.datetime(2012, 12, 12, 4, 16, 1, 575000)
    gcps = np.array([[2, 500], [1500, 700], [20, 1000], [500, 1100], [100, 2000]])
    max_scan_angle = 55.37
    planted_yaw = 0.1

    with config.set(rotation_order="pitch_first"):
        ref_lons, ref_lats, _ = compute_avhrr_gcps_lonlatalt(gcps, max_scan_angle, (0, 0, planted_yaw),
                                                             when, tle, nadir_convention="geodetic")
        _, (roll, _, yaw), _ = estimate_time_and_attitude_deviations(gcps, ref_lons, ref_lats, when, tle,
                                                                     max_scan_angle,
                                                                     nadir_convention="geodetic")

    assert yaw == pytest.approx(planted_yaw, abs=1e-2)
    # Standing on the wrong nadir tilts the swath meridionally, which the fit takes
    # up as roll: a mismatched convention lands here at 5.6e-4, not at nothing.
    assert roll == pytest.approx(0, abs=1e-4)


@pytest.mark.filterwarnings("ignore:pyorbital is using the legacy rotation order")
class TestFittingANavigation:
    """Fit a navigation to control points whose true position is known.

    The pass is synthesised from pyorbital's own geolocation at a known offset, so
    the answer the fit should return is known independently of the fit.
    """

    TLE = ("1 33591U 09005A   12345.45213434  .00000391  00000-0  24004-3 0  6113",
           "2 33591 098.8821 283.2036 0013384 242.4835 117.4960 14.11432063197875")
    STARTED = dt.datetime(2012, 12, 12, 4, 16, 1, 575000)
    LINES = 400

    def a_pass_displaced_along_its_track(self, seconds):
        """Return control points, and where they truly are for a swath that late."""
        from pyorbital.geoloc_avhrr import compute_avhrr_gcps_lonlatalt

        gcps = np.array([[float(line), float(sample)]
                         for line in range(20, self.LINES, 40) for sample in (300, 1000, 1700)])
        lons, lats, _ = compute_avhrr_gcps_lonlatalt(
            gcps, 55.37, (0, 0, 0), self.STARTED + dt.timedelta(seconds=seconds), self.TLE,
            nadir_convention="geodetic")
        return gcps, lons, lats

    def test_the_rotation_order_reaches_the_geolocation(self):
        """The corrected rotation order has to be selectable from the top of the chain.

        pyorbital defaults to the legacy order, which its own documentation puts at up
        to 2.7 km once a pitch bias is involved. Nothing underneath can be asked for the
        corrected order unless the entry points carry the choice down.
        """
        from pyorbital.geoloc_avhrr import compute_avhrr_gcps_lonlatalt

        gcps = np.array([[float(line), float(sample)]
                         for line in range(20, self.LINES, 40) for sample in (300, 1000, 1700)])
        pitched = (0.0, 0.01, 0.0)

        legacy_lons, _, _ = compute_avhrr_gcps_lonlatalt(
            gcps, 55.37, pitched, self.STARTED, self.TLE,
            nadir_convention="geodetic", rotation_order="legacy")
        corrected_lons, _, _ = compute_avhrr_gcps_lonlatalt(
            gcps, 55.37, pitched, self.STARTED, self.TLE,
            nadir_convention="geodetic", rotation_order="pitch_first")

        assert not np.allclose(legacy_lons, corrected_lons)

    @pytest.mark.filterwarnings("ignore:estimate_time_and_attitude_deviations is deprecated")
    def test_a_fit_not_asked_for_pitch_holds_it_at_zero(self):
        """A shift along the track can be written as time or as pitch, so fit one.

        The two exchange at about 2.25 seconds per degree and only the curvature
        across the swath tells them apart, which a pass rarely constrains. A caller
        that trusts neither into the other must be able to pin the one it does not
        want, in whichever direction suits the platform.
        """
        from pyorbital.geoloc_avhrr import estimate_time_and_attitude_deviations

        gcps, lons, lats = self.a_pass_displaced_along_its_track(6.0)

        _, (_, pitch, _), _ = estimate_time_and_attitude_deviations(
            gcps, lons, lats, self.STARTED, self.TLE, 55.37,
            nadir_convention="geodetic", solve_for_pitch=False)

        assert pitch == 0.0

    @pytest.mark.filterwarnings("ignore:estimate_time_and_attitude_deviations is deprecated")
    def test_a_fit_not_asked_for_time_holds_it_at_zero(self):
        """Where the clock is known, the swath must not be slid along its track to fit."""
        from pyorbital.geoloc_avhrr import estimate_time_and_attitude_deviations

        gcps, lons, lats = self.a_pass_displaced_along_its_track(6.0)

        seconds, _, _ = estimate_time_and_attitude_deviations(
            gcps, lons, lats, self.STARTED, self.TLE, 55.37,
            nadir_convention="geodetic", solve_for_time=False)

        assert seconds == 0.0


def test_the_fit_in_metres_points_to_its_successor():
    """The fit in metres is superseded, and a caller must be told where to go.

    It weighs each miss by its footprint and lets a few bad matches drag the rest;
    :func:`fit_navigation` judges misses in swath pixels, robustly, and says how far
    its answer can be trusted.
    """
    tle = ("1 33591U 09005A   12345.45213434  .00000391  00000-0  24004-3 0  6113",
           "2 33591 098.8821 283.2036 0013384 242.4835 117.4960 14.11432063197875")
    t = dt.datetime(2012, 12, 12, 4, 16, 1, 575000)
    gcps = np.array([[2, 500], [1500, 700], [20, 1000], [500, 1100], [100, 2000]])
    ref_lons, ref_lats, _ = compute_avhrr_gcps_lonlatalt(gcps, 55.37, (0, 0, 0), t, tle,
                                                         nadir_convention="geodetic")

    with pytest.warns(DeprecationWarning, match="fit_navigation"):
        estimate_time_and_attitude_deviations(gcps, ref_lons, ref_lats, t, tle, 55.37,
                                              nadir_convention="geodetic", rotation_order="pitch_first")

@pytest.mark.filterwarnings("ignore:pyorbital is using the legacy rotation order")
class TestMissesInSwathPixels:
    """Report how far each control point lands from its reference, in the swath's own pixels.

    The matching measures displacements in swath pixels, and its precision is roughly a
    fixed fraction of a pixel wherever in the swath it looks. A pixel is about a kilometre
    on the ground at nadir and several towards the edge, so a miss in metres says as much
    about where the point sits in the swath as about how well it was matched.
    """

    TLE = ("1 33591U 09005A   12345.45213434  .00000391  00000-0  24004-3 0  6113",
           "2 33591 098.8821 283.2036 0013384 242.4835 117.4960 14.11432063197875")
    STARTED = dt.datetime(2012, 12, 12, 4, 16, 1, 575000)
    GCPS = np.array([[float(line), float(sample)]
                     for line in (20, 400, 800) for sample in (100, 1024, 1950)])

    def references_displaced_by(self, lines, samples):
        """Return where the control points truly are, if the swath shows them *lines* and *samples* off."""
        lons, lats, _ = compute_avhrr_gcps_lonlatalt(
            self.GCPS + np.array([lines, samples]), 55.37, (0, 0, 0), self.STARTED, self.TLE,
            nadir_convention="geodetic")
        return lons, lats

    @pytest.mark.parametrize(("lines", "samples"), [(0.0, 1.0), (1.0, 0.0), (0.5, -0.5)])
    def test_a_miss_is_counted_in_pixels_wherever_it_lands(self, lines, samples):
        """The same miss in pixels reads the same at nadir and at the swath edge."""
        from pyorbital.geoloc_avhrr import compute_gcp_misses_in_pixels

        misses = compute_gcp_misses_in_pixels(
            (0, 0, 0, 0), self.GCPS, self.STARTED, self.TLE, 55.37,
            self.references_displaced_by(lines, samples), nadir_convention="geodetic")

        np.testing.assert_allclose(misses, np.tile([-lines, -samples], (len(self.GCPS), 1)), atol=2e-2)

    def test_a_point_that_cannot_be_placed_keeps_its_row(self):
        """Misses are stored next to the gcps they belong to, so none may be dropped silently."""
        from pyorbital.geoloc_avhrr import compute_gcp_misses_in_pixels

        gcps = self.GCPS.copy()
        gcps[4] = np.nan

        misses = compute_gcp_misses_in_pixels(
            (0, 0, 0, 0), gcps, self.STARTED, self.TLE, 55.37,
            self.references_displaced_by(0.0, 1.0), nadir_convention="geodetic")

        assert misses.shape == (len(gcps), 2)
        assert np.all(np.isnan(misses[4]))
        assert np.all(np.isfinite(np.delete(misses, 4, axis=0)))


class TestJudgingWhatAFitLeft:
    """Tell how far the trustworthy control points ended up, and how much of it is navigation.

    What a fit leaves of a good point's miss is the matcher's own noise, which differs
    from point to point, plus what the navigation still gets wrong, which varies
    smoothly across the swath. Bad matches are neither, and must not count as either.
    """

    GCPS = np.array([[float(line), float(sample)]
                     for line in np.linspace(0, 1200, 20) for sample in np.linspace(60, 1990, 15)])

    def test_bad_matches_are_set_aside_before_the_spread_is_quoted(self):
        """Ten mismatches among three hundred must not decide how good the rest look."""
        from pyorbital.geoloc_avhrr import judge_what_a_fit_left

        rng = np.random.default_rng(0)
        misses = rng.normal(0.0, 0.3, self.GCPS.shape)
        bad = rng.choice(len(self.GCPS), 10, replace=False)
        misses[bad] += [[12.0, -15.0]] * 10

        judged = judge_what_a_fit_left(self.GCPS, misses)

        # the ten, and at most one good point that happened to stray as far
        assert 10 <= judged.mismatches <= 11
        np.testing.assert_allclose(judged.trusted_rms, 0.3, rtol=0.15)

    def test_navigation_left_wrong_shows_as_a_smooth_part(self):
        """A miss that grows across the swath is navigation the fit did not remove, not noise."""
        from pyorbital.geoloc_avhrr import judge_what_a_fit_left

        rng = np.random.default_rng(1)
        across = (self.GCPS[:, 1] - 1024.0) / 1024.0
        drift = np.column_stack([np.zeros(len(self.GCPS)), 1.2 * across])
        misses = drift + rng.normal(0.0, 0.3, self.GCPS.shape)

        judged = judge_what_a_fit_left(self.GCPS, misses)

        assert judged.systematic_rms[1] == pytest.approx(np.sqrt(np.mean(drift[:, 1] ** 2)), rel=0.1)
        assert judged.systematic_rms[0] < 0.1

    def test_noise_alone_leaves_almost_no_smooth_part(self):
        """Matching noise is not navigation error, however large it is."""
        from pyorbital.geoloc_avhrr import judge_what_a_fit_left

        misses = np.random.default_rng(2).normal(0.0, 1.5, self.GCPS.shape)

        judged = judge_what_a_fit_left(self.GCPS, misses)

        np.testing.assert_allclose(judged.trusted_rms, 1.5, rtol=0.15)
        assert np.all(np.asarray(judged.systematic_rms) < 0.3)

    def test_points_that_could_not_be_placed_are_left_out(self):
        """A NaN row is no point at all, and is counted as neither good nor bad."""
        from pyorbital.geoloc_avhrr import judge_what_a_fit_left

        misses = np.random.default_rng(3).normal(0.0, 0.3, self.GCPS.shape)
        misses[5] = np.nan

        judged = judge_what_a_fit_left(self.GCPS, misses)

        assert judged.mismatches <= 1
        assert np.all(np.isfinite(judged.trusted_rms))

class TestTellingNoiseFromNavigation:
    """Tell the matcher's noise from the navigation error in what a fit left.

    Two control points near each other see the same navigation error, so the difference
    of their misses is the matcher's noise alone. Closer than the matching window, they
    share pixels and would share noise too, so only pairs beyond it count.
    """

    GCPS = TestJudgingWhatAFitLeft.GCPS

    def test_the_noise_is_measured_where_the_navigation_is_right(self):
        """With nothing but noise left, the noise is all there is, and the navigation error is next to nothing."""
        from pyorbital.geoloc_avhrr import tell_noise_from_navigation

        misses = np.random.default_rng(10).normal(0.0, 0.4, self.GCPS.shape)

        told = tell_noise_from_navigation(self.GCPS, misses, closest=48)

        np.testing.assert_allclose(told.matching_noise, 0.4, rtol=0.15)
        assert np.all(np.asarray(told.navigation_error) < 0.2)

    def test_a_navigation_error_across_the_swath_is_told_from_the_noise(self):
        """A bow across the scan is navigation left wrong, at the size it has, whatever the noise on top."""
        from pyorbital.geoloc_avhrr import tell_noise_from_navigation

        across = (self.GCPS[:, 1] - 1024.0) / 1024.0
        bow = np.column_stack([0.3 * np.ones(len(self.GCPS)), 0.6 - 1.2 * across ** 2])
        misses = bow + np.random.default_rng(11).normal(0.0, 0.4, self.GCPS.shape)

        told = tell_noise_from_navigation(self.GCPS, misses, closest=48)

        np.testing.assert_allclose(told.matching_noise, 0.4, rtol=0.2)
        np.testing.assert_allclose(told.navigation_error, np.sqrt(np.mean(bow ** 2, axis=0)), rtol=0.25)

    def test_neighbours_sharing_a_window_do_not_hide_the_noise(self):
        """A point matched again a few pixels off repeats its own noise, and says nothing about it."""
        from pyorbital.geoloc_avhrr import tell_noise_from_navigation

        misses = np.random.default_rng(12).normal(0.0, 0.4, self.GCPS.shape)
        twins = np.vstack([self.GCPS, self.GCPS + [5.0, 5.0]])

        told = tell_noise_from_navigation(twins, np.vstack([misses, misses]), closest=48)

        np.testing.assert_allclose(told.matching_noise, 0.4, rtol=0.15)

    def test_mismatches_do_not_count_as_noise(self):
        """Ten bad matches among three hundred are set aside, as when the fit is judged."""
        from pyorbital.geoloc_avhrr import tell_noise_from_navigation

        rng = np.random.default_rng(13)
        misses = rng.normal(0.0, 0.4, self.GCPS.shape)
        misses[rng.choice(len(self.GCPS), 10, replace=False)] += [12.0, -15.0]

        told = tell_noise_from_navigation(self.GCPS, misses, closest=48)

        np.testing.assert_allclose(told.matching_noise, 0.4, rtol=0.15)
        assert np.all(np.asarray(told.navigation_error) < 0.2)

    def test_too_few_neighbours_say_nothing(self):
        """Points too far apart to pair up give no measure of the noise, rather than a made-up one."""
        from pyorbital.geoloc_avhrr import tell_noise_from_navigation

        lonely = np.array([[0.0, 0.0], [0.0, 1000.0], [1000.0, 0.0], [1000.0, 1000.0], [500.0, 500.0]])

        told = tell_noise_from_navigation(lonely, np.full(lonely.shape, 0.3), closest=48)

        assert told.pairs == 0
        assert np.all(np.isnan(told.matching_noise))
        assert np.all(np.isnan(told.navigation_error))

    def test_noise_larger_than_the_spread_leaves_no_navigation_error(self):
        """Neighbours that disagree more than the misses spread leave nothing to the navigation, not a NaN."""
        from pyorbital.geoloc_avhrr import tell_noise_from_navigation

        lines, samples = np.meshgrid(np.arange(20), np.arange(15), indexing="ij")
        checkered = 0.4 * (-1.0) ** (lines + samples).ravel()
        misses = np.column_stack([checkered, checkered])

        told = tell_noise_from_navigation(self.GCPS, misses, closest=48)

        assert np.all(np.asarray(told.matching_noise) > 0.4)
        assert told.navigation_error == (0.0, 0.0)


@pytest.mark.filterwarnings("ignore:pyorbital is using the legacy rotation order")
class TestFittingInSwathPixels:
    """Fit a navigation to control points, judging each miss in the pixels it was measured in.

    The pass is synthesised from pyorbital's own geolocation with a known time offset
    and yaw, and its references displaced in swath pixels where a test needs them to be,
    so the answer the fit should return is known independently of the fit.
    """

    TLE = ("1 33591U 09005A   12345.45213434  .00000391  00000-0  24004-3 0  6113",
           "2 33591 098.8821 283.2036 0013384 242.4835 117.4960 14.11432063197875")
    STARTED = dt.datetime(2012, 12, 12, 4, 16, 1, 575000)
    LATE_BY = 0.51
    YAWED_BY = 0.01
    GCPS = np.array([[float(line), float(sample)]
                     for line in range(20, 1200, 100) for sample in (100, 500, 1024, 1500, 1950)])

    def references(self, displaced_by=None):
        """Return where the gcps truly are, moved in swath pixels by *displaced_by* if given."""
        seen_at = self.GCPS if displaced_by is None else self.GCPS + displaced_by
        lons, lats, _ = compute_avhrr_gcps_lonlatalt(
            seen_at, 55.37, (0, 0, self.YAWED_BY), self.STARTED + dt.timedelta(seconds=self.LATE_BY),
            self.TLE, nadir_convention="geodetic")
        return lons, lats

    def fit(self, refs, **kwargs):
        """Fit a navigation to the gcps against *refs*."""
        from pyorbital.geoloc_avhrr import fit_navigation

        return fit_navigation(self.GCPS, *refs, self.STARTED, self.TLE, 55.37,
                              nadir_convention="geodetic", **kwargs)

    def test_the_planted_navigation_is_recovered(self):
        """On a pass the model describes exactly, the fit lands on the truth and nothing is left over."""
        fit = self.fit(self.references())

        assert fit.time_offset == pytest.approx(self.LATE_BY, abs=1e-3)
        assert fit.attitude[2] == pytest.approx(self.YAWED_BY, abs=1e-4)
        assert fit.misses.shape == (len(self.GCPS), 2)
        np.testing.assert_allclose(fit.misses, 0.0, atol=1e-2)

    def test_the_fit_says_in_the_log_what_it_found_and_what_it_left(self, caplog):
        """A run log has to show how well the navigation fitted, not only the file it wrote.

        The fit in metres logged the distances it left; its successor says the same in the
        units it fits in, with how many points it stood on and what it changed.
        """
        import logging

        misses = np.zeros_like(self.GCPS)
        misses[:, 1] = np.tile([0.5, -0.5], len(self.GCPS) // 2)

        with caplog.at_level(logging.DEBUG, logger="pyorbital.geoloc_avhrr"):
            self.fit(self.references(displaced_by=misses), solve_for_pitch=False)

        import re
        said = re.search(r"Fitted (\d+) control points: time offset ([-\d.]+) s.*"
                         r"rms ([-\d.]+) lines, ([-\d.]+) samples", caplog.text)
        assert said, caplog.text
        assert int(said[1]) == len(self.GCPS)
        assert float(said[2]) == pytest.approx(self.LATE_BY, abs=0.01)
        assert float(said[3]) == pytest.approx(0.0, abs=0.02)
        assert float(said[4]) == pytest.approx(0.5, abs=0.02)
        # and how much of it is the navigation rather than the matching
        judged = re.search(r"(\d+) mismatches; trusted rms ([-\d.]+) lines, ([-\d.]+) samples; "
                           r"smooth part ([-\d.]+) lines, ([-\d.]+) samples", caplog.text)
        assert judged, caplog.text
        assert int(judged[1]) == 0
        assert float(judged[3]) == pytest.approx(0.5, abs=0.02)
        assert float(judged[5]) < 0.1

    def where_the_points_truly_stand(self, heights):
        """Return the true positions of points seen where the planted navigation puts them, at *heights*.

        Built by plain geometry, not by the fit's own shortcut: each true point is where the
        line from the satellite to the ellipsoid point it was seen at reaches its height.
        """
        from pyproj import Transformer

        from pyorbital.orbital import Orbital

        to_cartesian = Transformer.from_crs("EPSG:4979", "EPSG:4978", always_xy=True)
        to_geodetic = Transformer.from_crs("EPSG:4978", "EPSG:4979", always_xy=True)
        late = self.STARTED + dt.timedelta(seconds=self.LATE_BY)
        seen_lons, seen_lats = self.references()
        orbit = Orbital("noaa", line1=self.TLE[0], line2=self.TLE[1])
        lons, lats = [], []
        for (line, sample), lon, lat, height in zip(self.GCPS, seen_lons, seen_lats, heights):
            when = late + dt.timedelta(seconds=line / 6 + sample * 25e-6)
            sat = np.array(to_cartesian.transform(*orbit.get_lonlatalt(when)[:2], orbit.get_lonlatalt(when)[2] * 1e3))
            ground = np.array(to_cartesian.transform(lon, lat, 0.0))
            low, high = 0.0, 1.0
            for _ in range(60):
                middle = (low + high) / 2
                if to_geodetic.transform(*(ground + middle * (sat - ground)))[2] < height:
                    low = middle
                else:
                    high = middle
            true_lon, true_lat, _ = to_geodetic.transform(*(ground + low * (sat - ground)))
            lons.append(true_lon)
            lats.append(true_lat)
        return np.array(lons), np.array(lats)

    def test_a_fit_told_the_heights_finds_the_navigation_the_terrain_hid(self):
        """A mountain is seen away from nadir of where it stands; told its height, the fit allows for it.

        Without the heights, the fit takes the terrain's displacement for navigation error
        and tilts the whole pass to meet it; with them, it finds what was planted and leaves
        nothing behind.
        """
        from pyorbital.geoloc_avhrr import fit_navigation

        heights = 4000.0 * (self.GCPS[:, 1] - 60.0) / 1900.0
        true_lons, true_lats = self.where_the_points_truly_stand(heights)

        def fit(**kwargs):
            return fit_navigation(self.GCPS, true_lons, true_lats, self.STARTED, self.TLE, 55.37,
                                  nadir_convention="geodetic", solve_for_pitch=False, **kwargs)

        told = fit(heights=heights)
        blind = fit()

        assert told.attitude[2] == pytest.approx(self.YAWED_BY, abs=1e-4)
        assert told.time_offset == pytest.approx(self.LATE_BY, abs=1e-2)
        assert np.sqrt(np.nanmean(told.misses ** 2)) < 0.05
        assert np.sqrt(np.nanmean(blind.misses ** 2)) > 0.3

    def a_pass(self, late_by=0.0, attitude=(0.0, 0.0, 0.0), **geometry):
        """Return where the gcps truly are on a pass *late_by* seconds late and so turned."""
        geometry.setdefault("nadir_convention", "geodetic")
        lons, lats, _ = compute_avhrr_gcps_lonlatalt(
            self.GCPS, 55.37, attitude, self.STARTED + dt.timedelta(seconds=late_by), self.TLE, **geometry)
        return lons, lats

    def test_a_time_beyond_the_search_is_found_when_the_fit_is_told_where_to_look(self):
        """The coarse match's shift centres the time search, which otherwise reaches seven seconds."""
        fit = self.fit(self.a_pass(late_by=25.0), time_offset_guess=24.0, solve_for_pitch=False)

        assert fit.time_offset == pytest.approx(25.0, abs=1e-2)

    def test_a_time_offset_resting_on_its_bound_is_refused(self):
        """A time the data cannot pin down would be paid for elsewhere, so it is refused instead."""
        with pytest.raises(RuntimeError, match="did not settle"):
            self.fit(self.a_pass(late_by=25.0), solve_for_pitch=False)

    def test_a_trusted_clock_is_held_and_the_attitude_fitted_alone(self):
        """Where the clock is known, the swath must not be slid along its track to fit."""
        fit = self.fit(self.a_pass(attitude=(0.0, 0.0, self.YAWED_BY)), solve_for_time=False)

        assert fit.time_offset == 0.0
        assert fit.attitude[2] == pytest.approx(self.YAWED_BY, abs=1e-4)

    def test_a_fit_not_asked_for_pitch_holds_it_at_zero(self):
        """Time and pitch say the same thing along the track, so the one not wanted is pinned."""
        fit = self.fit(self.a_pass(late_by=self.LATE_BY), solve_for_pitch=False)

        assert fit.attitude[1] == 0.0
        assert fit.time_offset == pytest.approx(self.LATE_BY, abs=1e-3)

    def test_a_steered_swath_is_fitted_by_a_model_that_turns_with_it(self):
        """A model that turns with the swath finds the attitude planted in it, and no more."""
        fit = self.fit(self.a_pass(attitude=(0.0, 0.0, self.YAWED_BY), yaw_steering=True),
                       yaw_steering=True, solve_for_time=False)

        np.testing.assert_allclose(fit.attitude, (0.0, 0.0, self.YAWED_BY), atol=1e-4)

    def test_the_fit_stands_on_the_nadir_it_is_given(self):
        """Standing on the wrong nadir tilts the swath, and the fit takes that up as roll."""
        refs = self.a_pass(attitude=(0.0, 0.0, self.YAWED_BY))
        from pyorbital.geoloc_avhrr import fit_navigation

        right = fit_navigation(self.GCPS, *refs, self.STARTED, self.TLE, 55.37,
                               nadir_convention="geodetic", solve_for_time=False)
        wrong = fit_navigation(self.GCPS, *refs, self.STARTED, self.TLE, 55.37,
                               nadir_convention="geocentric", solve_for_time=False)

        assert right.attitude[0] == pytest.approx(0.0, abs=1e-5)
        assert abs(wrong.attitude[0]) > 1e-4

    def test_the_distance_left_on_the_ground_is_kept_too(self):
        """Products already quote the leftover distance in metres; the fit still has to supply it."""
        rng = np.random.default_rng(3)
        displaced = np.zeros_like(self.GCPS)
        displaced[:, 1] = rng.normal(0.0, 0.3, len(self.GCPS))
        displaced[7] = np.nan

        fit = self.fit(self.references(displaced_by=displaced))

        from pyorbital.geoloc_avhrr import compute_gcp_distances_to_reference_lonlats
        settled = (fit.time_offset / 1e3, *fit.attitude)
        kept = np.delete(np.arange(len(self.GCPS)), 7)
        expected = compute_gcp_distances_to_reference_lonlats(
            settled, self.GCPS[kept], self.STARTED, self.TLE, 55.37,
            tuple(ref[kept] for ref in self.references(displaced_by=displaced)),
            nadir_convention="geodetic")
        assert fit.distances.shape == (len(self.GCPS),)
        assert np.isnan(fit.distances[7])
        np.testing.assert_allclose(fit.distances[kept], expected, rtol=1e-6)

    def test_a_few_bad_matches_do_not_drag_the_good_ones(self):
        """Two matches fifteen samples out must not move a fit that fifty-eight others agree on.

        Squared misses let each point pull in proportion to how far out it is, so a pair
        of confident mismatches -- a cloud edge, a coast repeated inside the search --
        would push every good point half a pixel off to meet them part way.
        """
        bad = [3, 41]
        displaced = np.zeros_like(self.GCPS)
        displaced[bad] = [0.0, 15.0]

        fit = self.fit(self.references(displaced_by=displaced))

        # plain least squares lands 0.17 s off here; a convex robust loss still feels the
        # bad pair at a capped strength, so it is held to a fifth of a line, not to zero
        assert fit.time_offset == pytest.approx(self.LATE_BY, abs=3e-2)
        np.testing.assert_allclose(np.delete(fit.misses, bad, axis=0), 0.0, atol=5e-2)
        np.testing.assert_allclose(fit.misses[bad], [[0.0, -15.0]] * 2, atol=0.5)

    def test_the_reported_uncertainty_matches_the_scatter_noise_causes(self):
        """A fit says how far to trust it, and the figure has to be right, not merely present.

        Forty passes are drawn with a third of a pixel of matching noise. The spread of
        what they fit is the uncertainty a single pass really carries, and the one each
        pass reports from its own misses has to agree with it.
        """
        rng = np.random.default_rng(0)
        fits = [self.fit(self.references(displaced_by=rng.normal(0.0, 0.3, self.GCPS.shape)))
                for _ in range(40)]

        found = np.array([[fit.time_offset, *fit.attitude] for fit in fits])
        reported = np.median([np.sqrt(np.diag(fit.covariance)) for fit in fits], axis=0)

        np.testing.assert_allclose(reported, found.std(axis=0), rtol=0.35)

    def test_a_held_parameter_carries_no_uncertainty(self):
        """Holding the pitch at zero asserts it; reporting a spread for it would claim a measurement."""
        rng = np.random.default_rng(1)

        fit = self.fit(self.references(displaced_by=rng.normal(0.0, 0.3, self.GCPS.shape)),
                       solve_for_pitch=False)

        assert np.all(fit.covariance[2] == 0.0)
        assert np.all(fit.covariance[:, 2] == 0.0)
        assert np.all(np.diag(fit.covariance)[[0, 1, 3]] > 0.0)

    def test_time_and_pitch_are_reported_as_trading_against_each_other(self):
        """A pass rarely tells a late swath from a pitched one, and the fit has to say so.

        The two exchange at about 2.25 seconds per degree; only the curvature across the
        swath separates them. Their correlation is what tells a caller whether the split
        it was handed means anything.
        """
        rng = np.random.default_rng(2)

        fit = self.fit(self.references(displaced_by=rng.normal(0.0, 0.3, self.GCPS.shape)))

        assert abs(fit.correlation[0, 2]) > 0.99
        np.testing.assert_allclose(np.diag(fit.correlation), 1.0)

    def test_the_fit_records_the_conventions_it_actually_used(self):
        """A product has to say what it was fitted with, including what the config filled in.

        Refitting a pass later, with a richer model, is only comparable if every choice
        the first fit made can be reproduced; a convention left to the config would
        otherwise be recorded as nothing at all.
        """
        from pyorbital.geoloc_avhrr import fit_navigation

        with config.set(nadir_convention="geocentric", rotation_order="pitch_first"):
            fit = fit_navigation(self.GCPS, *self.references(), self.STARTED, self.TLE, 55.37,
                                 solve_for_pitch=False)

        assert fit.settings == {
            "solve_for_time": True,
            "solve_for_pitch": False,
            "time_offset_guess": 0.0,
            "yaw_steering": False,
            "nadir_convention": "geocentric",
            "rotation_order": "pitch_first",
            "max_scan_angle": 55.37,
            "loss": "soft_l1",
            "loss_scale": 1.0,
            "residual_units": "swath pixels (lines, samples)",
            "terrain_heights": False,
        }


def test_metimage_scan_geometry_shape():
    """Test that metimage produces 24 lines per scan over the full 3144-pixel swath."""
    from pyorbital.geoloc_instrument_definitions import metimage

    geom = metimage(3)

    assert geom.fovs.shape == (2, 3 * 24, 3144)
    assert geom.lines_per_scan == 24


def test_metimage_swath_spans_the_earth_view():
    """Check that the METimage swath edges are at the documented +-54 degrees."""
    from pyorbital.geoloc_instrument_definitions import metimage_edge_geom

    geom = metimage_edge_geom(1)

    cross_track = np.rad2deg(geom.fovs[0, 0, :])
    # pixel 1 is the furthest point from nadir on the left of the ground track
    assert cross_track[0] > 0
    np.testing.assert_allclose(cross_track, [53.9828, -53.9828], atol=1e-4)
    # the 108 degree Earth view is the edge-to-edge extent of the 3144 pixels
    edge_to_edge = cross_track[0] - cross_track[-1] + 108.0 / 3144
    np.testing.assert_allclose(edge_to_edge, 108.0, atol=1e-9)


def test_metimage_sampling_step_matches_the_ifov():
    """The 3144 samples over 108 degrees must come out at the documented 0.6 mrad IFOV."""
    from pyorbital.geoloc_instrument_definitions import METIMAGE_SCAN

    cross_track = METIMAGE_SCAN.cross_track_angles()
    steps = np.diff(cross_track)

    np.testing.assert_allclose(np.abs(steps), 6.0e-4, rtol=1e-2)
    # the pixels are square, so the detector rows are spaced by the same angle
    np.testing.assert_allclose(METIMAGE_SCAN.along_track_step, np.abs(steps), rtol=1e-9)


def test_metimage_scan_times_cover_the_earth_view_fraction():
    """The Earth view takes 108/360 of the 1.729 s revolution at constant scan rate."""
    from pyorbital.geoloc_instrument_definitions import METIMAGE_SCAN, metimage

    geom = metimage(2)
    first_scan = geom._times[:24, :]

    sweep = (first_scan[0, -1] - first_scan[0, 0]) / np.timedelta64(1, "s")
    np.testing.assert_allclose(sweep, 1.729 * 108.0 / 360.0, rtol=1e-3)
    # consecutive scans are one full revolution apart
    second_scan_start = geom._times[24, 0]
    np.testing.assert_allclose(
        (second_scan_start - first_scan[0, 0]) / np.timedelta64(1, "s"),
        METIMAGE_SCAN.scan_rate, rtol=1e-9)


@pytest.mark.parametrize("kwargs", NADIR_CONVENTION_CASES)
def test_metimage_geolocates_a_swath(kwargs):
    """Check that a METimage swath lands on the ground with the expected width."""
    from pyorbital.geoloc import compute_pixels, get_lonlatalt
    from pyorbital.geoloc_instrument_definitions import metimage_edge_geom

    tle1 = "1 33591U 09005A   21355.91138073  .00000074  00000+0  65091-4 0  9998"
    tle2 = "2 33591  99.1688  21.1338 0013414 329.8936  30.1462 14.12516400663123"
    t = dt.datetime(2021, 12, 21, 12, 0, 0)

    sgeom = metimage_edge_geom(3)
    s_times = sgeom.times(t)
    with config.set(rotation_order="legacy"):
        pixels = compute_pixels((tle1, tle2), sgeom, s_times, **kwargs)
    lons, lats, alts = get_lonlatalt(pixels, s_times)

    assert lons.shape == (3 * 24 * 2,)
    assert np.all(np.isfinite(lons))
    np.testing.assert_allclose(alts, 0.0, atol=1e-6)

    # the swath edges of the first line, some 1400 km either side of the track
    left, right = _earth_centred_vector(lons[0], lats[0]), _earth_centred_vector(lons[1], lats[1])
    width = np.linalg.norm(left - right)
    assert 2700 < width < 2900


def _earth_centred_vector(lon, lat):
    """Get the WGS84 cartesian position of a point on the ellipsoid, in km."""
    lon, lat = np.deg2rad(lon), np.deg2rad(lat)
    a, f = 6378.137, 1 / 298.257223563
    e2 = f * (2 - f)
    prime_vertical = a / np.sqrt(1 - e2 * np.sin(lat) ** 2)
    return np.array([prime_vertical * np.cos(lat) * np.cos(lon),
                     prime_vertical * np.cos(lat) * np.sin(lon),
                     prime_vertical * (1 - e2) * np.sin(lat)])
