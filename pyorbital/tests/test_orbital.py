"""Test the geoloc orbital."""

import datetime as dt
import unittest
import warnings
from unittest import mock

import numpy as np
import pytest

from pyorbital import orbital

eps_deg = 10e-3


class Test(unittest.TestCase):
    """Basic test class for unittesting the pyorbital.orbital class."""

    def test_get_orbit_number(self):
        """Testing getting the orbitnumber from the TLEs."""
        sat = orbital.Orbital("NPP",
                              line1="1 37849U 11061A   12017.90990040 "
                                    "-.00000112  00000-0 -32693-4 0   772",
                              line2="2 37849  98.7026 317.8811 0001845  "
                                    "92.4533 267.6830 14.19582686 11574")
        dobj = dt.datetime(2012, 1, 18, 8, 4, 19)
        orbnum = sat.get_orbit_number(dobj)
        assert orbnum == 1163

    def test_sublonlat(self):
        """Test getting the sub-satellite position."""
        sat = orbital.Orbital("ISS (ZARYA)",
                              line1="1 25544U 98067A   03097.78853147  "
                                    ".00021906  00000-0  28403-3 0  8652",
                              line2="2 25544  51.6361  13.7980 0004256  "
                                    "35.6671  59.2566 15.58778559250029")
        d = dt.datetime(2003, 3, 23, 0, 3, 22)
        lon, lat, alt = sat.get_lonlatalt(d)
        expected_lon = -68.199894472013213
        expected_lat = 23.159747677881075
        expected_alt = 392.01741432336377
        assert np.abs(lon - expected_lon) < eps_deg, "Calculation of sublon failed"
        assert np.abs(lat - expected_lat) < eps_deg, "Calculation of sublat failed"
        assert np.abs(alt - expected_alt) < 1e-6, "Calculation of altitude failed"

    def test_sublonlat_altitude_is_geodetic_on_wgs84(self):
        """The altitude is the WGS84 ellipsoidal height of the kilometer position.

        Converting the propagated position to geodetic coordinates entirely in
        WGS84 (equatorial radius A, flattening F) must reproduce get_lonlatalt.
        Scaling the position by the WGS72 radius XKMPER and the altitude by A
        instead inflates the altitude by A / XKMPER - 1, about 2 m for this orbit.
        """
        sat = orbital.Orbital("ISS (ZARYA)",
                              line1="1 25544U 98067A   03097.78853147  "
                                    ".00021906  00000-0  28403-3 0  8652",
                              line2="2 25544  51.6361  13.7980 0004256  "
                                    "35.6671  59.2566 15.58778559250029")
        times = [dt.datetime(2003, 3, 23, 0, 3, 22) + dt.timedelta(minutes=m) for m in range(0, 90, 10)]
        for d in times:
            _, _, alt = sat.get_lonlatalt(d)
            (x, y, z), _ = sat.get_position(d, normalize=False)
            r = np.hypot(x, y)
            e2 = orbital.F * (2 - orbital.F)
            phi = np.arctan2(z, r)
            for _ in range(50):
                n = orbital.A / np.sqrt(1 - e2 * np.sin(phi) ** 2)
                phi = np.arctan2(z + n * e2 * np.sin(phi), r)
            n = orbital.A / np.sqrt(1 - e2 * np.sin(phi) ** 2)
            expected_alt = r / np.cos(phi) - n
            assert abs(alt - expected_alt) < 1e-9, d
            inflated = expected_alt + (orbital.A / orbital.XKMPER - 1) * np.hypot(r, z)
            assert abs(alt - inflated) > 1e-3, d

    def test_observer_look(self):
        """Test getting the observer look angles."""
        sat = orbital.Orbital("ISS (ZARYA)",
                              line1="1 25544U 98067A   03097.78853147  "
                                    ".00021906  00000-0  28403-3 0  8652",
                              line2="2 25544  51.6361  13.7980 0004256  "
                                    "35.6671  59.2566 15.58778559250029")
        d = dt.datetime(2003, 3, 23, 0, 3, 22)
        az, el = sat.get_observer_look(d, -84.39733, 33.775867, 0)
        expected_az = 122.45169655331965
        expected_el = 1.9800219611255456
        assert np.abs(az - expected_az) < eps_deg, "Calculation of azimut failed"
        assert np.abs(el - expected_el) < eps_deg, "Calculation of elevation failed"

    def test_orbit_num_an(self):
        """Test getting orbit number - ascending node."""
        sat = orbital.Orbital("METOP-A",
                              line1="1 29499U 06044A   11254.96536486  "
                                    ".00000092  00000-0  62081-4 0  5221",
                              line2="2 29499  98.6804 312.6735 0001758 "
                                    "111.9178 248.2152 14.21501774254058")
        d = dt.datetime(2011, 9, 14, 5, 30)
        assert sat.get_orbit_number(d) == 25437

    def test_orbit_num_non_an(self):
        """Test getting orbit number - not ascending node."""
        sat = orbital.Orbital("METOP-A",
                              line1="1 29499U 06044A   13060.48822809  "
                                    ".00000017  00000-0  27793-4 0  9819",
                              line2="2 29499  98.6639 121.6164 0001449  "
                                    "71.9056  43.3132 14.21510544330271")
        dt = np.timedelta64(98, "m")
        assert sat.get_orbit_number(sat.tle.epoch + dt) == 33028

    def test_orbit_num_equator(self):
        """Test getting orbit numbers when being around equator."""
        sat = orbital.Orbital("SUOMI NPP",
                              line1="1 37849U 11061A   13061.24611272  "
                                    ".00000048  00000-0  43679-4 0  4334",
                              line2="2 37849  98.7444   1.0588 0001264  "
                                    "63.8791 102.8546 14.19528338 69643")
        t1 = dt.datetime(2013, 3, 2, 22, 2, 25)
        t2 = dt.datetime(2013, 3, 2, 22, 2, 26)
        on1 = sat.get_orbit_number(t1)
        on2 = sat.get_orbit_number(t2)
        assert on1 == 6973
        assert on2 == 6974
        pos1, vel1 = sat.get_position(t1, normalize=False)
        pos2, vel2 = sat.get_position(t2, normalize=False)
        del vel1, vel2
        assert pos1[2] < 0
        assert pos2[2] > 0

    def test_orbit_number_consistent_with_ascending_node(self):
        """The orbit number must change exactly at the ascending node (#69)."""
        sat = orbital.Orbital("sat",
                              line1="1 44370U 19037F   20001.32119615  "
                                    ".00004603  00000-0  11727-3 0  9993",
                              line2="2 44370  45.0162 334.0694 0014940 "
                                    "280.2831  79.6372 15.40966114 28640")
        for days in (3, 9, 100):
            an_time = sat.get_last_an_time(sat.tle.epoch + np.timedelta64(days, "D"))
            orbit = sat.get_orbit_number(an_time)
            assert sat.get_orbit_number(an_time, as_float=True) == orbit
            assert sat.get_orbit_number(an_time - np.timedelta64(1, "us")) == orbit - 1
            for seconds in range(-30, 31):
                utc_time = an_time + np.timedelta64(seconds, "s")
                z_km = sat.get_position(utc_time, normalize=False)[0][2]
                expected = orbit if z_km >= 0 else orbit - 1
                assert sat.get_orbit_number(utc_time) == expected, (days, seconds, z_km)

    def test_get_next_passes_apogee(self):
        """Regression test #22."""
        line1 = "1 24793U 97020B   18065.48735489  " \
                ".00000075  00000-0  19863-4 0  9994"
        line2 = "2 24793  86.3994 209.3241 0002020  " \
                "89.8714 270.2713 14.34246429 90794"

        orb = orbital.Orbital("IRIDIUM 7 [+]", line1=line1, line2=line2)
        d = dt.datetime(2018, 3, 7, 3, 30, 15)
        res = orb.get_next_passes(d, 1, 170.556, -43.368, 0.5, horizon=40)
        assert abs(res[0][2] - dt.datetime(2018, 3, 7, 3, 48, 13, 178439)) < dt.timedelta(seconds=0.01)

    def test_get_next_passes_ending_in_final_minute(self):
        """Include complete passes that end in the last minute of the search."""
        line1 = "1 06251U 62025E   06176.82412014  .00008885  00000-0  12808-3 0  3985"
        line2 = "2 06251  58.0579  54.0425 0030035 139.1568 221.1854 15.56387291  6774"
        orb = orbital.Orbital("DELTA 1 DEB", line1=line1, line2=line2)
        start = dt.datetime(2006, 6, 25, 19, 25, 26, 449438)

        res = orb.get_next_passes(start, 1, 0.0, 45.0, 0.0)

        assert len(res) == 1
        rise, fall, maximum = res[0]
        assert abs(rise - dt.datetime(2006, 6, 25, 20, 17, 12, 116017)) < dt.timedelta(seconds=0.01)
        assert abs(fall - dt.datetime(2006, 6, 25, 20, 24, 56, 449438)) < dt.timedelta(seconds=0.01)
        assert start < rise < maximum < fall < start + dt.timedelta(hours=1)
        assert res == orb.get_next_passes(start, 2, 0.0, 45.0, 0.0)
        assert orb.get_next_passes(start - dt.timedelta(minutes=1), 1, 0.0, 45.0, 0.0) == []

    def test_get_next_passes_tricky(self):
        """Check issue #34 for reference."""
        line1 = "1 43125U 18004Q   18251.42128650 " \
            "+.00001666 +00000-0 +73564-4 0  9991"

        line2 = "2 43125 097.5269 314.3317 0010735 "\
            "157.6344 202.5362 15.23132245036381"

        orb = orbital.Orbital("LEMUR-2-BROWNCOW", line1=line1, line2=line2)
        d = dt.datetime(2018, 9, 8)

        res = orb.get_next_passes(d, 72, -8.174163, 51.953319, 0.05, horizon=5)

        assert abs(res[0][2] - dt.datetime(2018, 9, 8, 9, 5, 46, 375248)) < dt.timedelta(seconds=0.01)
        assert abs(res[-1][2] - dt.datetime(2018, 9, 10, 22, 15, 3, 143469)) < dt.timedelta(seconds=0.01)

        assert len(res) == 15

    def test_get_next_passes_issue_22(self):
        """Check that max."""
        line1 = "1 28654U 05018A   21083.16603416  .00000102  00000-0  79268-4 0  9999"
        line2 = "2 28654  99.0035 147.6583 0014816 159.4931 200.6838 14.12591533816498"

        orb = orbital.Orbital("NOAA 18", line1=line1, line2=line2)
        t = dt.datetime(2021, 3, 9, 22)
        next_passes = orb.get_next_passes(t, 1, -15.6335, 27.762, 0.)
        rise, fall, max_elevation = next_passes[0]
        assert rise < max_elevation < fall

    @mock.patch("pyorbital.orbital.Orbital.get_lonlatalt")
    def test_utc2local(self, get_lonlatalt):
        """Test converting UTC to local time."""
        get_lonlatalt.return_value = -45, None, None
        sat = orbital.Orbital("METOP-A",
                              line1="1 29499U 06044A   13060.48822809  "
                                    ".00000017  00000-0  27793-4 0  9819",
                              line2="2 29499  98.6639 121.6164 0001449  "
                                    "71.9056  43.3132 14.21510544330271")
        assert sat.utc2local(dt.datetime(2009, 7, 1, 12)) == dt.datetime(2009, 7, 1, 9)

    @mock.patch("pyorbital.orbital.Orbital.utc2local")
    @mock.patch("pyorbital.orbital.Orbital.get_orbit_number")
    def test_get_equatorial_crossing_time(self, get_orbit_number, utc2local):
        """Test get the equatorial crossing time."""
        def get_orbit_number_patched(utc_time, **kwargs):
            utc_time = np.datetime64(utc_time)
            diff = (utc_time - np.datetime64("2009-07-01 12:38:12")) / np.timedelta64(7200, "s")
            return 1234 + diff

        get_orbit_number.side_effect = get_orbit_number_patched
        utc2local.return_value = "local_time"
        sat = orbital.Orbital("METOP-A",
                              line1="1 29499U 06044A   13060.48822809  "
                                    ".00000017  00000-0  27793-4 0  9819",
                              line2="2 29499  98.6639 121.6164 0001449  "
                                    "71.9056  43.3132 14.21510544330271")

        # Ascending node
        res = sat.get_equatorial_crossing_time(tstart=dt.datetime(2009, 7, 1, 12),
                                               tend=dt.datetime(2009, 7, 1, 13))
        exp = dt.datetime(2009, 7, 1, 12, 38, 12)
        assert res - exp < dt.timedelta(seconds=0.01)

        # Descending node
        res = sat.get_equatorial_crossing_time(tstart=dt.datetime(2009, 7, 1, 12),
                                               tend=dt.datetime(2009, 7, 1, 14, 0),
                                               node="descending")
        exp = dt.datetime(2009, 7, 1, 13, 38, 12)
        assert res - exp < dt.timedelta(seconds=0.01)

        # Conversion to local time
        res = sat.get_equatorial_crossing_time(tstart=dt.datetime(2009, 7, 1, 12),
                                               tend=dt.datetime(2009, 7, 1, 14),
                                               local_time=True)
        assert res == "local_time"


class TestGetObserverLook(unittest.TestCase):
    """Test the get_observer_look function."""

    def setUp(self):
        """Set up the test environment."""
        self.t = dt.datetime(2018, 1, 1, 0, 0, 0)
        self.sat_lon = np.array([[-89.5, -89.4, -89.5, -89.4],
                                 [-89.3, -89.2, -89.3, -89.2]])
        self.sat_lat = np.array([[45.5, 45.4, 45.5, 45.4],
                                 [45.3, 40.2, 45.3, 40.2]])
        self.sat_alt = 35786 * np.ones((2, 4))
        self.lon = np.array([[-85.5, -85.4, -89.5, -99.4],
                             [-85.3, -89.2, -89.3, -79.2]])
        self.lat = np.array([[40.5, 40.4, 65.5, 45.4],
                             [40.3, 40.2, 25.3, 40.2]])
        self.alt = np.zeros((2, 4))
        self.exp_azi = np.array([[331.00275902, 330.95954165, 180, 86.435411],
                                 [330.91642994, 180, 0, 273.232073]])
        self.exp_elev = np.array([[83.18070976, 83.17788976, 66.548467, 81.735221],
                                  [83.17507167, 90, 66.559906, 81.010018]])

    def test_basic_numpy(self):
        """Test with numpy array inputs."""
        from pyorbital import orbital
        azi, elev = orbital.get_observer_look(self.sat_lon, self.sat_lat,
                                              self.sat_alt, self.t,
                                              self.lon, self.lat, self.alt)
        np.testing.assert_allclose(azi, self.exp_azi)
        np.testing.assert_allclose(elev, self.exp_elev)

    def test_basic_dask(self):
        """Test with dask array inputs."""
        import dask.array as da

        from pyorbital import orbital
        sat_lon = da.from_array(self.sat_lon, chunks=2)
        sat_lat = da.from_array(self.sat_lat, chunks=2)
        sat_alt = da.from_array(self.sat_alt, chunks=2)
        lon = da.from_array(self.lon, chunks=2)
        lat = da.from_array(self.lat, chunks=2)
        alt = da.from_array(self.alt, chunks=2)
        azi, elev = orbital.get_observer_look(sat_lon, sat_lat,
                                              sat_alt, self.t,
                                              lon, lat, alt)
        np.testing.assert_allclose(azi.compute(), self.exp_azi)
        np.testing.assert_allclose(elev.compute(), self.exp_elev)

    def test_xarray_with_numpy(self):
        """Test with xarray DataArray with numpy array as inputs."""
        import xarray as xr

        from pyorbital import orbital

        def _xarr_conv(input_array):
            return xr.DataArray(input_array)
        sat_lon = _xarr_conv(self.sat_lon)
        sat_lat = _xarr_conv(self.sat_lat)
        sat_alt = _xarr_conv(self.sat_alt)
        lon = _xarr_conv(self.lon)
        lat = _xarr_conv(self.lat)
        alt = _xarr_conv(self.alt)
        azi, elev = orbital.get_observer_look(sat_lon, sat_lat,
                                              sat_alt, self.t,
                                              lon, lat, alt)
        np.testing.assert_allclose(azi.data, self.exp_azi)
        np.testing.assert_allclose(elev.data, self.exp_elev)

    def test_xarray_with_dask(self):
        """Test with xarray DataArray with dask array as inputs."""
        import dask.array as da
        import xarray as xr

        from pyorbital import orbital

        def _xarr_conv(input_array):
            return xr.DataArray(da.from_array(input_array, chunks=2))
        sat_lon = _xarr_conv(self.sat_lon)
        sat_lat = _xarr_conv(self.sat_lat)
        sat_alt = _xarr_conv(self.sat_alt)
        lon = _xarr_conv(self.lon)
        lat = _xarr_conv(self.lat)
        alt = _xarr_conv(self.alt)
        azi, elev = orbital.get_observer_look(sat_lon, sat_lat,
                                              sat_alt, self.t,
                                              lon, lat, alt)
        np.testing.assert_allclose(azi.data.compute(), self.exp_azi)
        np.testing.assert_allclose(elev.data.compute(), self.exp_elev)

    def test_scalar(self):
        """Test with scalar inputs."""
        from pyorbital.orbital import get_observer_look
        (azi, elev) = get_observer_look(0, 0, 30_000_000, self.t, 0, 0, 0)
        np.testing.assert_allclose(elev, 90)


class TestGetObserverLookNadir(unittest.TestCase):
    """Test the get_observer_look function when satellite is at nadir."""

    def setUp(self):
        """Set up for test observer at nadir.

        Note that rounding error differs between array types.
        With 1000 elements a test gives:
          1 error for basic numpy
          41 errors for basic dask
          63 errors for xarray with dask
          2 error for xarray with numpy
        """
        rng = np.random.RandomState(125)
        self.t = dt.datetime(2018, 1, 1, 0, 0, 0)
        self.sat_lon = 360 * rng.rand(100) - 180
        self.sat_lat = 180 * rng.rand(100) - 90
        self.sat_alt = rng.rand(100) + 850
        self.lon = self.sat_lon  # + 10E-17
        self.lat = self.sat_lat  # + 10E-17
        self.alt = np.zeros((100))
        self.exp_elev = np.zeros((100)) + 90

    def test_basic_numpy(self):
        """Test with numpy array inputs."""
        from pyorbital import orbital
        azi, elev = orbital.get_observer_look(self.sat_lon, self.sat_lat,
                                              self.sat_alt, self.t,
                                              self.lon, self.lat, self.alt)
        assert np.sum(np.isnan(azi)) == 0
        assert not np.isnan(azi).any()
        np.testing.assert_allclose(elev, self.exp_elev)

    def test_basic_dask(self):
        """Test with dask array inputs."""
        import dask.array as da

        from pyorbital import orbital
        sat_lon = da.from_array(self.sat_lon, chunks=2)
        sat_lat = da.from_array(self.sat_lat, chunks=2)
        sat_alt = da.from_array(self.sat_alt, chunks=2)
        lon = da.from_array(self.lon, chunks=2)
        lat = da.from_array(self.lat, chunks=2)
        alt = da.from_array(self.alt, chunks=2)
        azi, elev = orbital.get_observer_look(sat_lon, sat_lat,
                                              sat_alt, self.t,
                                              lon, lat, alt)
        assert np.sum(np.isnan(azi)) == 0
        assert not np.isnan(azi).any()
        np.testing.assert_allclose(elev.compute(), self.exp_elev)

    def test_xarray_with_numpy(self):
        """Test with xarray DataArray with numpy array as inputs."""
        import xarray as xr

        from pyorbital import orbital

        def _xarr_conv(input_array):
            return xr.DataArray(input_array)
        sat_lon = _xarr_conv(self.sat_lon)
        sat_lat = _xarr_conv(self.sat_lat)
        sat_alt = _xarr_conv(self.sat_alt)
        lon = _xarr_conv(self.lon)
        lat = _xarr_conv(self.lat)
        alt = _xarr_conv(self.alt)
        azi, elev = orbital.get_observer_look(sat_lon, sat_lat,
                                              sat_alt, self.t,
                                              lon, lat, alt)
        assert np.sum(np.isnan(azi)) == 0
        assert not np.isnan(azi).any()
        np.testing.assert_allclose(elev.data, self.exp_elev)

    def test_xarray_with_dask(self):
        """Test with xarray DataArray with dask array as inputs."""
        import dask.array as da
        import xarray as xr

        from pyorbital import orbital

        def _xarr_conv(input_array):
            return xr.DataArray(da.from_array(input_array, chunks=2))
        sat_lon = _xarr_conv(self.sat_lon)
        sat_lat = _xarr_conv(self.sat_lat)
        sat_alt = _xarr_conv(self.sat_alt)
        lon = _xarr_conv(self.lon)
        lat = _xarr_conv(self.lat)
        alt = _xarr_conv(self.alt)
        azi, elev = orbital.get_observer_look(sat_lon, sat_lat,
                                              sat_alt, self.t,
                                              lon, lat, alt)
        assert np.sum(np.isnan(azi)) == 0
        assert not np.isnan(azi).any()
        np.testing.assert_allclose(elev.data.compute(), self.exp_elev)


class TestRegressions(unittest.TestCase):
    """Test regressions."""

    def test_63(self):
        """Check that no runtimewarning is raised, #63."""
        import warnings

        from pyorbital.orbital import Orbital
        warnings.filterwarnings("error")
        orb = Orbital("Suomi-NPP",
                      line1="1 37849U 11061A   19292.84582509  .00000011  00000-0  25668-4 0  9997",
                      line2="2 37849  98.7092 229.3263 0000715  98.5313 290.6262 14.19554485413345")
        orb.get_next_passes(dt.datetime(2019, 10, 21, 16, 0, 0), 12, 123.29736, -13.93763, 0)
        warnings.filterwarnings("default")


@pytest.fixture
def noaa_20():
    """Orbital for NOAA-20, from a TLE of the 24th of June 2024."""
    from pyorbital.orbital import Orbital
    return Orbital("NOAA-20",
                   line1="1 43013U 17073A   24176.73674251  .00000000  00000+0  11066-3 0 00014",
                   line2="2 43013  98.7060 114.5340 0001454 139.3958 190.7541 14.19599847341971")


# An observer in Copenhagen: longitude and latitude in degrees, altitude in km.
OBSERVER = (12.4143, 55.9065, 0.02)


def elevations_astride(orb, time, lon, lat, alt):
    """Get the elevation of *orb* ten seconds before and ten seconds after *time*."""
    a_moment = dt.timedelta(seconds=10)
    return (orb.get_observer_look(time - a_moment, lon, lat, alt)[1],
            orb.get_observer_look(time + a_moment, lon, lat, alt)[1])


@pytest.mark.parametrize("dtime",
                         [dt.datetime(2024, 6, 25, 11, 0, 18),
                          dt.datetime(2024, 6, 25, 11, 5, 0, 0, dt.timezone.utc),
                          np.datetime64("2024-06-25T11:10:00.000000")
                          ]
                         )
def test_get_last_an_time_scalar_input(dtime, noaa_20):
    """Test getting the time of the last ascending node - input time is a scalar."""
    expected = np.datetime64("2024-06-25T10:44:18.234375")
    result = noaa_20.get_last_an_time(dtime)
    assert abs(expected - result) < np.timedelta64(1, "s")


@pytest.mark.parametrize("dtime",
                         [dt.datetime(2024, 6, 25, 11, 5, 0, 0, dt.timezone(dt.timedelta(hours=1))),
                          ]
                         )
def test_get_last_an_time_wrong_input(dtime, noaa_20):
    """Test getting the time of the last ascending node - wrong input."""
    expected = "UTC time expected! Parsing a timezone aware datetime object requires it to be UTC!"
    with pytest.raises(ValueError, match=expected):
        _ = noaa_20.get_last_an_time(dtime)


def test_a_circular_orbit_can_be_propagated():
    """An orbit of no eccentricity at all is a real orbit, not a bad element set.

    Its distance from the centre of the Earth stays nearly constant, varying
    only by the short period wobble the equatorial bulge imposes.
    """
    from pyorbital.orbital import Orbital
    orb = Orbital(
        "CIRCULAR",
        line1="1 43013U 06001A   24176.00000000  .00000000  00000+0  00000+0 0  9996",
        line2="2 43013  98.7060 114.5340 0000000 139.3958 190.7541 14.19599847    14")

    times = orb.tle.epoch + np.arange(0, 101) * np.timedelta64(60, "s")
    position, _ = orb.get_position(times, normalize=False)

    radius = np.sqrt((np.asarray(position) ** 2).sum(axis=0))
    assert radius.max() - radius.min() < 20.0
    np.testing.assert_allclose(radius.mean(), 7205.0, atol=20.0)


def test_get_last_dn_time_is_a_descending_node(noaa_20):
    """The last descending node is a time when the satellite crosses the equator southbound."""
    result = noaa_20.get_last_dn_time(dt.datetime(2024, 6, 25, 11, 0, 18))

    (_, _, pos_z), (_, _, vel_z) = noaa_20.get_position(result, normalize=False)
    assert abs(pos_z) < 1
    assert vel_z < 0


@pytest.mark.parametrize(("method", "heading"), [("get_last_an_time", 1), ("get_last_dn_time", -1)])
def test_last_node_time_is_the_first_microsecond_past_the_equator(noaa_20, method, heading):
    """The node time is where the satellite changes hemisphere, wherever the search started."""
    get_last_node_time = getattr(noaa_20, method)
    node_time = get_last_node_time(np.datetime64("2024-06-25T11:00:18.000000"))

    def z_position(utc_time):
        return noaa_20.get_position(utc_time, normalize=False)[0][2]

    assert z_position(node_time) * heading >= 0
    assert z_position(node_time - np.timedelta64(1, "us")) * heading < 0
    for milliseconds in (0, 1, 50, 100, 1000, 60000, 1800000):
        assert get_last_node_time(node_time + np.timedelta64(milliseconds, "ms")) == node_time


# Numpy does its arithmetic on times in whole numbers of their unit, so searching
# for a node in a unit as coarse as these used to go on forever.
@pytest.mark.parametrize("unit", ["D", "h", "m", "s", "ms", "ns"])
@pytest.mark.parametrize("method", ["get_last_an_time", "get_last_dn_time", "get_orbit_number"])
def test_node_search_does_not_depend_on_the_time_unit(noaa_20, method, unit):
    """The same time gives the same answer whatever numpy unit it is expressed in."""
    utc_time = np.datetime64("2024-06-25T11:10:12.345").astype(f"datetime64[{unit}]")

    result = getattr(noaa_20, method)(utc_time)

    assert result == getattr(noaa_20, method)(utc_time.astype("datetime64[us]"))


def test_equatorial_crossing_time_accepts_times_in_seconds(noaa_20):
    """The crossing time can be searched for between times of one second precision."""
    tstart = np.datetime64("2024-06-25T10:00:00")
    tend = np.datetime64("2024-06-25T11:00:00")

    result = noaa_20.get_equatorial_crossing_time(tstart, tend, rtol=1e-12)

    assert abs(np.datetime64(result) - noaa_20.get_last_an_time(tend)) < np.timedelta64(10, "ms")


def test_orbit_number_does_not_depend_on_earlier_calls():
    """Asking about another time first must not change the orbit number near a node."""
    # At this time the satellite is 0.2 km south of the equator, heading north.
    utc_time = np.datetime64("2020-01-02T07:02:44.843923")
    minute = np.timedelta64(1, "m")

    for other_time in (utc_time - minute, utc_time + minute):
        sat = orbital.Orbital("sat",
                              line1="1 44370U 19037F   20001.32119615  "
                                    ".00004603  00000-0  11727-3 0  9993",
                              line2="2 44370  45.0162 334.0694 0014940 "
                                    "280.2831  79.6372 15.40966114 28640")
        sat.get_orbit_number(other_time)
        assert sat.get_orbit_number(utc_time) == 2878


def test_orbit_number_of_a_nearly_equatorial_orbit():
    """A satellite that hardly leaves the equatorial plane still has an orbit number."""
    sat = orbital.Orbital("GEO",
                          line1="1 28626U 05008A   06176.46683397 -.00000205  00000-0  10000-3 0  2190",
                          line2="2 28626   0.0019 286.9433 0000335  13.7918  55.6504  1.00270176  4891")
    an_time = sat.get_last_an_time(sat.tle.epoch + np.timedelta64(2, "D"))

    orbit = sat.get_orbit_number(an_time)

    assert sat.get_orbit_number(an_time, as_float=True) == orbit
    assert orbit < sat.get_orbit_number(an_time + np.timedelta64(6, "h"), as_float=True) < orbit + 1
    # The satellite is geostationary, so it completes one orbit a day. Its nodes
    # are unevenly spaced, so allow for one orbit more or less.
    orbit_after_ten_days = sat.get_orbit_number(sat.tle.epoch + np.timedelta64(10, "D"))
    assert abs(orbit_after_ten_days - (sat.tle.orbit + 10)) <= 1


def test_find_aos_is_the_satellite_rising_through_the_horizon(noaa_20):
    """Acquisition of signal is when the satellite comes up over the horizon."""
    # 11:00 falls in the middle of a pass, so the answer is the pass after
    # this one, not the horizon crossing this one already made at 10:53.
    utc_time = dt.datetime(2024, 6, 25, 11, 0)

    aos = noaa_20.find_aos(utc_time, *OBSERVER)

    before, after = elevations_astride(noaa_20, aos, *OBSERVER)
    assert before < 0 < after
    assert aos > utc_time


def test_find_aol_ends_the_pass_already_under_way(noaa_20):
    """Loss of signal is the next time the satellite sets, which may end the current pass."""
    # The satellite is already up at 11:00, so it sets before it next rises.
    utc_time = dt.datetime(2024, 6, 25, 11, 0)

    aol = noaa_20.find_aol(utc_time, *OBSERVER)

    before, after = elevations_astride(noaa_20, aol, *OBSERVER)
    assert before > 0 > after
    assert utc_time < aol < noaa_20.find_aos(utc_time, *OBSERVER)


def test_find_aos_says_so_when_the_satellite_never_rises_that_far(noaa_20):
    """A horizon the satellite never clears is reported, not left to an IndexError."""
    # The horizon asked for belongs in the message; its exact prose does not.
    with pytest.raises(ValueError, match="85"):
        noaa_20.find_aos(dt.datetime(2024, 6, 25, 11, 0), *OBSERVER, horizon=85)


def test_find_aol_says_so_when_the_satellite_never_sets_that_far(noaa_20):
    """A horizon the satellite never sets below is reported, not returned as a silent None."""
    with pytest.raises(ValueError, match="85"):
        noaa_20.find_aol(dt.datetime(2024, 6, 25, 11, 0), *OBSERVER, horizon=85)

NOAA_20 = ("1 43013U 17073A   24176.73674251  .00000000  00000+0  11066-3 0 00014",
           "2 43013  98.7060 114.5340 0001454 139.3958 190.7541 14.19599847341971")

def _noaa_20():
    return orbital.Orbital("NOAA-20", line1=NOAA_20[0], line2=NOAA_20[1])


def test_satellite_overhead_is_ninety_degrees_up():
    """An observer under the satellite sees it at the zenith.

    There the ratio the elevation is taken from is one, and rounding can put it
    a hair above, which is outside the domain of the arc sine. The answer is
    ninety degrees, not a nan.
    """
    orb = _noaa_20()

    for minutes in range(120):
        time = dt.datetime(2024, 6, 25, 11, 5) + dt.timedelta(minutes=minutes)
        sub_lon, sub_lat, _ = orb.get_lonlatalt(time)

        with warnings.catch_warnings():
            warnings.simplefilter("error")
            _, elevation = orb.get_observer_look(time, float(sub_lon), float(sub_lat), 0.0)

        np.testing.assert_allclose(float(elevation), 90.0, atol=1e-5)


def test_the_method_answers_as_the_function_does():
    """Both ways of asking give the same angles, including due east and west.

    They were written twice and drifted apart, which is what issue #44 reports.
    """
    orb = _noaa_20()

    for minutes in range(0, 240, 7):
        time = dt.datetime(2024, 6, 25, 11, 5) + dt.timedelta(minutes=minutes)
        sat_lon, sat_lat, sat_alt = orb.get_lonlatalt(time)

        for east_west_offset in (-40.0, -10.0, 10.0, 40.0):
            lon = float(sat_lon) + east_west_offset
            lat = float(sat_lat)

            from_method = orb.get_observer_look(time, lon, lat, 0.0)
            from_function = orbital.get_observer_look(sat_lon, sat_lat, sat_alt,
                                                      time, lon, lat, 0.0)

            np.testing.assert_allclose(from_method, from_function, atol=1e-3)


# The propagator gives the same answer either way; numpy may evaluate a sine
# over an array with different instructions than over a single number, and the
# two can differ in the last bit. See the same note in test_aiaa.py.
AT_ONCE_TOLERANCE = 1e-9  # km


def _deep_space_orbital(satellite, line1, line2):
    from pyorbital.orbital import Orbital
    return Orbital(satellite, line1=line1, line2=line2)


RESONANT_DEEP_SPACE = (
    "1 08195U 75081A   06176.33215444  .00000099  00000-0  11873-3 0   813",
    "2 08195  64.1586 279.0717 6877146 264.7651  20.2257  2.00491383225656")


NON_RESONANT_DEEP_SPACE = (
    "1 23177U 94040C   06175.45752052  .00000386  00000-0  76590-3 0    95",
    "2 23177   7.0496 179.8238 7258491 296.0482   8.3061  2.25906668 97438")


def test_resonant_deep_space_propagates_several_times_like_one_at_a_time():
    """A resonant orbit gives the same answer for many times at once as for each alone."""
    orb = _deep_space_orbital("MOLNIYA 2-14", *RESONANT_DEEP_SPACE)
    times = orb.tle.epoch + np.array([0, 720, 1440, 2000], dtype="timedelta64[m]")

    together = orb.get_position(times, normalize=False)
    separately = [orb.get_position(time, normalize=False) for time in times]

    np.testing.assert_allclose(together[0], np.array([p for p, _ in separately]).T,
                               rtol=0, atol=AT_ONCE_TOLERANCE)
    np.testing.assert_allclose(together[1], np.array([v for _, v in separately]).T,
                               rtol=0, atol=AT_ONCE_TOLERANCE)


def test_deep_space_propagates_several_times_like_one_at_a_time():
    """Propagating to many times at once agrees with propagating to each in turn."""
    orb = _deep_space_orbital("ARIANE", *NON_RESONANT_DEEP_SPACE)
    times = orb.tle.epoch + np.array([0, 120, 360, 720], dtype="timedelta64[m]")

    together = orb.get_position(times, normalize=False)
    separately = [orb.get_position(time, normalize=False) for time in times]

    np.testing.assert_allclose(together[0], np.array([p for p, _ in separately]).T,
                               rtol=0, atol=AT_ONCE_TOLERANCE)
    np.testing.assert_allclose(together[1], np.array([v for _, v in separately]).T,
                               rtol=0, atol=AT_ONCE_TOLERANCE)


def test_resonant_deep_space_propagates_backwards_and_forwards_at_once():
    """Times before and after the epoch may be mixed in one array."""
    orb = _deep_space_orbital("MOLNIYA 2-14", *RESONANT_DEEP_SPACE)
    times = orb.tle.epoch + np.array([-1440, -720, 0, 720, 1440], dtype="timedelta64[m]")

    together = orb.get_position(times, normalize=False)
    separately = [orb.get_position(time, normalize=False) for time in times]

    np.testing.assert_allclose(together[0], np.array([p for p, _ in separately]).T,
                               rtol=0, atol=AT_ONCE_TOLERANCE)
    np.testing.assert_allclose(together[1], np.array([v for _, v in separately]).T,
                               rtol=0, atol=AT_ONCE_TOLERANCE)


def test_resonant_deep_space_does_not_care_what_order_the_times_come_in():
    """The answer for a time does not depend on which other times are asked for.

    The resonance is followed step by step from the epoch, which would invite
    carrying the integration between calls; doing so would make the answer
    depend on the order of the calls, and it must not.
    """
    orb = _deep_space_orbital("MOLNIYA 2-14", *RESONANT_DEEP_SPACE)
    offsets = np.array([0, 2000, -1440, 720, 5000, -300], dtype="timedelta64[m]")
    times = orb.tle.epoch + offsets

    in_order = orb.get_position(times, normalize=False)
    shuffled = np.array([3, 0, 5, 1, 4, 2])
    out_of_order = orb.get_position(times[shuffled], normalize=False)
    again = orb.get_position(times, normalize=False)

    np.testing.assert_array_equal(out_of_order[0], in_order[0][:, shuffled])
    np.testing.assert_array_equal(again[0], in_order[0])
