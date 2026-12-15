"""Module for computing the orbital parameters of satellites."""

import datetime as dt
import logging
import warnings
from functools import partial

import numpy as np
from scipy import optimize

from pyorbital import astronomy, dt2np
from pyorbital._sgdp4_deep import NOT_RESONANT, DeepSpace, apply_periodics

try:
    import dask.array as da
    has_dask = True
except ImportError:
    da = None
    has_dask = False

try:
    import xarray as xr
    has_xarray = True
except ImportError:
    xr = None
    has_xarray = False

logger = logging.getLogger(__name__)

ECC_EPS = 1.0e-6  # Too low for computing further drops.
ECC_LIMIT_LOW = -1.0e-3
ECC_LIMIT_HIGH = 1.0 - ECC_EPS  # Too close to 1
ECC_ALL = 1.0e-4

EPS_COS = 1.5e-12

NR_EPS = 1.0e-12

CK2 = 5.413080e-4
CK4 = 0.62098875e-6
S0 = 78.0
XJ3 = -0.253881e-5
XKMPER = 6378.135
XMU = 398600.8  # Earth gravitational parameter, km**3/s**2, WGS-72
XMNPDA = 1440.0

# Spacetrack Report #3 prints these two as decimals rounded to nine digits.
# That is not enough: the rounding of the mean motion constant carries into the
# semi-major axis, and from there into a difference of two nearly equal
# altitudes that the atmospheric drag fit raises to the fourth power. For a
# satellite whose perigee is low enough for that fit to apply, the amplified
# error moves the position half a metre along track over a day, ten times the
# accuracy the model is verified to. Compute them instead.
SECONDS_PER_MINUTE = 60.0
XKE = SECONDS_PER_MINUTE / np.sqrt(XKMPER**3 / XMU)
QOMS2T = ((120.0 - S0) / XKMPER)**4
# MFACTOR = 7.292115E-5
AE = 1.0
SECDAY = 8.6400E4

F = 1 / 298.257223563  # Earth flattening WGS-84
A = 6378.137  # WGS84 Equatorial radius

# How far back to step when hunting for the equator crossing before a given time,
# and how precisely in time to pin that crossing down once it is bracketed.
_NODE_SEARCH_STEP = np.timedelta64(10, "m")
_NODE_TIME_RESOLUTION = np.timedelta64(1, "us")

# How far ahead to look for the next horizon crossing.
_HORIZON_SEARCH_HOURS = 24

# Precision of a computed horizon crossing, in seconds.
_CROSSING_TOLERANCE_SECONDS = 0.001


SGDP4_DEEP_NORM = 1
SGDP4_NEAR_SIMP = 2
SGDP4_NEAR_NORM = 3

KS = AE * (1.0 + S0 / XKMPER)
A3OVK2 = (-XJ3 / CK2) * AE**3


class OrbitalError(Exception):
    """Custom exception for the Orbital class."""

    pass


def get_observer_look(sat_lon, sat_lat, sat_alt, utc_time, lon, lat, alt):
    """Calculate observers look angle to a satellite.

    http://celestrak.com/columns/v02n02/

    :utc_time: Observation time (datetime object)
    :lon: Longitude of observer position on ground in degrees east
    :lat: Latitude of observer position on ground in degrees north
    :alt: Altitude above sea-level (geoid) of observer position on ground in km

    :return: (Azimuth, Elevation)
    """
    (pos_x, pos_y, pos_z), (vel_x, vel_y, vel_z) = astronomy.observer_position(
        utc_time, sat_lon, sat_lat, sat_alt)

    return get_observer_look_from_cartesian_position(utc_time, lon, lat, alt, pos_x, pos_y, pos_z)


def get_observer_look_from_cartesian_position(utc_time, lon, lat, alt, pos_x, pos_y, pos_z):
    """Calculate an observer's look angle to a satellite given in cartesian coordinates.

    The satellite is given as an earth-centered inertial position, which is what
    the propagator produces, so that a caller holding one need not turn it into
    a longitude and latitude and back again.

    :utc_time: Observation time (datetime object)
    :lon: Longitude of observer position on ground in degrees east
    :lat: Latitude of observer position on ground in degrees north
    :alt: Altitude above sea-level (geoid) of observer position on ground in km
    :pos_x, pos_y, pos_z: Satellite position in km

    :return: (Azimuth, Elevation) in degrees
    """
    (opos_x, opos_y, opos_z), (ovel_x, ovel_y, ovel_z) = \
        astronomy.observer_position(utc_time, lon, lat, alt)
    lon = np.deg2rad(lon)
    lat = np.deg2rad(lat)
    theta = (astronomy.gmst(utc_time) + lon) % (2 * np.pi)
    rx = pos_x - opos_x
    ry = pos_y - opos_y
    rz = pos_z - opos_z
    sin_lat = np.sin(lat)
    cos_lat = np.cos(lat)
    sin_theta = np.sin(theta)
    cos_theta = np.cos(theta)
    top_s = sin_lat * cos_theta * rx + \
        sin_lat * sin_theta * ry - cos_lat * rz
    top_e = -sin_theta * rx + cos_theta * ry
    top_z = cos_lat * cos_theta * rx + \
        cos_lat * sin_theta * ry + sin_lat * rz
    # Azimuth is undefined when elevation is 90 degrees, 180 (pi) will be returned.
    az_ = np.arctan2(-top_e, top_s) + np.pi
    az_ = np.mod(az_, 2 * np.pi)  # Needed on some platforms
    rg_ = np.sqrt(rx * rx + ry * ry + rz * rz)
    top_z_divided_by_rg_ = top_z / rg_
    # Due to rounding top_z can be larger than rg_ (when el_ ~ 90).
    top_z_divided_by_rg_ = top_z_divided_by_rg_.clip(max=1)
    el_ = np.arcsin(top_z_divided_by_rg_)
    return np.rad2deg(az_), np.rad2deg(el_)


class Orbital(object):
    """Class for orbital computations.

    The *satellite* parameter is the name of the satellite to work on and is
    used to retrieve the right TLE data for internet or from *tle_file* in case
    it is provided.
    """

    def __init__(self, satellite, tle_file=None, line1=None, line2=None):
        """Initialize the class."""
        from pyorbital import tlefile

        satellite = satellite.upper()
        self.satellite_name = satellite
        self.tle = tlefile.read(satellite, tle_file=tle_file,
                                line1=line1, line2=line2)
        self.orbit_elements = OrbitElements(self.tle)
        self._sgdp4 = _SGDP4(self.orbit_elements)

    def __str__(self):
        """Print the Orbital object state."""
        return self.satellite_name + " " + str(self.tle)

    def get_last_an_time(self, utc_time):
        """Calculate time of last ascending node relative to the specified time."""
        return self._get_last_node_time(utc_time, ascending=True)

    def get_last_dn_time(self, utc_time):
        """Calculate time of last descending node relative to the specified time."""
        return self._get_last_node_time(utc_time, ascending=False)

    def _get_last_node_time(self, utc_time, ascending):
        """Calculate time of the last equator crossing before the specified time.

        The satellite crosses an ascending node heading north and a descending
        node heading south. Multiplying its z coordinate by *heading* makes the
        two cases one: the product is positive after the node and negative
        before it, whichever node is asked for.
        """
        heading = 1 if ascending else -1

        # Halving the search interval truncates to the unit of the times, so a
        # coarser unit (e.g. seconds) could not get close to the crossing.
        later = np.datetime64(_get_tz_unaware_utctime(utc_time)).astype("datetime64[us]")
        earlier = later - _NODE_SEARCH_STEP
        z_later = self._z_position(later)
        z_earlier = self._z_position(earlier)

        while not (z_later * heading >= 0 and z_earlier * heading < 0):
            z_later = z_earlier
            later = earlier
            earlier = later - _NODE_SEARCH_STEP
            z_earlier = self._z_position(earlier)

        return self._pin_down_node_time(earlier, later, heading)

    def _get_next_an_time(self, utc_time):
        """Calculate time of the first ascending node after the specified time."""
        earlier = np.datetime64(_get_tz_unaware_utctime(utc_time)).astype("datetime64[us]")
        later = earlier + _NODE_SEARCH_STEP
        z_earlier = self._z_position(earlier)
        z_later = self._z_position(later)

        while not (z_later >= 0 and z_earlier < 0):
            z_earlier = z_later
            earlier = later
            later = earlier + _NODE_SEARCH_STEP
            z_later = self._z_position(later)

        return self._pin_down_node_time(earlier, later, heading=1)

    def _pin_down_node_time(self, earlier, later, heading):
        """Find the equator crossing between two times on either side of it.

        The time returned is the first whole microsecond at or after the
        crossing. A given node thus always gets the same time, wherever the
        search for it started, and the satellite has crossed the equator by then.
        """
        while later - earlier > _NODE_TIME_RESOLUTION:
            middle = later - (later - earlier) // 2
            if self._z_position(middle) * heading >= 0:
                later = middle
            else:
                earlier = middle
        return later

    def _z_position(self, utc_time):
        """Get the satellite's distance north of the equatorial plane, in km."""
        position, _ = self.get_position(utc_time, normalize=False)
        return position[2]

    def get_position(self, utc_time, normalize=True):
        """Get the cartesian position and velocity from the satellite."""
        kep = self._sgdp4.propagate(utc_time)
        pos, vel = kep2xyz(kep)

        if normalize:
            pos /= XKMPER
            vel /= XKMPER * XMNPDA / SECDAY

        return pos, vel

    def get_lonlatalt(self, utc_time):
        """Calculate sublon, sublat and altitude of satellite.

        http://celestrak.com/columns/v02n03/
        """
        (pos_x, pos_y, pos_z), (vel_x, vel_y, vel_z) = self.get_position(
            utc_time, normalize=False)

        # The geodetic conversion below is written in WGS84 Earth radii, so the
        # kilometer position is scaled by the WGS84 equatorial radius A. Scaling
        # by XKMPER instead (the WGS72 radius SGP4 propagates with) and then
        # multiplying the altitude by A inflates it by A / XKMPER - 1, about
        # 2 m for a low orbit and 13 m at geostationary altitude.
        pos_x = pos_x / A
        pos_y = pos_y / A
        pos_z = pos_z / A

        lon = ((np.arctan2(pos_y, pos_x) - astronomy.gmst(utc_time))
               % (2 * np.pi))

        lon = np.where(lon > np.pi, lon - np.pi * 2, lon)
        lon = np.where(lon <= -np.pi, lon + np.pi * 2, lon)

        r = np.sqrt(pos_x ** 2 + pos_y ** 2)
        lat = np.arctan2(pos_z, r)
        e2 = F * (2 - F)
        while True:
            lat2 = lat
            c = 1 / (np.sqrt(1 - e2 * (np.sin(lat2) ** 2)))
            lat = np.arctan2(pos_z + c * e2 * np.sin(lat2), r)
            if np.all(abs(lat - lat2) < 1e-10):
                break
        alt = r / np.cos(lat) - c
        alt *= A
        return np.rad2deg(lon), np.rad2deg(lat), alt

    def find_aos(self, utc_time, lon, lat, alt=0, horizon=0):
        """Find when the satellite next rises above the observer's horizon.

        The search runs over the next 24 hours, and raises a ValueError if
        nothing rises in that time. A pass already under way when *utc_time*
        falls inside it is not reported; the answer is the rise of the pass
        after it.

        Elevation is sampled once a minute to bracket the crossing, so a pass
        that begins and ends between two samples is not seen.
        """
        passes = self.get_next_passes(utc_time, _HORIZON_SEARCH_HOURS, lon, lat, alt, horizon=horizon)
        if not passes:
            raise self._no_crossing_found(horizon, utc_time, rising=True)
        rise_time, _, _ = passes[0]
        return rise_time

    def find_aol(self, utc_time, lon, lat, alt=0, horizon=0):
        """Find when the satellite next sets below the observer's horizon.

        The search runs over the next 24 hours, and raises a ValueError if no
        setting is found in that time. Unlike find_aos, a pass already
        under way when *utc_time* falls inside it does count: the answer is
        then the end of that pass, so the two need not describe the same one.

        Elevation is sampled once a minute to bracket the crossing, so a pass
        that begins and ends between two samples is not seen.
        """
        elevation, crossings = self._scan_elevation(utc_time, _HORIZON_SEARCH_HOURS,
                                                    lon, lat, alt, horizon)
        elevation_at = partial(self._elevation, utc_time, lon, lat, alt, horizon)
        for crossing in crossings:
            if elevation[crossing] > 0:
                minutes = _get_root(elevation_at, crossing, crossing + 1.0,
                                    tol=_CROSSING_TOLERANCE_SECONDS / 60.0)
                return utc_time + dt.timedelta(minutes=minutes)
        raise self._no_crossing_found(horizon, utc_time, rising=False)

    def _no_crossing_found(self, horizon, utc_time, rising):
        """Explain that the horizon crossing asked for is not in the searched window."""
        crossing = "rise above" if rising else "set below"
        return ValueError(f"{self.satellite_name} does not {crossing} {horizon} degrees "
                          f"for this observer within {_HORIZON_SEARCH_HOURS} hours of {utc_time}")

    def _scan_elevation(self, utc_time, hours, lon, lat, alt, horizon):
        """Sample the elevation above *horizon* once a minute, and find the horizon crossings.

        Returns the samples and the indices preceding a crossing, so crossing
        *i* lies between minute *i* and minute *i* + 1.
        """
        times = utc_time + np.array([dt.timedelta(minutes=minutes)
                                     for minutes in range(hours * 60 + 1)])
        elevation = self.get_observer_look(times, lon, lat, alt)[1] - horizon
        return elevation, np.where(np.diff(np.sign(elevation)))[0]

    def get_observer_look(self, utc_time, lon, lat, alt):
        """Calculate observers look angle to a satellite.

        See http://celestrak.com/columns/v02n02/

        utc_time: Observation time (datetime object)
        lon: Longitude of observer position on ground in degrees east
        lat: Latitude of observer position on ground in degrees north
        alt: Altitude above sea-level (geoid) of observer position on ground in km

        Return: (Azimuth, Elevation)

        """
        utc_time = dt2np(utc_time)
        (pos_x, pos_y, pos_z), (vel_x, vel_y, vel_z) = self.get_position(utc_time, normalize=False)

        return get_observer_look_from_cartesian_position(utc_time, lon, lat, alt, pos_x, pos_y, pos_z)

    def get_orbit_number(self, utc_time, tbus_style=False, as_float=False):
        """Calculate orbit number at specified time.

        The orbit number increases by one at each ascending node. Its integer
        part is estimated from the TLE revolution number and mean motion, and
        its fractional part is the fraction of time elapsed between the
        ascending nodes before and after *utc_time*. The orbit number thus
        changes exactly when the satellite crosses the equator northwards,
        consistently with its computed position.

        Args:
            utc_time: UTC time as a datetime.datetime object.
            tbus_style: If True, use TBUS-style orbit numbering (TLE orbit number + 1)
            as_float: Return a continuous orbit number as float.
        """
        utc_time = np.datetime64(utc_time)
        last_an, next_an = self._get_ascending_node_interval(utc_time)
        orbit = np.round(self._estimate_orbit_number(last_an)) + \
            (utc_time - last_an) / (next_an - last_an)
        if not as_float:
            orbit = int(orbit)

        if tbus_style:
            orbit += 1

        return orbit

    def _get_ascending_node_interval(self, utc_time):
        """Get the ascending nodes before (or at) and after *utc_time*."""
        interval = getattr(self, "_ascending_node_interval", None)
        if interval is not None and interval[0] <= utc_time < interval[1]:
            return interval

        self._ascending_node_interval = (self.get_last_an_time(utc_time),
                                         self._get_next_an_time(utc_time))
        return self._ascending_node_interval

    def _get_an_period(self):
        """Get the nodal period near the TLE epoch."""
        try:
            return self.orbit_elements.an_period
        except AttributeError:
            pass
        last_an = self.get_last_an_time(self.tle.epoch)
        pos_epoch, vel_epoch = self.get_position(self.tle.epoch,
                                                 normalize=False)
        if np.abs(pos_epoch[2]) > 1 or not vel_epoch[2] > 0:
            # Epoch not at ascending node
            self.orbit_elements.an_time = last_an
        else:
            # Epoch at ascending node (z < 1 km) and positive v_z
            self.orbit_elements.an_time = self.tle.epoch

        # Measure from one node to the next, not from the epoch: a satellite in a
        # nearly equatorial orbit can be within 1 km of the equator yet far from
        # its node.
        self.orbit_elements.an_period = last_an - \
            self.get_last_an_time(last_an - np.timedelta64(10, "m"))
        return self.orbit_elements.an_period

    def _estimate_orbit_number(self, utc_time):
        """Estimate the continuous orbit number from the TLE mean motion."""
        orbit_period = astronomy._days(self._get_an_period())
        dt = astronomy._days(utc_time - self.orbit_elements.an_time)
        return self.tle.orbit + dt / orbit_period + \
            self.tle.mean_motion_derivative * dt ** 2 + \
            self.tle.mean_motion_sec_derivative * dt ** 3

    def get_next_passes(self, utc_time, length, lon, lat, alt,
                        tol=_CROSSING_TOLERANCE_SECONDS, horizon=0):
        """Calculate passes for the next hours for a given start time and a given observer.

        Original by Martin.

        :utc_time: Observation time (datetime object)
        :length: Number of hours to find passes (int)
        :lon: Longitude of observer position on ground (float)
        :lat: Latitude of observer position on ground (float)
        :alt: Altitude above sea-level (geoid) in km of observer position on ground (float)
        :tol: precision of the result in seconds
        :horizon: the elevation of horizon to compute risetime and falltime.

        :return: [(rise-time, fall-time, max-elevation-time), ...]

        """
        elev, zcs = self._scan_elevation(utc_time, length, lon, lat, alt, horizon)
        res = []
        risetime = None
        risemins = None
        elev_func = partial(self._elevation, utc_time, lon, lat, alt, horizon)
        elev_inv_func = partial(self._elevation_inv, utc_time, lon, lat, alt, horizon)
        for guess in zcs:
            horizon_mins = _get_root(elev_func, guess, guess + 1.0, tol=tol / 60.0)
            horizon_time = utc_time + dt.timedelta(minutes=horizon_mins)
            if elev[guess] < 0:
                risetime = horizon_time
                risemins = horizon_mins
            else:
                falltime = horizon_time
                fallmins = horizon_mins
                if risetime is None:
                    continue
                int_start = max(0, int(np.floor(risemins)))
                int_end = min(len(elev), int(np.ceil(fallmins) + 1))
                middle = int_start + np.argmax(elev[int_start:int_end])
                highest = utc_time + \
                    dt.timedelta(minutes=_get_max_parab(
                        elev_inv_func,
                        max(risemins, middle - 1), min(fallmins, middle + 1),
                        tol=tol / 60.0
                    ))
                res += [(risetime, falltime, highest)]
        return res

    def _get_time_at_horizon(self, utc_time, obslon, obslat, **kwargs):
        """Determine when the satellite is at the horizon relative to an observer on ground.

        Get the time closest in time to *utc_time* when the satellite is at the
        horizon relative to the position of an observer on ground (altitude =
        0).

        Note: This is considered deprecated and it's functionality is currently
        replaced by 'get_next_passes'.

        """
        warnings.warn("_get_time_at_horizon is replaced with get_next_passes",
                      DeprecationWarning, stacklevel=2)
        if "precision" in kwargs:
            precision = kwargs["precision"]
        else:
            precision = dt.timedelta(seconds=0.001)
        if "max_iterations" in kwargs:
            nmax_iter = kwargs["max_iterations"]
        else:
            nmax_iter = 100

        sec_step = 0.5
        t_step = dt.timedelta(seconds=sec_step / 2.0)

        # Local derivative:
        def fprime(timex):
            el0 = self.get_observer_look(timex - t_step,
                                         obslon, obslat, 0.0)[1]
            el1 = self.get_observer_look(timex + t_step,
                                         obslon, obslat, 0.0)[1]
            return el0, (abs(el1) - abs(el0)) / sec_step

        tx0 = utc_time - dt.timedelta(seconds=1.0)
        tx1 = utc_time
        idx = 0
        # eps = 500.
        eps = 100.
        while abs(tx1 - tx0) > precision and idx < nmax_iter:
            tx0 = tx1
            fpr = fprime(tx0)
            # When the elevation is high the scale is high, and when
            # the elevation is low the scale is low
            # var_scale = np.abs(np.sin(fpr[0] * np.pi/180.))
            # var_scale = np.sqrt(var_scale)
            var_scale = np.abs(fpr[0])
            tx1 = tx0 - dt.timedelta(seconds=(eps * var_scale * fpr[1]))
            idx = idx + 1
            # print idx, tx0, tx1, var_scale, fpr
            if abs(tx1 - utc_time) < precision and idx < 2:
                tx1 = tx1 + dt.timedelta(seconds=1.0)

        if abs(tx1 - tx0) <= precision and idx < nmax_iter:
            return tx1
        else:
            return None

    def utc2local(self, utc_time):
        """Convert UTC to local time."""
        lon, _, _ = self.get_lonlatalt(utc_time)
        return utc_time + dt.timedelta(hours=lon * 24 / 360.0)

    def get_equatorial_crossing_time(self, tstart, tend, node="ascending", local_time=False,
                                     rtol=1E-9):
        """Estimate the equatorial crossing time of an orbit.

        The crossing time is determined via the orbit number, which increases by one if the
        spacecraft passes the ascending node at the equator. A bisection algorithm is used to find
        the time of that passage.

        Args:
            tstart: Start time of the orbit
            tend: End time of the orbit. Orbit number at the end must be at least one greater than
                at the start. If there are multiple revolutions in the given time interval, the
                crossing time of the last revolution in that interval will be computed.
            node: Specifies whether to compute the crossing time at the ascending or descending
                node. Choices: ('ascending', 'descending').
            local_time: By default the UTC crossing time is returned. Use this flag to convert UTC
                to local time.
            rtol: Tolerance of the bisection algorithm. The smaller the tolerance, the more accurate
                the result.
        """
        # Determine orbit number at the start and end of the orbit.
        n_start = self.get_orbit_number(tstart, as_float=True)
        n_end = self.get_orbit_number(tend, as_float=True)
        if int(n_end) - int(n_start) == 0:
            # Orbit doesn't cross the equator in the given time interval
            return None
        elif n_end - n_start > 1:
            warnings.warn("Multiple revolutions between start and end time. Computing crossing "
                          "time for the last revolution in that interval.", stacklevel=2)

        # Let n'(t) = n(t) - offset. Determine offset so that n'(tstart) < 0 and n'(tend) > 0 and
        # n'(tcross) = 0.
        offset = int(n_end)
        if node == "descending":
            offset = offset + 0.5

        # Use bisection algorithm to find the root of n'(t), which is the crossing time. The
        # algorithm requires continuous time coordinates, so convert timestamps to microseconds
        # since 1970.
        time_unit = "us"  # same precision as datetime

        def _nprime(time_f):
            """Continuous orbit number as a function of time."""
            time64 = np.datetime64(int(time_f), time_unit)
            n = self.get_orbit_number(time64, as_float=True)
            return n - offset

        try:
            tcross = optimize.bisect(_nprime,
                                     a=np.datetime64(tstart, time_unit).astype(np.int64),
                                     b=np.datetime64(tend, time_unit).astype(np.int64),
                                     rtol=rtol)
        except ValueError:
            # Bisection did not converge
            return None
        tcross = np.datetime64(int(tcross), time_unit).astype(dt.datetime)

        # Convert UTC to local time
        if local_time:
            tcross = self.utc2local(tcross)

        return tcross


    def _elevation(self, utc_time, lon, lat, alt, horizon, minutes):
        """Compute the elevation."""
        return self.get_observer_look(utc_time +
                                      dt.timedelta(minutes=np.float64(minutes)),
                                      lon, lat, alt)[1] - horizon


    def _elevation_inv(self, utc_time, lon, lat, alt, horizon, minutes):
        """Compute the inverse of elevation."""
        return -self._elevation(utc_time, lon, lat, alt, horizon, minutes)


def _get_root(fun, start, end, tol=0.01):
    """Root finding scheme."""
    x_0 = end
    x_1 = start
    fx_0 = fun(end)
    fx_1 = fun(start)
    if abs(fx_0) < abs(fx_1):
        fx_0, fx_1 = fx_1, fx_0
        x_0, x_1 = x_1, x_0

    x_n = optimize.brentq(fun, x_0, x_1)
    return x_n


def _get_max_parab(fun, start, end, tol=0.01):
    """Successive parabolic interpolation."""
    a = float(start)
    c = float(end)
    b = (a + c) / 2.0

    f_a = fun(a)
    f_b = fun(b)
    f_c = fun(c)

    x = b
    with np.errstate(invalid="raise"):
        while True:
            try:
                x = x - 0.5 * (((b - a) ** 2 * (f_b - f_c)
                                - (b - c) ** 2 * (f_b - f_a)) /
                               ((b - a) * (f_b - f_c) - (b - c) * (f_b - f_a)))
            except FloatingPointError:
                return b
            if abs(b - x) <= tol:
                return x
            f_x = fun(x)
            # sometimes the estimation diverges... return best guess
            if f_x > f_b:
                logger.info("Parabolic interpolation did not converge, returning best guess so far.")
                return b

            a, b, c = (a + x) / 2.0, x, (x + c) / 2.0
            f_a, f_b, f_c = fun(a), f_x, fun(c)


class OrbitElements:
    """Class holding the orbital elements."""

    def __init__(self, tle):
        """Initialize the class."""
        self.epoch = tle.epoch
        self.eccentricity = tle.eccentricity
        self.inclination = np.deg2rad(tle.inclination)
        self.right_ascension = np.deg2rad(tle.right_ascension)
        self.arg_perigee = np.deg2rad(tle.arg_perigee)
        self.mean_anomaly = np.deg2rad(tle.mean_anomaly)

        self.mean_motion = tle.mean_motion * (2 * np.pi / XMNPDA)
        self.mean_motion_derivative = tle.mean_motion_derivative * (2 * np.pi / XMNPDA**2)
        self.mean_motion_sec_derivative = tle.mean_motion_sec_derivative * (2 * np.pi / XMNPDA**3)
        self.bstar = tle.bstar * AE

        self.original_mean_motion, self.semi_major_axis = self._calculate_mean_motion_and_semi_major_axis()

        self.period = 2 * np.pi / self.original_mean_motion
        self.right_ascension_lon = self.right_ascension - astronomy.gmst(self.epoch)
        self.right_ascension_lon = np.fmod(self.right_ascension_lon + np.pi, 2 * np.pi) - np.pi

    @property
    def excentricity(self):
        """Get 'eccentricity' using legacy 'excentricity' name."""
        warnings.warn("The 'eccentricity' property is deprecated in favor of 'eccentricity'", stacklevel=2)
        return self.eccentricity

    @property
    def apogee(self):
        """Compute apogee altitude in kilometers."""
        return ((self.semi_major_axis * (1 + self.eccentricity)) / AE - AE) * XKMPER

    @property
    def perigee(self):
        """Compute perigee altitude in kilometers."""
        return ((self.semi_major_axis * (1 - self.eccentricity)) / AE - AE) * XKMPER

    @property
    def is_circular(self):
        """Check if orbit is nearly circular."""
        return self.eccentricity < 1e-3

    @property
    def is_retrograde(self):
        """Check if orbit is retrograde (inclination > 90°)."""
        return self.inclination > np.pi / 2

    def _get_true_anomaly(self):
        """Computes the True Anomaly (nu) from Mean Anomaly (M) and Eccentricity (e)."""
        M = self.mean_anomaly
        e = self.eccentricity
        E = M # Initial guess for Eccentric Anomaly (E)

        # Iteratively solve Kepler's Equation (M = E - e*sin(E))
        for _ in range(10): # Max 10 iterations
            f = E - e * np.sin(E) - M
            f_prime = 1 - e * np.cos(E)
            E_new = E - f / f_prime
            if np.abs(E_new - E) < 1e-8: # Tolerance
                E = E_new
                break
            E = E_new

        # Convert Eccentric Anomaly (E) to True Anomaly (nu)
        nu = 2 * np.arctan2(
            np.sqrt(1 + e) * np.sin(E / 2),
            np.sqrt(1 - e) * np.cos(E / 2)
        )
        return nu

    def position_vector_in_orbital_plane(self):
        """Compute position vector in the orbital plane at epoch.

        The x-axis points toward the perigee.
        """
        true_anomaly = self._get_true_anomaly()

        # Calculate radius (r) and coordinates using the True Anomaly
        r = self.semi_major_axis * (1 - self.eccentricity**2) / \
            (1 + self.eccentricity * np.cos(true_anomaly))

        x = r * np.cos(true_anomaly)
        y = r * np.sin(true_anomaly)

        return np.array([x, y])

    def _get_velocity_at_apsis(self, e_1, e_2):
        """Helper method to compute orbital velocity at an apsis."""
        mu = XKE**2 * AE**3

        # r_apsis is the distance at the apsis (perigee or apogee)
        r_apsis = self.semi_major_axis * e_1

        # The velocity formula: V = sqrt( mu * (2/r - 1/a) ).
        # For apse lines (r = a * (1-e^2)/(1+e*cos(nu)), it simplifies to:
        # V = sqrt( mu * (1 ± e) / r )
        v_er_per_min = np.sqrt(mu * (e_2 / r_apsis))

        # Conversion factor: (AE * XKMPER) converts ER -> km; / 60 converts min -> s
        conversion_factor = (AE * XKMPER) / 60.0

        return v_er_per_min * conversion_factor

    def velocity_at_perigee(self):
        """Compute orbital velocity at perigee in km/s."""
        return self._get_velocity_at_apsis(1 - self.eccentricity, 1 + self.eccentricity)

    def velocity_at_apogee(self):
        """Compute orbital velocity at apogee in km/s."""
        return self._get_velocity_at_apsis(1 + self.eccentricity, 1 - self.eccentricity)

    def _calculate_mean_motion_and_semi_major_axis(self):
        """Apply SGP4 perturbation corrections to mean motion and semi-major axis.

        Based on inclination and eccentricity.
        """
        a_1 = (XKE / self.mean_motion) ** (2.0 / 3)
        delta_1 = (3 / 2.0) * (CK2 / a_1**2) * ((3 * np.cos(self.inclination)**2 - 1) /
                                               (1 - self.eccentricity**2)**(3 / 2))
        a_0 = a_1 * (1 - delta_1 / 3 - delta_1**2 - (134.0 / 81) * delta_1**3)
        delta_0 = (3 / 2.0) * (CK2 / a_0**2) * ((3 * np.cos(self.inclination)**2 - 1) /
                                               (1 - self.eccentricity**2)**(3 / 2))

        corrected_mean_motion = self.mean_motion / (1 + delta_0)
        corrected_semi_major_axis = a_0 / (1 - delta_0)

        return corrected_mean_motion, corrected_semi_major_axis


class _SGDP4:
    """The orbit of one satellite, as SGP4 and SDP4 describe it."""

    def __init__(self, orbit_elements):
        """Initialize class."""
        self.mode = None

        _check_orbital_elements(orbit_elements)

        self.eo = orbit_elements.eccentricity
        self.xincl = orbit_elements.inclination
        self.xno = orbit_elements.original_mean_motion
        self.bstar = orbit_elements.bstar
        self.omegao = orbit_elements.arg_perigee
        self.xmo = orbit_elements.mean_anomaly
        self.xnodeo = orbit_elements.right_ascension
        self.t_0 = orbit_elements.epoch
        self.xn_0 = orbit_elements.mean_motion

        self.cosIO = np.cos(self.xincl)
        self.sinIO = np.sin(self.xincl)
        theta2 = self.cosIO**2
        self.x3thm1 = 3.0 * theta2 - 1.0
        self.x1mth2 = 1.0 - theta2
        self.x7thm1 = 7.0 * theta2 - 1.0

        self.xnodp = None
        self.aodp = None
        self.perigee = None
        self.apogee = None
        self.period = None
        self._betao = None
        self._betao2 = None
        self._calculate_basic_orbit_params()

        self._set_mode()

        s4, qoms24 = self._get_s4_qoms24()
        tsi = 1.0 / (self.aodp - s4)
        self.eta = self.aodp * self.eo * tsi
        eeta = self.eo * self.eta
        coef = qoms24 * tsi**4

        self.c1 = None
        self.c2 = None
        self.c3 = None
        self.c4 = None
        self.c5 = None
        self._calculate_c_coefficients(coef, eeta, tsi)

        self.xmdot = None
        self.omgdot = None
        self.xnodot = None
        self._calculate_dot_products(theta2)

        self.xmcof = self._calculate_xmcof(coef, eeta)
        self.xnodcf = 3.5 * self._betao2 * self._xhdot1 * self.c1
        self.t2cof = 1.5 * self.c1
        self.xlcof = self._calculate_xlcof()
        self.aycof = _aycof(self.sinIO)
        self.cosXMO = np.cos(self.xmo)
        self.sinXMO = np.sin(self.xmo)
        self.delmo = (1.0 + self.eta * self.cosXMO)**3

        self.d2 = None
        self.d3 = None
        self.d4 = None
        self.t3cof = None
        self.t4cof = None
        self.t5cof = None
        if self.mode == SGDP4_NEAR_NORM:
            self._calculate_near_norm_parameters(tsi, s4)

        self.deep_space = None
        if self.mode == SGDP4_DEEP_NORM:
            self.sidereal_time_at_epoch = np.fmod(astronomy.gmst(self.t_0), 2 * np.pi)
            self.deep_space = DeepSpace(
                self._days_since_1949(), self.eo, self.omegao, self.xincl, self.xnodeo,
                self.xnodp, self.xmo, self.sidereal_time_at_epoch, self.xmdot,
                self.omgdot, self.xnodot, self.aodp)

    def _days_since_1949(self):
        """Date the epoch the way the lunar and solar ephemerides are written.

        Counted straight from the epoch rather than by way of a Julian day, as
        the article does. A Julian day of the nineteen-nineties is a number
        around two and a half million, where the doubles either side of it lie
        forty microseconds apart, so the count that comes back from one is
        wrong by up to that much. Here it is right to a fraction of a
        microsecond, against an epoch the element set only states to the
        nearest millisecond anyway.

        The difference is not quite invisible. It moves where the Sun and the
        Moon are taken to be, and for an orbit as eccentric as that of the WIND
        spacecraft, one of the verification satellites, it moves the satellite
        four micrometres, which is most of the distance between what this
        computes and what the verification file records.
        """
        return (self.t_0 - np.datetime64("1949-12-31T00:00:00")) / np.timedelta64(1, "D")

    def propagate(self, utc_time):
        """Give the Keplerian elements of the orbit at the given time or times."""
        return _Keplerians(self).calculate(utc_time)

    @property
    def uses_simplified_drag(self):
        """Tell whether drag is modelled by the simplified equations.

        Those apply to a satellite whose perigee is too low for the full drag
        expansion to be well behaved, and to every deep-space satellite.
        """
        return self.mode != SGDP4_NEAR_NORM

    def _calculate_basic_orbit_params(self):
        a1 = (XKE / self.xn_0) ** (2. / 3)
        self._betao2 = 1.0 - self.eo**2
        self._betao = np.sqrt(self._betao2)
        temp0 = 1.5 * CK2 * self.x3thm1 / (self._betao * self._betao2)
        del1 = temp0 / (a1**2)
        a0 = a1 * (1.0 - del1 * (1.0 / 3.0 + del1 * (1.0 + del1 * 134.0 / 81.0)))
        del0 = temp0 / (a0**2)
        self.xnodp = self.xn_0 / (1.0 + del0)
        self.aodp = (a0 / (1.0 - del0))
        self.perigee = (self.aodp * (1.0 - self.eo) - AE) * XKMPER
        self.apogee = (self.aodp * (1.0 + self.eo) - AE) * XKMPER
        self.period = (2 * np.pi * 1440.0 / XMNPDA) / self.xnodp

    def _set_mode(self):
        if self.period >= 225:
            # Deep-Space model
            self.mode = SGDP4_DEEP_NORM
        elif self.perigee < 220:
            # Near-space, simplified equations
            self.mode = SGDP4_NEAR_SIMP
        else:
            # Near-space, normal equations
            self.mode = SGDP4_NEAR_NORM

    def _calculate_c_coefficients(self, coef, eeta, tsi):
        etasq = self.eta**2
        psisq = np.abs(1.0 - etasq)
        coef_1 = coef / psisq**3.5
        self.c2 = (coef_1 * self.xnodp * (self.aodp *
                                          (1.0 + 1.5 * etasq + eeta * (4.0 + etasq)) +
                                          (0.75 * CK2) * tsi / psisq * self.x3thm1 *
                                          (8.0 + 3.0 * etasq * (8.0 + etasq))))

        self.c1 = self.bstar * self.c2

        self.c4 = (2.0 * self.xnodp * coef_1 * self.aodp * self._betao2 * (
            self.eta * (2.0 + 0.5 * etasq) + self.eo * (0.5 + 2.0 * etasq) - (2.0 * CK2) * tsi /
            (self.aodp * psisq) * (-3.0 * self.x3thm1 * (1.0 - 2.0 * eeta + etasq * (1.5 - 0.5 * eeta)) +
                                   0.75 * self.x1mth2 * (2.0 * etasq - eeta * (1.0 + etasq)) *
                                   np.cos(2.0 * self.omegao))))

        self.c5, self.c3, self.omgcof = 0.0, 0.0, 0.0

        if self.mode == SGDP4_NEAR_NORM:
            self.c5 = (2.0 * coef_1 * self.aodp * self._betao2 *
                       (1.0 + 2.75 * (etasq + eeta) + eeta * etasq))
            if self.eo > ECC_ALL:
                self.c3 = coef * tsi * A3OVK2 * \
                    self.xnodp * AE * self.sinIO / self.eo
            self.omgcof = self.bstar * self.c3 * np.cos(self.omegao)

    def _get_s4_qoms24(self):
        if self.perigee < 156:
            s4 = self.perigee - 78
            if s4 < 20:
                s4 = 20

            qoms24 = ((120 - s4) * (AE / XKMPER))**4
            s4 = (s4 / XKMPER + AE)
            return (s4, qoms24)
        return (KS, QOMS2T)

    def _calculate_dot_products(self, theta2):
        pinvsq = 1.0 / (self.aodp**2 * self._betao2**2)
        temp1 = 3.0 * CK2 * pinvsq * self.xnodp
        temp2 = temp1 * CK2 * pinvsq
        temp3 = 1.25 * CK4 * pinvsq**2 * self.xnodp
        theta4 = theta2 ** 2

        self.xmdot = (self.xnodp + (0.5 * temp1 * self._betao * self.x3thm1 + 0.0625 *
                                    temp2 * self._betao * (13.0 - 78.0 * theta2 +
                                                     137.0 * theta4)))

        x1m5th = 1.0 - 5.0 * theta2

        self.omgdot = (-0.5 * temp1 * x1m5th + 0.0625 * temp2 *
                       (7.0 - 114.0 * theta2 + 395.0 * theta4) +
                       temp3 * (3.0 - 36.0 * theta2 + 49.0 * theta4))

        self._xhdot1 = -temp1 * self.cosIO
        self.xnodot = (self._xhdot1 + (0.5 * temp2 * (4.0 - 19.0 * theta2) +
                                 2.0 * temp3 * (3.0 - 7.0 * theta2)) * self.cosIO)

    def _calculate_xmcof(self, coef, eeta):
        if self.eo > ECC_ALL:
            return (-(2. / 3) * AE) * coef * self.bstar / eeta
        return 0.0

    def _calculate_xlcof(self):
        return _xlcof(self.sinIO, self.cosIO)

    def _calculate_near_norm_parameters(self, tsi, s4):
        c1sq = self.c1**2
        self.d2 = 4.0 * self.aodp * tsi * c1sq
        temp0 = self.d2 * tsi * self.c1 / 3.0
        self.d3 = (17.0 * self.aodp + s4) * temp0
        self.d4 = 0.5 * temp0 * self.aodp * tsi * \
            (221.0 * self.aodp + 31.0 * s4) * self.c1
        self.t3cof = self.d2 + 2.0 * c1sq
        self.t4cof = 0.25 * \
            (3.0 * self.d3 + self.c1 * (12.0 * self.d2 + 10.0 * c1sq))
        self.t5cof = (0.2 * (3.0 * self.d4 + 12.0 * self.c1 * self.d3 + 6.0 * self.d2**2 +
                                15.0 * c1sq * (2.0 * self.d2 + c1sq)))


class _Keplerians:
    """Class for computing Keplerian parameters."""

    def __init__(self, params):
        """Initialize the class."""
        self._params = params
        self.ecc = None
        self.radius = None
        self.theta = None
        self.eqinc = None
        self.ascn = None
        self.argp = None
        self.smjaxs = None
        self.rdotk = None
        self.rfdotk = None
        self.omega = None

        self._utc_time = None
        self._ts = None
        self._xmp = None
        self._xnode = None
        self._temp0 = None
        self._elsq = None
        self._tempe = None
        self._templ = None
        self._a = None
        self._axn = None
        self._ayn = None
        self._xlt = None
        self._betal = None
        self._pl = None
        self._r = None
        self._ecosE = None
        self._invR = None
        self._cosEPW = None
        self._esinE = None
        self._sinEPW = None
        self._u = None
        self._sin2u = None
        self._cos2u = None
        self._temp1 = None
        self._temp2 = None

    def calculate(self, utc_time):
        """Calculate Keplerians and return them as a dict."""
        self._utc_time = utc_time
        self._get_timedelta_in_minutes()

        self._xmp = self._params.xmo + self._params.xmdot * self._ts
        self._xnode = self._params.xnodeo + self._ts * (self._params.xnodot + self._ts * self._params.xnodcf)

        self._temp0 = self._calculate_drag_correction()
        self._xmp += self._temp0

        self._calculate_omega()
        self._calculate_tempe()
        self._calculate_templ()

        self._adopt_orbit_at_epoch()
        if self._params.deep_space is not None:
            self._add_lunisolar_perturbations()

        self._calculate_a()
        self._calculate_axn_and_ayn()
        self._elsq = _calculate_elsq(self._axn, self._ayn, self._utc_time)

        self.ecc = np.sqrt(self._elsq)

        self._calculate_preliminary_short_period()
        self._update_short_period()
        kep = self._collect_return_values()

        return kep

    def _adopt_orbit_at_epoch(self):
        """Start from the shape and orientation the elements had at the epoch.

        Only the Sun and the Moon change these, so for a near-earth satellite
        they stay as they were computed once.
        """
        params = self._params
        self._eccentricity = params.eo
        self._inclination = params.xincl
        self._mean_motion = params.xnodp
        self._semi_major_axis_at_epoch = params.aodp
        self.sinIO, self.cosIO = params.sinIO, params.cosIO
        self.x3thm1, self.x1mth2, self.x7thm1 = params.x3thm1, params.x1mth2, params.x7thm1
        self.aycof, self.xlcof = params.aycof, params.xlcof
        self._mean_longitude_drift = params.xnodp * self._templ

    def _add_lunisolar_perturbations(self):
        """Move the orbit the way the Sun and the Moon do.

        Their slow drift is added to the mean elements, then the mean longitude
        is folded into one turn, and only then is their periodic wobble applied,
        because the wobble is written in terms of the folded angles.
        """
        deep_space = self._params.deep_space
        drift = deep_space.secular_drift(self._ts)

        self._eccentricity += drift["eccentricity"]
        inclination = self._params.xincl + drift["inclination"]
        self.omega += drift["arg_perigee"]
        self._xnode += drift["right_ascension"]
        self._xmp += drift["mean_anomaly"]

        if deep_space.resonance != NOT_RESONANT:
            self._mean_motion, self._xmp = deep_space.resonant_correction(
                self._ts, self._xnode, self.omega, self._params.sidereal_time_at_epoch)

        self._xmp += self._mean_longitude_drift
        self._mean_longitude_drift = 0.0

        mean_longitude = np.fmod(self._xmp + self.omega + self._xnode, 2 * np.pi)
        self._xnode = np.fmod(self._xnode, 2 * np.pi)
        self.omega = np.fmod(self.omega, 2 * np.pi)
        self._xmp = np.fmod(mean_longitude - self.omega - self._xnode, 2 * np.pi)

        shift = deep_space.periodic_shift(self._ts)
        (self._eccentricity, inclination, self._xnode, self.omega,
         self._xmp) = apply_periodics(shift, self._eccentricity, inclination,
                                      self._xnode, self.omega, self._xmp)

        inclination, self._xnode, self.omega = _fold_negative_inclination(
            inclination, self._xnode, self.omega)
        self._adopt_inclination(inclination)
        self._semi_major_axis_at_epoch = (XKE / self._mean_motion) ** (2.0 / 3)

    def _adopt_inclination(self, inclination):
        """Recompute what depends on the inclination, which the Moon has moved."""
        self._inclination = inclination
        self.sinIO, self.cosIO = np.sin(inclination), np.cos(inclination)
        theta2 = self.cosIO**2
        self.x3thm1 = 3.0 * theta2 - 1.0
        self.x1mth2 = 1.0 - theta2
        self.x7thm1 = 7.0 * theta2 - 1.0
        self.aycof = _aycof(self.sinIO)
        self.xlcof = _xlcof(self.sinIO, self.cosIO)

    def _calculate_drag_correction(self):
        """Correct mean anomaly and argument of perigee for drag on the perigee.

        The simplified drag equations leave both untouched.
        """
        if self._params.uses_simplified_drag:
            return 0.0

        delm = self._params.xmcof * \
            ((1.0 + self._params.eta * np.cos(self._xmp))**3 - self._params.delmo)
        return self._ts * self._params.omgcof + delm

    def _get_timedelta_in_minutes(self):
        self._ts = (dt2np(self._utc_time) - self._params.t_0) / np.timedelta64(1, "m")

    def _calculate_omega(self):
        self.omega = self._params.omegao + self._params.omgdot * self._ts - self._temp0

    def _calculate_tempe(self):
        if self._params.uses_simplified_drag:
            self._tempe = self._params.bstar * self._ts * self._params.c4
        else:
            self._tempe = self._params.bstar * \
                (self._params.c4 * self._ts + self._params.c5 * (np.sin(self._xmp) - self._params.sinXMO))

    def _calculate_templ(self):
        if self._params.uses_simplified_drag:
            self._templ = self._ts * self._ts * self._params.t2cof
        else:
            self._templ = self._ts * self._ts * \
            (self._params.t2cof + self._ts *
                (self._params.t3cof + self._ts * (self._params.t4cof + self._ts * self._params.t5cof)))

    def _calculate_a(self):
        if self._params.uses_simplified_drag:
            tempa = 1.0 - self._ts * self._params.c1
        else:
            tempa = 1.0 - \
                (self._ts *
                 (self._params.c1 + self._ts * (self._params.d2 + self._ts *
                  (self._params.d3 + self._ts * self._params.d4))))
        self._a = self._semi_major_axis_at_epoch * tempa**2

        if np.any(self._a < 1):
            raise Exception("Satellite crashed at time %s", self._utc_time)

    def _calculate_axn_and_ayn(self):
        e = self._calculate_e(self._tempe)
        beta2 = 1.0 - e**2

        # Long period periodics
        sinOMG = np.sin(self.omega)
        cosOMG = np.cos(self.omega)

        self._temp0 = 1.0 / (self._a * beta2)
        self._axn = e * cosOMG
        self._ayn = e * sinOMG + self._temp0 * self.aycof

    def _calculate_e(self, tempe):
        e = self._eccentricity - tempe

        if np.any(e < ECC_LIMIT_LOW):
            raise ValueError("Satellite modified eccentricity too low: %s < %e"
                             % (str(e[e < ECC_LIMIT_LOW]), ECC_LIMIT_LOW))

        e = np.where(e < ECC_EPS, ECC_EPS, e)
        e = np.where(e > ECC_LIMIT_HIGH, ECC_LIMIT_HIGH, e)

        return e

    def _calculate_preliminary_short_period(self):
        xl = self._xmp + self.omega + self._xnode + self._mean_longitude_drift
        self._xlt = xl + self._temp0 * self.xlcof * self._axn

        self._iterate_newton_raphson()

        # Short period preliminary quantities
        self._temp0 = 1.0 - self._elsq
        self._betal = np.sqrt(self._temp0)
        self._pl = self._a * self._temp0
        self._r = self._a * (1.0 - self._ecosE)
        self._invR = 1.0 / self._r
        temp2 = self._a * self._invR
        temp3 = 1.0 / (1.0 + self._betal)
        cosu = temp2 * (self._cosEPW - self._axn + self._ayn * self._esinE * temp3)
        sinu = temp2 * (self._sinEPW - self._ayn - self._axn * self._esinE * temp3)

        self._u = np.arctan2(sinu, cosu)
        self._sin2u = 2.0 * sinu * cosu
        self._cos2u = 2.0 * cosu**2 - 1.0
        self._temp0 = 1.0 / self._pl
        self._temp1 = CK2 * self._temp0
        self._temp2 = self._temp1 * self._temp0

    def _iterate_newton_raphson(self):
        """Solve Kepler's equation for the eccentric anomaly.

        A time that has converged is left alone while the others catch up, so
        that it ends up where it would have had it been asked for by itself.
        """
        epw = np.fmod(self._xlt - self._xnode, 2 * np.pi)
        # needs a copy in case of an array
        capu = np.array(epw)
        for i in range(10):
            self._sinEPW = np.sin(epw)
            self._cosEPW = np.cos(epw)

            self._ecosE = self._axn * self._cosEPW + self._ayn * self._sinEPW
            self._esinE = self._axn * self._sinEPW - self._ayn * self._cosEPW
            f = capu - epw + self._esinE
            still_converging = np.abs(f) >= NR_EPS
            if not np.any(still_converging):
                break

            df = 1.0 - self._ecosE

            # 1st order Newton-Raphson correction.
            nr = f / df

            # 2nd order Newton-Raphson correction.
            nr = np.where(np.logical_and(i == 0, np.abs(nr) > 1.25 * self.ecc),
                          np.sign(nr) * self.ecc,
                          f / (df + 0.5 * self._esinE * nr))
            epw = np.where(still_converging, epw + nr, epw)


    def _update_short_period(self):
        self.rk = self._r * (1.0 - 1.5 * self._temp2 * self._betal * self.x3thm1) + \
            0.5 * self._temp1 * self.x1mth2 * self._cos2u
        self.uk = self._u - 0.25 * self._temp2 * self.x7thm1 * self._sin2u
        self.xnodek = self._xnode + 1.5 * self._temp2 * self.cosIO * self._sin2u
        self.xinc = self._inclination + 1.5 * self._temp2 * self.cosIO * self.sinIO * self._cos2u

        if np.any(self.rk < 1):
            raise Exception("Satellite crashed at time %s", self._utc_time)

        self._temp0 = np.sqrt(self._a)
        temp2 = XKE / (self._a * self._temp0)
        self.rdotk = (
            (XKE * self._temp0 * self._esinE * self._invR -
                temp2 * self._temp1 * self.x1mth2 * self._sin2u) *
            (XKMPER / AE * XMNPDA / 86400.0))
        self.rfdotk = ((XKE * np.sqrt(self._pl) * self._invR + temp2 * self._temp1 *
                   (self.x1mth2 * self._cos2u + 1.5 * self.x3thm1)) *
                  (XKMPER / AE * XMNPDA / 86400.0))

    def _collect_return_values(self):
        kep = {}
        kep["ecc"] = self.ecc
        kep["radius"] = self.rk * XKMPER / AE
        kep["theta"] = self.uk
        kep["eqinc"] = self.xinc
        kep["ascn"] = self.xnodek
        kep["argp"] = self.omega
        kep["smjaxs"] = self._a * XKMPER / AE
        kep["rdotk"] = self.rdotk
        kep["rfdotk"] = self.rfdotk

        return kep


def _check_orbital_elements(orbit_elements):
    # An orbit of no eccentricity at all is a circle, which is a perfectly good
    # orbit and one this model propagates as well as any other.
    if not (0 <= orbit_elements.eccentricity < ECC_LIMIT_HIGH):
        raise OrbitalError("Eccentricity out of range: %e" % orbit_elements.eccentricity)
    if not ((0.0035 * 2 * np.pi / XMNPDA) < orbit_elements.original_mean_motion < (18 * 2 * np.pi / XMNPDA)):
        raise OrbitalError("Mean motion out of range: %e" % orbit_elements.original_mean_motion)
    if not (0 < orbit_elements.inclination < np.pi):
        raise OrbitalError("Inclination out of range: %e" % orbit_elements.inclination)


def _fold_negative_inclination(inclination, right_ascension, arg_perigee):
    """Bring an orbit the perturbations tipped past the equator back the right way up.

    A negative inclination describes the same orbit as its positive counterpart
    turned half way around, and the rest of the model expects the latter.
    """
    tipped_over = inclination < 0.0
    return (np.where(tipped_over, -inclination, inclination),
            np.where(tipped_over, right_ascension + np.pi, right_ascension),
            np.where(tipped_over, arg_perigee - np.pi, arg_perigee))


def _aycof(sin_inclination):
    """Give the coefficient of the long period periodic in the y direction."""
    return 0.25 * A3OVK2 * sin_inclination


def _xlcof(sin_inclination, cos_inclination):
    """Give the coefficient of the long period periodic in the mean longitude.

    The expression divides by one plus the cosine of the inclination, which a
    retrograde equatorial orbit drives to zero.
    """
    temp0 = 1.0 + cos_inclination
    temp0 = np.where(np.abs(temp0) < EPS_COS, np.sign(temp0) * EPS_COS, temp0)
    return 0.125 * A3OVK2 * sin_inclination * (3.0 + 5.0 * cos_inclination) / temp0


def _calculate_elsq(axn, ayn, utc_time):
    elsq = axn**2 + ayn**2

    if np.any(elsq >= 1):
        raise Exception("e**2 >= 1 at %s", utc_time)

    return elsq


def _get_tz_unaware_utctime(utc_time):
    """Return timzone unaware datetime object.

    The input *utc_time* is either a timezone unaware object assumed to be in
    UTC, or a timezone aware datetime object in UTC.
    """
    if isinstance(utc_time, dt.datetime):
        if utc_time.tzinfo and utc_time.tzinfo != dt.timezone.utc:
            raise ValueError("UTC time expected! Parsing a timezone aware datetime object requires it to be UTC!")
        return utc_time.replace(tzinfo=None)

    return utc_time


def kep2xyz(kep):
    """Keppler to cartesian coordinates conversion.

    (Not sure what 'kep' actually refers to, just guessing! FIXME!)
    """
    sinT = np.sin(kep["theta"])
    cosT = np.cos(kep["theta"])
    sinI = np.sin(kep["eqinc"])
    cosI = np.cos(kep["eqinc"])
    sinS = np.sin(kep["ascn"])
    cosS = np.cos(kep["ascn"])

    xmx = -sinS * cosI
    xmy = cosS * cosI

    ux = xmx * sinT + cosS * cosT
    uy = xmy * sinT + sinS * cosT
    uz = sinI * sinT

    x = kep["radius"] * ux
    y = kep["radius"] * uy
    z = kep["radius"] * uz

    vx = xmx * cosT - cosS * sinT
    vy = xmy * cosT - sinS * sinT
    vz = sinI * cosT

    v_x = kep["rdotk"] * ux + kep["rfdotk"] * vx
    v_y = kep["rdotk"] * uy + kep["rfdotk"] * vy
    v_z = kep["rdotk"] * uz + kep["rfdotk"] * vz

    return np.array((x, y, z)), np.array((v_x, v_y, v_z))


if __name__ == "__main__":
    obs_lon, obs_lat = np.deg2rad((12.4143, 55.9065))
    obs_alt = 0.02
    o = Orbital(satellite="METOP-B")

    t_start = dt.datetime.now()
    t_stop = t_start + dt.timedelta(minutes=20)
    t = t_start
    while t < t_stop:
        t += dt.timedelta(seconds=15)
        lon, lat, alt = o.get_lonlatalt(t)
        lon, lat = np.rad2deg((lon, lat))
        az, el = o.get_observer_look(t, obs_lon, obs_lat, obs_alt)
        ob = o.get_orbit_number(t, tbus_style=True)
        print(az, el, ob)
