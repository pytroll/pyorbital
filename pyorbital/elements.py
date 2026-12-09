#!/usr/bin/env python
#
# Copyright (c) 2026 Pytroll Community
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <http://www.gnu.org/licenses/>.

"""Orbital mean elements, independent of the format they are read from.

The :class:`MeanElements` base class holds the mean elements used by the SGP4
propagator. The :class:`pyorbital.tlefile.Tle` class reads them from
Two-Line Element (TLE) data, and the :class:`pyorbital.omm.OMM` class from
CCSDS Orbit Mean-Elements Messages (OMM).

Use :func:`read_elements` to read the elements of a satellite from a file. It
detects the format of the file and uses the matching reader.
"""

import glob
import io
import os
import pprint
import warnings

ELEMENT_ATTRIBUTES = (
    "satnumber", "classification", "id_launch_year", "id_launch_number", "id_launch_piece",
    "epoch_year", "epoch_day", "epoch", "mean_motion_derivative", "mean_motion_sec_derivative",
    "bstar", "ephemeris_type", "element_number", "inclination", "right_ascension",
    "eccentricity", "arg_perigee", "mean_anomaly", "mean_motion", "orbit",
)


class MeanElements:
    """Base class for orbital mean elements.

    The elements are available as attributes with the same names and units as in the TLE:

    * ``satnumber``: satellite catalog number as in the data, a string (may be in Alpha-5 format)
    * ``classification``, ``id_launch_year``, ``id_launch_number``, ``id_launch_piece``
    * ``epoch``: :class:`numpy.datetime64` with microsecond resolution, and ``epoch_year``, ``epoch_day``
    * ``mean_motion`` [rev/day], ``mean_motion_derivative`` [rev/day²] and
      ``mean_motion_sec_derivative`` [rev/day³], with the TLE conventions (divided by 2 and 6)
    * ``bstar`` [1/earth radii], ``ephemeris_type``, ``element_number``
    * ``inclination``, ``right_ascension``, ``arg_perigee``, ``mean_anomaly`` [deg]
    * ``eccentricity``, ``orbit`` (revolution number at epoch)

    Subclasses read the elements and implement :meth:`to_omm_dict`.
    """

    def __init__(self, platform=""):
        """Initialize the elements with empty values."""
        self._platform = (platform or "").strip().upper()
        for attr in ELEMENT_ATTRIBUTES:
            setattr(self, attr, None)

    @property
    def platform(self):
        """Return satellite platform name."""
        return self._platform

    @property
    def norad_cat_id(self):
        """Return the NORAD catalog number as an integer, or None if not known."""
        from pyorbital.omm import alpha5_to_int

        if self.satnumber is None or not str(self.satnumber).strip():
            return None
        return alpha5_to_int(self.satnumber)

    @property
    def excentricity(self):
        """Get 'eccentricity' using legacy 'excentricity' name."""
        warnings.warn("The 'excentricity' property is deprecated in favor of 'eccentricity'", stacklevel=2)
        return self.eccentricity

    @property
    def line1(self):
        """Return the first line of the corresponding TLE.

        Raises ValueError if the elements can't be represented as a TLE.
        """
        return self._tle_lines()[0]

    @property
    def line2(self):
        """Return the second line of the corresponding TLE.

        Raises ValueError if the elements can't be represented as a TLE.
        """
        return self._tle_lines()[1]

    def _tle_lines(self):
        from pyorbital.omm import to_tle_lines

        return to_tle_lines(self.to_omm_dict())

    def to_omm_dict(self):
        """Return the elements as a dictionary of Orbit Mean-Elements Message (OMM) keywords."""
        raise NotImplementedError

    def to_dict(self):
        """Return the elements as a dictionary.

        The TLE lines are included as ``line1`` and ``line2``, or as None if the elements can't be
        represented as a TLE.
        """
        try:
            line1, line2 = self.line1, self.line2
        except ValueError:
            line1, line2 = None, None
        return {"platform": self.platform, **{attr: getattr(self, attr) for attr in ELEMENT_ATTRIBUTES},
                "line1": line1, "line2": line2}

    def __str__(self):
        """Format the class data for printing."""
        public = {key: val for key, val in self.__dict__.items() if not key.startswith("_")}
        return pprint.pformat(public)


def read_elements(platform, filename=None, line1=None, line2=None):
    """Read the orbital mean elements of *platform*.

    The elements are read from *line1* and *line2*, from *filename*, from the newest file
    matching the ``TLES`` environment variable, or from the internet if none of these are given.

    The file can contain Two-Line Elements (TLE), or Orbit Mean-Elements Messages (OMM) in
    KVN, XML or JSON format. The format is detected from the contents. *filename* can also be a
    :class:`io.StringIO` instance.

    For OMM data the entry is matched by the ``OBJECT_NAME``, or by the NORAD ID given for the
    platform in ``platforms.txt``. If *platform* is empty, the first entry is used.

    Returns:
        A :class:`pyorbital.tlefile.Tle` instance for TLE data, and a :class:`pyorbital.omm.OMM`
        instance for OMM data. Both are :class:`MeanElements` instances.

    Raises:
        KeyError: if no elements are found for the platform.
    """
    from pyorbital import tlefile

    platform = (platform or "").strip().upper()
    if line1 is not None and line2 is not None:
        return tlefile.Tle(platform, line1=line1, line2=line2)
    omm_data = _read_omm_text(filename)
    if omm_data is not None:
        text, fmt, _ = omm_data
        return _find_omm(platform, text, fmt)
    line1, line2 = tlefile._find_tle_lines(platform, filename)
    return tlefile.Tle(platform, line1=line1, line2=line2)


def _handle_deprecated_tle_file(filename, tle_file, caller, stacklevel=3):
    """Return the file name to use, given the *filename* and the deprecated *tle_file* arguments of *caller*."""
    if tle_file is None:
        return filename
    if filename is not None:
        raise ValueError("Give either 'filename' or the deprecated 'tle_file', not both")
    warnings.warn(f"The 'tle_file' keyword argument of {caller} is deprecated, use 'filename' instead.",
                  DeprecationWarning, stacklevel=stacklevel)
    return tle_file


def _read_omm_text(filename):
    """Read the elements file, if it is an OMM file.

    The file is *filename*, or the newest file matching the ``TLES`` environment variable.

    Returns a tuple of the text, the OMM format and a description of the source, or None if the
    data aren't OMM or there is no local file to read.
    """
    if isinstance(filename, io.StringIO):
        text = filename.getvalue()
        source = "The given data"
    else:
        path = filename
        if not path:
            local_path = os.environ.get("TLES")
            files = glob.glob(local_path) if local_path else []
            path = max(files, key=os.path.getctime) if files else None
        if path is None or "ADMIN_MESSAGE" in str(path) or not os.path.isfile(path):
            return None
        with open(path, "rb") as fid:
            text = fid.read().decode("utf-8", errors="replace")
        source = f"'{path}'"
    from pyorbital.omm import detect_format

    fmt = detect_format(text)
    if fmt == "tle":
        return None
    return text, fmt, source


def _find_omm(platform, text, fmt):
    """Find the OMM entry for *platform* from *text*."""
    from pyorbital.omm import OMM, alpha5_to_int, parse
    from pyorbital.tlefile import SATELLITES

    satid = SATELLITES.get(platform)
    norad_id = alpha5_to_int(satid) if satid else None
    for record in parse(text, fmt):
        name = str(record.get("OBJECT_NAME", "")).strip().upper()
        if not platform or name == platform or (norad_id is not None and record.get("NORAD_CAT_ID") == norad_id):
            return OMM(record, platform=platform or None, source_format=fmt)
    raise KeyError("Found no OMM entry for '%s'" % platform)
