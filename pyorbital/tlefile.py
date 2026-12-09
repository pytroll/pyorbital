"""Classes and functions for handling TLE files."""
import contextlib
import datetime as dt
import glob
import io
import json
import logging
import os
import sqlite3
import warnings
from itertools import zip_longest
from urllib.request import urlopen
from warnings import warn

import defusedxml.ElementTree as ET
import numpy as np
import requests

from pyorbital import omm
from pyorbital.config import config
from pyorbital.elements import MeanElements, _handle_deprecated_tle_file, _read_omm_text, read_elements
from pyorbital.omm import ALPHA5_LETTERS, OMM, _normalize_satid  # noqa: F401  (re-exported for compatibility)

TLE_GROUPS = ("active",
              "weather",
              "resource",
              "cubesat",
              "stations",
              "sarsat",
              "noaa",
              "amateur",
              "engineering")

TLE_URLS = [f"https://celestrak.org/NORAD/elements/gp.php?GROUP={group}&FORMAT=tle"
            for group in TLE_GROUPS]


LOGGER = logging.getLogger(__name__)
PKG_CONFIG_DIR = os.path.join(os.path.realpath(os.path.dirname(__file__)), "etc")


def _get_config_path():
    """Get the config path for Pyorbital."""
    if "PPP_CONFIG_DIR" in os.environ and "config_path" not in config:
        LOGGER.warning(
            "The use of PPP_CONFIG_DIR is no longer supported!" +
            " Please use PYORBITAL_CONFIG_PATH if you need a custom config path for pyorbital!")
        LOGGER.debug("Using the package default for configuration: %s", PKG_CONFIG_DIR)
        return PKG_CONFIG_DIR
    else:
        pyorbital_config_path = config.get("config_path", PKG_CONFIG_DIR)

    LOGGER.debug("Path to the Pyorbital configuration (where e.g. platforms.txt is found): %s",
                 str(pyorbital_config_path))
    return pyorbital_config_path


def get_platforms_filepath():
    """Get the platforms.txt file path.

    Check that the file exists or raise an error.
    """
    config_path = _get_config_path()
    platform_file = os.path.join(config_path, "platforms.txt")
    if not os.path.isfile(platform_file):
        platform_file = os.path.join(PKG_CONFIG_DIR, "platforms.txt")
        if not os.path.isfile(platform_file):
            raise OSError("Platform file {filepath} does not exist!".format(filepath=platform_file))

    return platform_file


def read_platform_numbers(filename, in_upper=False, num_as_int=False):
    """Read platform numbers from $PYORBITAL_CONFIG_PATH/platforms.txt."""
    out_dict = {}

    with open(filename, "r") as fid:
        for row in fid:
            # skip comment lines
            if not row.startswith("#"):
                parts = row.split()
                if len(parts) < 2:
                    continue
                # The satellite name might have whitespace
                platform = " ".join(parts[:-1])
                num = parts[-1]
                if in_upper:
                    platform = platform.upper()
                if num_as_int:
                    num = int(num)
                out_dict[platform] = num

    return out_dict


SATELLITES = read_platform_numbers(get_platforms_filepath(),
                                   in_upper=True, num_as_int=False)
"""
The platform numbers are given in a file $PYORBITAL_CONFIG_PATH/platforms.txt
in the following format:

.. literalinclude:: ../../pyorbital/etc/platforms.txt
  :language: text
  :lines: 5-
"""


def check_is_platform_supported(satname):
    """Check if satellite is supported and print info."""
    if satname in SATELLITES:
        LOGGER.info("Satellite {name} is supported. NORAD number: {norad}".format(
            name=satname, norad=SATELLITES[satname]))
    else:
        LOGGER.info("Satellite {name} is NOT supported.".format(name=satname))
        LOGGER.info("Please add it to a local copy of the platforms.txt file and put in " +
                    "the directory pointed to by the environment variable PYORBITAL_CONFIG_PATH")

    LOGGER.info("Satellite names and NORAD numbers are defined in {filepath}".format(
        filepath=get_platforms_filepath()))


def _dummy_open_stringio(stream):
    return stream


def read(platform, filename=None, line1=None, line2=None, tle_file=None):
    """Read orbital elements for *platform*.

    The data are read from *filename*, from *line1* and *line2*, from
    the newest file provided in the TLES pattern, or from internet if
    none is provided.

    The file can be either a TLE file or an Orbit Mean-Elements Message
    (OMM) in KVN, XML or JSON format. See :func:`pyorbital.elements.read_elements`,
    which this function calls.

    The *tle_file* keyword argument is deprecated, use *filename* instead.
    """
    filename = _handle_deprecated_tle_file(filename, tle_file, "pyorbital.tlefile.read()")
    return read_elements(platform, filename=filename, line1=line1, line2=line2)


def fetch(destination):
    """Fetch TLE from internet and save it to `destination`."""
    with io.open(destination, mode="w", encoding="utf-8") as dest:
        for url in TLE_URLS:
            if not url.lower().startswith("http"):
                raise ValueError(f"{str(url)} is not accepted!")
            response = urlopen(url)  # nosec
            dest.write(response.read().decode("utf-8"))


class ChecksumError(Exception):
    """ChecksumError."""


class Tle(MeanElements):
    """Orbital mean elements read from Two-Line Element (TLE) data.

    Reading the elements from a file, from the files matching the ``TLES`` environment variable or
    from the internet is deprecated: use :func:`pyorbital.elements.read_elements`, which reads
    also Orbit Mean-Elements Message (OMM) files. Creating the instance from *line1* and *line2*
    is supported.

    The *tle_file* keyword argument is a deprecated alias of *filename*.
    """

    def __init__(self, platform, filename=None, line1=None, line2=None, tle_file=None):
        """Init."""
        super().__init__(platform)
        if tle_file is not None:
            # No separate warning for the keyword, reading a file with the Tle class warns anyway
            if filename is not None:
                raise ValueError("Give either 'filename' or the deprecated 'tle_file', not both")
            filename = tle_file
        self._filename = filename
        self._line1 = line1
        self._line2 = line2

        self._read_tle()
        self._checksum()
        self._parse_tle()

    @property
    def line1(self):
        """Return first TLE line."""
        return self._line1

    @property
    def line2(self):
        """Return second TLE line."""
        return self._line2

    def _checksum(self):
        """Calculate checksum for the current TLE."""
        for line in [self._line1, self._line2]:
            check = 0
            for char in line[:-1]:
                if char.isdigit():
                    check += int(char)
                if char == "-":
                    check += 1

            if (check % 10) != int(line[-1]):
                raise ChecksumError(self._platform + " " + line)

    def _read_tle(self):
        """Read TLE data."""
        if self._line1 is not None and self._line2 is not None:
            self._line1, self._line2 = self._line1.strip(), self._line2.strip()
            return
        warnings.warn("Reading TLE files with the Tle class is deprecated, use "
                      "pyorbital.elements.read_elements() instead. It reads also Orbit Mean-Elements "
                      "Message (OMM) files.", DeprecationWarning, stacklevel=3)
        omm_data = _read_omm_text(self._filename)
        if omm_data is not None:
            _, fmt, source = omm_data
            raise ValueError(f"{source} is an Orbit Mean-Elements Message ({fmt.upper()}) file, which the "
                             "Tle class can't read. Use pyorbital.elements.read_elements() instead.")
        self._line1, self._line2 = _find_tle_lines(self._platform, self._filename)

    def _parse_tle(self):
        """Parse values from TLE data."""
        def _read_tle_decimal(rep):
            """Convert *rep* to decimal value."""
            if rep[0] in ["-", " ", "+"]:
                digits = rep[1:-2].strip()
                val = rep[0] + "." + digits + "e" + rep[-2:]
            else:
                digits = rep[:-2].strip()
                val = "." + digits + "e" + rep[-2:]

            return float(val)

        self.satnumber = self._line1[2:7]
        self.classification = self._line1[7]
        self.id_launch_year = self._line1[9:11]
        self.id_launch_number = self._line1[11:14]
        self.id_launch_piece = self._line1[14:17]
        self.epoch_year = self._line1[18:20]
        self.epoch_day = float(self._line1[20:32])
        self.epoch = \
            np.datetime64(dt.datetime.strptime(self.epoch_year, "%y") +
                          dt.timedelta(days=self.epoch_day - 1), "us")
        self.mean_motion_derivative = float(self._line1[33:43])
        self.mean_motion_sec_derivative = _read_tle_decimal(self._line1[44:52])
        self.bstar = _read_tle_decimal(self._line1[53:61])
        try:
            self.ephemeris_type = int(self._line1[62])
        except ValueError:
            self.ephemeris_type = 0
        self.element_number = int(self._line1[64:68])

        self.inclination = float(self._line2[8:16])
        self.right_ascension = float(self._line2[17:25])
        self.eccentricity = int(self._line2[26:33]) * 10 ** -7
        self.arg_perigee = float(self._line2[34:42])
        self.mean_anomaly = float(self._line2[43:51])
        self.mean_motion = float(self._line2[52:63])
        self.orbit = int(self._line2[63:68])

    def to_omm_dict(self):
        """Return the TLE elements as a dictionary of Orbit Mean-Elements Message (OMM) keywords."""
        return omm.tle_to_omm_dict(self)


def _get_local_tle_path_from_env():
    """Get the path to possible local TLE files using the environment variable."""
    return os.environ.get("TLES")


def _find_tle_lines(platform, filename=None):
    """Find the TLE lines of *platform* from *filename*, the TLES files or the internet."""
    uris, open_func = _get_uris_and_open_func(filename=filename)
    tle = _get_first_tle(uris, open_func, platform=platform)
    if not tle:
        raise KeyError("Found no TLE entry for '%s'" % platform)
    line1, line2 = tle.split("\n")
    return line1, line2


def _get_uris_and_open_func(filename=None):
    """Get the uri's and the adequate file open call for the TLE files."""
    local_tle_path = _get_local_tle_path_from_env()

    if filename:
        uris, open_func = _get_file_uris_and_open_method(filename)
    elif local_tle_path:
        uris, open_func = _get_local_uris_and_open_method(local_tle_path)
    else:
        uris, open_func = _get_internet_uris_and_open_method()
    return uris, open_func


def _get_file_uris_and_open_method(filename):
    if isinstance(filename, io.StringIO):
        uris = (filename,)
        open_func = _dummy_open_stringio
    elif "ADMIN_MESSAGE" in filename:
        uris = (io.StringIO(read_tle_from_mmam_xml_file(filename)),)
        open_func = _dummy_open_stringio
    else:
        uris = (filename,)
        open_func = _open
    return uris, open_func


def _open(filename):
    return io.open(filename, "rb")


def _get_local_uris_and_open_method(local_tle_path):
    # TODO: get the TLE file closest in time to the actual satellite
    # overpass, NOT the latest!
    list_of_tle_files = glob.glob(local_tle_path)
    if list_of_tle_files:
        uris = (max(list_of_tle_files, key=os.path.getctime), )
        LOGGER.debug("Reading TLE from %s", uris[0])
        open_func = _open
    else:
        if config.get("fetch_from_celestrak", None) is not True:
            warn("In the future, implicit downloads of TLEs from Celestrak will be disabled by default. "
                 "You can enable it (and remove this warning) by setting PYORBITAL_FETCH_FROM_CELESTRAK to True.",
                 DeprecationWarning)
        LOGGER.warning("TLES environment variable points to no TLE files")
        throttle_warning = "TLEs will be downloaded from Celestrak, which can throttle the connection."
        LOGGER.warning(throttle_warning)
        warnings.warn(throttle_warning)

        uris, open_func = _get_internet_uris_and_open_method()

    return uris, open_func


def _get_internet_uris_and_open_method():
    LOGGER.debug("Fetch TLE from the internet.")
    return TLE_URLS, urlopen


def _get_first_tle(uris, open_func, platform=""):
    return _get_tles_from_uris(uris, open_func, platform=platform, only_first=True)


def _get_tles_from_uris(uris, open_func, platform="", only_first=True):
    tles = []
    for url in uris:
        tles += _get_tles_from_url(url, open_func, platform, only_first)
    if only_first:
        if tles:
            return tles[0]
        return ""
    return tles


@contextlib.contextmanager
def _uri_open(uri, open_func):
    file_obj = open_func(uri)
    try:
        yield file_obj
    finally:
        if hasattr(file_obj, "close"):
            file_obj.close()


def _get_tles_from_url(url, open_func, platform, only_first):
    with _uri_open(url, open_func) as fid:
        open_is_dummy = open_func == _dummy_open_stringio
        tles = []
        for l_0 in fid:
            tle = _decode_lines(fid, l_0, platform, only_first, open_is_dummy=open_is_dummy)
            if tle:
                if only_first:
                    return [tle]
                tles.append(tle)
        return tles


def _decode(itm):
    if isinstance(itm, str):
        return itm
    return itm.decode("utf-8")


def _decode_lines(fid, l_0, platform, only_first, open_is_dummy=False):
    designator = "1 " + SATELLITES.get(platform, "")
    tle = ""
    l_0 = _decode(l_0)
    if l_0.strip() == platform and platform != "":
        tle = _decode_lines_with_platform_header(fid)
    elif l_0.strip().startswith(designator):
        tle = _decode_lines_without_platform_header(fid, l_0, platform, only_first, open_is_dummy)
    elif l_0.startswith(platform) and platform not in SATELLITES:
        LOGGER.debug("Found a possible match: %s?", str(l_0.strip()))

    return tle


def _decode_lines_with_platform_header(fid):
    l_1 = _decode(next(fid))
    l_2 = _decode(next(fid))
    tle = _merge_tle_from_two_lines(l_1, l_2)
    return tle


def _decode_lines_without_platform_header(fid, l_0, platform, only_first, open_is_dummy):
    tle = ""
    if (platform in SATELLITES or not only_first) or open_is_dummy:
        l_1 = l_0
        l_2 = _decode(next(fid))
        tle = _merge_tle_from_two_lines(l_1, l_2)
        if platform:
            LOGGER.debug("Found platform %s, ID: %s", platform, SATELLITES[platform])
    return tle


def _merge_tle_from_two_lines(l_1, l_2):
    """Merge line1 and line2 to fulle TLE string."""
    return l_1.strip() + "\n" + l_2.strip()


PLATFORM_NAMES_TABLE = "(satid text primary key, platform_name text)"
SATID_TABLE = ("'{}' (epoch date primary key, tle text, insertion_time date,"
               " source text)")
SATID_VALUES = "INSERT INTO '{}' VALUES (?, ?, ?, ?)"
PLATFORM_VALUES = "INSERT INTO platform_names VALUES (?, ?)"

MEAN_ELEMENTS_TABLE_NAME = "mean_elements"
DB_SCHEMA_VERSION = 2
# Database column name, OMM keyword and column type
_DB_COLUMNS = (
    ("norad_cat_id", "NORAD_CAT_ID", "integer not null"),
    ("epoch", "EPOCH", "text not null"),
    ("object_name", "OBJECT_NAME", "text"),
    ("object_id", "OBJECT_ID", "text"),
    ("classification_type", "CLASSIFICATION_TYPE", "text"),
    ("mean_motion", "MEAN_MOTION", "real"),
    ("eccentricity", "ECCENTRICITY", "real"),
    ("inclination", "INCLINATION", "real"),
    ("ra_of_asc_node", "RA_OF_ASC_NODE", "real"),
    ("arg_of_pericenter", "ARG_OF_PERICENTER", "real"),
    ("mean_anomaly", "MEAN_ANOMALY", "real"),
    ("ephemeris_type", "EPHEMERIS_TYPE", "integer"),
    ("element_set_no", "ELEMENT_SET_NO", "integer"),
    ("rev_at_epoch", "REV_AT_EPOCH", "integer"),
    ("bstar", "BSTAR", "real"),
    ("mean_motion_dot", "MEAN_MOTION_DOT", "real"),
    ("mean_motion_ddot", "MEAN_MOTION_DDOT", "real"),
    ("originator", "ORIGINATOR", "text"),
    ("creation_date", "CREATION_DATE", "text"),
)
MEAN_ELEMENTS_TABLE = ("(" + ", ".join(f"{col} {col_type}" for col, _, col_type in _DB_COLUMNS) +
                       ", source_format text, raw text, source text, insertion_time text,"
                       " primary key (norad_cat_id, epoch))")


LEGACY_READ_FILES_DOWNLOADER = "read_tle_files"


class Downloader(object):
    """Class for downloading TLE data."""

    def __init__(self, config):
        """Init."""
        self.config = config

    def fetch_plain_tle(self):
        """Fetch plain text-formated TLE data."""
        if "fetch_plain_tle" in self.config["downloaders"]:
            sources = self.config["downloaders"]["fetch_plain_tle"]
            return self._fetch_plain_tle_for_sources(sources)
        return {}


    @staticmethod
    def _fetch_plain_tle_for_sources(sources):
        tles = {}
        for source in sources:
            tles[source] = []
            failures = []
            for uri in sources[source]:
                req = Downloader._fetch_uri(uri)
                if req and req.status_code == 200:
                    tles[source] += _parse_elements_for_downloader((req.text,), io.StringIO)
                else:
                    failures.append(uri)
            if len(failures) > 0:
                logging.error(
                    "Could not fetch TLEs from %s, %d failure(s): [%s]",
                    source, len(failures), ", ".join(failures))
            logging.info("Downloaded %d TLEs from %s", len(tles[source]), source)
        return tles

    @staticmethod
    def _fetch_uri(uri):
        try:
            req = requests.get(uri, timeout=15)  # 15 seconds
        except requests.exceptions.Timeout:
            logging.error(f"Failed to make request to {str(uri)} within 15 seconds!")
            req = None
        return req

    def fetch_spacetrack(self):
        """Fetch TLE or OMM data from Space-Track.

        By default TLE data are downloaded. Setting ``format: json`` in the
        ``fetch_spacetrack`` configuration downloads OMM data in JSON format instead.
        """
        tles = []
        spacetrack_config = self.config["downloaders"]["fetch_spacetrack"]
        login_url = "https://www.space-track.org/ajaxauth/login"
        satids = ",".join([str(key) for key in self.config["platforms"]])
        data_format = spacetrack_config.get("format", "tle")
        download_url = self._get_spacetrack_download_url(data_format, satids)

        user = spacetrack_config["user"]
        password = spacetrack_config["password"]
        credentials = {"identity": user, "password": password}

        with requests.Session() as session:
            # Login
            req = session.post(login_url, data=credentials)

            if req.status_code != 200:
                logging.error("Could not login to Space-Track")
                return tles

            # Get the data
            req = session.get(download_url)

            if req.status_code == 200:
                tles = _parse_elements_for_downloader((req.text,), io.StringIO)
            else:
                logging.error("Could not retrieve TLEs from Space-Track")

        logging.info("Downloaded %d TLEs from %s", len(tles), "spacetrack")

        return tles

    @staticmethod
    def _get_spacetrack_download_url(data_format, satids):
        if data_format == "tle":
            download_url = ("https://www.space-track.org/basicspacedata/query/"
                            f"class/tle_latest/ORDINAL/1/NORAD_CAT_ID/{satids}/format/tle")
        elif data_format == "json":
            download_url = ("https://www.space-track.org/basicspacedata/query/"
                            f"class/gp/NORAD_CAT_ID/{satids}/format/json")
        else:
            raise ValueError(f"Unsupported Space-Track format {data_format!r}, use 'tle' or 'json'")
        return download_url

    def read_files(self):
        """Read TLE and OMM data from files.

        The format of each file is detected automatically. The files are configured in the
        ``read_files`` downloader configuration, or in the deprecated ``read_tle_files`` one.
        """
        paths = self._get_read_files_config()["paths"]

        # Collect filenames
        fnames = collect_filenames(paths)
        tles = _parse_elements_for_downloader(fnames, open)
        logging.info("Loaded %d TLEs from local files", len(tles))

        return tles

    def read_tle_files(self):
        """Read TLE and OMM data from files.

        Deprecated, use :meth:`read_files` instead.
        """
        warnings.warn("Downloader.read_tle_files() is deprecated, use Downloader.read_files() instead.",
                      DeprecationWarning, stacklevel=2)
        return self.read_files()

    def _get_read_files_config(self):
        downloaders = self.config["downloaders"]
        if LEGACY_READ_FILES_DOWNLOADER not in downloaders:
            return downloaders["read_files"]
        if "read_files" in downloaders:
            raise ValueError("Both 'read_files' and the deprecated 'read_tle_files' downloaders are configured, "
                             "use only 'read_files'.")
        msg = "The 'read_tle_files' downloader configuration is deprecated, rename it to 'read_files'."
        logging.warning(msg)
        warnings.warn(msg, DeprecationWarning, stacklevel=3)
        return downloaders[LEGACY_READ_FILES_DOWNLOADER]

    def read_xml_admin_messages(self):
        """Read Eumetsat admin messages in XML format."""
        paths = self.config["downloaders"]["read_xml_admin_messages"]["paths"]
        tles = read_tles_from_mmam_xml_files(paths)
        logging.info("Loaded %d TLEs from admin message XML files", len(tles))

        return tles

    def fetch_n2yo(self):
        """Fetch TLE data from N2YO."""
        tles = []
        api_key = self.config["downloaders"]["fetch_n2yo"]["api_key"]
        for platform in self.config["platforms"]:
            url = f"https://api.n2yo.com/rest/v1/satellite/tle/{platform}&apiKey={api_key}"
            req = requests.get(url, timeout=10)
            if req.status_code == 200:
                tles.append(_parse_n2yo_response(req.text))
            else:
                logging.error("Could not retrieve TLEs from N2YO for platform %s", platform)

        logging.info("Downloaded %d TLEs from %s", len(tles), "n2yo")

        return tles

def _parse_tles_for_downloader(item, open_func):
    tles = []
    for tle in _get_tles_from_uris(item, open_func, platform="", only_first=False):
        line1, line2 = tle.split("\n")
        tles.append(Tle("", line1=line1, line2=line2))
    return tles


def _parse_elements_for_downloader(items, open_func):
    """Parse TLE and OMM data from files or strings in *items*.

    The format of each item is detected separately. Returns a list of
    :class:`Tle` and :class:`pyorbital.omm.OMM` instances.
    """
    elements = []
    for item in items:
        with _uri_open(item, open_func) as fid:
            text = _decode(fid.read())
        fmt = omm.detect_format(text)
        if fmt == "tle":
            elements += _parse_tles_for_downloader((text,), io.StringIO)
            continue
        try:
            elements += omm.read_records(text, fmt)
        except (ValueError, SyntaxError) as err:
            logging.error("Could not parse OMM data: %s", str(err))
    return elements


def _parse_n2yo_response(text):
    """Parse N2YO API response and return a StringIO object containing the TLE."""
    data = json.loads(text)
    line1, line2 = data["tle"].split("\n")
    return Tle("", line1=line1, line2=line2)


def collect_filenames(paths):
    """Collect all filenames from *paths*."""
    fnames = []
    for path in paths:
        if "*" in path:
            fnames += glob.glob(path)
        else:
            if not os.path.exists(path):
                logging.error("File %s doesn't exist.", path)
                continue
            fnames += [path]
    return fnames


def read_tles_from_mmam_xml_files(paths):
    """Read TLE data from a list of MMAM XMl file (EUMETSAT).

    MMAM = Multi-Mission Administration Message
    """
    fnames = collect_filenames(paths)
    tles = []
    for fname in fnames:
        data = read_tle_from_mmam_xml_file(fname).split("\n")
        for two_lines in _group_iterable_to_chunks(2, data):
            tles.append(Tle("", line1=two_lines[0], line2=two_lines[1]))
    return tles


def read_tle_from_mmam_xml_file(fname):
    """Read TLE data from MMAM XMl file (EUMETSAT)."""
    tree = ET.parse(fname)
    root = tree.getroot()
    data = []
    for nav in root.findall(".//navigation"):
        data.append(nav.find(".//line-1").text)
        data.append(nav.find(".//line-2").text)

    return "\n".join(data)


def _group_iterable_to_chunks(n, iterable, fillvalue=None):
    """Collect data into fixed-length chunks or blocks."""
    # _group_iterable_to_chunks(3, 'ABCDEFG', 'x') --> ABC DEF Gxx"
    args = [iter(iterable)] * n
    return zip_longest(fillvalue=fillvalue, *args)


class SQLiteTLE(object):
    """Store TLE and OMM data in a sqlite3 database.

    The orbital elements of all the satellites are stored as individual values in a
    single table, ``mean_elements``, together with the original data.

    Databases created with pyorbital versions before OMM support have a separate table
    for each satellite holding the raw TLE data. These can be converted with
    :meth:`migrate_legacy_db`. Until that, the legacy tables are only read when writing
    the output files, and new data are added only to the new table.
    """

    def __init__(self, db_location, platforms, writer_config):
        """Init."""
        self.db = sqlite3.connect(db_location)
        self.platforms = platforms
        self.writer_config = writer_config
        self.updated = False

        with self.db:
            self._create_platform_names_table_if_not_exists()
            legacy_tables = self._legacy_tables()
            self._create_mean_elements_table_if_not_exists(legacy_tables)
        if legacy_tables and not self.is_migrated:
            logging.warning("The database has %d table(s) in the legacy TLE format. New data are stored only "
                            "in the '%s' table. Migrate the old data with 'fetch_tles --migrate-db'.",
                            len(legacy_tables), MEAN_ELEMENTS_TABLE_NAME)

    def _create_platform_names_table_if_not_exists(self):
        if not table_exists(self.db, "platform_names"):
            self.db.execute("CREATE TABLE platform_names " + PLATFORM_NAMES_TABLE)
            logging.info("Created database table 'platform_names'")

    def _create_mean_elements_table_if_not_exists(self, legacy_tables):
        if not table_exists(self.db, MEAN_ELEMENTS_TABLE_NAME):
            self.db.execute(f"CREATE TABLE {MEAN_ELEMENTS_TABLE_NAME} {MEAN_ELEMENTS_TABLE}")
            logging.info("Created database table '%s'", MEAN_ELEMENTS_TABLE_NAME)
            if not legacy_tables:
                self._set_schema_version(DB_SCHEMA_VERSION)

    @property
    def platforms(self):
        """Get the configured platforms as a dictionary of satellite ID strings and platform names."""
        return self._platforms

    @platforms.setter
    def platforms(self, platforms):
        self._platforms = {_normalize_satid(satid): name for satid, name in platforms.items()}

    @property
    def writer_configs(self):
        """Get the text writer configurations as a list.

        The writer configuration can be given either as a single dictionary or as a list of them.
        """
        if isinstance(self.writer_config, (list, tuple)):
            return list(self.writer_config)
        return [self.writer_config]

    @property
    def is_migrated(self):
        """Check if the database uses the current schema with all the data in the 'mean_elements' table."""
        return self.db.execute("PRAGMA user_version").fetchone()[0] >= DB_SCHEMA_VERSION

    def _set_schema_version(self, version):
        self.db.execute(f"PRAGMA user_version = {int(version)}")

    def _legacy_tables(self):
        """Get the names of the per-satellite tables used before OMM support."""
        query = "SELECT name FROM sqlite_master WHERE type='table' AND name NOT LIKE 'sqlite_%'"
        names = [row[0] for row in self.db.execute(query).fetchall()]
        legacy = []
        for name in names:
            if name in ("platform_names", MEAN_ELEMENTS_TABLE_NAME):
                continue
            columns = {row[1] for row in self.db.execute(f"PRAGMA table_info('{name}')")}  # nosec
            if {"epoch", "tle", "insertion_time", "source"} <= columns:
                legacy.append(name)
        return legacy

    def update_db(self, tle, source):
        """Update the collected data.

        The *tle* can be either a :class:`Tle` or an :class:`pyorbital.omm.OMM` instance.
        Data with an epoch (within 1 ms) already in the database are not added.
        """
        num = _normalize_satid(tle.satnumber)
        if num not in self.platforms:
            return
        tle.platform_name = self.platforms[num]
        record = tle.to_omm_dict()
        with self.db:
            self._add_platform_name(num)
            inserted = self._insert(tle, record, source, _utcnow().isoformat())
        if inserted:
            logging.info("Added orbital elements for %s (%s), epoch: %s, source: %s",
                         num, self.platforms[num], omm.format_epoch(record["EPOCH"]), source)
            self.updated = True

    def _add_platform_name(self, num):
        cur = self.db.execute("INSERT OR IGNORE INTO platform_names VALUES (?, ?)", (num, self.platforms[num]))
        if cur.rowcount:
            logging.info("Added platform name '%s' for ID '%s'", self.platforms[num], num)

    def _insert(self, elements, record, source, insertion_time):
        """Insert the elements to the database, if the epoch isn't already there. Return True if data were added."""
        norad_id = int(record["NORAD_CAT_ID"])
        epoch = omm.parse_epoch(record["EPOCH"])
        if self._has_epoch(norad_id, epoch):
            return False
        if isinstance(elements, Tle):
            source_format = "tle"
            raw = "\n".join([elements.line1, elements.line2])
        else:
            source_format = getattr(elements, "source_format", "json")
            raw = json.dumps(omm.record_to_jsonable(record))
        values = [norad_id, omm.format_epoch(epoch)]
        values += [_db_value(record.get(keyword)) for _, keyword, _ in _DB_COLUMNS[2:]]
        values += [source_format, raw, source, insertion_time]
        columns = [col for col, _, _ in _DB_COLUMNS] + ["source_format", "raw", "source", "insertion_time"]
        query = (f"INSERT OR IGNORE INTO {MEAN_ELEMENTS_TABLE_NAME} ({', '.join(columns)}) "
                 f"VALUES ({', '.join('?' * len(columns))})")
        return self.db.execute(query, values).rowcount > 0

    def _has_epoch(self, norad_id, epoch):
        tolerance = np.timedelta64(1, "ms")
        query = (f"SELECT 1 FROM {MEAN_ELEMENTS_TABLE_NAME} "  # nosec B608 - constant table name
                 "WHERE norad_cat_id = ? AND epoch BETWEEN ? AND ? LIMIT 1")
        args = (norad_id, omm.format_epoch(epoch - tolerance), omm.format_epoch(epoch + tolerance))
        return self.db.execute(query, args).fetchone() is not None

    def migrate_legacy_db(self):
        """Copy the data from the legacy per-satellite TLE tables to the 'mean_elements' table.

        The legacy tables are left untouched, so older pyorbital versions can still use the
        database. Running the migration again doesn't duplicate the data.

        Returns:
            Dictionary of legacy table names and (number of migrated entries, number of entries) tuples.
        """
        counts = {}
        with self.db:
            for table in self._legacy_tables():
                counts[table] = self._migrate_legacy_table(table)
            self._set_schema_version(DB_SCHEMA_VERSION)
        return counts

    def _migrate_legacy_table(self, table):
        query = f"SELECT epoch, tle, insertion_time, source FROM '{table}' ORDER BY epoch"  # nosec
        rows = self.db.execute(query).fetchall()  # nosec
        migrated = 0
        for _epoch, tle_text, insertion_time, source in rows:
            try:
                line1, line2 = tle_text.strip().split("\n")
                tle = Tle("", line1=line1, line2=line2)
            except (ValueError, ChecksumError) as err:
                logging.warning("Skipping invalid TLE in table '%s': %s", table, str(err))
                continue
            if self._insert(tle, tle.to_omm_dict(), source, insertion_time):
                migrated += 1
        logging.info("Migrated %d of %d entries from legacy table '%s'", migrated, len(rows), table)
        return (migrated, len(rows))

    def write_files(self):
        """Write the latest orbital elements of all the platforms to files.

        Each writer configuration produces its own file(s) in the configured
        ``output_format``: ``tle`` (default), ``kvn``, ``xml`` or ``json``.
        If the ``filename_pattern`` has ``{platform_name}`` or ``{norad_cat_id}``
        placeholders, a separate file is written for each platform.
        """
        for writer_config in self.writer_configs:
            self._write_files(writer_config)

    def write_tle_txt(self):
        """Write the latest orbital elements to files.

        Kept for backwards compatibility, use :meth:`write_files` instead.
        """
        self.write_files()

    def _write_files(self, writer_config):
        if not self.updated and not writer_config.get("write_always", False):
            return
        output_format = writer_config.get("output_format", "tle").lower()
        if output_format != "tle" and output_format not in omm.WRITERS:
            raise ValueError(f"Unsupported output format {output_format!r}")
        pattern = _utcnow().strftime(os.path.join(writer_config["output_dir"],
                                                  writer_config["filename_pattern"]))
        latest = self._get_latest_elements()
        if "{platform_name}" in pattern or "{norad_cat_id}" in pattern:
            groups = [(_fill_filename_placeholders(pattern, item), [item]) for item in latest]
        else:
            groups = [(pattern, latest)]
        for fname, items in groups:
            text, count = _format_elements(items, output_format, writer_config)
            if count == 0:
                logging.warning("No data to write to %s", fname)
                continue
            _write_text_file(fname, text)
            logging.info("Wrote %d orbital element sets to %s", count, fname)

    def _get_latest_elements(self):
        """Get the latest elements as (satid, platform name, Tle or OMM instance) tuples."""
        latest = []
        for satid, platform_name in self.platforms.items():
            epoch, elements = self._get_latest_for_satid(satid)
            if elements is None:
                logging.warning("No orbital elements for '%s' (%s) in the database", satid, platform_name)
                continue
            age = (np.datetime64(_utcnow(), "us") - epoch) / np.timedelta64(1, "h")
            logging.info("Latest TLE for '%s' (%s) is %d hours old.", satid, platform_name, int(age))
            latest.append((satid, platform_name, elements))
        return latest

    def _get_latest_for_satid(self, satid):
        query = (f"SELECT epoch, source_format, raw FROM {MEAN_ELEMENTS_TABLE_NAME} "  # nosec B608
                 "WHERE norad_cat_id = ? ORDER BY epoch DESC LIMIT 1")
        row = self.db.execute(query, (omm.alpha5_to_int(satid),)).fetchone()
        epoch, elements = None, None
        if row is not None:
            epoch = np.datetime64(row[0], "us")
            elements = _elements_from_db(row[1], row[2])
        if not self.is_migrated and table_exists(self.db, satid):
            query = f"SELECT epoch, tle FROM '{satid}' ORDER BY epoch DESC LIMIT 1"  # nosec
            legacy_row = self.db.execute(query).fetchone()  # nosec
            if legacy_row is not None:
                legacy_epoch = np.datetime64(legacy_row[0], "us")
                if epoch is None or legacy_epoch > epoch:
                    epoch, elements = legacy_epoch, _elements_from_db("tle", legacy_row[1])
        return epoch, elements

    def close(self):
        """Close the database."""
        self.db.close()


def _db_value(value):
    if isinstance(value, np.datetime64):
        return omm.format_epoch(value)
    if isinstance(value, np.generic):
        return value.item()
    return value


def _elements_from_db(source_format, raw):
    if source_format == "tle":
        line1, line2 = raw.strip().split("\n")
        return Tle("", line1=line1, line2=line2)
    return OMM(json.loads(raw), source_format=source_format)


def _fill_filename_placeholders(pattern, item):
    satid, platform_name, _ = item
    safe_name = str(platform_name).replace(os.sep, "_")
    return (pattern.replace("{platform_name}", safe_name)
            .replace("{norad_cat_id}", str(omm.alpha5_to_int(satid))))


def _format_elements(items, output_format, writer_config):
    """Format the elements to text. Return the text and the number of element sets in it."""
    if output_format == "tle":
        data = []
        count = 0
        for satid, platform_name, elements in items:
            try:
                lines = [elements.line1, elements.line2]
            except ValueError as err:
                logging.warning("Can't write '%s' (%s) as TLE: %s", satid, platform_name, str(err))
                continue
            if writer_config.get("write_name", False):
                data.append(platform_name)
            data += lines
            count += 1
        # Add a line-change after the last entry
        return "\n".join(data) + "\n", count

    records = []
    for _satid, platform_name, elements in items:
        record = elements.to_omm_dict()
        if record.get("OBJECT_NAME") in (None, "", "UNKNOWN"):
            record["OBJECT_NAME"] = platform_name
        if "originator" in writer_config:
            record.setdefault("ORIGINATOR", writer_config["originator"])
        records.append(record)
    return omm.WRITERS[output_format](records), len(records)


def _write_text_file(fname, text):
    out_dir = os.path.dirname(fname)
    if out_dir and not os.path.exists(out_dir):
        os.makedirs(out_dir)
        logging.info("Created directory %s", out_dir)
    with open(fname, "w") as fid:
        fid.write(text)


def table_exists(db, name):
    """Check if the table 'name' exists in the database."""
    name = str(name)
    query = "SELECT 1 FROM sqlite_master WHERE type='table' and name=?"
    return db.execute(query, (name,)).fetchone() is not None  # nosec


def _utcnow():
    return dt.datetime.now(tz=dt.timezone.utc).replace(tzinfo=None)

def main():
    """Run a test TLE reading."""
    tle_data = read("Noaa-19")
    print(tle_data)


if __name__ == "__main__":
    main()
