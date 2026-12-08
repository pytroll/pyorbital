"""Read and write CCSDS Orbit Mean-Elements Messages (OMM).

The OMM is defined in the CCSDS 502.0-B-3 standard (Orbit Data Messages,
https://ccsds.org/Pubs/502x0b3e1.pdf) in two encodings: Keyword=Value
Notation (KVN) and XML. Space-Track and CelesTrak also provide a JSON
variant that uses the same keywords as the KVN format.

Only mean elements usable with the SGP4/SDP4 propagator are supported.

.. note::

   The CCSDS standard defines ``MEAN_MOTION_DOT`` and ``MEAN_MOTION_DDOT``
   as the true time derivatives of the mean motion, which would need to be
   divided by 2 and 6 to get the corresponding TLE values. All the common
   data providers (Space-Track, CelesTrak, EU SST) however put the TLE values
   in these fields as-is, so that convention is used here as well.

This module only handles the parsing and formatting of the messages. The
platform name lookups are done in :mod:`pyorbital.tlefile`.
"""

import json
import re
import warnings
import xml.etree.ElementTree as ET  # nosec - only used for writing XML

import defusedxml.ElementTree as DET
import numpy as np

DEFAULT_OMM_VERSION = "3.0"

HEADER_KEYWORDS = ("CCSDS_OMM_VERS", "CLASSIFICATION", "CREATION_DATE", "ORIGINATOR", "MESSAGE_ID")
METADATA_KEYWORDS = ("OBJECT_NAME", "OBJECT_ID", "CENTER_NAME", "REF_FRAME", "REF_FRAME_EPOCH",
                     "TIME_SYSTEM", "MEAN_ELEMENT_THEORY")
MEAN_ELEMENTS_KEYWORDS = ("EPOCH", "SEMI_MAJOR_AXIS", "MEAN_MOTION", "ECCENTRICITY", "INCLINATION",
                          "RA_OF_ASC_NODE", "ARG_OF_PERICENTER", "MEAN_ANOMALY", "GM")
SPACECRAFT_KEYWORDS = ("MASS", "SOLAR_RAD_AREA", "SOLAR_RAD_COEFF", "DRAG_AREA", "DRAG_COEFF")
TLE_PARAMETER_KEYWORDS = ("EPHEMERIS_TYPE", "CLASSIFICATION_TYPE", "NORAD_CAT_ID", "ELEMENT_SET_NO",
                          "REV_AT_EPOCH", "BSTAR", "BTERM", "MEAN_MOTION_DOT", "MEAN_MOTION_DDOT", "AGOM")
COVARIANCE_KEYWORDS = ("COV_REF_FRAME",
                       "CX_X", "CY_X", "CY_Y", "CZ_X", "CZ_Y", "CZ_Z",
                       "CX_DOT_X", "CX_DOT_Y", "CX_DOT_Z", "CX_DOT_X_DOT",
                       "CY_DOT_X", "CY_DOT_Y", "CY_DOT_Z", "CY_DOT_X_DOT", "CY_DOT_Y_DOT",
                       "CZ_DOT_X", "CZ_DOT_Y", "CZ_DOT_Z", "CZ_DOT_X_DOT", "CZ_DOT_Y_DOT", "CZ_DOT_Z_DOT")

# XML tags of the logical blocks in the OMM data section
_DATA_BLOCKS = (("meanElements", MEAN_ELEMENTS_KEYWORDS),
                ("spacecraftParameters", SPACECRAFT_KEYWORDS),
                ("tleParameters", TLE_PARAMETER_KEYWORDS),
                ("covarianceMatrix", COVARIANCE_KEYWORDS))
_STRUCTURAL_XML_TAGS = {"ndm", "omm", "header", "body", "segment", "metadata", "data",
                        "userDefinedParameters"} | {block for block, _ in _DATA_BLOCKS}

_INT_KEYWORDS = {"EPHEMERIS_TYPE", "NORAD_CAT_ID", "ELEMENT_SET_NO", "REV_AT_EPOCH"}
_FLOAT_KEYWORDS = (set(MEAN_ELEMENTS_KEYWORDS) | set(SPACECRAFT_KEYWORDS) | set(TLE_PARAMETER_KEYWORDS)
                   | set(COVARIANCE_KEYWORDS)) - _INT_KEYWORDS - {"EPOCH", "CLASSIFICATION_TYPE", "COV_REF_FRAME"}
_EPOCH_KEYWORDS = {"EPOCH"}

_REQUIRED_KEYWORDS = ("EPOCH", "MEAN_MOTION", "ECCENTRICITY", "INCLINATION", "RA_OF_ASC_NODE",
                      "ARG_OF_PERICENTER", "MEAN_ANOMALY")
_DEFAULTS = {
    "CENTER_NAME": "EARTH",
    "REF_FRAME": "TEME",
    "TIME_SYSTEM": "UTC",
    "MEAN_ELEMENT_THEORY": "SGP4",
    "EPHEMERIS_TYPE": 0,
    "CLASSIFICATION_TYPE": "U",
    "ELEMENT_SET_NO": 999,
    "REV_AT_EPOCH": 0,
    "BSTAR": 0.0,
    "MEAN_MOTION_DOT": 0.0,
    "MEAN_MOTION_DDOT": 0.0,
}
SUPPORTED_MEAN_ELEMENT_THEORIES = ("SGP4", "SGP", "SGP/SGP4", "SDP4", "SGP4/SDP4")

# Mapping from OMM keywords to the attribute names used in pyorbital.tlefile.Tle
OMM_TO_TLE_ATTRIBUTES = {
    "EPOCH": "epoch",
    "MEAN_MOTION": "mean_motion",
    "ECCENTRICITY": "eccentricity",
    "INCLINATION": "inclination",
    "RA_OF_ASC_NODE": "right_ascension",
    "ARG_OF_PERICENTER": "arg_perigee",
    "MEAN_ANOMALY": "mean_anomaly",
    "EPHEMERIS_TYPE": "ephemeris_type",
    "CLASSIFICATION_TYPE": "classification",
    "ELEMENT_SET_NO": "element_number",
    "REV_AT_EPOCH": "orbit",
    "BSTAR": "bstar",
    "MEAN_MOTION_DOT": "mean_motion_derivative",
    "MEAN_MOTION_DDOT": "mean_motion_sec_derivative",
}

ALPHA5_LETTERS = "ABCDEFGHJKLMNPQRSTUVWXYZ"
MAX_TLE_SATID = 339999

_KVN_UNITS = re.compile(r"\s*\[[^\]]*\]\s*$")
_KVN_OMM_START = re.compile(r"^\s*CCSDS_OMM_VERS\s*=", re.MULTILINE)
_XML_OMM_TAG = re.compile(r"<(?:[\w.-]+:)?omm[\s>/]")
_CALENDAR_EPOCH = re.compile(r"^(\d{4})-(\d{2})-(\d{2})T(\d{2}):(\d{2}):(\d{2})(\.\d*)?Z?$")
_DOY_EPOCH = re.compile(r"^(\d{4})-(\d{3})T(\d{2}):(\d{2}):(\d{2})(\.\d*)?Z?$")
_OBJECT_ID = re.compile(r"^(\d{4})-(\d{3})([A-Z]{1,3})$")

_DETECTION_HEAD_SIZE = 65536


def _normalize_satid(satid):
    """Convert satellite ID to the string used in the database.

    Purely numeric IDs have leading zeros and whitespace removed. Numeric IDs between 100000
    and 339999 are converted to Alpha-5 format used in the TLEs (e.g. 100910 -> 'A0910'). IDs
    already in Alpha-5 format are kept as-is. Larger IDs, which can't be represented in TLEs,
    are kept as plain numbers.
    """
    satid = str(satid).strip()
    if not satid.isdigit():
        return satid
    num = int(satid)
    if num < 100000 or num > MAX_TLE_SATID:
        return str(num)
    prefix, rest = divmod(num, 10000)
    return f"{ALPHA5_LETTERS[prefix - 10]}{rest:04d}"


def alpha5_to_int(satid):
    """Convert a satellite ID, possibly in Alpha-5 format (e.g. 'A0910'), to an integer."""
    satid = str(satid).strip()
    if satid.isdigit():
        return int(satid)
    letter, rest = satid[0].upper(), satid[1:]
    if letter not in ALPHA5_LETTERS or not rest.isdigit() or len(rest) != 4:
        raise ValueError(f"Invalid satellite ID: {satid!r}")
    return (ALPHA5_LETTERS.index(letter) + 10) * 10000 + int(rest)


def detect_format(text):
    """Detect the format of orbital element data in *text*.

    Returns one of ``"json"``, ``"xml"``, ``"kvn"`` or ``"tle"``. Anything that isn't recognized
    as an OMM (including e.g. EUMETSAT admin message XML files) is reported as ``"tle"``.
    """
    if isinstance(text, bytes):
        text = text.decode("utf-8", errors="replace")
    head = text[:_DETECTION_HEAD_SIZE].lstrip("﻿ \t\r\n")
    if head.startswith(("{", "[")):
        return "json"
    if head.startswith("<"):
        if _XML_OMM_TAG.search(head):
            return "xml"
        return "tle"
    if _KVN_OMM_START.search(head):
        return "kvn"
    return "tle"


def parse(text, fmt=None):
    """Parse OMM *text* in the given or detected format to a list of keyword dictionaries."""
    if fmt is None:
        fmt = detect_format(text)
    parsers = {"json": parse_json, "xml": parse_xml, "kvn": parse_kvn}
    if fmt not in parsers:
        raise ValueError(f"Data is not in any of the supported OMM formats: {sorted(parsers)}")
    return parsers[fmt](text)


def parse_kvn(text):
    """Parse OMM messages in KVN format.

    Several messages can be concatenated, each of them starting with the ``CCSDS_OMM_VERS`` keyword.
    """
    records = []
    current = None
    for line in text.splitlines():
        line = line.strip()
        if not line:
            continue
        if line == "COMMENT" or line.startswith("COMMENT "):
            if current is not None:
                current.setdefault("COMMENT", []).append(line[len("COMMENT"):].strip())
            continue
        if "=" not in line:
            continue
        key, value = (part.strip() for part in line.split("=", 1))
        value = _KVN_UNITS.sub("", value)
        if key == "CCSDS_OMM_VERS" or current is None:
            current = {}
            records.append(current)
        current[key] = value
    return [_coerce_record(rec) for rec in records]


def parse_xml(text):
    """Parse OMM messages in XML format.

    The root element can be either a single ``<omm>`` or an ``<ndm>`` combined instantiation holding
    several of them. XML namespaces are ignored.
    """
    if isinstance(text, str):
        text = text.encode("utf-8")
    root = DET.fromstring(text)
    return [_coerce_record(_xml_omm_to_dict(elem)) for elem in root.iter() if _local_name(elem.tag) == "omm"]


def _local_name(tag):
    return tag.rsplit("}", 1)[-1].rsplit(":", 1)[-1]


def _xml_omm_to_dict(omm_elem):
    record = {"CCSDS_OMM_VERS": omm_elem.attrib.get("version", DEFAULT_OMM_VERSION)}
    for elem in omm_elem.iter():
        tag = _local_name(elem.tag)
        if tag in _STRUCTURAL_XML_TAGS:
            continue
        value = (elem.text or "").strip()
        if tag == "COMMENT":
            record.setdefault("COMMENT", []).append(value)
        elif tag == "USER_DEFINED":
            record["USER_DEFINED_" + elem.attrib.get("parameter", "")] = value
        else:
            record[tag] = value
    return record


def parse_json(text):
    """Parse OMM data in JSON format.

    The data can be a single object or a list of objects, as returned by e.g. Space-Track and CelesTrak.
    Numeric values given as strings are converted to numbers.
    """
    data = json.loads(text)
    if isinstance(data, dict):
        data = [data]
    return [_coerce_record(rec) for rec in data]


def _coerce_record(record):
    """Convert the values of an OMM keyword dictionary to proper Python types."""
    out = {}
    for key, value in record.items():
        if value is None:
            continue
        if key == "COMMENT":
            out[key] = [value] if isinstance(value, str) else list(value)
        elif key in _EPOCH_KEYWORDS:
            out[key] = parse_epoch(value)
        elif key in _INT_KEYWORDS:
            out[key] = _to_int(value)
        elif key in _FLOAT_KEYWORDS:
            out[key] = float(value)
        else:
            out[key] = value if isinstance(value, (int, float)) else str(value).strip()
    return out


def _to_int(value):
    try:
        return int(value)
    except ValueError:
        return int(float(value))


def parse_epoch(value):
    """Parse a CCSDS epoch string to :class:`numpy.datetime64` with microsecond resolution.

    Both the calendar (``YYYY-MM-DDThh:mm:ss[.d→d][Z]``) and day-of-year
    (``YYYY-DDDThh:mm:ss[.d→d][Z]``) formats are supported.
    """
    if isinstance(value, np.datetime64):
        return value.astype("datetime64[us]")
    value = str(value).strip()
    match = _CALENDAR_EPOCH.match(value)
    if match:
        year, month, day, hour, minute, second, frac = match.groups()
        date = np.datetime64(f"{year}-{month}-{day}", "us")
    else:
        match = _DOY_EPOCH.match(value)
        if not match:
            raise ValueError(f"Invalid epoch: {value!r}")
        year, doy, hour, minute, second, frac = match.groups()
        date = np.datetime64(year, "us") + np.timedelta64(int(doy) - 1, "D")
    micros = int(round(float("0" + frac) * 1e6)) if frac else 0
    return (date + np.timedelta64(int(hour), "h") + np.timedelta64(int(minute), "m")
            + np.timedelta64(int(second), "s") + np.timedelta64(micros, "us"))


def format_epoch(epoch):
    """Format an epoch to the CCSDS calendar format with microsecond precision."""
    return np.datetime_as_string(parse_epoch(epoch), unit="us")


def validate(record):
    """Check that the OMM *record* can be used with the SGP4 propagator.

    Raises ValueError for unsupported data and issues warnings for suspicious metadata.
    """
    theory = str(record.get("MEAN_ELEMENT_THEORY", "SGP4")).upper()
    if theory not in SUPPORTED_MEAN_ELEMENT_THEORIES:
        raise ValueError(f"Unsupported MEAN_ELEMENT_THEORY {theory!r}, "
                         f"supported are {SUPPORTED_MEAN_ELEMENT_THEORIES}")
    missing = [key for key in _REQUIRED_KEYWORDS if key not in record]
    if missing:
        raise ValueError(f"OMM is missing mandatory keyword(s) {missing}")
    time_system = record.get("TIME_SYSTEM", "UTC")
    if time_system != "UTC":
        warnings.warn(f"OMM TIME_SYSTEM is {time_system!r}, assuming UTC", stacklevel=3)
    ref_frame = record.get("REF_FRAME", "TEME")
    if ref_frame != "TEME":
        warnings.warn(f"OMM REF_FRAME is {ref_frame!r}, SGP4 expects TEME", stacklevel=3)


class OMM:
    """Orbital mean elements from a CCSDS Orbit Mean-Elements Message.

    The instance has the same attributes as :class:`pyorbital.tlefile.Tle`, so it can be used
    everywhere a Tle instance is used, for example in :class:`pyorbital.orbital.Orbital`.
    """

    def __init__(self, record, platform=None, source_format="json"):
        """Initialize the instance from an OMM keyword dictionary.

        Args:
            record: Dictionary of OMM keywords, as returned by e.g. :func:`parse`. Values given as strings are
                converted to the proper types.
            platform: Platform name. Defaults to the upper-cased ``OBJECT_NAME`` of the message.
            source_format: The format the data were read from (``"json"``, ``"kvn"`` or ``"xml"``).
        """
        record = _coerce_record(record)
        validate(record)
        self._record = {**_DEFAULTS, **record}
        self._source_format = source_format
        if platform is None:
            platform = self._record.get("OBJECT_NAME", "")
        self._platform = platform.strip().upper()

        for key, attr in OMM_TO_TLE_ATTRIBUTES.items():
            setattr(self, attr, self._record[key])
        norad_id = self._record.get("NORAD_CAT_ID")
        self.satnumber = None if norad_id is None else str(norad_id)
        self.id_launch_year, self.id_launch_number, self.id_launch_piece = _object_id_to_tle_parts(
            self._record.get("OBJECT_ID"))
        self.epoch_year = f"{_epoch_year(self.epoch) % 100:02d}"
        self.epoch_day = _epoch_day_of_year(self.epoch)

    @property
    def platform(self):
        """Return satellite platform name."""
        return self._platform

    @property
    def object_name(self):
        """Return the OBJECT_NAME of the message."""
        return self._record.get("OBJECT_NAME")

    @property
    def object_id(self):
        """Return the OBJECT_ID (international designator) of the message."""
        return self._record.get("OBJECT_ID")

    @property
    def originator(self):
        """Return the ORIGINATOR of the message."""
        return self._record.get("ORIGINATOR")

    @property
    def creation_date(self):
        """Return the CREATION_DATE of the message."""
        return self._record.get("CREATION_DATE")

    @property
    def source_format(self):
        """Return the format the data were read from."""
        return self._source_format

    @property
    def line1(self):
        """Return the first line of the corresponding TLE.

        Raises ValueError if the data can't be represented as a TLE.
        """
        return to_tle_lines(self._record)[0]

    @property
    def line2(self):
        """Return the second line of the corresponding TLE.

        Raises ValueError if the data can't be represented as a TLE.
        """
        return to_tle_lines(self._record)[1]

    def to_omm_dict(self):
        """Return the OMM keywords and values as a dictionary."""
        record = dict(self._record)
        if "COMMENT" in record:
            record["COMMENT"] = list(record["COMMENT"])
        return record

    def to_dict(self):
        """Return the parsed elements as a dictionary, with the same keys as :meth:`Tle.to_dict`."""
        try:
            line1, line2 = to_tle_lines(self._record)
        except ValueError:
            line1, line2 = None, None
        attrs = ("satnumber", "classification", "id_launch_year", "id_launch_number", "id_launch_piece",
                 "epoch_year", "epoch_day", "epoch", "mean_motion_derivative", "mean_motion_sec_derivative",
                 "bstar", "ephemeris_type", "element_number", "inclination", "right_ascension",
                 "eccentricity", "arg_perigee", "mean_anomaly", "mean_motion", "orbit")
        return {"platform": self.platform, **{attr: getattr(self, attr) for attr in attrs},
                "line1": line1, "line2": line2}

    def __str__(self):
        """Format the class data for printing."""
        import pprint
        public = {key: val for key, val in self.__dict__.items() if not key.startswith("_")}
        return pprint.pformat(public)


def _epoch_year(epoch):
    return int(str(np.datetime64(epoch, "Y")))


def _epoch_day_of_year(epoch):
    start_of_year = np.datetime64(epoch, "Y").astype("datetime64[us]")
    return float((epoch - start_of_year) / np.timedelta64(1, "D") + 1)


def _object_id_to_tle_parts(object_id):
    """Convert OBJECT_ID (e.g. '2017-073A') to TLE launch year, number and piece ('17', '073', 'A  ')."""
    match = _OBJECT_ID.match(str(object_id or "").strip())
    if not match:
        return "  ", "   ", "   "
    year, number, piece = match.groups()
    return year[2:], number, piece.ljust(3)


def _tle_parts_to_object_id(year, number, piece):
    """Convert TLE launch year, number and piece to OBJECT_ID ('98', '067', 'A  ' -> '1998-067A')."""
    year, number, piece = (str(part or "").strip() for part in (year, number, piece))
    if not (year.isdigit() and number.isdigit() and piece):
        return "UNKNOWN"
    year = int(year)
    year += 1900 if year >= 57 else 2000
    return f"{year:04d}-{int(number):03d}{piece}"


def tle_to_omm_dict(tle):
    """Convert the elements of a :class:`pyorbital.tlefile.Tle` instance to an OMM keyword dictionary."""
    record = {
        "OBJECT_NAME": tle.platform or "UNKNOWN",
        "OBJECT_ID": _tle_parts_to_object_id(tle.id_launch_year, tle.id_launch_number, tle.id_launch_piece),
        "CENTER_NAME": "EARTH",
        "REF_FRAME": "TEME",
        "TIME_SYSTEM": "UTC",
        "MEAN_ELEMENT_THEORY": "SGP4",
    }
    for key, attr in OMM_TO_TLE_ATTRIBUTES.items():
        record[key] = getattr(tle, attr)
    record["EPOCH"] = parse_epoch(tle.epoch)
    record["ECCENTRICITY"] = round(float(tle.eccentricity), 7)
    record["NORAD_CAT_ID"] = alpha5_to_int(tle.satnumber)
    return record


def _tle_satnum(norad_id):
    if norad_id is None:
        raise ValueError("NORAD_CAT_ID is required for creating a TLE")
    norad_id = int(norad_id)
    if norad_id > MAX_TLE_SATID:
        raise ValueError(f"NORAD_CAT_ID {norad_id} is too large to be represented in a TLE")
    if norad_id < 100000:
        return f"{norad_id:05d}"
    return _normalize_satid(norad_id)


def _format_tle_ndot(value):
    """Format the first derivative of the mean motion to the TLE format, e.g. ' .00016717'."""
    digits = f"{abs(value):.8f}"
    if not digits.startswith("0."):
        raise ValueError(f"MEAN_MOTION_DOT {value} can't be represented in a TLE")
    return ("-" if value < 0 else " ") + digits[1:]


def _format_tle_exp(value):
    """Format a value to the TLE assumed decimal point exponential notation, e.g. '-11606-4'."""
    if value == 0:
        return " 00000-0"
    exponent = int(np.floor(np.log10(abs(value)))) + 1
    mantissa = int(round(abs(value) / 10.0 ** exponent * 1e5))
    if mantissa == 100000:
        mantissa = 10000
        exponent += 1
    if not -9 <= exponent <= 9:
        raise ValueError(f"Value {value} can't be represented in a TLE")
    sign = "-" if value < 0 else " "
    return f"{sign}{mantissa:05d}{exponent:+d}"


def tle_checksum(line):
    """Compute the TLE checksum digit for the first 68 characters of *line*."""
    check = sum(int(char) if char.isdigit() else int(char == "-") for char in line[:68])
    return check % 10


def to_tle_lines(record):
    """Convert an OMM keyword dictionary to the two lines of a TLE.

    Raises ValueError if the data can't be represented as a TLE, e.g. for NORAD catalog numbers above 339999.
    """
    record = {**_DEFAULTS, **record}
    satnum = _tle_satnum(record.get("NORAD_CAT_ID"))
    classification = (str(record["CLASSIFICATION_TYPE"]).strip() or "U")[0]
    year, number, piece = _object_id_to_tle_parts(record.get("OBJECT_ID"))
    epoch = parse_epoch(record["EPOCH"])
    epoch_str = f"{_epoch_year(epoch) % 100:02d}{_epoch_day_of_year(epoch):012.8f}"
    eccentricity = int(round(float(record["ECCENTRICITY"]) * 1e7))
    if not 0 <= eccentricity < 10000000:
        raise ValueError(f"ECCENTRICITY {record['ECCENTRICITY']} can't be represented in a TLE")

    line1 = (f"1 {satnum}{classification} {year}{number}{piece} {epoch_str} "
             f"{_format_tle_ndot(float(record['MEAN_MOTION_DOT']))} "
             f"{_format_tle_exp(float(record['MEAN_MOTION_DDOT']))} "
             f"{_format_tle_exp(float(record['BSTAR']))} "
             f"{int(record['EPHEMERIS_TYPE']) % 10} {int(record['ELEMENT_SET_NO']) % 10000:4d}")
    line2 = (f"2 {satnum} {float(record['INCLINATION']):8.4f} {float(record['RA_OF_ASC_NODE']):8.4f} "
             f"{eccentricity:07d} {float(record['ARG_OF_PERICENTER']):8.4f} "
             f"{float(record['MEAN_ANOMALY']):8.4f} {float(record['MEAN_MOTION']):11.8f}"
             f"{int(record['REV_AT_EPOCH']) % 100000:5d}")
    return line1 + str(tle_checksum(line1)), line2 + str(tle_checksum(line2))


def _ordered_items(record):
    """Return the (keyword, value) pairs of *record* grouped by the OMM logical blocks.

    Returns a list of (block name, items) tuples. Keywords that are not part of the OMM standard
    are not included, except for USER_DEFINED_* parameters.
    """
    blocks = [("header", HEADER_KEYWORDS), ("metadata", METADATA_KEYWORDS)] + list(_DATA_BLOCKS)
    out = []
    for name, keywords in blocks:
        items = [(key, record[key]) for key in keywords if key in record]
        if items:
            out.append((name, items))
    user_defined = [(key, val) for key, val in record.items() if key.startswith("USER_DEFINED_")]
    if user_defined:
        out.append(("userDefinedParameters", user_defined))
    return out


def _format_value(key, value):
    if key in _EPOCH_KEYWORDS:
        return format_epoch(value)
    if isinstance(value, float):
        return repr(value)
    return str(value)


def _with_header_defaults(record):
    record = {"CCSDS_OMM_VERS": DEFAULT_OMM_VERSION, **_DEFAULTS, **record}
    record.setdefault("CREATION_DATE", np.datetime_as_string(np.datetime64("now", "s")))
    record.setdefault("ORIGINATOR", "UNKNOWN")
    record.setdefault("OBJECT_NAME", "UNKNOWN")
    record.setdefault("OBJECT_ID", "UNKNOWN")
    return _in_standard_order(record)


def _in_standard_order(record):
    """Return a copy of *record* with the standard OMM keywords first, in the order given in the standard."""
    ordered = {}
    for _, items in _ordered_items(record):
        for key, value in items:
            ordered[key] = value
            if key == "CCSDS_OMM_VERS" and "COMMENT" in record:
                ordered["COMMENT"] = record["COMMENT"]
    return {**ordered, **record}


def _as_record(item):
    return item.to_omm_dict() if hasattr(item, "to_omm_dict") else dict(item)


def write_kvn(records):
    """Format OMM records (dictionaries or objects with a ``to_omm_dict()`` method) as KVN text."""
    messages = []
    for item in records:
        record = _with_header_defaults(_as_record(item))
        lines = []
        for name, items in _ordered_items(record):
            if name == "header":
                items = [items[0]] + [("COMMENT", com) for com in record.get("COMMENT", [])] + items[1:]
            lines += [f"COMMENT {value}" if key == "COMMENT" else f"{key} = {_format_value(key, value)}"
                      for key, value in items]
            lines.append("")
        messages.append("\n".join(lines))
    return "\n".join(messages)


def write_xml(records):
    """Format OMM records as XML.

    A single record is written with an ``<omm>`` root element, several records are wrapped in an
    ``<ndm>`` combined instantiation.
    """
    records = [_with_header_defaults(_as_record(item)) for item in records]
    omms = [_record_to_xml(record) for record in records]
    if len(omms) == 1:
        root = omms[0]
    else:
        root = ET.Element("ndm")
        root.extend(omms)
    root.attrib = {"xmlns:xsi": "http://www.w3.org/2001/XMLSchema-instance",
                   "xsi:noNamespaceSchemaLocation":
                   "https://sanaregistry.org/r/ndmxml_unqualified/ndmxml-3.0.0-master-3.0.xsd",
                   **root.attrib}
    ET.indent(root)
    return '<?xml version="1.0" encoding="UTF-8"?>\n' + ET.tostring(root, encoding="unicode") + "\n"


def _record_to_xml(record):
    omm = ET.Element("omm", {"id": "CCSDS_OMM_VERS", "version": str(record["CCSDS_OMM_VERS"])})
    header = ET.SubElement(omm, "header")
    for comment in record.get("COMMENT", []):
        ET.SubElement(header, "COMMENT").text = comment
    segment = ET.SubElement(ET.SubElement(omm, "body"), "segment")
    metadata = ET.SubElement(segment, "metadata")
    data = ET.SubElement(segment, "data")
    for name, items in _ordered_items(record):
        if name == "header":
            parent = header
            items = items[1:]  # The version is an attribute of the <omm> element
        elif name == "metadata":
            parent = metadata
        else:
            parent = ET.SubElement(data, name)
        for key, value in items:
            if name == "userDefinedParameters":
                elem = ET.SubElement(parent, "USER_DEFINED", {"parameter": key[len("USER_DEFINED_"):]})
            else:
                elem = ET.SubElement(parent, key)
            elem.text = _format_value(key, value)
    return omm


def record_to_jsonable(record):
    """Convert an OMM keyword dictionary to a JSON serializable dictionary.

    The epoch is formatted to the CCSDS calendar format and a single comment is written as a string,
    as done by Space-Track.
    """
    out = {}
    for key, value in record.items():
        if key in _EPOCH_KEYWORDS:
            value = format_epoch(value)
        elif key == "COMMENT":
            value = value[0] if len(value) == 1 else list(value)
        elif isinstance(value, np.generic):
            value = value.item()
        out[key] = value
    return out


def write_json(records):
    """Format OMM records as a JSON list."""
    data = [record_to_jsonable(_with_header_defaults(_as_record(item))) for item in records]
    return json.dumps(data, indent=2) + "\n"


WRITERS = {"kvn": write_kvn, "xml": write_xml, "json": write_json}


def read_records(text, fmt=None):
    """Parse OMM *text* and return a list of :class:`OMM` instances.

    Records that can't be used with the SGP4 propagator are skipped with a warning.
    """
    fmt = fmt or detect_format(text)
    elements = []
    for record in parse(text, fmt):
        try:
            elements.append(OMM(record, source_format=fmt))
        except ValueError as err:
            warnings.warn(f"Skipping OMM for {record.get('OBJECT_NAME')!r}: {err}", stacklevel=2)
    return elements
