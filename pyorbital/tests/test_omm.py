"""Test reading and writing Orbit Mean-Elements Messages (OMM)."""

import json

import numpy as np
import pytest

from pyorbital import omm

# A made-up satellite. The OMM data below describe exactly the same elements as this TLE.
TEST_LINE1 = "1 89123U 24123B   25073.39367581  .00000321  00000-0  12345-3 0  9998"
TEST_LINE2 = "2 89123  98.6543 123.4567 0011235  45.6789 314.1593 14.21345678123451"
TEST_EPOCH = np.datetime64("2025-03-14T09:26:53.589984", "us")

TEST_JSON = """{
  "CCSDS_OMM_VERS": "3.0",
  "COMMENT": "Test data for pyorbital",
  "CREATION_DATE": "2025-03-14T12:00:00",
  "ORIGINATOR": "PYTROLL",
  "OBJECT_NAME": "PYTROLL-TEST 1",
  "OBJECT_ID": "2024-123B",
  "CENTER_NAME": "EARTH",
  "REF_FRAME": "TEME",
  "TIME_SYSTEM": "UTC",
  "MEAN_ELEMENT_THEORY": "SGP4",
  "EPOCH": "2025-03-14T09:26:53.589984",
  "MEAN_MOTION": 14.21345678,
  "ECCENTRICITY": 0.0011235,
  "INCLINATION": 98.6543,
  "RA_OF_ASC_NODE": 123.4567,
  "ARG_OF_PERICENTER": 45.6789,
  "MEAN_ANOMALY": 314.1593,
  "EPHEMERIS_TYPE": 0,
  "CLASSIFICATION_TYPE": "U",
  "NORAD_CAT_ID": 89123,
  "ELEMENT_SET_NO": 999,
  "REV_AT_EPOCH": 12345,
  "BSTAR": 0.00012345,
  "MEAN_MOTION_DOT": 3.21e-06,
  "MEAN_MOTION_DDOT": 0.0
}
"""

# Space-Track style: numbers as strings, extra non-standard keywords and null values
TEST_JSON_STRINGS = """[{
  "CCSDS_OMM_VERS": "3.0",
  "COMMENT": "Test data for pyorbital",
  "CREATION_DATE": "2025-03-14T12:00:00",
  "ORIGINATOR": "PYTROLL",
  "OBJECT_NAME": "PYTROLL-TEST 1",
  "OBJECT_ID": "2024-123B",
  "CENTER_NAME": "EARTH",
  "REF_FRAME": "TEME",
  "TIME_SYSTEM": "UTC",
  "MEAN_ELEMENT_THEORY": "SGP4",
  "EPOCH": "2025-03-14T09:26:53.589984",
  "MEAN_MOTION": "14.21345678",
  "ECCENTRICITY": "0.00112350",
  "INCLINATION": "98.6543",
  "RA_OF_ASC_NODE": "123.4567",
  "ARG_OF_PERICENTER": "45.6789",
  "MEAN_ANOMALY": "314.1593",
  "EPHEMERIS_TYPE": "0",
  "CLASSIFICATION_TYPE": "U",
  "NORAD_CAT_ID": "89123",
  "ELEMENT_SET_NO": "999",
  "REV_AT_EPOCH": "12345",
  "BSTAR": "0.00012345000000",
  "MEAN_MOTION_DOT": "0.00000321",
  "MEAN_MOTION_DDOT": "0.0000000000000",
  "OBJECT_TYPE": "PAYLOAD",
  "DECAY_DATE": null
}]
"""

TEST_KVN = """CCSDS_OMM_VERS = 3.0
COMMENT Test data for pyorbital
CREATION_DATE = 2025-073T12:00:00
ORIGINATOR = PYTROLL

OBJECT_NAME = PYTROLL-TEST 1
OBJECT_ID = 2024-123B
CENTER_NAME = EARTH
REF_FRAME = TEME
TIME_SYSTEM = UTC
MEAN_ELEMENT_THEORY = SGP/SGP4

EPOCH = 2025-073T09:26:53.589984Z
MEAN_MOTION = 14.21345678 [rev/day]
ECCENTRICITY = 0.0011235
INCLINATION = 98.6543 [deg]
RA_OF_ASC_NODE = 123.4567 [deg]
ARG_OF_PERICENTER = 45.6789 [deg]
MEAN_ANOMALY = 314.1593 [deg]

EPHEMERIS_TYPE = 0
CLASSIFICATION_TYPE = U
NORAD_CAT_ID = 89123
ELEMENT_SET_NO = 0999
REV_AT_EPOCH = 12345
BSTAR = 0.00012345 [1/ER]
MEAN_MOTION_DOT = 0.00000321 [rev/day**2]
MEAN_MOTION_DDOT = 0.0 [rev/day**3]

USER_DEFINED_TEST_PARAMETER = something
"""

# The second satellite has a catalog number that can't be represented in a TLE
TEST_KVN_SECOND = """CCSDS_OMM_VERS = 3.0
CREATION_DATE = 2025-03-14T12:00:00
ORIGINATOR = PYTROLL
OBJECT_NAME = PYTROLL-TEST 2
OBJECT_ID = 2025-001A
CENTER_NAME = EARTH
REF_FRAME = TEME
TIME_SYSTEM = UTC
MEAN_ELEMENT_THEORY = SGP4
EPOCH = 2025-03-15T00:00:00
MEAN_MOTION = 15.1
ECCENTRICITY = 0.0002
INCLINATION = 97.5
RA_OF_ASC_NODE = 10.0
ARG_OF_PERICENTER = 20.0
MEAN_ANOMALY = 30.0
NORAD_CAT_ID = 412345
BSTAR = 0.0003
"""

TEST_XML = """<?xml version="1.0" encoding="UTF-8"?>
<ndm xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance">
  <omm id="CCSDS_OMM_VERS" version="3.0">
    <header>
      <COMMENT>Test data for pyorbital</COMMENT>
      <CREATION_DATE>2025-03-14T12:00:00</CREATION_DATE>
      <ORIGINATOR>PYTROLL</ORIGINATOR>
    </header>
    <body>
      <segment>
        <metadata>
          <OBJECT_NAME>PYTROLL-TEST 1</OBJECT_NAME>
          <OBJECT_ID>2024-123B</OBJECT_ID>
          <CENTER_NAME>EARTH</CENTER_NAME>
          <REF_FRAME>TEME</REF_FRAME>
          <TIME_SYSTEM>UTC</TIME_SYSTEM>
          <MEAN_ELEMENT_THEORY>SGP4</MEAN_ELEMENT_THEORY>
        </metadata>
        <data>
          <meanElements>
            <EPOCH>2025-03-14T09:26:53.589984</EPOCH>
            <MEAN_MOTION units="rev/day">14.21345678</MEAN_MOTION>
            <ECCENTRICITY>0.0011235</ECCENTRICITY>
            <INCLINATION units="deg">98.6543</INCLINATION>
            <RA_OF_ASC_NODE>123.4567</RA_OF_ASC_NODE>
            <ARG_OF_PERICENTER>45.6789</ARG_OF_PERICENTER>
            <MEAN_ANOMALY>314.1593</MEAN_ANOMALY>
          </meanElements>
          <tleParameters>
            <EPHEMERIS_TYPE>0</EPHEMERIS_TYPE>
            <CLASSIFICATION_TYPE>U</CLASSIFICATION_TYPE>
            <NORAD_CAT_ID>89123</NORAD_CAT_ID>
            <ELEMENT_SET_NO>999</ELEMENT_SET_NO>
            <REV_AT_EPOCH>12345</REV_AT_EPOCH>
            <BSTAR units="1/ER">0.00012345</BSTAR>
            <MEAN_MOTION_DOT>0.00000321</MEAN_MOTION_DOT>
            <MEAN_MOTION_DDOT>0.0</MEAN_MOTION_DDOT>
          </tleParameters>
          <userDefinedParameters>
            <USER_DEFINED parameter="TEST_PARAMETER">something</USER_DEFINED>
          </userDefinedParameters>
        </data>
      </segment>
    </body>
  </omm>
</ndm>
"""

TEST_XML_NAMESPACED = """<?xml version="1.0" encoding="UTF-8"?>
<ns:omm xmlns:ns="urn:example:ndm" id="CCSDS_OMM_VERS" version="2.0">
  <ns:header><ns:CREATION_DATE>2025-03-14T12:00:00</ns:CREATION_DATE><ns:ORIGINATOR>PYTROLL</ns:ORIGINATOR></ns:header>
  <ns:body><ns:segment>
    <ns:metadata><ns:OBJECT_NAME>PYTROLL-TEST 1</ns:OBJECT_NAME><ns:OBJECT_ID>2024-123B</ns:OBJECT_ID>
      <ns:CENTER_NAME>EARTH</ns:CENTER_NAME><ns:REF_FRAME>TEME</ns:REF_FRAME><ns:TIME_SYSTEM>UTC</ns:TIME_SYSTEM>
      <ns:MEAN_ELEMENT_THEORY>SGP4</ns:MEAN_ELEMENT_THEORY></ns:metadata>
    <ns:data>
      <ns:meanElements><ns:EPOCH>2025-03-14T09:26:53.589984</ns:EPOCH><ns:MEAN_MOTION>14.21345678</ns:MEAN_MOTION>
        <ns:ECCENTRICITY>0.0011235</ns:ECCENTRICITY><ns:INCLINATION>98.6543</ns:INCLINATION>
        <ns:RA_OF_ASC_NODE>123.4567</ns:RA_OF_ASC_NODE><ns:ARG_OF_PERICENTER>45.6789</ns:ARG_OF_PERICENTER>
        <ns:MEAN_ANOMALY>314.1593</ns:MEAN_ANOMALY></ns:meanElements>
      <ns:tleParameters><ns:NORAD_CAT_ID>89123</ns:NORAD_CAT_ID><ns:ELEMENT_SET_NO>999</ns:ELEMENT_SET_NO>
        <ns:REV_AT_EPOCH>12345</ns:REV_AT_EPOCH><ns:BSTAR>0.00012345</ns:BSTAR>
        <ns:MEAN_MOTION_DOT>0.00000321</ns:MEAN_MOTION_DOT><ns:MEAN_MOTION_DDOT>0.0</ns:MEAN_MOTION_DDOT>
      </ns:tleParameters>
    </ns:data>
  </ns:segment></ns:body>
</ns:omm>
"""

ALL_FORMATS = [(TEST_JSON, "json"), (TEST_JSON_STRINGS, "json"), (TEST_KVN, "kvn"),
               (TEST_XML, "xml"), (TEST_XML_NAMESPACED, "xml")]


def _check_test_elements(elements):
    """Check that the *elements* (Tle or OMM) match the test satellite."""
    assert elements.satnumber == "89123"
    assert elements.classification == "U"
    assert elements.id_launch_year == "24"
    assert elements.id_launch_number == "123"
    assert elements.id_launch_piece == "B  "
    assert elements.epoch_year == "25"
    assert elements.epoch_day == pytest.approx(73.39367581, abs=1e-10)
    assert elements.epoch == TEST_EPOCH
    assert elements.mean_motion == 14.21345678
    assert elements.eccentricity == pytest.approx(0.0011235, abs=1e-12)
    assert elements.inclination == 98.6543
    assert elements.right_ascension == 123.4567
    assert elements.arg_perigee == 45.6789
    assert elements.mean_anomaly == 314.1593
    assert elements.bstar == pytest.approx(0.00012345, rel=1e-12)
    assert elements.mean_motion_derivative == pytest.approx(3.21e-06, rel=1e-12)
    assert elements.mean_motion_sec_derivative == 0.0
    assert elements.ephemeris_type == 0
    assert elements.element_number == 999
    assert elements.orbit == 12345


@pytest.mark.parametrize(("text", "expected"), [
    *ALL_FORMATS,
    (TEST_LINE1 + "\n" + TEST_LINE2 + "\n", "tle"),
    ("PYTROLL-TEST 1\n" + TEST_LINE1 + "\n" + TEST_LINE2 + "\n", "tle"),
    ("﻿  \n" + TEST_JSON, "json"),
    ('<?xml version="1.0"?><multi-mission-administrative-message/>', "tle"),
    (TEST_JSON.encode("utf-8"), "json"),
])
def test_detect_format(text, expected):
    """Test detecting the data format."""
    assert omm.detect_format(text) == expected


@pytest.mark.parametrize(("text", "fmt"), ALL_FORMATS)
def test_parse_all_formats(text, fmt):
    """Test parsing the test satellite from all the supported formats."""
    records = omm.parse(text)
    assert len(records) == 1
    elements = omm.OMM(records[0], source_format=fmt)
    _check_test_elements(elements)
    assert elements.platform == "PYTROLL-TEST 1"
    assert elements.object_name == "PYTROLL-TEST 1"
    assert elements.object_id == "2024-123B"
    assert elements.originator == "PYTROLL"
    assert elements.source_format == fmt
    assert elements.line1 == TEST_LINE1
    assert elements.line2 == TEST_LINE2


def test_parse_unsupported_format():
    """Test that parsing TLE data as OMM fails."""
    with pytest.raises(ValueError, match="not in any of the supported OMM formats"):
        omm.parse(TEST_LINE1 + "\n" + TEST_LINE2)


def test_parse_kvn_details():
    """Test KVN specifics: comments, units, user defined parameters and day-of-year dates."""
    record = omm.parse_kvn(TEST_KVN)[0]
    assert record["COMMENT"] == ["Test data for pyorbital"]
    assert record["CREATION_DATE"] == "2025-073T12:00:00"
    assert record["MEAN_ELEMENT_THEORY"] == "SGP/SGP4"
    assert record["USER_DEFINED_TEST_PARAMETER"] == "something"
    assert record["ELEMENT_SET_NO"] == 999
    assert record["EPOCH"] == TEST_EPOCH


def test_parse_xml_details():
    """Test XML specifics: version attribute, comments and user defined parameters."""
    record = omm.parse_xml(TEST_XML)[0]
    assert record["CCSDS_OMM_VERS"] == "3.0"
    assert record["COMMENT"] == ["Test data for pyorbital"]
    assert record["USER_DEFINED_TEST_PARAMETER"] == "something"
    assert omm.parse_xml(TEST_XML_NAMESPACED)[0]["CCSDS_OMM_VERS"] == "2.0"


def test_parse_json_types():
    """Test that string values are converted, and extra keys kept, in JSON data."""
    record = omm.parse_json(TEST_JSON_STRINGS)[0]
    assert isinstance(record["NORAD_CAT_ID"], int)
    assert isinstance(record["MEAN_MOTION"], float)
    assert record["OBJECT_TYPE"] == "PAYLOAD"
    assert "DECAY_DATE" not in record
    assert record["COMMENT"] == ["Test data for pyorbital"]


def test_parse_multiple_messages():
    """Test parsing several messages in one file."""
    kvn = TEST_KVN + "\n" + TEST_KVN_SECOND
    records = omm.parse(kvn)
    assert [rec["NORAD_CAT_ID"] for rec in records] == [89123, 412345]
    # Defaults are used for missing optional values
    second = omm.OMM(records[1])
    assert second.classification == "U"
    assert second.orbit == 0
    assert second.mean_motion_derivative == 0.0

    records_json = [json.loads(TEST_JSON), omm.record_to_jsonable(records[1])]
    assert len(omm.parse(json.dumps(records_json))) == 2

    xml = omm.write_xml(records)
    assert xml.count("<omm ") == 2
    assert "<ndm " in xml
    assert [rec["NORAD_CAT_ID"] for rec in omm.parse(xml)] == [89123, 412345]


@pytest.mark.parametrize(("epoch", "expected"), [
    ("2025-03-14T09:26:53.589984", "2025-03-14T09:26:53.589984"),
    ("2025-03-14T09:26:53.589984Z", "2025-03-14T09:26:53.589984"),
    ("2025-03-14T09:26:53", "2025-03-14T09:26:53.000000"),
    ("2025-03-14T09:26:53.5", "2025-03-14T09:26:53.500000"),
    ("2025-03-14T09:26:53.12345678", "2025-03-14T09:26:53.123457"),
    ("2025-073T09:26:53.589984", "2025-03-14T09:26:53.589984"),
    ("2024-366T00:00:00Z", "2024-12-31T00:00:00.000000"),
])
def test_parse_epoch(epoch, expected):
    """Test parsing the different epoch formats."""
    assert omm.parse_epoch(epoch) == np.datetime64(expected, "us")
    assert omm.format_epoch(epoch) == expected


def test_parse_epoch_invalid():
    """Test that invalid epochs are rejected."""
    with pytest.raises(ValueError, match="Invalid epoch"):
        omm.parse_epoch("14.3.2025 09:26:53")


def test_unsupported_mean_element_theory():
    """Test that mean elements for other propagators than SGP4 are rejected."""
    record = json.loads(TEST_JSON)
    record["MEAN_ELEMENT_THEORY"] = "SGP4-XP"
    with pytest.raises(ValueError, match="Unsupported MEAN_ELEMENT_THEORY"):
        omm.OMM(record)


def test_missing_mandatory_keyword():
    """Test that missing mean elements are reported."""
    record = json.loads(TEST_JSON)
    del record["MEAN_MOTION"]
    with pytest.raises(ValueError, match="MEAN_MOTION"):
        omm.OMM(record)


def test_suspicious_metadata_warns():
    """Test that non-TEME frames and non-UTC time systems issue warnings."""
    record = json.loads(TEST_JSON)
    record["REF_FRAME"] = "ICRF"
    record["TIME_SYSTEM"] = "TAI"
    with pytest.warns(UserWarning, match="SGP4 expects TEME"), pytest.warns(UserWarning, match="assuming UTC"):
        omm.OMM(record)


def test_read_records_skips_unsupported():
    """Test that unsupported records are skipped with a warning when reading many records."""
    unsupported = TEST_KVN_SECOND.replace("MEAN_ELEMENT_THEORY = SGP4", "MEAN_ELEMENT_THEORY = DSST")
    with pytest.warns(UserWarning, match="Skipping OMM for 'PYTROLL-TEST 2'"):
        elements = omm.read_records(TEST_KVN + unsupported)
    assert [elem.satnumber for elem in elements] == ["89123"]


def test_tle_round_trip():
    """Test converting a TLE to OMM and back to TLE."""
    from pyorbital.tlefile import Tle

    tle = Tle("PYTROLL-TEST 1", line1=TEST_LINE1, line2=TEST_LINE2)
    _check_test_elements(tle)
    record = tle.to_omm_dict()
    assert record["OBJECT_NAME"] == "PYTROLL-TEST 1"
    assert record["OBJECT_ID"] == "2024-123B"
    assert record["NORAD_CAT_ID"] == 89123
    assert record["ECCENTRICITY"] == 0.0011235
    assert omm.to_tle_lines(record) == (TEST_LINE1, TEST_LINE2)
    _check_test_elements(omm.OMM(record))


@pytest.mark.parametrize("lines", [
    ("1 25544U 98067A   08264.51782528 -.00002182  00000-0 -11606-4 0  2927",
     "2 25544  51.6416 247.4627 0006703 130.5360 325.0288 15.72125391563537"),
    ("1 A0910U 26227AD  26298.94545882  .00004416  00000-0  22172-3 0  9993",
     "2 A0910  97.4429   8.0526 0003941  83.8695 276.2988 15.17799901  3671"),
    ("1 00005U 58002B   25070.50000000  .00000123  00000-0  12345-3 0  9993",
     "2 00005  34.2500 123.4500 1845000 234.5600  98.7600 10.85123456 12349"),
])
def test_tle_round_trip_special_cases(lines):
    """Test TLE round trips with negative values, Alpha-5 IDs, launches before 2000 and small IDs."""
    from pyorbital.tlefile import Tle

    tle = Tle("", line1=lines[0], line2=lines[1])
    assert omm.to_tle_lines(tle.to_omm_dict()) == lines


def test_alpha5_catalog_numbers():
    """Test the conversion of large catalog numbers."""
    assert omm.alpha5_to_int("A0910") == 100910
    assert omm.alpha5_to_int("Z9999") == 339999
    assert omm.alpha5_to_int(" 25544") == 25544
    with pytest.raises(ValueError, match="Invalid satellite ID"):
        omm.alpha5_to_int("I0000")
    assert omm._normalize_satid(412345) == "412345"


def test_no_tle_for_large_catalog_numbers():
    """Test that elements for catalog numbers above 339999 can't be written as TLE."""
    elements = omm.OMM(omm.parse(TEST_KVN_SECOND)[0])
    assert elements.satnumber == "412345"
    with pytest.raises(ValueError, match="too large"):
        _ = elements.line1
    assert elements.to_dict()["line1"] is None


@pytest.mark.parametrize(("value", "expected"), [
    (0.0, " 00000-0"),
    (0.00012345, " 12345-3"),
    (-1.1606e-05, "-11606-4"),
    (0.999999, " 10000+1"),
    (1.5e-10, " 15000-9"),
])
def test_format_tle_exponent(value, expected):
    """Test formatting values to the TLE exponent notation."""
    assert omm._format_tle_exp(value) == expected


def test_format_tle_out_of_range():
    """Test that values not fitting the TLE fields are rejected."""
    with pytest.raises(ValueError, match="can't be represented in a TLE"):
        omm._format_tle_exp(1e-12)
    with pytest.raises(ValueError, match="can't be represented in a TLE"):
        omm._format_tle_ndot(1.5)


@pytest.mark.parametrize("fmt", ["kvn", "xml", "json"])
def test_write_read_round_trip(fmt):
    """Test that written OMM data can be read back without changes."""
    original = omm.OMM(omm.parse(TEST_KVN)[0], source_format="kvn")
    text = omm.WRITERS[fmt]([original])
    assert omm.detect_format(text) == fmt
    records = omm.parse(text)
    assert len(records) == 1
    elements = omm.OMM(records[0])
    _check_test_elements(elements)
    assert records[0]["ORIGINATOR"] == "PYTROLL"
    assert records[0]["COMMENT"] == ["Test data for pyorbital"]
    assert records[0]["USER_DEFINED_TEST_PARAMETER"] == "something"
    assert (elements.line1, elements.line2) == (TEST_LINE1, TEST_LINE2)


def test_write_fills_mandatory_header():
    """Test that mandatory header and metadata values are added when missing, e.g. for data from TLEs."""
    from pyorbital.tlefile import Tle

    tle = Tle("", line1=TEST_LINE1, line2=TEST_LINE2)
    text = omm.write_kvn([tle])
    record = omm.parse_kvn(text)[0]
    assert record["CCSDS_OMM_VERS"] == "3.0"
    assert record["ORIGINATOR"] == "UNKNOWN"
    assert record["OBJECT_NAME"] == "UNKNOWN"
    assert "CREATION_DATE" in record
    # Standard keyword order
    keys = [line.split("=")[0].strip() for line in text.splitlines() if "=" in line]
    assert keys.index("CCSDS_OMM_VERS") == 0
    assert keys.index("OBJECT_NAME") < keys.index("EPOCH") < keys.index("NORAD_CAT_ID")


def test_write_json_keeps_extra_keys():
    """Test that non-standard keys are kept in JSON output but dropped from KVN output."""
    records = omm.parse(TEST_JSON_STRINGS)
    assert json.loads(omm.write_json(records))[0]["OBJECT_TYPE"] == "PAYLOAD"
    assert "OBJECT_TYPE" not in omm.write_kvn(records)


def test_omm_str_and_dict():
    """Test the string representation and dictionary conversion."""
    elements = omm.OMM(omm.parse(TEST_JSON)[0])
    assert "'satnumber': '89123'" in str(elements)
    as_dict = elements.to_dict()
    assert as_dict["platform"] == "PYTROLL-TEST 1"
    assert as_dict["line1"] == TEST_LINE1
    record = elements.to_omm_dict()
    record["COMMENT"].append("modified")
    assert elements.to_omm_dict()["COMMENT"] == ["Test data for pyorbital"]
