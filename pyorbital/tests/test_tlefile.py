"""Test TLE file reading, TLE downloading and stroging TLEs to database."""


import datetime as dt
import glob
import json
import logging
import os
import time
import unittest
from contextlib import nullcontext, suppress
from pathlib import Path
from tempfile import mkstemp
from unittest import mock

import numpy as np
import pytest

from pyorbital.config import config

LINE0 = "ISS (ZARYA)"
LINE1 = "1 25544U 98067A   08264.51782528 -.00002182  00000-0 -11606-4 0  2927"
LINE2 = "2 25544  51.6416 247.4627 0006703 130.5360 325.0288 15.72125391563537"
LINE1_2 = "1 38771U 12049A   21137.30264622  .00000000  00000+0 -49996-5 0 00017"
LINE2_2 = "2 38771  98.7162 197.7716 0002383 106.1049 122.6344 14.21477797449453"
LINE1_ALPHA5 = "1 A0910U 26227AD  26298.94545882  .00004416  00000-0  22172-3 0  9993"
LINE2_ALPHA5 = "2 A0910  97.4429   8.0526 0003941  83.8695 276.2988 15.17799901  3671"

def _write_fake_platforms_txt_file(platforms_filename) -> None:
    with open(platforms_filename, "w") as platforms_file:
        platforms_file.write("""NOAA-18 28654
NOAA-19 33591
NOAA-20 43013
NOAA-21 54234
# ISS 25544
""")


# NOAA 18
# 1 28654U 05018A   23045.48509621  .00000446  00000+0  26330-3 0  9998
# 2 28654  98.9223 120.4228 0014233  11.3574 348.7916 14.12862494914152

def _write_fake_tle_file(tlefilename: Path) -> None:
    with open(tlefilename, "w") as tle_file:
        tle_file.write("""NOAA 20
1 43013U 17073A   23045.54907786  .00000253  00000+0  14081-3 0  9995
2 43013  98.7419 345.5839 0001610  80.3742 279.7616 14.19558274271576
NOAA 21 (JPSS-2)
1 54234U 22150A   23045.56664999  .00000332  00000+0  17829-3 0  9993
2 54234  98.7059 345.5113 0001226  81.6523 278.4792 14.19543871 13653
ISS (ZARYA)
1 25544U 98067A   08264.51782528 -.00002182  00000-0 -11606-4 0  2927
2 25544  51.6416 247.4627 0006703 130.5360 325.0288 15.72125391563537
""")


@pytest.fixture
def fake_platforms_txt_file(tmp_path: Path) -> Path:
    """Make fake platforms.txt file."""
    filename = tmp_path / "platforms.txt"
    _write_fake_platforms_txt_file(filename)
    return filename


@pytest.fixture
def fake_tlefile(tmp_path: Path) -> Path:
    """Make fake tle file."""
    filename = tmp_path / "sometlefile.txt"
    _write_fake_tle_file(filename)
    return filename




NOAA19_2LINES = """1 33591U 09005A   21355.91138073  .00000074  00000+0  65091-4 0  9998
2 33591  99.1688  21.1338 0013414 329.8936  30.1462 14.12516400663123
"""
NOAA19_3LINES = "NOAA 19\n" + NOAA19_2LINES


tle_xml = "\n".join(
    ('<?xml version="1.0" encoding="UTF-8"?>',
        "<multi-mission-administrative-message>",
        "<message>",
        "<two-line-elements>",
        "<navigation>",
        "<line-1>" + LINE1 + "</line-1>",
        "<line-2>" + LINE2 + "</line-2>",
        "</navigation>",
        "</two-line-elements>",
        "</message>",
        "<message>",
        "<two-line-elements>",
        "<navigation>",
        "<line-1>" + LINE1_2 + "</line-1>",
        "<line-2>" + LINE2_2 + "</line-2>",
        "</navigation>",
        "</two-line-elements>",
        "</message>",
        "</multi-mission-administrative-message>"))


def test_read_tlefile_standard_platform_name(monkeypatch, fake_platforms_txt_file, fake_tlefile):
    """Test create a tle-object by reading tle data from file.

    Use Oscar naming matching name in platforms.txt.
    """
    from pyorbital import tlefile

    path_to_platforms_txt_file = fake_platforms_txt_file.parent

    with config.set(config_path=str(path_to_platforms_txt_file)):
        tle_n21 = tlefile.read("NOAA-21", str(fake_tlefile))
    assert tle_n21.line1 == "1 54234U 22150A   23045.56664999  .00000332  00000+0  17829-3 0  9993"
    assert tle_n21.line2 == "2 54234  98.7059 345.5113 0001226  81.6523 278.4792 14.19543871 13653"


def test_read_tlefile_non_standard_platform_name(monkeypatch, fake_platforms_txt_file, fake_tlefile):
    """Test create a tle-object by reading tle data from file.

    Use naming matching what is in the TLE files, but non-standard (non Oscar) naming.
    """
    from pyorbital import tlefile

    path_to_platforms_txt_file = fake_platforms_txt_file.parent

    with config.set(config_path=str(path_to_platforms_txt_file)):
        tle_n20 = tlefile.read("NOAA 20", str(fake_tlefile))

    assert tle_n20.line1 == "1 43013U 17073A   23045.54907786  .00000253  00000+0  14081-3 0  9995"
    assert tle_n20.line2 == "2 43013  98.7419 345.5839 0001610  80.3742 279.7616 14.19558274271576"


@pytest.mark.parametrize(("sat_name" ,"expected"),
                         [("NOAA 21",
                           "NOAA 21 (JPSS-2)"),
                          ("NOAA 2",
                           "NOAA 21 (JPSS-2)"),
                          ("NOAA 2",
                           "NOAA 20"),
                          ("NOAA",
                           "NOAA 21 (JPSS-2)"),
                          ("N",
                           "NOAA 21 (JPSS-2)")
                          ]
                         )
def test_read_tlefile_non_standard_platform_name_matching_start_of_name_in_tlefile(sat_name, expected,
                                                                                   caplog,
                                                                                   monkeypatch,
                                                                                   fake_platforms_txt_file,
                                                                                   fake_tlefile):
    """Test create a tle-object by reading tle data from file.

    Use non-standard naming matching only the beginning of what is in the TLE files.
    """
    from pyorbital import tlefile

    path_to_platforms_txt_file = fake_platforms_txt_file.parent

    with config.set(config_path=str(path_to_platforms_txt_file)):
        with pytest.raises(KeyError) as exc_info:
            with caplog.at_level(logging.DEBUG):
                _ = tlefile.read(sat_name, str(fake_tlefile))

    assert f"Found a possible match: {expected}?" in caplog.text
    assert str(exc_info.value) == f'"Found no TLE entry for \'{sat_name}\'"'


@pytest.fixture
def fake_platforms_file(tmp_path):
    """Return file path to a fake platforms.txt file."""
    file_path = tmp_path / "platforms.txt"
    lines = ["# Some header lines - line 1\n",
             "# Some header lines - line 2\n",
             "NOAA-21 54234\n",
             "NOAA-20 43013\n",
             "UNKNOWN SATELLITE 99999\n"
             ]
    with open(file_path, "w") as fpt:
        fpt.writelines(lines)

    return file_path


@pytest.fixture(scope="session")
def fake_local_tles_dir(tmp_path_factory):
    """Make a list of fake tle files in a directory."""
    tle_dir = tmp_path_factory.mktemp("tle_files")
    file_path = tle_dir / "tle-202211180230.txt"
    file_path.touch()
    time.sleep(1)
    file_path = tle_dir / "tle-202211180430.txt"
    file_path.touch()
    time.sleep(1)
    file_path = tle_dir / "tle-202211180630.txt"
    file_path.touch()
    time.sleep(1)
    file_path = tle_dir / "tle-202211180830.txt"
    file_path.touch()

    return tle_dir


@pytest.fixture
def _mock_env_ppp_config_dir(monkeypatch):
    """Mock environment variable PPP_CONFIG_DIR."""
    monkeypatch.setenv("PPP_CONFIG_DIR", "/path/to/old/mpop/config/dir")


@pytest.fixture
def _mock_env_ppp_config_dir_missing(monkeypatch):
    """Mock that the environment variable PPP_CONFIG_DIR is missing."""
    monkeypatch.delenv("PPP_CONFIG_DIR", raising=False)


@pytest.fixture
def _mock_env_tles_missing(monkeypatch):
    """Mock that the environment variable TLES is missing."""
    monkeypatch.delenv("TLES", raising=False)


@pytest.fixture
def _mock_env_tles(monkeypatch, fake_local_tles_dir):
    """Mock environment variable TLES."""
    monkeypatch.setenv("TLES", os.path.join(fake_local_tles_dir, "*"))


@pytest.mark.usefixtures("_mock_env_ppp_config_dir_missing")
def test_get_config_path_no_env_defined(caplog):
    """Test getting the config path."""
    from pyorbital.tlefile import PKG_CONFIG_DIR, _get_config_path

    with caplog.at_level(logging.WARNING):
        res = _get_config_path()

    assert res == PKG_CONFIG_DIR
    assert caplog.text == ""


@pytest.mark.usefixtures("_mock_env_ppp_config_dir_missing")
def test_check_is_platform_supported_existing(caplog):
    """Test the function to check if an existing platform is supported on default."""
    from pyorbital.tlefile import PKG_CONFIG_DIR, check_is_platform_supported

    with caplog.at_level(logging.INFO):
        check_is_platform_supported("NOAA-21")

    logoutput_lines = caplog.text.split("\n")

    expected1 = "Satellite NOAA-21 is supported. NORAD number: 54234"
    expected2 = "Satellite names and NORAD numbers are defined in {path}".format(path=PKG_CONFIG_DIR)

    assert expected1 in logoutput_lines[0]
    assert expected2 in logoutput_lines[1]


def test_iss_platform_maps_to_norad_25544():
    """ISS maps to NORAD catalogue number 25544 in the packaged platforms.txt."""
    from pyorbital.tlefile import SATELLITES

    assert SATELLITES["ISS"] == "25544"


@pytest.mark.usefixtures("_mock_env_ppp_config_dir_missing")
def test_check_is_platform_supported_unknown(caplog):
    """Test the function to check if an unknown  platform is supported on default."""
    from pyorbital.tlefile import PKG_CONFIG_DIR, check_is_platform_supported

    sat = "UNKNOWN"
    with caplog.at_level(logging.INFO):
        check_is_platform_supported(sat)

    logoutput_lines = caplog.text.split("\n")

    expected1 = "Satellite {satellite} is NOT supported.".format(satellite=sat)
    expected2 = ("Please add it to a local copy of the platforms.txt file and put in " +
                 "the directory pointed to by the environment variable PYORBITAL_CONFIG_PATH")
    expected3 = "Satellite names and NORAD numbers are defined in {path}".format(path=PKG_CONFIG_DIR)

    assert expected1 in logoutput_lines[0]
    assert expected2 in logoutput_lines[1]
    assert expected3 in logoutput_lines[2]


def test_get_config_path_ppp_config_set_but_not_pyorbital_future(caplog, monkeypatch):
    """Test getting the config path."""
    from pyorbital.tlefile import PKG_CONFIG_DIR, _get_config_path

    monkeypatch.setenv("SATPY_CONFIG_PATH", "/path/to/satpy/etc")
    monkeypatch.setenv("PPP_CONFIG_DIR", "/path/to/old/mpop/config/dir")

    with caplog.at_level(logging.WARNING):
        res = _get_config_path()

    log_output = ("The use of PPP_CONFIG_DIR is no longer supported! " +
                  "Please use PYORBITAL_CONFIG_PATH if you need a custom config path for pyorbital!")
    assert log_output in caplog.text
    assert res == PKG_CONFIG_DIR


def test_get_config_path_ppp_config_set_and_pyorbital(caplog, monkeypatch):
    """Test getting the config path."""
    from pyorbital.tlefile import _get_config_path

    pyorbital_config_dir = "/path/to/pyorbital/config/dir"
    monkeypatch.setenv("PPP_CONFIG_DIR", "/path/to/old/mpop/config/dir")
    with config.set(config_path=pyorbital_config_dir):
        with caplog.at_level(logging.WARNING):
            res = _get_config_path()

    assert res == pyorbital_config_dir
    assert caplog.text == ""


@pytest.mark.usefixtures("_mock_env_ppp_config_dir_missing")
def test_get_config_path_pyorbital_ppp_missing(caplog, monkeypatch):
    """Test getting the config path.

    The old mpop PPP_CONFIG_PATH is not set but the PYORBITAL one is.
    """
    from pyorbital.tlefile import _get_config_path

    pyorbital_config_dir = "/path/to/pyorbital/config/dir"

    with config.set(config_path=pyorbital_config_dir):
        with caplog.at_level(logging.DEBUG):
            res = _get_config_path()

    assert res == pyorbital_config_dir
    log_output = ("Path to the Pyorbital configuration (where e.g. " +
                  "platforms.txt is found): {path}".format(path=pyorbital_config_dir))
    assert log_output in caplog.text


def test_read_platform_numbers(fake_platforms_file):
    """Test reading the platform names and associated catalougue numbers."""
    from pyorbital.tlefile import read_platform_numbers

    res = read_platform_numbers(str(fake_platforms_file))
    assert res == {"NOAA-21": "54234", "NOAA-20": "43013", "UNKNOWN SATELLITE": "99999"}


@pytest.mark.usefixtures("_mock_env_tles_missing")
def test_get_local_tle_path_tle_env_missing():
    """Test getting the path to local TLE files - env TLES missing."""
    from pyorbital.tlefile import _get_local_tle_path_from_env

    res = _get_local_tle_path_from_env()
    assert res is None


@pytest.mark.usefixtures("_mock_env_tles")
def test_get_local_tle_path(fake_local_tles_dir):
    """Test getting the path to local TLE files."""
    from pyorbital.tlefile import _get_local_tle_path_from_env

    res = _get_local_tle_path_from_env()
    assert res == os.path.join(fake_local_tles_dir, "*")


def test_get_uris_and_open_func_using_tles_env(caplog, fake_local_tles_dir, monkeypatch):
    """Test getting the uris and associated open-function for reading tles.

    Test providing no tle file but using the TLES env to find local tle files.
    """
    from collections.abc import Sequence

    from pyorbital.tlefile import _get_uris_and_open_func

    monkeypatch.setenv("TLES", str(os.path.join(fake_local_tles_dir, "*")))

    with caplog.at_level(logging.DEBUG):
        uris, _ = _get_uris_and_open_func()

    assert isinstance(uris, Sequence)
    assert uris[0] == str(fake_local_tles_dir / "tle-202211180830.txt")
    log_message = "Reading TLE from {msg}".format(msg=str(fake_local_tles_dir))
    assert log_message in caplog.text


def test_get_uris_and_open_func_using_empty_tles_env(caplog, fake_local_tles_dir, monkeypatch):
    """Test getting the uris and associated open-function for reading tles.

    Test providing no tle file but using TLES env that returns no files.
    """
    from pyorbital.tlefile import _get_uris_and_open_func

    monkeypatch.setenv("TLES", "/no/files/here/tle*txt")

    with caplog.at_level(logging.DEBUG):
        with pytest.warns():
            uris, _ = _get_uris_and_open_func()

    warning_text = "TLES environment variable points to no TLE files"
    debug_text = "Fetch TLE from the internet."
    assert warning_text in caplog.text
    assert debug_text in caplog.text


class TLETest(unittest.TestCase):
    """Test TLE reading.

    We're using the wikipedia example::

     ISS (ZARYA)
     1 25544U 98067A   08264.51782528 -.00002182  00000-0 -11606-4 0  2927
     2 25544  51.6416 247.4627 0006703 130.5360 325.0288 15.72125391563537

    """

    def check_example(self, tle):
        """Check the *tle* instance against predetermined values."""
        # line 1
        assert tle.satnumber == "25544"
        assert tle.classification == "U"
        assert tle.id_launch_year == "98"
        assert tle.id_launch_number == "067"
        assert tle.id_launch_piece.strip() == "A"
        assert tle.epoch_year == "08"
        assert tle.epoch_day == 264.51782528
        epoch = (dt.datetime(2008, 1, 1)
                 + dt.timedelta(days=264.51782528 - 1))
        assert tle.epoch == epoch
        assert tle.mean_motion_derivative == -2.182e-05
        assert tle.mean_motion_sec_derivative == 0.0
        assert tle.bstar == -1.1606e-05
        assert tle.ephemeris_type == 0
        assert tle.element_number == 292

        # line 2
        assert tle.inclination == 51.6416
        assert tle.right_ascension == 247.4627
        assert tle.eccentricity == 0.0006703
        assert tle.arg_perigee == 130.536
        assert tle.mean_anomaly == 325.0288
        assert tle.mean_motion == 15.72125391
        assert tle.orbit == 56353

    def test_from_line(self):
        """Test parsing from line elements."""
        from pyorbital.tlefile import Tle

        tle = Tle("ISS (ZARYA)", line1=LINE1, line2=LINE2)
        self.check_example(tle)

    def test_from_file(self):
        """Test reading and parsing from a file."""
        from pyorbital.tlefile import Tle

        filehandle, filename = mkstemp()
        try:
            os.write(filehandle, "\n".join([LINE0, LINE1, LINE2]).encode("utf-8"))
            os.close(filehandle)
            with pytest.warns(DeprecationWarning, match="read_elements"):
                tle = Tle("ISS (ZARYA)", filename)
            self.check_example(tle)
        finally:
            os.remove(filename)

    def test_from_file_with_hyphenated_platform_name(self):
        """Test reading and parsing from a file with a slightly different name."""
        from pyorbital.tlefile import Tle

        filehandle, filename = mkstemp()
        try:
            os.write(filehandle, NOAA19_3LINES.encode("utf-8"))
            os.close(filehandle)
            with pytest.warns(DeprecationWarning, match="read_elements"):
                tle = Tle("NOAA-19", filename)
            assert tle.satnumber == "33591"
        finally:
            os.remove(filename)

    def test_from_file_with_no_platform_name(self):
        """Test reading and parsing from a file with a slightly different name."""
        from pyorbital.tlefile import Tle

        filehandle, filename = mkstemp()
        try:
            os.write(filehandle, NOAA19_2LINES.encode("utf-8"))
            os.close(filehandle)
            with pytest.warns(DeprecationWarning, match="read_elements"):
                tle = Tle("NOAA-19", filename)
            assert tle.satnumber == "33591"
        finally:
            os.remove(filename)

    def test_from_mmam_xml(self):
        """Test reading from an MMAM XML file."""
        from tempfile import TemporaryDirectory

        from pyorbital.tlefile import Tle

        save_dir = TemporaryDirectory()
        with save_dir:
            fname = os.path.join(save_dir.name, "20210420_Metop-B_ADMIN_MESSAGE_NO_127.xml")
            with open(fname, "w") as fid:
                fid.write(tle_xml)
            with pytest.warns(DeprecationWarning, match="read_elements"):
                tle = Tle("", filename=fname)
        self.check_example(tle)


FETCH_PLAIN_TLE_CONFIG = {
    "fetch_plain_tle": {
        "source_1": ["mocked_url_1", "mocked_url_2", "mocked_url_3"],
        "source_2": ["mocked_url_4"]
    }
}
FETCH_SPACETRACK_CONFIG = {
    "fetch_spacetrack": {
        "user": "username",
        "password": "passw0rd"
    }
}


class TestDownloader:
    """Test TLE downloader."""

    def setup_method(self):
        """Create a downloader instance."""
        from pyorbital.tlefile import Downloader
        self.config = {}
        self.dl = Downloader(self.config)

    def test_init(self):
        """Test the initialization."""
        assert self.dl.config is self.config

    @mock.patch("pyorbital.tlefile.requests")
    def test_fetch_plain_tle_not_configured(self, requests):
        """Test that plain TLE downloading is not called when not configured."""
        self.dl.config["downloaders"] = {}
        res = self.dl.fetch_plain_tle()
        assert res == {}
        requests.get.assert_not_called()

    @mock.patch("pyorbital.tlefile.requests")
    def test_fetch_plain_tle_two_sources(self, requests):
        """Test downloading a TLE file from internet."""
        requests.get = mock.MagicMock()
        requests.get.return_value = _get_req_response(200)

        # Two sources, one with multiple locations
        self.dl.config["downloaders"] = FETCH_PLAIN_TLE_CONFIG

        res = self.dl.fetch_plain_tle()
        assert "source_1" in res
        assert len(res["source_1"]) == 3
        assert res["source_1"][0].line1 == LINE1
        assert res["source_1"][0].line2 == LINE2
        assert "source_2" in res
        assert len(res["source_2"]) == 1
        assert mock.call("mocked_url_1", timeout=15) in requests.get.mock_calls
        assert len([c for c in requests.get.mock_calls if c.args]) == 4

    @mock.patch("logging.error")
    @mock.patch("pyorbital.tlefile.requests.get")
    def test_fetch_plain_tle_timeout(self, requests_get, logging_error):
        """Test that timeout is logged."""
        from requests.exceptions import Timeout

        requests_get.side_effect = Timeout

        self.dl.config["downloaders"] = FETCH_PLAIN_TLE_CONFIG

        res = self.dl.fetch_plain_tle()
        for url in ["mocked_url_1", "mocked_url_2", "mocked_url_3", "mocked_url_4"]:
            expected = mock.call(f"Failed to make request to {url} within 15 seconds!")
            assert expected in logging_error.mock_calls
        assert not res["source_1"]
        assert not res["source_2"]

    @mock.patch("pyorbital.tlefile.requests")
    def test_fetch_plain_tle_server_is_a_teapot(self, requests):
        """Test downloading a TLE file from internet."""
        requests.get = mock.MagicMock()
        # No data returned because the server is a teapot
        requests.get.return_value = _get_req_response(418)

        # Two sources, one with multiple locations
        self.dl.config["downloaders"] = FETCH_PLAIN_TLE_CONFIG

        res = self.dl.fetch_plain_tle()
        # The sources are in the dict ...
        assert len(res) == 2
        # ... but there are no TLEs
        assert len(res["source_1"]) == 0
        assert len(res["source_2"]) == 0

        assert mock.call("mocked_url_1", timeout=15) in requests.get.mock_calls
        assert len([c for c in requests.get.mock_calls if c.args]) == 4

    @mock.patch("pyorbital.tlefile.requests")
    def test_fetch_spacetrack_login_fails(self, requests):
        """Test downloading TLEs from space-track.org."""
        mock_post = mock.MagicMock()
        mock_session = mock.MagicMock()
        mock_session.post = mock_post
        requests.Session.return_value.__enter__.return_value = mock_session

        self.dl.config["platforms"] = {
            25544: "ISS"
        }
        self.dl.config["downloaders"] = FETCH_SPACETRACK_CONFIG

        # Login fails, because the server is a teapot
        mock_post.return_value.status_code = 418
        res = self.dl.fetch_spacetrack()
        # Empty list of TLEs is returned
        assert res == []
        # The login was anyway attempted
        mock_post.assert_called_with(
            "https://www.space-track.org/ajaxauth/login",
            data={"identity": "username", "password": "passw0rd"})

    @mock.patch("pyorbital.tlefile.requests")
    def test_fetch_spacetrack_get_fails(self, requests):
        """Test downloading TLEs from space-track.org."""
        mock_post = mock.MagicMock()
        mock_get = mock.MagicMock()
        mock_session = mock.MagicMock()
        mock_session.post = mock_post
        mock_session.get = mock_get
        requests.Session.return_value.__enter__.return_value = mock_session

        self.dl.config["platforms"] = {
            25544: "ISS"
        }
        self.dl.config["downloaders"] = FETCH_SPACETRACK_CONFIG

        # Login works, but something is wrong (teapot) when asking for data
        mock_post.return_value.status_code = 200
        mock_get.return_value.status_code = 418
        res = self.dl.fetch_spacetrack()
        assert res == []
        mock_get.assert_called_with("https://www.space-track.org/"
                                    "basicspacedata/query/class/tle_latest/"
                                    "ORDINAL/1/NORAD_CAT_ID/25544/format/tle")

    @mock.patch("pyorbital.tlefile.requests")
    def test_fetch_spacetrack_success(self, requests):
        """Test downloading TLEs from space-track.org."""
        mock_post = mock.MagicMock()
        mock_get = mock.MagicMock()
        mock_session = mock.MagicMock()
        mock_session.post = mock_post
        mock_session.get = mock_get
        requests.Session.return_value.__enter__.return_value = mock_session

        tle_text = "\n".join((LINE0, LINE1, LINE2))
        self.dl.config["platforms"] = {
            25544: "ISS"
        }
        self.dl.config["downloaders"] = FETCH_SPACETRACK_CONFIG

        # Login works and data is received
        mock_post.return_value.status_code = 200
        mock_get.return_value.status_code = 200
        mock_get.return_value.text = tle_text
        res = self.dl.fetch_spacetrack()
        assert len(res) == 1
        assert res[0].line1 == LINE1
        assert res[0].line2 == LINE2

    @pytest.mark.parametrize(
        "tle_lines", [(LINE1, LINE2),
                      (LINE1, LINE2, ""),
                      (LINE1, LINE2, "", ""),
                      (LINE0, LINE1, LINE2),
                      (LINE0, LINE1, LINE2, ""),
                      (LINE0, LINE1, LINE2, "", ""),
                      ]
    )
    def test_read_files(self, tle_lines):
        """Test reading TLE files from a file system."""
        from tempfile import TemporaryDirectory

        tle_text = "\n".join(tle_lines)

        save_dir = TemporaryDirectory()
        with save_dir:
            fname = os.path.join(save_dir.name, "tle_20200129_1600.txt")
            with open(fname, "w") as fid:
                fid.write(tle_text)

            # Add a non-existent file, it shouldn't cause a crash
            nonexistent = os.path.join(save_dir.name, "not_here.txt")
            # Use a wildcard to collect files (passed to glob)
            starred_fname = os.path.join(save_dir.name, "tle*txt")
            self.dl.config["downloaders"] = {
                "read_files": {
                    "paths": [fname, nonexistent, starred_fname]
                }
            }
            res = self.dl.read_files()
        assert len(res) == 2
        assert res[0].line1 == LINE1
        assert res[0].line2 == LINE2

    def test_read_xml_admin_messages(self):
        """Test reading TLE files from a file system."""
        from tempfile import TemporaryDirectory

        save_dir = TemporaryDirectory()
        with save_dir:
            fname = os.path.join(save_dir.name, "20210420_Metop-B_ADMIN_MESSAGE_NO_127.xml")
            with open(fname, "w") as fid:
                fid.write(tle_xml)
            # Add a non-existent file, it shouldn't cause a crash
            nonexistent = os.path.join(save_dir.name, "not_here.txt")
            # Use a wildcard to collect files (passed to glob)
            starred_fname = os.path.join(save_dir.name, "*.xml")
            self.dl.config["downloaders"] = {
                "read_xml_admin_messages": {
                    "paths": [fname, nonexistent, starred_fname]
                }
            }
            res = self.dl.read_xml_admin_messages()

        # There are two sets of TLEs in the file.  And as the same file is
        # parsed twice, 4 TLE objects are returned
        assert len(res) == 4
        assert res[0].line1 == LINE1
        assert res[0].line2 == LINE2
        assert res[1].line1 == LINE1_2
        assert res[1].line2 == LINE2_2

    def test_fetch_n2yo(self):
        """Test fetching TLE data from N2YO."""
        self.dl.config["downloaders"] = {
            "fetch_n2yo": {
                "api_key": "<api_key>"
            }
        }
        self.dl.config["platforms"] = [25544]
        with mock.patch("requests.get") as mock_get:
            mock_get.return_value = _get_n2yo_req_response(200)
            res = self.dl.fetch_n2yo()
        assert len(res) == 1
        assert res[0].line1 == LINE1
        assert res[0].line2 == LINE2


def _get_req_response(code):
    req = mock.MagicMock()
    req.status_code = code
    req.text = "\n".join((LINE0, LINE1, LINE2))
    return req


def _get_n2yo_req_response(code):
    req = mock.MagicMock()
    req.status_code = code
    req.text = '{"tle": "' + LINE1 + "\\n" + LINE2 + r'"}'
    return req


class TestSQLiteTLE(unittest.TestCase):
    """Test saving TLE data to a SQLite database."""

    def setUp(self):
        """Create a database instance."""
        from tempfile import TemporaryDirectory

        from pyorbital.tlefile import SQLiteTLE, Tle

        self.temp_dir = TemporaryDirectory()
        self.db_fname = os.path.join(self.temp_dir.name, "tle.db")
        self.platforms = {25544: "ISS"}
        self.writer_config = {
            "output_dir": os.path.join(self.temp_dir.name, "tle_dir"),
            "filename_pattern": "tle_%Y%m%d_%H%M%S.%f.txt",
            "write_name": True,
            "write_always": False
        }
        self.db = SQLiteTLE(self.db_fname, self.platforms, self.writer_config)
        self.tle = Tle("ISS", line1=LINE1, line2=LINE2)

    def tearDown(self):
        """Clean temporary files."""
        with suppress(PermissionError, NotADirectoryError):
            self.temp_dir.cleanup()
        self.db.close()

    def test_init(self):
        """Test that the init did what it should have."""
        from pyorbital.tlefile import PLATFORM_NAMES_TABLE, table_exists

        columns = [col.strip() for col in
                   PLATFORM_NAMES_TABLE.strip("()").split(",")]
        num_columns = len(columns)

        assert os.path.exists(self.db_fname)
        assert table_exists(self.db.db, "platform_names")
        res = self.db.db.execute("select * from platform_names")
        names = [description[0] for description in res.description]
        assert len(names) == num_columns
        for col in columns:
            assert col.split(" ")[0] in names

    def test_update_db(self):
        """Test updating database with new data."""
        from pyorbital.tlefile import _DB_COLUMNS, MEAN_ELEMENTS_TABLE_NAME, _utcnow

        query = f"select * from {MEAN_ELEMENTS_TABLE_NAME}"  # noseq

        # Data from a platform that isn't configured
        self.db.platforms = {}
        self.db.update_db(self.tle, "foo")
        assert self.db.db.execute(query).fetchall() == []
        assert not self.db.updated

        # Configured platform
        self.db.platforms = self.platforms
        self.db.update_db(self.tle, "foo")
        assert self.db.updated

        # Check that all the columns were added
        res = self.db.db.execute(query)
        names = [description[0] for description in res.description]
        expected_names = [col for col, _, _ in _DB_COLUMNS] + ["source_format", "raw", "source", "insertion_time"]
        assert names == expected_names

        # Check the data
        data = [dict(zip(names, row)) for row in res.fetchall()]
        assert len(data) == 1
        row = data[0]
        assert row["norad_cat_id"] == 25544
        assert row["epoch"] == "2008-09-20T12:25:40.104192"
        assert row["object_id"] == "1998-067A"
        assert row["mean_motion"] == 15.72125391
        assert row["eccentricity"] == 0.0006703
        assert row["bstar"] == -1.1606e-05
        assert row["rev_at_epoch"] == 56353
        assert row["source_format"] == "tle"
        assert row["raw"] == "\n".join((LINE1, LINE2))
        # Date when the data were added should be close to current time
        date_added = dt.datetime.fromisoformat(row["insertion_time"])
        now = _utcnow()
        assert (now - date_added).total_seconds() < 1.0
        # Source of the data
        assert row["source"] == "foo"

        # Try to add the same data again. Nothing should change even
        # if the source is different if the epoch is the same
        self.db.updated = False
        self.db.update_db(self.tle, "bar")
        data = self.db.db.execute(query).fetchall()
        assert len(data) == 1
        assert not self.db.updated
        assert data[0][names.index("insertion_time")] == row["insertion_time"]
        assert data[0][names.index("source")] == "foo"

    def test_write_tle_txt(self):
        """Test reading data from the database and writing it to a file."""
        import glob
        tle_dir = self.writer_config["output_dir"]

        # Put some data in the database
        self.db.update_db(self.tle, "foo")

        # Fake that the database hasn't been updated
        self.db.updated = False

        # Try to dump the data to disk
        self.db.write_tle_txt()

        # The output dir hasn't been created
        assert not os.path.exists(tle_dir)

        self.db.updated = True
        self.db.write_tle_txt()

        # The dir should be there
        assert os.path.exists(tle_dir)
        # There should be one file in the directory
        files = glob.glob(os.path.join(tle_dir, "tle_*txt"))
        assert len(files) == 1
        # The file should have been named with the date ('%' characters
        # not there anymore)
        assert "%" not in files[0]
        # The satellite name should be in the file
        with open(files[0], "r") as fid:
            data = fid.read()
        assert data.endswith("\n")
        data = data.strip("\n").split("\n")
        assert len(data) == 3
        assert "ISS" in data[0]
        assert data[1] == LINE1
        assert data[2] == LINE2

        # Call the writing again, nothing should be written. In
        # real-life this assumes a re-run has been done without new
        # TLE data
        self.db.updated = False
        self.db.write_tle_txt()
        files = glob.glob(os.path.join(tle_dir, "tle_*txt"))
        assert len(files) == 1

        # Force writing with every call
        # Do not write the satellite name
        self.db.writer_config["write_always"] = True
        self.db.writer_config["write_name"] = False
        # Wait a bit to ensure different filename
        time.sleep(2)
        self.db.write_tle_txt()
        files = sorted(glob.glob(os.path.join(tle_dir, "tle_*txt")))
        assert len(files) == 2
        with open(files[1], "r") as fid:
            data = fid.read().strip("\n").split("\n")
        assert len(data) == 2
        assert data[0] == LINE1
        assert data[1] == LINE2

    def test_alpha5_satid(self):
        """Test that satellites with Alpha-5 IDs are saved and written."""
        from pyorbital.tlefile import Tle

        tle = Tle("FOO", line1=LINE1_ALPHA5, line2=LINE2_ALPHA5)
        self.db.platforms = {25544: "ISS", 100910: "FOO"}
        self.db.update_db(tle, "foo")
        res = self.db.db.execute("select norad_cat_id from mean_elements").fetchall()
        assert res == [(100910,)]
        res = self.db.db.execute("select satid, typeof(satid), platform_name from platform_names").fetchall()
        assert ("A0910", "text", "FOO") in res
        assert ("25544", "text", "ISS") not in res

        self.db.update_db(self.tle, "foo")
        res = self.db.db.execute("select satid, typeof(satid), platform_name from platform_names").fetchall()
        assert ("25544", "text", "ISS") in res

        self.db.write_tle_txt()
        files = glob.glob(os.path.join(self.writer_config["output_dir"], "tle_*txt"))
        with open(files[0], "r") as fid:
            data = fid.read().strip("\n").split("\n")
        assert data == ["ISS", LINE1, LINE2, "FOO", LINE1_ALPHA5, LINE2_ALPHA5]


def test_normalize_satid():
    """Test normalizing satellite IDs to strings."""
    from pyorbital.tlefile import _normalize_satid

    assert _normalize_satid(25544) == "25544"
    assert _normalize_satid("25544") == "25544"
    assert _normalize_satid("00900") == "900"
    assert _normalize_satid(" 900") == "900"
    assert _normalize_satid(100910) == "A0910"
    assert _normalize_satid("100910") == "A0910"
    assert _normalize_satid(179999) == "H9999"
    assert _normalize_satid(180000) == "J0000"
    assert _normalize_satid(339999) == "Z9999"
    assert _normalize_satid("A0910") == "A0910"


def test_tle_instance_printing():
    """Test the print the Tle instance."""
    from pyorbital.tlefile import Tle

    tle = Tle("ISS", line1=LINE1, line2=LINE2)

    expected = "{'arg_perigee': 130.536,\n 'bstar': -1.1606e-05,\n 'classification': 'U',\n 'eccentricity': 0.0006703,\n 'element_number': 292,\n 'ephemeris_type': 0,\n 'epoch': np.datetime64('2008-09-20T12:25:40.104192'),\n 'epoch_day': 264.51782528,\n 'epoch_year': '08',\n 'id_launch_number': '067',\n 'id_launch_piece': 'A  ',\n 'id_launch_year': '98',\n 'inclination': 51.6416,\n 'mean_anomaly': 325.0288,\n 'mean_motion': 15.72125391,\n 'mean_motion_derivative': -2.182e-05,\n 'mean_motion_sec_derivative': 0.0,\n 'orbit': 56353,\n 'right_ascension': 247.4627,\n 'satnumber': '25544'}"  # noqa

    assert str(tle) == expected


class TestDownloaderOMM:
    """Test downloading and reading OMM data."""

    def setup_method(self):
        """Create a downloader instance."""
        from pyorbital.tlefile import Downloader
        self.dl = Downloader({"platforms": {89123: "PYTROLL-TEST 1"}})

    @mock.patch("pyorbital.tlefile.requests")
    def test_fetch_plain_tle_detects_omm(self, requests):
        """Test that OMM data from URLs are detected and parsed."""
        from pyorbital.omm import OMM
        from pyorbital.tests.test_omm import TEST_KVN, TEST_KVN_SECOND, TEST_XML

        responses = {"url_tle": "\n".join((LINE0, LINE1, LINE2)),
                     "url_kvn": TEST_KVN + TEST_KVN_SECOND,
                     "url_xml": TEST_XML,
                     "url_broken": '<?xml version="1.0"?><omm><body>'}

        def _get(url, timeout=None):
            req = mock.MagicMock()
            req.status_code = 200
            req.text = responses[url]
            return req

        requests.get = _get
        self.dl.config["downloaders"] = {"fetch_plain_tle": {"mixed": list(responses)}}
        res = self.dl.fetch_plain_tle()["mixed"]
        assert [elem.satnumber for elem in res] == ["25544", "89123", "412345", "89123"]
        assert [type(elem).__name__ for elem in res] == ["Tle", "OMM", "OMM", "OMM"]
        assert isinstance(res[1], OMM)
        assert res[1].source_format == "kvn"
        assert res[3].source_format == "xml"

    def test_read_files_detects_omm(self, tmp_path):
        """Test reading local TLE and OMM files."""
        from pyorbital.tests.test_omm import TEST_JSON_STRINGS

        (tmp_path / "tle.txt").write_text("\n".join((LINE1, LINE2)) + "\n")
        (tmp_path / "omm.json").write_text(TEST_JSON_STRINGS)
        self.dl.config["downloaders"] = {"read_files": {"paths": [str(tmp_path / "*")]}}
        res = self.dl.read_files()
        assert sorted(elem.satnumber for elem in res) == ["25544", "89123"]

    def test_read_tle_files_deprecated(self, tmp_path, caplog):
        """Test that the deprecated 'read_tle_files' configuration and method still work."""
        (tmp_path / "tle.txt").write_text("\n".join((LINE1, LINE2)) + "\n")
        self.dl.config["downloaders"] = {"read_tle_files": {"paths": [str(tmp_path / "*")]}}

        with pytest.warns(DeprecationWarning, match="rename it to 'read_files'"):
            res = self.dl.read_files()
        assert [elem.satnumber for elem in res] == ["25544"]
        assert "rename it to 'read_files'" in caplog.text

        with pytest.warns(DeprecationWarning, match=r"use Downloader.read_files\(\) instead"):
            with pytest.warns(DeprecationWarning, match="rename it to 'read_files'"):
                res = self.dl.read_tle_files()
        assert [elem.satnumber for elem in res] == ["25544"]

    def test_read_files_both_configurations(self, tmp_path):
        """Test that configuring both 'read_files' and 'read_tle_files' is an error."""
        paths = {"paths": [str(tmp_path / "*")]}
        self.dl.config["downloaders"] = {"read_files": paths, "read_tle_files": paths}
        with pytest.raises(ValueError, match="use only 'read_files'"):
            self.dl.read_files()

    @pytest.mark.parametrize(("data_format", "url_part", "text"), [
        (None, "class/tle_latest/ORDINAL/1/NORAD_CAT_ID/89123/format/tle", "TLE"),
        ("tle", "class/tle_latest/ORDINAL/1/NORAD_CAT_ID/89123/format/tle", "TLE"),
        ("json", "class/gp/NORAD_CAT_ID/89123/format/json", "JSON"),
    ])
    @mock.patch("pyorbital.tlefile.requests")
    def test_fetch_spacetrack_formats(self, requests, data_format, url_part, text):
        """Test downloading TLE and OMM data from Space-Track."""
        from pyorbital.tests import test_omm

        session = requests.Session.return_value.__enter__.return_value
        session.post.return_value.status_code = 200
        session.get.return_value.status_code = 200
        session.get.return_value.text = {
            "TLE": "\n".join((test_omm.TEST_LINE1, test_omm.TEST_LINE2)),
            "JSON": test_omm.TEST_JSON_STRINGS,
        }[text]
        spacetrack_config = {"user": "foo", "password": "bar"}
        if data_format:
            spacetrack_config["format"] = data_format
        self.dl.config["downloaders"] = {"fetch_spacetrack": spacetrack_config}

        res = self.dl.fetch_spacetrack()
        assert url_part in session.get.call_args.args[0]
        assert len(res) == 1
        assert res[0].satnumber == "89123"
        assert (res[0].line1, res[0].line2) == (test_omm.TEST_LINE1, test_omm.TEST_LINE2)

    def test_fetch_spacetrack_invalid_format(self):
        """Test that unknown Space-Track formats are rejected."""
        self.dl.config["downloaders"] = {"fetch_spacetrack": {"user": "foo", "password": "bar", "format": "xml"}}
        with pytest.raises(ValueError, match="Unsupported Space-Track format"):
            self.dl.fetch_spacetrack()


def _create_legacy_db(fname, entries):
    """Create a database with the schema used before OMM support.

    *entries* is a list of (satid, platform name, [(TLE line 1, TLE line 2), ...]).
    """
    import sqlite3

    from pyorbital.tlefile import PLATFORM_NAMES_TABLE, PLATFORM_VALUES, SATID_TABLE, SATID_VALUES, ChecksumError, Tle

    db = sqlite3.connect(fname)
    with db:
        db.execute("CREATE TABLE platform_names " + PLATFORM_NAMES_TABLE)
        for satid, name, tles in entries:
            db.execute("CREATE TABLE " + SATID_TABLE.format(satid))
            db.execute(PLATFORM_VALUES, (satid, name))
            for i, (line1, line2) in enumerate(tles):
                try:
                    epoch = Tle("", line1=line1, line2=line2).epoch.item().isoformat()
                except ChecksumError:
                    epoch = f"2000-01-01T00:00:0{i}"
                db.execute(SATID_VALUES.format(satid),
                           (epoch, "\n".join((line1, line2)), "2020-01-01T00:00:00", "legacy"))
    db.close()


class TestSQLiteOMM:
    """Test storing OMM data and the legacy database migration."""

    @pytest.fixture(autouse=True)
    def _setup(self, tmp_path):
        from pyorbital.omm import OMM, parse
        from pyorbital.tests import test_omm

        self.tmp_path = tmp_path
        self.db_fname = str(tmp_path / "tle.db")
        self.output_dir = tmp_path / "out"
        self.platforms = {25544: "ISS", 89123: "TEST-1", 412345: "TEST-2"}
        self.writer_config = {"output_dir": str(self.output_dir), "filename_pattern": "tle.txt",
                              "write_name": True}
        self.omm_1 = OMM(parse(test_omm.TEST_KVN)[0], source_format="kvn")
        self.omm_2 = OMM(parse(test_omm.TEST_KVN_SECOND)[0], source_format="kvn")
        self.test_omm = test_omm
        yield
        if hasattr(self, "db"):
            self.db.close()

    def _open_db(self, writer_config=None):
        from pyorbital.tlefile import SQLiteTLE
        self.db = SQLiteTLE(self.db_fname, self.platforms, writer_config or self.writer_config)
        return self.db

    def _rows(self):
        res = self.db.db.execute("SELECT * FROM mean_elements ORDER BY norad_cat_id")
        names = [desc[0] for desc in res.description]
        return [dict(zip(names, row)) for row in res.fetchall()]

    def test_new_db_schema_version(self):
        """Test that new databases are marked as using the current schema."""
        db = self._open_db()
        assert db.is_migrated
        assert db._legacy_tables() == []

    def test_update_db_with_omm(self):
        """Test that OMM data are stored as individual values."""
        db = self._open_db()
        db.update_db(self.omm_1, "test")
        db.update_db(self.omm_2, "test")
        rows = self._rows()
        assert [row["norad_cat_id"] for row in rows] == [89123, 412345]
        row = rows[0]
        assert row["epoch"] == "2025-03-14T09:26:53.589984"
        assert row["object_name"] == "PYTROLL-TEST 1"
        assert row["originator"] == "PYTROLL"
        assert row["creation_date"] == "2025-073T12:00:00"
        assert row["inclination"] == 98.6543
        assert row["source_format"] == "kvn"
        assert json.loads(row["raw"])["USER_DEFINED_TEST_PARAMETER"] == "something"
        platform_names = db.db.execute("SELECT satid, platform_name FROM platform_names").fetchall()
        assert sorted(platform_names) == [("412345", "TEST-2"), ("89123", "TEST-1")]

    def test_same_elements_from_tle_and_omm_not_duplicated(self):
        """Test that the same elements from TLE and OMM sources (sub-millisecond epoch difference) are stored once."""
        from pyorbital.omm import OMM
        from pyorbital.tlefile import Tle

        db = self._open_db()
        db.update_db(Tle("", line1=self.test_omm.TEST_LINE1, line2=self.test_omm.TEST_LINE2), "tle")
        record = self.omm_1.to_omm_dict()
        record["EPOCH"] = record["EPOCH"] + np.timedelta64(400, "us")
        db.updated = False
        db.update_db(OMM(record), "omm")
        assert len(self._rows()) == 1
        assert not db.updated
        record["EPOCH"] = record["EPOCH"] + np.timedelta64(1, "s")
        db.update_db(OMM(record), "omm")
        assert len(self._rows()) == 2
        assert db.updated

    @pytest.mark.parametrize("output_format", ["tle", "kvn", "xml", "json"])
    def test_write_formats(self, output_format):
        """Test writing the latest elements in all the formats."""
        from pyorbital.omm import parse
        from pyorbital.tlefile import Tle

        writer_config = {**self.writer_config, "output_format": output_format, "filename_pattern": "out_%Y"}
        db = self._open_db(writer_config)
        db.update_db(Tle("", line1=LINE1, line2=LINE2), "tle")
        db.update_db(self.omm_1, "omm")
        db.update_db(self.omm_2, "omm")
        db.write_files()
        files = list(self.output_dir.glob("out_*"))
        assert len(files) == 1
        text = files[0].read_text()
        if output_format == "tle":
            # The satellite with too large catalog number can't be written as TLE
            assert text.split("\n") == ["ISS", LINE1, LINE2, "TEST-1", self.test_omm.TEST_LINE1,
                                        self.test_omm.TEST_LINE2, ""]
        else:
            records = parse(text)
            assert [rec["NORAD_CAT_ID"] for rec in records] == [25544, 89123, 412345]
            # TLE has no name, so the platform name from the configuration is used
            assert records[0]["OBJECT_NAME"] == "ISS"
            assert records[0]["OBJECT_ID"] == "1998-067A"
            assert records[1]["OBJECT_NAME"] == "PYTROLL-TEST 1"
            assert records[1]["ORIGINATOR"] == "PYTROLL"

    def test_write_per_platform_files_and_multiple_writers(self):
        """Test writing a file per platform, and using several writers."""
        writer_configs = [
            {"output_dir": str(self.output_dir), "filename_pattern": "{platform_name}_{norad_cat_id}.json",
             "output_format": "json", "originator": "PYTROLL-TEST"},
            {"output_dir": str(self.output_dir / "tle"), "filename_pattern": "all.txt"},
        ]
        db = self._open_db(writer_configs)
        assert db.writer_configs == writer_configs
        db.update_db(self.omm_2, "omm")
        db.update_db(_iss_tle(), "tle")
        db.write_files()
        assert sorted(path.name for path in self.output_dir.glob("*.json")) == ["ISS_25544.json",
                                                                                 "TEST-2_412345.json"]
        iss = json.loads((self.output_dir / "ISS_25544.json").read_text())
        assert iss[0]["ORIGINATOR"] == "PYTROLL-TEST"
        assert (self.output_dir / "tle" / "all.txt").read_text() == "\n".join((LINE1, LINE2)) + "\n"

    def test_invalid_output_format(self):
        """Test that unknown output formats are rejected."""
        db = self._open_db({**self.writer_config, "output_format": "csv", "write_always": True})
        with pytest.raises(ValueError, match="Unsupported output format"):
            db.write_files()

    def test_legacy_db_migration(self, caplog):
        """Test migrating a database created before OMM support."""
        _create_legacy_db(self.db_fname, [
            ("25544", "ISS", [(LINE1, LINE2)]),
            ("89123", "TEST-1", [(self.test_omm.TEST_LINE1, self.test_omm.TEST_LINE2),
                                 (self.test_omm.TEST_LINE1, self.test_omm.TEST_LINE2[:-1] + "0")]),
            ("A0910", "FOO", [(LINE1_ALPHA5, LINE2_ALPHA5)]),
        ])
        with caplog.at_level(logging.WARNING):
            db = self._open_db()
        assert "legacy TLE format" in caplog.text
        assert not db.is_migrated
        assert sorted(db._legacy_tables()) == ["25544", "89123", "A0910"]

        with caplog.at_level(logging.WARNING):
            counts = db.migrate_legacy_db()
        assert "Skipping invalid TLE in table '89123'" in caplog.text
        assert counts == {"25544": (1, 1), "89123": (1, 2), "A0910": (1, 1)}
        assert db.is_migrated
        rows = self._rows()
        assert [row["norad_cat_id"] for row in rows] == [25544, 89123, 100910]
        assert all(row["source"] == "legacy" and row["insertion_time"] == "2020-01-01T00:00:00" for row in rows)
        assert rows[2]["raw"] == "\n".join((LINE1_ALPHA5, LINE2_ALPHA5))

        # The legacy tables are kept and running the migration again doesn't add anything
        assert sorted(db._legacy_tables()) == ["25544", "89123", "A0910"]
        assert db.migrate_legacy_db() == {"25544": (0, 1), "89123": (0, 2), "A0910": (0, 1)}
        assert len(self._rows()) == 3

    def test_unmigrated_db_writes_newest_data(self):
        """Test that the newest data are written from both legacy and new tables before migration."""
        from pyorbital.omm import OMM, to_tle_lines
        from pyorbital.tlefile import Tle

        _create_legacy_db(self.db_fname, [("25544", "ISS", [(LINE1, LINE2)]),
                                           ("89123", "TEST-1", [(self.test_omm.TEST_LINE1,
                                                                 self.test_omm.TEST_LINE2)])])
        db = self._open_db({**self.writer_config, "write_name": False})
        # Older data for ISS
        older_iss = Tle("", line1="1 25544U 98067A   03097.78853147  .00021906  00000-0  28403-3 0  8652",
                        line2="2 25544  51.6361  13.7980 0004256  35.6671  59.2566 15.58778559250029")
        db.update_db(older_iss, "new")
        # Newer data for TEST-1
        record = self.omm_1.to_omm_dict()
        record["EPOCH"] = record["EPOCH"] + np.timedelta64(1, "D")
        db.update_db(OMM(record), "new")
        db.write_files()
        text = (self.output_dir / "tle.txt").read_text()
        assert text.split("\n") == [LINE1, LINE2, *to_tle_lines(record), ""]

    def test_no_data_for_platform(self, caplog):
        """Test that platforms without data are skipped when writing."""
        db = self._open_db({**self.writer_config, "write_always": True})
        with caplog.at_level(logging.WARNING):
            db.write_files()
        assert "No orbital elements for '25544' (ISS)" in caplog.text
        assert "No data to write" in caplog.text
        assert not self.output_dir.exists()


def _iss_tle():
    """Create the ISS test TLE."""
    from pyorbital.tlefile import Tle
    return Tle("", line1=LINE1, line2=LINE2)


@pytest.mark.parametrize("downloader", ["read_files", "read_tle_files"])
def test_fetch_tles_run(tmp_path, downloader):
    """Test running the fetch_tles script with local files and legacy database migration.

    The deprecated 'read_tle_files' downloader configuration is still supported.
    """
    import yaml

    from pyorbital.fetch_tles import run
    from pyorbital.tests.test_omm import TEST_JSON

    db_fname = tmp_path / "tle.db"
    _create_legacy_db(str(db_fname), [("25544", "ISS", [(LINE1, LINE2)])])
    (tmp_path / "omm.json").write_text(TEST_JSON)
    config = {
        "database": {"path": str(db_fname)},
        "text_writer": [{"output_dir": str(tmp_path / "out"), "filename_pattern": "elements.kvn",
                         "output_format": "kvn", "write_always": True}],
        "platforms": {25544: "ISS", 89123: "TEST-1"},
        "downloaders": {downloader: {"paths": [str(tmp_path / "omm.json")]}},
    }
    config_fname = tmp_path / "config.yaml"
    config_fname.write_text(yaml.safe_dump(config))

    expect_warning = nullcontext()
    if downloader == "read_tle_files":
        expect_warning = pytest.warns(DeprecationWarning, match="rename it to 'read_files'")
    with expect_warning:
        run([str(config_fname), "--migrate-db"])

    from pyorbital.omm import parse
    records = parse((tmp_path / "out" / "elements.kvn").read_text())
    assert [rec["NORAD_CAT_ID"] for rec in records] == [25544, 89123]
