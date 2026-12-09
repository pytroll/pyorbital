"""Test the format independent mean elements interface."""

import io
import warnings

import numpy as np
import pytest

from pyorbital import elements, omm, orbital, tlefile
from pyorbital.tests import test_omm

ALPHA5_LINE1 = "1 A0910U 26227AD  26298.94545882  .00004416  00000-0  22172-3 0  9993"
ALPHA5_LINE2 = "2 A0910  97.4429   8.0526 0003941  83.8695 276.2988 15.17799901  3671"


@pytest.mark.parametrize(("omm_text", "suffix", "fmt"), [
    ("TEST_JSON", ".json", "json"),
    ("TEST_JSON_STRINGS", ".json", "json"),
    ("TEST_KVN", ".kvn", "kvn"),
    ("TEST_XML", ".xml", "xml"),
    ("TEST_XML_NAMESPACED", ".xml", "xml"),
])
def test_read_elements_from_omm_file(tmp_path, omm_text, suffix, fmt):
    """Test reading OMM files with the format specific reader selected automatically."""
    fname = tmp_path / ("elements" + suffix)
    fname.write_text(getattr(test_omm, omm_text))

    res = elements.read_elements("pytroll-test 1", filename=str(fname))
    assert isinstance(res, omm.OMM)
    assert isinstance(res, elements.MeanElements)
    assert res.source_format == fmt
    assert res.platform == "PYTROLL-TEST 1"
    test_omm._check_test_elements(res)
    assert (res.line1, res.line2) == (test_omm.TEST_LINE1, test_omm.TEST_LINE2)


def test_read_elements_from_tle_file(tmp_path):
    """Test reading TLE files, without deprecation warnings."""
    fname = tmp_path / "elements.txt"
    fname.write_text("\n".join(["PYTROLL-TEST 1", test_omm.TEST_LINE1, test_omm.TEST_LINE2]))

    res = elements.read_elements("PYTROLL-TEST 1", filename=str(fname))
    assert isinstance(res, tlefile.Tle)
    assert isinstance(res, elements.MeanElements)
    test_omm._check_test_elements(res)
    assert res.line1 == test_omm.TEST_LINE1


def test_read_elements_from_lines_and_stringio():
    """Test reading the elements from TLE lines and from StringIO objects."""
    res = elements.read_elements("PYTROLL-TEST 1", line1=test_omm.TEST_LINE1, line2=test_omm.TEST_LINE2)
    assert isinstance(res, tlefile.Tle)
    test_omm._check_test_elements(res)

    res = elements.read_elements("PYTROLL-TEST 1", filename=io.StringIO(test_omm.TEST_KVN))
    assert isinstance(res, omm.OMM)
    test_omm._check_test_elements(res)

    res = elements.read_elements("", filename=io.StringIO(test_omm.TEST_KVN_SECOND + test_omm.TEST_KVN))
    assert res.platform == "PYTROLL-TEST 2"


def test_read_elements_from_tles_env(tmp_path, monkeypatch):
    """Test reading the newest file matching the TLES environment variable."""
    (tmp_path / "elements_1.json").write_text(test_omm.TEST_JSON)
    monkeypatch.setenv("TLES", str(tmp_path / "elements_*"))

    res = elements.read_elements("PYTROLL-TEST 1")
    assert isinstance(res, omm.OMM)
    test_omm._check_test_elements(res)


def test_read_elements_by_norad_id(tmp_path, monkeypatch):
    """Test finding the OMM entry with the NORAD ID from platforms.txt when the names differ."""
    fname = tmp_path / "elements.kvn"
    fname.write_text(test_omm.TEST_KVN_SECOND + "\n" + test_omm.TEST_KVN)
    monkeypatch.setitem(tlefile.SATELLITES, "TESTSAT-1", "89123")

    res = elements.read_elements("TestSat-1", filename=str(fname))
    assert res.satnumber == "89123"
    assert res.platform == "TESTSAT-1"
    with pytest.raises(KeyError, match="Found no OMM entry"):
        elements.read_elements("PYTROLL-TEST 3", filename=str(fname))


def test_tlefile_read_uses_read_elements(tmp_path):
    """Test that the old tlefile.read() function reads also OMM files."""
    fname = tmp_path / "elements.json"
    fname.write_text(test_omm.TEST_JSON)

    res = tlefile.read("PYTROLL-TEST 1", filename=str(fname))
    assert isinstance(res, omm.OMM)
    assert res.to_dict() == elements.read_elements("PYTROLL-TEST 1", filename=str(fname)).to_dict()


@pytest.mark.parametrize("omm_text", ["TEST_JSON", "TEST_KVN", "TEST_XML"])
def test_tle_fails_for_omm_file(tmp_path, omm_text):
    """Test that the Tle class gives a clear error for OMM files."""
    fname = tmp_path / "elements.dat"
    fname.write_text(getattr(test_omm, omm_text))

    with pytest.warns(DeprecationWarning, match="read_elements"):
        with pytest.raises(ValueError, match=r"is an Orbit Mean-Elements Message .*read_elements"):
            tlefile.Tle("PYTROLL-TEST 1", filename=str(fname))


def test_tle_fails_for_omm_stringio_and_tles_env(tmp_path, monkeypatch):
    """Test that the Tle class gives a clear error for OMM data from StringIO and TLES files."""
    with pytest.warns(DeprecationWarning, match="read_elements"):
        with pytest.raises(ValueError, match="The given data is an Orbit Mean-Elements Message"):
            tlefile.Tle("PYTROLL-TEST 1", filename=io.StringIO(test_omm.TEST_JSON))

    fname = tmp_path / "elements_1.json"
    fname.write_text(test_omm.TEST_JSON)
    monkeypatch.setenv("TLES", str(tmp_path / "elements_*"))
    with pytest.warns(DeprecationWarning, match="read_elements"):
        with pytest.raises(ValueError, match="elements_1.json"):
            tlefile.Tle("PYTROLL-TEST 1")


def test_tle_file_lookup_warning_points_to_caller(tmp_path):
    """Test that the deprecation warning refers to the code creating the Tle instance."""
    fname = tmp_path / "elements.txt"
    fname.write_text("\n".join(["PYTROLL-TEST 1", test_omm.TEST_LINE1, test_omm.TEST_LINE2]))

    with pytest.warns(DeprecationWarning, match="read_elements") as record:
        tle = tlefile.Tle("PYTROLL-TEST 1", filename=str(fname))
    assert record[0].filename == __file__
    test_omm._check_test_elements(tle)


def test_tle_from_lines_does_not_warn():
    """Test that creating Tle instances from TLE lines is not deprecated."""
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        tle = tlefile.Tle("PYTROLL-TEST 1", line1=test_omm.TEST_LINE1, line2=test_omm.TEST_LINE2)
    test_omm._check_test_elements(tle)


def test_norad_cat_id():
    """Test the NORAD catalog number as an integer for TLE and OMM data."""
    tle = tlefile.Tle("", line1=ALPHA5_LINE1, line2=ALPHA5_LINE2)
    assert tle.satnumber == "A0910"
    assert tle.norad_cat_id == 100910
    from_omm = omm.OMM(tle.to_omm_dict())
    assert from_omm.satnumber == "100910"
    assert from_omm.norad_cat_id == 100910
    assert omm.OMM(omm.parse(test_omm.TEST_KVN_SECOND)[0]).norad_cat_id == 412345


def test_mean_elements_base_class():
    """Test the methods common to all mean elements."""
    tle = tlefile.Tle("PYTROLL-TEST 1", line1=test_omm.TEST_LINE1, line2=test_omm.TEST_LINE2)
    from_omm = omm.OMM(tle.to_omm_dict())

    tle_dict = tle.to_dict()
    omm_dict = from_omm.to_dict()
    assert tle_dict.keys() == omm_dict.keys()
    assert tle_dict["line1"] == omm_dict["line1"] == test_omm.TEST_LINE1
    assert "'satnumber': '89123'" in str(tle)
    with pytest.warns(UserWarning, match="excentricity"):
        assert from_omm.excentricity == tle.eccentricity

    empty = elements.MeanElements("test")
    assert empty.platform == "TEST"
    assert empty.norad_cat_id is None
    with pytest.raises(NotImplementedError):
        empty.to_omm_dict()


def test_orbital_from_elements():
    """Test giving the elements to Orbital, also for catalog numbers that can't be written as TLE."""
    record = omm.parse(test_omm.TEST_KVN_SECOND)[0]
    large_id = omm.OMM(record)
    with pytest.raises(ValueError, match="too large"):
        _ = large_id.line1

    sat = orbital.Orbital("PYTROLL-TEST 2", elements=large_id)
    assert sat.tle is large_id
    epoch = large_id.epoch
    pos, _ = sat.get_position(epoch, normalize=False)

    record["NORAD_CAT_ID"] = 89999
    from_tle = orbital.Orbital("PYTROLL-TEST 2", line1=omm.OMM(record).line1, line2=omm.OMM(record).line2)
    np.testing.assert_allclose(pos, from_tle.get_position(epoch, normalize=False)[0], rtol=0, atol=1e-9)


def test_orbital_elements_exclusive():
    """Test that the elements can't be given together with a file or TLE lines."""
    tle = tlefile.Tle("PYTROLL-TEST 1", line1=test_omm.TEST_LINE1, line2=test_omm.TEST_LINE2)
    with pytest.raises(ValueError, match="either 'elements'"):
        orbital.Orbital("PYTROLL-TEST 1", filename="elements.txt", elements=tle)


def test_orbital_tle_file_keyword_deprecated(tmp_path):
    """Test that the 'tle_file' keyword argument of Orbital still works, but is deprecated."""
    fname = tmp_path / "elements.json"
    fname.write_text(test_omm.TEST_JSON)

    with pytest.warns(DeprecationWarning, match="'tle_file' keyword argument of Orbital") as record:
        sat = orbital.Orbital("PYTROLL-TEST 1", tle_file=str(fname))
    assert record[0].filename == __file__
    test_omm._check_test_elements(sat.tle)

    with warnings.catch_warnings():
        warnings.simplefilter("error")
        positional = orbital.Orbital("PYTROLL-TEST 1", str(fname))
    assert positional.tle.to_dict() == sat.tle.to_dict()

    with pytest.raises(ValueError, match="either 'filename' or the deprecated 'tle_file'"):
        orbital.Orbital("PYTROLL-TEST 1", filename=str(fname), tle_file=str(fname))


def test_read_tle_file_keyword_deprecated(tmp_path):
    """Test that the 'tle_file' keyword argument of tlefile.read() still works, but is deprecated."""
    fname = tmp_path / "elements.json"
    fname.write_text(test_omm.TEST_JSON)

    with pytest.warns(DeprecationWarning, match=r"'tle_file' keyword argument of pyorbital.tlefile.read\(\)") as rec:
        res = tlefile.read("PYTROLL-TEST 1", tle_file=str(fname))
    assert rec[0].filename == __file__
    test_omm._check_test_elements(res)

    with pytest.raises(ValueError, match="either 'filename' or the deprecated 'tle_file'"):
        tlefile.read("PYTROLL-TEST 1", filename=str(fname), tle_file=str(fname))


def test_tle_tle_file_keyword(tmp_path):
    """Test that the 'tle_file' keyword argument of Tle is an alias of 'filename'."""
    fname = tmp_path / "elements.txt"
    fname.write_text("\n".join(["PYTROLL-TEST 1", test_omm.TEST_LINE1, test_omm.TEST_LINE2]))

    with pytest.warns(DeprecationWarning, match="read_elements") as record:
        tle = tlefile.Tle("PYTROLL-TEST 1", tle_file=str(fname))
    assert len(record) == 1
    test_omm._check_test_elements(tle)

    with pytest.raises(ValueError, match="either 'filename' or the deprecated 'tle_file'"):
        tlefile.Tle("PYTROLL-TEST 1", filename=str(fname), tle_file=str(fname))
