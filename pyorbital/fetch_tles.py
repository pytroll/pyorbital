#!/usr/bin/env python
"""Script to download and store satellite TLE data."""

import argparse
import logging
import logging.config

import yaml

from pyorbital.tlefile import LEGACY_READ_FILES_DOWNLOADER, Downloader, SQLiteTLE


def read_config(config_fname):
    """Read and parse config file."""
    with open(config_fname, "r") as fid:
        config = yaml.load(fid, Loader=yaml.SafeLoader)
    return config


def parse_args(args=None):
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(description="Download and store satellite TLE and OMM data.")
    parser.add_argument("config", help="YAML configuration file")
    parser.add_argument("--migrate-db", action="store_true",
                        help="Copy the data from a database created with an older pyorbital version "
                             "to the current database schema before downloading new data")
    return parser.parse_args(args)


def run(args=None):
    """Run TLE downloader."""
    args = parse_args(args)
    config = read_config(args.config)
    if "logging" in config:
        logging.config.dictConfig(config["logging"])
    else:
        logging.basicConfig(level=logging.INFO)

    downloader = Downloader(config)
    db = SQLiteTLE(config["database"]["path"], config["platforms"],
                   config["text_writer"])
    if args.migrate_db or config["database"].get("migrate_legacy_db", False):
        logging.info("Migrating legacy database tables")
        db.migrate_legacy_db()

    logging.info("Start downloading TLEs")
    for dl_ in config["downloaders"]:
        if dl_ == LEGACY_READ_FILES_DOWNLOADER:
            dl_ = "read_files"
        fetcher = getattr(downloader, dl_)
        tles = fetcher()
        if isinstance(tles, dict):
            for source in tles:
                for tle in tles[source]:
                    db.update_db(tle, source)
        else:
            source = "file"
            if "spacetrack" in dl_:
                source = "spacetrack"
            for tle in tles:
                db.update_db(tle, source)

    db.write_files()
    db.close()
    logging.info("TLE downloading finished")
