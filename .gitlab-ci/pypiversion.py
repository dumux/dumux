#!/usr/bin/env python3
# SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
# SPDX-License-Identifier: GPL-3.0-or-later

"""
Determine the version of an upload of DuMux to PyPI

dune.module names the release but not the number of a snapshot or a release candidate. A
development version X.Y-dev is uploaded as snapshots X.Y.0.devN, numbered one above the latest
snapshot on the package index (--next). A release X.Y is uploaded under the version of its tag
(python-<version>): X.Y.0rcN, X.Y.N or X.Y.N.postM. Versions are in the normalized form of PEP 440
under which PyPI lists them. With --write, the version replaces the version rule in pyproject.toml,
so that the source distribution and every wheel built from it carry it.
"""

import argparse
import json
import pathlib
import re
import sys
import urllib.error
import urllib.request

NUMBER = r"(?:0|[1-9][0-9]*)"
PROJECT = "dumux"
INDEXES = {"pypi": "https://pypi.org", "testpypi": "https://test.pypi.org"}


def release(duneModule):
    """The major and minor version in dune.module and whether it is a development version"""
    match = re.search(r"(?m)^Version:\s*([0-9]+)\.([0-9]+)(-dev)?\s*$", duneModule)
    if match is None:
        raise ValueError("dune.module has no version of the form X.Y or X.Y-dev")
    return match.group(1), match.group(2), match.group(3) is not None


def admits(version, major, minor):
    """Whether a version is a release candidate, a release or a post-release of major.minor"""
    pattern = rf"{major}\.{minor}\.(?:0rc{NUMBER}|{NUMBER}(?:\.post{NUMBER})?)"
    return re.fullmatch(pattern, version) is not None


def nextSnapshot(versions, major, minor):
    """The snapshot of major.minor-dev that follows the given versions on the index"""
    released = [v for v in versions if admits(v, major, minor)]
    if released:
        raise ValueError(
            f"The index has {', '.join(released)} of {major}.{minor}, which rank above every"
            f" snapshot {major}.{minor}.0.devN"
        )
    snapshots = [re.fullmatch(rf"{major}\.{minor}\.0\.dev({NUMBER})", v) for v in versions]
    latest = max((int(m.group(1)) for m in snapshots if m), default=0)
    return f"{major}.{minor}.0.dev{latest + 1}"


def indexVersions(repository):
    """The versions of DuMux on the package index (Simple API), none if the project is missing"""
    request = urllib.request.Request(
        f"{INDEXES[repository]}/simple/{PROJECT}/",
        headers={"Accept": "application/vnd.pypi.simple.v1+json"},
    )
    try:
        with urllib.request.urlopen(request, timeout=60) as response:
            return json.load(response)["versions"]
    except urllib.error.HTTPError as error:
        if error.code == 404:
            return []
        raise


def main():
    parser = argparse.ArgumentParser(description=__doc__.strip().split("\n")[0])
    parser.add_argument("tag", nargs="?", help="the version of a release, may start with python-")
    parser.add_argument("--next", action="store_true", help="the next snapshot on the index")
    parser.add_argument("--repository", choices=INDEXES, default="pypi", help="index for --next")
    parser.add_argument("--write", action="store_true", help="write it into pyproject.toml")
    parser.add_argument("--root", default=".", help="the top-level folder of DuMux")
    args = parser.parse_args()
    if args.next == (args.tag is not None):
        parser.error("either a tag or --next is required")

    root = pathlib.Path(args.root)
    major, minor, dev = release((root / "dune.module").read_text(encoding="utf-8"))
    if args.next:
        if not dev:
            sys.exit(f"dune.module names the release {major}.{minor}, which has no snapshots")
        try:
            version = nextSnapshot(indexVersions(args.repository), major, minor)
        except ValueError as error:
            sys.exit(str(error))
    else:
        version = args.tag.removeprefix("python-")
        if dev:
            sys.exit(
                f"dune.module names the development version {major}.{minor}-dev, which is"
                " uploaded as snapshots with --next"
            )
        if not admits(version, major, minor):
            sys.exit(
                f"Version {version} does not belong to dune.module's {major}.{minor}: expected"
                f" {major}.{minor}.0rcN, {major}.{minor}.N or {major}.{minor}.N.postM"
            )

    if args.write:
        pyproject = root / "pyproject.toml"
        text, count = re.subn(
            r'(?m)^result = ".*"$', f'result = "{version}"', pyproject.read_text(encoding="utf-8")
        )
        if count != 1:
            sys.exit("pyproject.toml has no single version rule 'result = ...' to replace")
        pyproject.write_text(text, encoding="utf-8")
    print(version)


if __name__ == "__main__":
    main()
