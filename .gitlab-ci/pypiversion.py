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

With --pin-dune, every Dune module in pyproject.toml, also those of the extras, is required in the
newest version that all of them have on PyPI, for the build and at run time. Dune uploads its
modules in batches of one version. Without the pin, pip's isolated build environment takes the
newest Dune while the installation may keep or resolve an older one, and DuMux runs with another
Dune than it was compiled against.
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


def simpleIndex(repository, project):
    """The page of a project in the Simple API of a package index, None if the project is missing"""
    request = urllib.request.Request(
        f"{INDEXES[repository]}/simple/{project}/",
        headers={"Accept": "application/vnd.pypi.simple.v1+json"},
    )
    try:
        with urllib.request.urlopen(request, timeout=60) as response:
            return json.load(response)
    except urllib.error.HTTPError as error:
        if error.code == 404:
            return None
        raise


def indexVersions(repository):
    """The versions of DuMux on the package index, none if the project is missing"""
    page = simpleIndex(repository, PROJECT)
    return page["versions"] if page else []


def duneModules(pyproject):
    """The Dune modules that pyproject.toml requires"""
    return sorted(set(re.findall(r'"(dune-[a-z]+)(?:\s*[<>=!~][^"]*)?"', pyproject)))


def releases(page, module):
    """The versions of a module with a file that is not yanked, only those of numbers and dots"""
    name = re.sub(r"[-_.]+", "[-_.]", module)
    pattern = rf"(?i){name}-([0-9]+(?:\.[0-9]+)*)(?:\.tar\.gz|\.zip|-[^-]+-[^-]+-[^-]+\.whl)"
    matches = [re.fullmatch(pattern, f["filename"]) for f in page["files"] if not f.get("yanked")]
    return {m.group(1) for m in matches if m}


def newestBatch(versions):
    """The newest version that every module has, given the versions of each module"""
    common = set.intersection(*versions.values())
    if not common:
        raise ValueError(f"PyPI has no version that all of {', '.join(sorted(versions))} have")
    return max(common, key=lambda v: tuple(int(n) for n in v.split(".")))


def duneBatch(modules):
    """The newest version that every one of the modules has on PyPI"""
    pages = {module: simpleIndex("pypi", module) for module in modules}
    missing = [module for module, page in pages.items() if page is None]
    if missing:
        raise ValueError(f"PyPI has no {', '.join(missing)}")
    return newestBatch({module: releases(page, module) for module, page in pages.items()})


def pinDune(pyproject, version):
    """pyproject.toml with every Dune module required in the given version"""
    text, count = re.subn(r'"(dune-[a-z]+)(?:\s*[<>=!~][^"]*)?"', rf'"\g<1>=={version}"', pyproject)
    if count == 0:
        raise ValueError("pyproject.toml requires no Dune module")
    return text


def prepare(pyproject, version, pin):
    """pyproject.toml with the version and, if pin, the Dune batch, and that batch"""
    text, count = re.subn(r'(?m)^result = ".*"$', f'result = "{version}"', pyproject)
    if count != 1:
        raise ValueError("pyproject.toml has no single version rule 'result = ...' to replace")
    if not pin:
        return text, None
    batch = duneBatch(duneModules(text))
    return pinDune(text, batch), batch


def main():
    parser = argparse.ArgumentParser(description=__doc__.strip().split("\n")[0])
    parser.add_argument("tag", nargs="?", help="the version of a release, may start with python-")
    parser.add_argument("--next", action="store_true", help="the next snapshot on the index")
    parser.add_argument("--repository", choices=INDEXES, default="pypi", help="index for --next")
    parser.add_argument("--pin-dune", action="store_true", help="require one batch of Dune")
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

    if args.write or args.pin_dune:
        pyproject = root / "pyproject.toml"
        try:
            text, batch = prepare(pyproject.read_text(encoding="utf-8"), version, args.pin_dune)
        except ValueError as error:
            sys.exit(str(error))
        if args.write:
            pyproject.write_text(text, encoding="utf-8")
    print(version)
    if args.pin_dune:
        print(f"Dune {batch}")


if __name__ == "__main__":
    main()
