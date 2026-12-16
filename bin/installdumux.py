#!/usr/bin/env python3
# SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
# SPDX-License-Identifier: GPL-3.0-or-later


"""
One click install script for dumux
"""

import os
import sys
import argparse
import itertools
import logging
import subprocess
import time
from shutil import which

logger = logging.getLogger("installdumux")
logger.setLevel(logging.DEBUG)

streamHandler = logging.StreamHandler(stream=sys.stdout)
streamHandler.setLevel(logging.INFO)
streamHandler.setFormatter(logging.Formatter("-- %(levelname)s: %(message)s"))
logger.addHandler(streamHandler)

fileHandler = logging.FileHandler("installdumux.log", encoding="utf-8")
fileHandler.setLevel(logging.DEBUG)
logger.addHandler(fileHandler)

_SPINNER = itertools.cycle(range(4))


class _Version:
    def __init__(self, version: str) -> None:
        self._version = [int(v) for v in version.strip(" ").strip("\n").split(".")]

    def __lt__(self, other) -> bool:
        for versionSelf, versionOther in zip(self._version, other._version):
            if versionSelf < versionOther:
                return True
            if versionSelf > versionOther:
                return False
        return False


parser = argparse.ArgumentParser(
    prog="installdumux",
    usage="./installdumux.py [OPTIONS]",
    description="This script downloads and compiles the latest release of Dumux.",
)
# Optional arguments
parser.add_argument("--dune-version", default="2.10", help="Dune version to be checked out.")
parser.add_argument("--dumux-version", default="3.10", help="Dumux version to be checked out.")
parser.add_argument(
    "--download", action="store_true", default=False, help="Only download the packages."
)
parser.add_argument(
    "--dumux-git-group-url",
    default="https://bwgit.de/hub/dumux",
    help="Base URL for DuMux repositories",
)

parser.add_argument(
    "-d",
    "--target-directory",
    dest="target_directory",
    required=False,
    default="./dumux",
    help="Directory this script creates, where the dune-modules are being installed.",
)

parser.add_argument(
    "-D",
    "--download-only",
    dest="flag_downloadonly",
    action="store_true",
    default=False,
    help="Only download the modules. Do not compile.",
)

parser.add_argument(
    "-g",
    "--git-clone-arguments",
    dest="git-clone-arguments",
    required=False,
    default="",
    help="Use this to pass in arguments to git clone. "
    "For example -g='--depth 1' for shallow checkouts.",
)

parser.add_argument(
    "-P",
    "--bypass-check-for-prerequisites",
    dest="flag_bypass_prerequisites_check",
    action="store_true",
    default=False,
    help="Do not check for prerequisites.",
)

args = vars(parser.parse_args())

duneBranch = (
    args["dune_version"] if args["dune_version"] == "master" else "releases/" + args["dune_version"]
)
dumuxBranch = (
    args["dumux_version"]
    if args["dumux_version"] == "master"
    else "releases/" + args["dumux_version"]
)

NUM_STEPS = 2 if args["download"] else 3


def showMessage(message):
    """Pretty print message"""
    logger.info("*" * 120)
    logger.info(message)
    logger.info("*" * 120)


def spin(condition, *arguments, **keyWordArguments):
    """Display a progress symbol while condition is true"""
    while condition(*arguments, **keyWordArguments):
        sys.stdout.write("༄ " * next(_SPINNER))
        sys.stdout.flush()
        time.sleep(0.2)
        sys.stdout.write("\r\033[K")


def checkCppVersion():
    """Check compiler version"""
    requiredversion = "9.3"
    result = subprocess.check_output(["g++", "-dumpversion"]).decode().strip()
    if _Version(result) < _Version(requiredversion):
        logger.error("An error occurred while checking for prerequisites.")
        logger.error(f"g++ greater than or equal to {requiredversion} is required.")
        sys.exit(1)


def runCommand(command, workdir="."):
    """Run command with error checking"""
    logger.debug(f"Running {' '.join(command)}")
    with open("../installdumux.log", "a") as log:
        with subprocess.Popen(
            command,
            stdout=log,
            stderr=log,
            universal_newlines=True,
            cwd=workdir,
        ) as popen:
            spin(lambda p: p.poll() is None, popen)
            returnCode = popen.wait()
            if returnCode:
                logger.error(f"The command {' '.join(command)} returned with non-zero exit code.")
                logger.error("You find the error message in the file 'installdumux.log'.")
                logger.error("If you can't fix the problem yourself consider reporting your issue")
                logger.error("on the mailing list (dumux@listserv.uni-stuttgart.de) and")
                logger.error("attach the file 'installdumux.log'.")
                sys.exit(1)


def gitClone(url, branch=None, cloneArgs=""):
    """Clone git repo"""
    clone = ["git", "clone"]

    if branch:
        clone += ["-b", branch]

    if cloneArgs:
        clone += cloneArgs.split()

    runCommand(command=[*clone, url])


def gitSetBranch(folder, branch):
    """Checkout specific git branch"""
    checkout = ["git", "checkout", branch]
    runCommand(command=checkout, workdir=folder)


# clear the log file
with open("installdumux.log", "w") as _:
    pass

#################################################################
#################################################################
# (1) Check some prerequisites
#################################################################
#################################################################
if not args["flag_bypass_prerequisites_check"]:

    programs = ["git", "gcc", "g++", "cmake", "pkg-config"]
    showMessage(f"(1/{NUM_STEPS}) Checking all prerequisites: {' '.join(programs)}...")

    # check some prerequisites
    for program in programs:
        if which(program) is None:
            logger.error("An error occurred while checking for prerequisites.")
            logger.error(f"The required program '{program}' has not been found.")
            sys.exit(1)

    if which("paraview") is None:
        logger.warning(
            "ParaView could not be found. (You might have it but we can't find it (e.g. on macOS).)"
        )
        logger.warning("We recommend installing ParaView to view simulation results.")

    checkCppVersion()

    showMessage(f"(1/{NUM_STEPS}) Step completed. All prerequisites found.")

else:
    showMessage(f"(1/{NUM_STEPS}) Bypassing checking of prerequisites.")
    showMessage(f"(1/{NUM_STEPS}) Continuing with git clone")

#################################################################
#################################################################
# (2) Clone modules
#################################################################
#################################################################
# make a new folder containing everything
os.makedirs(args["target_directory"], exist_ok=True)
os.chdir(args["target_directory"])

showMessage(
    f"(2/{NUM_STEPS}) Cloning repositories. This may take a while. "
    "Make sure to be connected to the internet..."
)

# the core modules
for module in ["common", "geometry", "grid", "localfunctions", "istl"]:
    if not os.path.exists(f"dune-{module}"):
        gitClone(
            f"https://gitlab.dune-project.org/core/dune-{module}.git",
            duneBranch,
            args["git-clone-arguments"],
        )
    else:
        logger.info(f"Skip cloning dune-{module} because the folder already exists.")
        gitSetBranch(f"dune-{module}", duneBranch)

# dumux
if not os.path.exists("dumux"):
    gitClone(
        f"{args['dumux_git_group_url'].rstrip('/')}/dumux.git",
        dumuxBranch,
        args["git-clone-arguments"],
    )
else:
    logger.info("Skip cloning dumux because the folder already exists.")
    gitSetBranch("dumux", dumuxBranch)


showMessage(
    f"(2/{NUM_STEPS}) Step completed. All repositories have been cloned/downloaded"
    "into a containing folder."
)

if args["download"]:
    logger.info("Possible next steps:")
    logger.info("  you may now install additional packages using `dumux/bin/installexternal.py`")
    logger.info("  you may adapt `dumux/cmake.opts` to your needs")
    logger.info(
        "  you can complete the installation with "
        "`./dune-common/bin/dunecontrol --opts=dumux/cmake.opts all`"
    )
    sys.exit(0)


#################################################################
#################################################################
# (3) Configure and build
#################################################################
#################################################################
if args["flag_downloadonly"]:
    showMessage(
        "(3/3) Skipping configure and build according to the given download-only option. "
        "Finishing now. "
    )
    sys.exit()

showMessage(
    f"(3/{NUM_STEPS}) Configure and build dune modules and dumux using dunecontrol. "
    "This may take several minutes..."
)

# run dunecontrol
runCommand(command=["./dune-common/bin/dunecontrol", "--opts=dumux/cmake.opts", "all"])


showMessage(f"(3/{NUM_STEPS}) Step completed. Successfully configured and built dune and dumux.")

#################################################################
#################################################################
# Show message how to check that everything works
#################################################################
#################################################################
TEST_PATH = "dumux/dumux/build-cmake/test/porousmediumflow/1p"
if dumuxBranch == "master" or _Version(args["dumux_version"]) > _Version("3.3"):
    TEST_PATH += "/isothermal"
else:
    TEST_PATH += "/implicit/isothermal"

showMessage("༄  DuMuˣ installation complete 🎉")
print(
    "To test if everything works, "
    "please run the following commands (can be copied to command line):\n\n"
    f"  cd {TEST_PATH}\n"
    "  make test_1p_tpfa\n"
    "  ./test_1p_tpfa\n"
    "  paraview *pvd\n"
)
