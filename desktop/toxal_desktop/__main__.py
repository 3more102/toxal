"""Command-line launcher: version and help work without the Qt runtime."""

import argparse
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path

from . import DISPLAY_NAME


def _installed_version():
    try:
        return version("toxal-thermal-desktop")
    except PackageNotFoundError:
        return "uninstalled source checkout"


def main():
    parser = argparse.ArgumentParser(prog="toxal-desktop", description=f"{DISPLAY_NAME} desktop project editor")
    parser.add_argument("--version", action="version", version=f"%(prog)s {_installed_version()}")
    parser.add_argument("project", nargs="?", type=Path)
    parser.add_argument("--runner", help="Path to the installed toxal-run executable")
    args = parser.parse_args()
    from .app import launch

    return launch(args.project, args.runner)


if __name__ == "__main__":
    raise SystemExit(main())
