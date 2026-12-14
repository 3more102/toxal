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
    parser.add_argument("--check-install", action="store_true",
                        help="Check Qt startup and an explicit installed solver without opening a project")
    args = parser.parse_args()
    if args.check_install:
        if args.project is not None or not args.runner:
            parser.error("--check-install requires --runner PATH and does not accept a project")
        from .install_check import check_install

        return check_install(args.runner, _installed_version())
    from .app import launch

    return launch(args.project, args.runner)


if __name__ == "__main__":
    raise SystemExit(main())
