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
    checks = parser.add_mutually_exclusive_group()
    checks.add_argument("--check-install", action="store_true",
                        help="Check Qt startup and run disposable reference solves with an explicit installed solver")
    checks.add_argument("--check-solver", action="store_true",
                        help="Run headless disposable reference solves without importing Qt")
    args = parser.parse_args()
    if args.check_solver:
        if args.project is not None or not args.runner:
            parser.error("--check-solver requires --runner PATH and does not accept a project")
        from .install_check import check_solver

        return 0 if check_solver(args.runner) else 1
    if args.check_install:
        if args.project is not None or not args.runner:
            parser.error("--check-install requires --runner PATH and does not accept a project")
        from .install_check import check_install

        return check_install(args.runner, _installed_version())
    from .app import launch

    return launch(args.project, args.runner)


if __name__ == "__main__":
    raise SystemExit(main())
