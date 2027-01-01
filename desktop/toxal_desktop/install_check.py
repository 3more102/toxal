"""Read-only first-run probes of the Qt runtime and a user-selected solver."""
import os
from pathlib import Path
import re
import subprocess
import sys


_TIMEOUT_SECONDS = 10
_RUNNER_VERSION = re.compile(r"toxal-run [0-9]+\.[0-9]+\.[0-9]+(?:\.[0-9]+)?")


def _run(command):
    return subprocess.run(
        command, capture_output=True, encoding="utf-8", errors="replace",
        stdin=subprocess.DEVNULL, timeout=_TIMEOUT_SECONDS, check=False,
        creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0),
    )


def _detail(message):
    # Keep leading diagnostic text but don't pass terminal control characters
    # (including from custom plugin logs or an unexpected executable) through.
    detail = " ".join("".join(char if char.isprintable() else " "
                              for char in message[:1000]).split())
    encoding = getattr(sys.stdout, "encoding", None) or "utf-8"
    return detail.encode(encoding, "backslashreplace").decode(encoding)


def _qt_probe():
    if os.name == "posix":
        # Some platform plugin failures abort rather than raise; the probe
        # should provide a message without leaving a local process dump.
        import resource

        resource.setrlimit(resource.RLIMIT_CORE, (0, 0))
    try:
        from PySide6 import __version__ as pyside_version
        from PySide6.QtCore import qVersion
        from PySide6.QtWidgets import QApplication

        from .app import configure_application

        application = QApplication([])
        configure_application(application)
        print(f"PySide6 {pyside_version}, Qt {qVersion()}, platform {application.platformName()}")
        return 0
    except (ImportError, OSError, RuntimeError) as error:
        print(f"{type(error).__name__}: {error}", file=sys.stderr)
        return 1


def _check_qt():
    # A missing plugin or display can abort QApplication before any Python
    # handler runs. Keep that failure inside a separate process.
    command = [sys.executable]
    if sys.flags.isolated:
        command.append("-I")
    else:
        if sys.flags.ignore_environment:
            command.append("-E")
        if sys.flags.no_user_site:
            command.append("-s")
    if sys.flags.no_site:
        command.append("-S")
    command.extend(["-c", "from toxal_desktop.install_check import _qt_probe; raise SystemExit(_qt_probe())"])
    try:
        result = _run(command)
    except subprocess.TimeoutExpired:
        return False, f"Qt startup did not finish within {_TIMEOUT_SECONDS} s."
    except OSError as error:
        return False, _detail(str(error))
    if result.returncode:
        return False, (_detail(result.stderr or result.stdout)
                       or f"Qt startup exited with status {result.returncode}.")
    status = _detail(result.stdout)
    if not status.startswith("PySide6 "):
        return False, "Qt startup did not report a platform."
    return True, status


def probe_runner(path):
    """Run only the version command of an executable explicitly selected by the user."""
    try:
        runner = Path(path).expanduser().resolve(strict=True)
        if not runner.is_file():
            return False, "The selected path is not an executable file."
    except FileNotFoundError:
        return False, "The selected executable was not found."
    except (OSError, ValueError, RuntimeError) as error:
        return False, _detail(str(error))
    try:
        result = _run([str(runner), "--version"])
    except subprocess.TimeoutExpired:
        return False, f"Solver did not report a version within {_TIMEOUT_SECONDS} s."
    except OSError as error:
        return False, _detail(str(error))
    if result.returncode:
        reason = _detail(result.stderr or result.stdout)
        return False, f"Solver exited with status {result.returncode}." + (f" {reason}" if reason else "")
    version = result.stdout.rstrip("\r\n")
    if _RUNNER_VERSION.fullmatch(version) is None:
        return False, "The executable did not report a Toxal SDK version."
    return True, version


def check_solver(runner):
    """Version plus actual headless disposable thermal reference solve."""
    runner_ok, runner_message = probe_runner(runner)
    if not runner_ok:
        print(f"Solver: FAILED. {runner_message}\n"
              "Select the installed toxal-run and keep the entire SDK together for this OS and CPU.")
        return False
    try:
        from .solver_smoke import verify_installed_solver
        outcomes, fingerprint = verify_installed_solver(runner)
    except subprocess.TimeoutExpired:
        print("Solver: FAILED. Functional smoke timed out.")
        return False
    except (OSError, ValueError, RuntimeError, OverflowError) as error:
        print(f"Solver: FAILED. Functional smoke: {_detail(str(error))}")
        return False
    print(f"Solver: OK ({runner_message})")
    print("Functional smoke: OK (" + "; ".join(outcomes) + ")")
    print(f"Runner SHA-256: {fingerprint}")
    return True


def check_install(runner, desktop_version):
    print(f"Toxal desktop: {desktop_version}", flush=True)
    qt_ok, qt_message = _check_qt()
    if qt_ok:
        print(f"Qt: OK ({qt_message})", flush=True)
    else:
        print(f"Qt: FAILED. {qt_message}\n"
              "Check PySide6-Essentials in this Python environment and the Qt platform dependencies.",
              flush=True)
    runner_ok = check_solver(runner)
    return 0 if qt_ok and runner_ok else 1
