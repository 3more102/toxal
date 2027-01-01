#!/usr/bin/env python3
"""Verify a wheel and staged native runner from a fresh, isolated desktop install."""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile
from zipfile import ZipFile


def exercise(runner, project):
    # Qt is deliberately imported only by the fresh environment.
    import toxal_desktop.app as desktop
    from PySide6.QtCore import QEventLoop, QSettings, QTimer
    from PySide6.QtGui import QImage
    from PySide6.QtWidgets import QApplication

    installed = Path(desktop.__file__).resolve()
    if not installed.is_relative_to(Path(sys.prefix).resolve()):
        raise RuntimeError(f"Desktop did not load from the installed wheel: {installed}")
    app = QApplication(sys.argv[:1])
    desktop.configure_application(app)
    # Isolate preferences on Windows too (where the default backend is registry).
    QSettings.setDefaultFormat(QSettings.Format.IniFormat)
    for scope in (QSettings.Scope.UserScope, QSettings.Scope.SystemScope):
        QSettings.setPath(QSettings.Format.IniFormat, scope, str(Path.cwd() / scope.name))

    window = desktop.Window()
    try:
        if not window.runner or Path(window.runner).resolve() != runner.resolve():
            raise RuntimeError("The desktop did not automatically find the staged SDK solver")
        window.show()
        window.open_path(project)
        if not window.path or Path(window.path).resolve() != project.resolve():
            raise RuntimeError(window.console.toPlainText())
        loop = QEventLoop()
        outcomes = []

        def finished(ok):
            outcomes.append(ok)
            loop.quit()

        timer = QTimer()
        timer.setSingleShot(True)
        timer.timeout.connect(loop.quit)
        window.study_finished.connect(finished)
        timer.start(30000)
        window.run_action.trigger()
        if not outcomes:
            loop.exec()
        timer.stop()
        if outcomes != [True] or not window.vtk.is_file():
            raise RuntimeError("First solve did not produce a current field: " + window.console.toPlainText())
        field = window.view.canvas.field
        if field is None or len(field.values) != 108:
            raise RuntimeError("Expected a complete 108-node reference field")
        xs = field.axes[0]
        error = max(abs(value - (400 - 150 * xs[i % len(xs)])) for i, value in enumerate(field.values))
        if not all(math.isfinite(value) for value in field.values) or error > 2e-7:
            raise RuntimeError(f"Installed solve disagrees with the reference wall: {error:.9g} K")
        archive = Path.cwd() / "first study – دراسة.zip"
        if not window.export_bundle_to(archive):
            raise RuntimeError("First-run bundle export failed: " + window.console.toPlainText())
        verify_export(runner, archive)
        figure = Path.cwd() / "wall slice – مقطع.png"
        if not window.export_slice_image_to(figure):
            raise RuntimeError("First-run figure export failed: " + window.console.toPlainText())
        image = QImage(str(figure))
        if (image.isNull() or (image.width(), image.height()) != (1200, 800)
                or image.text("Slice") != "XY at Z=0.25 m"
                or image.text("Geometry") != "Physical aspect ratio"):
            raise RuntimeError("First-run figure was missing the expected wall slice metadata")
        limits = tuple(map(float, image.text("Limits (K)").split(",")))
        if len(limits) != 2 or any(not math.isclose(t, ref, rel_tol=0, abs_tol=2e-7)
                                   for t, ref in zip(limits, (325., 400.))):
            raise RuntimeError("First-run figure temperature limits disagree with the analytic wall")
        print(f"Clean installed desktop solved {len(field.values)} nodes; max error {error:.9g} K.")
        print("First-run ZIP verified the solver fingerprint, recovery and exact re-solve.")
        print("First-run PNG matched the reference wall plane and temperature limits.")
    finally:
        window.close()
        app.processEvents()



def verify_export(runner, archive):
    # Read only the four expected members of this just-created study archive.
    members = {"project.toxal", "solution.vtk", "solver-result.txt"}
    with ZipFile(archive) as bundle:
        if sorted(bundle.namelist()) != sorted(members | {"manifest.json"}):
            raise RuntimeError("First-run bundle has missing, extra or duplicate members")
        manifest = json.loads(bundle.read("manifest.json"))
        if (manifest["format"], manifest["version"], manifest["result_protocol"]) != (
            "toxal.study-bundle", 2, "TOXAL_RESULT 1",
        ) or set(manifest["entries"]) != members:
            raise RuntimeError("First-run study bundle manifest disagrees with its archive")
        # Every new desktop export records the exact installed solver bytes.
        # Archive schema v2 is independent from the verifier's CLI JSON v1.
        if manifest.get("runner_sha256") != sha256_file(runner):
            raise RuntimeError("First-run study bundle has the wrong installed solver fingerprint")
        files = {name: bundle.read(name) for name in members}
    for name, payload in files.items():
        expected = {"bytes": len(payload), "sha256": hashlib.sha256(payload).hexdigest()}
        if manifest["entries"][name] != expected:
            raise RuntimeError(f"First-run bundle integrity mismatch: {name}")
    with tempfile.TemporaryDirectory(prefix="Toxal first replay ", dir=archive.parent) as tmp:
        work = Path(tmp)
        source = work / "restored – استعادة.toxal"
        archive_digest = sha256_file(archive)
        field_digest = manifest["entries"]["solution.vtk"]["sha256"]

        def installed_verifier(*args):
            return subprocess.run(
                [sys.executable, "-I", "-m", "toxal_desktop.study_bundle", str(archive),
                 "--json", *map(str, args)],
                cwd=work, capture_output=True, text=True, check=False, timeout=30,
            )

        def require_success(mode, *args):
            checked = installed_verifier(*args)
            expected = {"schema_version": 1, "mode": mode, "ok": True,
                        "vtk_sha256": field_digest}
            if checked.returncode or json.loads(checked.stdout) != expected:
                raise RuntimeError(f"Installed verifier failed {mode}: {checked.stdout}{checked.stderr}")

        require_success("integrity")
        require_success("restore_project", "--restore-project", source)
        if source.read_bytes() != files["project.toxal"]:
            raise RuntimeError("Installed restore did not recover the exported project bytes")
        existing = b"preserve this existing file"
        source.write_bytes(existing)
        refused = installed_verifier("--restore-project", source)
        if (refused.returncode != 1 or json.loads(refused.stdout).get("ok") is not False
                or source.read_bytes() != existing):
            raise RuntimeError(f"Installed restore did not protect an existing file: {refused.stdout}{refused.stderr}")
        source.unlink()
        require_success("restore_project", "--restore-project", source)
        require_success("exact_replay", "--runner", runner)
        if sha256_file(archive) != archive_digest:
            raise RuntimeError("Installed verification or restore modified the input archive")
        result = work / "replayed.vtk"
        solved = subprocess.run(
            [str(runner), "solve", str(source), "--vtk", str(result)],
            cwd=work, capture_output=True, check=True, timeout=30,
        )
        if (result.read_bytes() != files["solution.vtk"]
                or solved.stdout.splitlines() != files["solver-result.txt"].splitlines()):
            raise RuntimeError("First-run study did not reproduce its exported field and solver summary")


def installed_file(sdk, name):
    matches = [path for path in sdk.rglob(name) if path.is_file()]
    if len(matches) != 1 or not matches[0].resolve().is_relative_to(sdk.resolve()):
        raise ValueError(f"Need exactly one installed {name} contained in the SDK")
    return matches[0]

def sha256_file(path):
    digest = hashlib.sha256()
    with path.open("rb") as source:
        while chunk := source.read(65536):
            digest.update(chunk)
    return digest.hexdigest()


def sdk_manifest(sdk):
    """Compare SDK layout, file bytes and relative symbolic links."""
    entries = {}
    for path in sdk.rglob("*"):
        name = path.relative_to(sdk).as_posix()
        if path.is_symlink():
            target = path.readlink()
            resolved = path.resolve(strict=True)
            if target.is_absolute() or not resolved.is_relative_to(sdk):
                raise ValueError(f"SDK link must resolve within its own installation: {name}")
            entries[name] = ("link", str(target))
        elif path.is_dir():
            entries[name] = ("directory",)
        elif path.is_file():
            entries[name] = ("file", sha256_file(path))
        else:
            raise ValueError(f"Unsupported SDK entry: {name}")
    return entries


def archive_roundtrip(sdk, root, relocated_sdk):
    """Exercise a newly created archive, not an arbitrary download."""
    expected = sdk_manifest(sdk)
    archive = root / "staged-sdk.tar.gz"
    with tarfile.open(archive, "w:gz", format=tarfile.PAX_FORMAT) as output:
        output.add(sdk, arcname=relocated_sdk.name)
    with tarfile.open(archive, "r:gz") as source:
        source.extractall(root, filter="data")
    actual = sdk_manifest(relocated_sdk)
    if actual != expected:
        changed = sorted(key for key in expected.keys() | actual.keys()
                         if expected.get(key) != actual.get(key))
        raise RuntimeError("Packaged SDK layout or bytes changed: " + ", ".join(changed[:5]))
    print(f"Staged SDK archive SHA-256: {sha256_file(archive)} ({len(actual)} entries verified).")


def verify(sdk, wheelhouse):
    windows = os.name == "nt"
    name = "toxal-run.exe" if windows else "toxal-run"
    expected = installed_file(sdk, name).relative_to(sdk)
    source = installed_file(sdk, "convecting_wall.toxal").relative_to(sdk)
    wheels = sorted(wheelhouse.glob("toxal_thermal_desktop-*.whl"))
    if len(wheels) != 1:
        raise ValueError("Need exactly one Toxal wheel")
    # Exercise spaces and Unicode in the native arguments, wheel installation,
    # desktop paths, and replay path on both Windows and Linux.
    with tempfile.TemporaryDirectory(prefix="Toxal تجربة 東京 ") as temp:
        root = Path(temp).resolve()
        clean_home = root / "profile"
        clean_home.mkdir()
        work = root / "first study"
        work.mkdir()
        venv_path = root / "desktop environment"
        relocated_sdk = root / "installed SDK"
        # Solve from the unpacked archive, not the originally staged SDK.
        archive_roundtrip(sdk, root, relocated_sdk)
        runner = installed_file(relocated_sdk, name)
        relocated_source = installed_file(relocated_sdk, "convecting_wall.toxal")
        if (runner != relocated_sdk / expected or relocated_source != relocated_sdk / source):
            raise RuntimeError("Relocated SDK layout does not match the original")
        env = {
            k: v for k, v in os.environ.items()
            if not k.upper().startswith(("PYTHON", "PIP_", "QT_", "QML", "LD_", "DYLD_"))
        }
        env.update(HOME=str(clean_home), USERPROFILE=str(clean_home), XDG_CONFIG_HOME=str(clean_home),
                   APPDATA=str(clean_home), LOCALAPPDATA=str(clean_home), QT_QPA_PLATFORM="offscreen")
        env["PATH"] = os.pathsep.join([str(Path(sys.executable).resolve().parent), os.defpath])

        def run(*args, check=True, env_overrides=None, **kwargs):
            return subprocess.run([str(arg) for arg in args], check=check, cwd=work,
                                  env={**env, **(env_overrides or {})}, timeout=180, **kwargs)

        # -I and a copied verifier prevent importing anything from the source checkout.
        run(sys.executable, "-I", "-m", "venv", venv_path)
        scripts = venv_path / ("Scripts" if windows else "bin")
        python = scripts / ("python.exe" if windows else "python")
        pip_install = (python, "-I", "-m", "pip", "--isolated", "--disable-pip-version-check", "install",
                       "--no-index", "--only-binary=:all:", "--find-links", wheelhouse)

        def check_preflight(expected, selected_runner=runner, *, env_overrides=None, exit_code=1):
            attempted = run(python, "-I", "-m", "toxal_desktop", "--check-install", "--runner", selected_runner,
                            capture_output=True, text=True, check=False, env_overrides=env_overrides)
            if attempted.returncode != exit_code or any(part not in attempted.stdout for part in expected):
                raise RuntimeError(f"Unexpected install check ({attempted.returncode}):\n"
                                   f"{attempted.stdout}{attempted.stderr}")

        run(*pip_install, "--no-deps", wheels[0])
        check_preflight(("Qt: FAILED.", "No module named 'PySide6'", "Solver: OK (toxal-run ", "Functional smoke: OK ("))
        run(*pip_install, "PySide6-Essentials==6.8.3", "shiboken6==6.8.3")
        run(python, "-I", "-m", "pip", "check")
        check_preflight(("Qt: OK (PySide6 ", "platform offscreen", "Solver: OK (toxal-run ", "Functional smoke: OK ("), exit_code=0)
        check_preflight(("Qt: OK (PySide6 ", "Solver: FAILED.", "was not found"), work / "missing-solver")
        check_preflight(("Qt: OK (PySide6 ", "Solver: FAILED.", "did not report a Toxal SDK version"), python)
        if not windows:
            # A bogus platform causes a native Qt failure rather than a Python exception.
            check_preflight(("Qt: FAILED.", "toxal-test-no-qt-platform", "Solver: OK (toxal-run ", "Functional smoke: OK ("),
                            env_overrides={"QT_QPA_PLATFORM": "toxal-test-no-qt-platform"})
        print("Installed preflight distinguished the working setup from prerequisite failures.")
        # Exercise documented PATH-based discovery without moving the binary out
        # of its SDK or depending on a pre-existing solver on the machine.
        env["PATH"] = os.pathsep.join([str(runner.parent), env["PATH"]])
        script = work / "verify installed.py"
        shutil.copy2(__file__, script)
        project = work / "reference wall – جدار.toxal"
        shutil.copy2(relocated_source, project)
        # GUI-script wrappers on Windows do not expose a console; actual Qt startup
        # and automatic runner discovery are tested by the isolated GUI process.
        launcher = scripts / ("toxal-desktop.exe" if windows else "toxal-desktop")
        if not launcher.is_file():
            raise RuntimeError("Wheel did not install the desktop launcher")
        native_version = run(runner, "--version", capture_output=True, text=True).stdout.rstrip("\n")
        if not re.fullmatch(r"toxal-run [0-9]+\.[0-9]+\.[0-9]+(?:\.[0-9]+)?", native_version):
            raise RuntimeError("Installed runner did not report a single SDK version.")
        desktop_version = run(python, "-I", "-m", "toxal_desktop", "--version",
                              capture_output=True, text=True).stdout.rstrip("\n")
        # Wheel names encode the version as the component after the distribution.
        if desktop_version != f"toxal-desktop {wheels[0].name.split('-')[1]}":
            raise RuntimeError("Installed desktop version does not match the staged wheel.")
        if not windows:
            run(launcher, "--help")
            launched = run(launcher, "--version", capture_output=True, text=True).stdout.rstrip("\n")
            if launched != desktop_version:
                raise RuntimeError("The launcher does not report the installed desktop version.")
            launched_check = run(launcher, "--check-install", "--runner", runner,
                                 capture_output=True, text=True).stdout
            if ("Qt: OK (PySide6 " not in launched_check or f"Solver: OK ({native_version})" not in launched_check
                    or "Functional smoke: OK (" not in launched_check):
                raise RuntimeError("The launcher does not report both healthy prerequisites.")
        run(python, "-I", script, "--exercise", runner, project)
        print(f"Installed versions: {native_version}; {desktop_version}")
        print(f"Tested native executable SHA-256: {sha256_file(runner)}")
        print(f"Tested desktop wheel SHA-256: {sha256_file(wheels[0])}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exercise", action="store_true", help=argparse.SUPPRESS)
    parser.add_argument("sdk_or_runner", type=Path, help="CMake installation prefix")
    parser.add_argument("wheelhouse_or_project", type=Path, help="Directory with the built wheel and Qt wheels")
    args = parser.parse_args()
    function = exercise if args.exercise else verify
    function(args.sdk_or_runner.resolve(strict=True), args.wheelhouse_or_project.resolve(strict=True))


if __name__ == "__main__":
    main()
