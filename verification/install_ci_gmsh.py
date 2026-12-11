"""Install the hash-pinned official Gmsh CLI into a CI temp directory."""

import hashlib
import os
from pathlib import Path
import shutil
import sys
import tarfile
import tempfile
from urllib.request import urlopen
from zipfile import ZipFile


def install(target):
    if sys.platform == "win32":
        url = "https://gmsh.info/bin/Windows/gmsh-4.15.2-Windows64.zip"
        expected = "a8208b56aedee3434907a893e303422acacd9003140766e09f2abbc664ba7157"
        member = "gmsh-4.15.2-Windows64/gmsh.exe"
        output = target / "gmsh.exe"
    elif sys.platform == "linux":
        url = "https://gmsh.info/bin/Linux/gmsh-4.15.2-Linux64.tgz"
        expected = "6c62116e072db29fd1f701fdb9d3d34b46ed5373545063e177b965a008274745"
        member = "gmsh-4.15.2-Linux64/bin/gmsh"
        output = target / "gmsh"
    else:
        raise RuntimeError("No pinned Gmsh build for this CI platform.")
    target.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=target) as directory:
        path = Path(directory) / "distribution"
        digest, length = hashlib.sha256(), 0
        with urlopen(url, timeout=45) as remote, path.open("xb") as archive:
            while chunk := remote.read(65536):
                length += len(chunk)
                if length > 64 * 1024**2:
                    raise ValueError("Pinned Gmsh download exceeded its size limit.")
                digest.update(chunk)
                archive.write(chunk)
        if digest.hexdigest() != expected:
            raise ValueError("Official Gmsh distribution does not match the pinned SHA-256.")
        if sys.platform == "win32":
            with ZipFile(path) as archive, archive.open(member) as source, output.open("xb") as dest:
                shutil.copyfileobj(source, dest)
        else:
            with tarfile.open(path) as archive:
                entry = archive.getmember(member)
                if not entry.isfile():
                    raise ValueError("Pinned Gmsh binary is not a regular file.")
                with archive.extractfile(entry) as source, output.open("xb") as dest:
                    shutil.copyfileobj(source, dest)
            output.chmod(0o755)
    return output.resolve(strict=True)


if __name__ == "__main__":
    binary = install(Path(sys.argv[1]))
    print(f"Verified Gmsh 4.15.2 archive and installed {binary.name} in the CI temp directory.")
    if "GITHUB_ENV" in os.environ:
        with open(os.environ["GITHUB_ENV"], "a", encoding="utf-8") as env:
            env.write(f"TOXAL_TEST_GMSH={binary}\n")
