# =============================================================================
# Authors
#
# Created by jaychowcl @ Saez-Rodriguez Group & EMBL-EBI Functional Genomics Team on May 2026
# https://github.com/jaychowcl
# https://saezlab.org
# https://www.ebi.ac.uk/about/teams/functional-genomics/
# =============================================================================
"""Assemble /opt/msc from hash-locked wheels and this checkout's metadata modules."""
import argparse
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import tomllib


def install(*flags):
    subprocess.run([sys.executable, "-m", "pip", "--disable-pip-version-check", "install",
                    "--no-cache-dir", "--no-compile", *map(str, flags)], check=True)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("repo", type=Path)
    parser.add_argument("destination", type=Path)
    parser.add_argument("--revision", required=True)
    args = parser.parse_args()
    root, dest = args.repo.resolve(), args.destination.resolve()
    if not re.fullmatch(r"[0-9a-f]{40}", args.revision):
        parser.error("supply the full source Git revision")
    if dest.exists() and any(dest.iterdir()):
        parser.error("use an empty staging destination")
    dest.mkdir(parents=True, exist_ok=True)
    packaging = root / "packaging/production"
    install("--target", dest / "lib", "--require-hashes", "--only-binary=:all:", "-r", packaging / "requirements.lock")
    with tempfile.TemporaryDirectory(prefix="msc-production-") as tmp:
        project = Path(tmp)
        shutil.copytree(root / "src/meta_standards_converter", project / "src/meta_standards_converter",
                        ignore=shutil.ignore_patterns("__pycache__", "*.pyc", "expression", "expression.py",
                                                      "anndata.py", "json2h5ad.py", "json2obs.py"))
        for name in ("README.md", "LICENSE"):
            shutil.copy2(root / name, project / name)
        config = (root / "pyproject.toml").read_text()
        # Only the public service and converter are installed in this distribution.
        config = re.sub(r"(?ms)^\[project\.optional-dependencies\]\n.*?(?=^\[)", "", config)
        config = re.sub(r"(?ms)^\[project\.scripts\]\n.*?(?=^\[)", '''[project.scripts]
msc-convert = "meta_standards_converter.cli.convert:main"
msc-serve = "meta_standards_converter.production.api:main"

''', config)
        (project / "pyproject.toml").write_text(config)
        version = tomllib.loads(config)["project"]["version"]
        install("--no-deps", "--no-build-isolation", "--target", dest / "app", project)
    (dest / "build.json").write_text(json.dumps({"version": version, "revision": args.revision}) + "\n")
    # Inside and outside Docker, the final image uses the base image's Python.
    for launcher in (dest / "app/bin").iterdir():
        _, _, body = launcher.read_bytes().partition(b"\n")
        launcher.write_bytes(b"#!/usr/local/bin/python\n" + body)
        os.chmod(launcher, 0o755)


if __name__ == "__main__":
    main()
