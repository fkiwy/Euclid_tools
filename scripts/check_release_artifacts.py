"""Verify built Python distributions against the release checkout (Python 3.11+).

Build from a clean checkout with ``python -m build``, then run
``python scripts/check_release_artifacts.py dist``. No archive/network requests.
"""

import argparse
from email.parser import BytesParser
from hashlib import sha256
from pathlib import Path
import tarfile
import tomllib
import zipfile

ROOT = Path(__file__).resolve().parents[1]


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def paths_under(directory, suffixes):
    return {p.relative_to(ROOT).as_posix() for p in (ROOT / directory).rglob("*")
            if p.is_file() and p.suffix in suffixes}


def check_payload(paths, read, names, prefix=""):
    for path in sorted(paths):
        member = prefix + path
        require(member in names, f"Missing distribution member: {member}")
        require(sha256(read(member)).digest() == sha256((ROOT / path).read_bytes()).digest(),
                f"Distribution member differs from source: {member}")


def check(dist):
    version = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))["project"]["version"]
    wheels = list(dist.glob("*.whl"))
    sdists = list(dist.glob("*.tar.gz"))
    require(len(wheels) == len(sdists) == 1, "Expected one wheel and one source distribution; build into an empty directory")
    code = paths_under("src", {".py"})
    templates = paths_under("src/flux_comp/templates", {".fits", ".txt", ".csv"})
    expected_counts = {"Burgasser+2017": 30, "Kesseli+2017": 324, "Theissen+2022": 18}
    for family, count in expected_counts.items():
        require(sum(p.endswith(".fits") and f"/{family}/" in p for p in templates) == count,
                f"Unexpected FITS inventory for {family}")
    require("src/flux_comp/templates/NOTICE.txt" in templates, "Missing template licence notice")
    require("src/flux_comp/templates/Burgasser+2017/SOURCE_REFERENCES.csv" in templates,
            "Missing SPLAT data citations")
    ancillary = (
        paths_under("docs", {".md", ".csv", ".json"})
        | paths_under("scripts", {".py"})
        | paths_under("tests", {".py", ".csv", ".ecsv", ".txt", ".vot"})
        | paths_under("example_plots", {".png"})
        | {"CITATION.cff", "CHANGELOG.md", "LICENSE", "MANIFEST.in", "pyproject.toml",
           "README.md", "setup.py", "euclid_tools/__init__.py", "flux_comp/__init__.py"}
        | {p.name for p in ROOT.glob("*_example.py")}
    )
    for name in ("tests/data/dr1_sample.csv", "tests/data/dr1_irsa_spectrum_excerpt.vot",
                 "tests/data/esa_dr1_spectrum_excerpt.ecsv", "tests/data/dr1_deep_mosaic_header.txt",
                 "tests/data/dr1_wide_survey_mosaic_header.txt", "tests/data/esa_dr1_wide_cutout_header.txt"):
        require(name in ancillary, f"Missing source fixture: {name}")

    with zipfile.ZipFile(wheels[0]) as wheel:
        names = set(wheel.namelist())
        metadata_paths = [p for p in names if p.endswith(".dist-info/METADATA")]
        require(len(metadata_paths) == 1, "Unexpected wheel metadata layout")
        metadata = BytesParser().parsebytes(wheel.read(metadata_paths[0]))
        require(metadata["Version"] == version, "Wheel version mismatch")
        require(any(p.endswith("/LICENSE") for p in names), "Wheel has no software licence")
        require("LICENSE" in metadata.get_all("License-File", []), "Wheel metadata lacks software licence file")
        require("src/flux_comp/templates/NOTICE.txt" in metadata.get_all("License-File", []),
                "Wheel metadata lacks separate third-party rights notice")
        expected = {p.removeprefix("src/"): p for p in code | templates}
        for member, source in expected.items():
            require(member in names, f"Missing wheel member: {member}")
            require(sha256(wheel.read(member)).digest() == sha256((ROOT / source).read_bytes()).digest(),
                    f"Wheel member differs from source: {member}")
        require({p for p in names if p.startswith("flux_comp/templates/") and p.endswith(".fits")}
                == {p for p in expected if p.endswith(".fits")}, "Wheel FITS inventory mismatch")
    with tarfile.open(sdists[0]) as sdist:
        files = {member.name for member in sdist.getmembers() if member.isfile()}
        roots = {name.split("/", 1)[0] for name in files}
        require(len(roots) == 1, "Unexpected source distribution layout")
        prefix = next(iter(roots)) + "/"
        def read(name):
            with sdist.extractfile(name) as stream:
                return stream.read()
        metadata = BytesParser().parsebytes(read(prefix + "PKG-INFO"))
        require(metadata["Version"] == version, "Source distribution version mismatch")
        check_payload(code | templates | ancillary, read, files, prefix)
        require({p for p in files if p.startswith(prefix + "src/flux_comp/templates/") and p.endswith(".fits")}
                == {prefix + p for p in templates if p.endswith(".fits")}, "Source FITS inventory mismatch")
    print(f"Validated {version}: {sum(expected_counts.values())} FITS templates, notices, code, "
          f"and {len(ancillary)} source documentation/test/example files; all compared bytes match.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dist", type=Path, help="directory containing the wheel and sdist")
    check(parser.parse_args().dist)
