"""Keep the source and citation version in sync with packaging metadata."""
from pathlib import Path
import re

from euclid_tools import __version__

ROOT = Path(__file__).resolve().parents[1]


def test_release_versions_agree():
    # Python 3.10 has no tomllib; these files each use a simple static version.
    project = (ROOT / "pyproject.toml").read_text(encoding="utf-8")
    citation = (ROOT / "CITATION.cff").read_text(encoding="utf-8")
    package_version = re.search(r'^version\s*=\s*"([^"\n]+)"\s*$', project, re.M).group(1)
    citation_version = re.search(r'^version:\s*"?([\d.]+)"?\s*$', citation, re.M).group(1)
    assert __version__ == package_version == citation_version
