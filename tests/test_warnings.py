"""
Tests for warning suppression and propagation across processes.
"""

import os
import subprocess
import sys
import warnings
from pathlib import Path

try:
    import tomllib  # Python 3.11+
except ModuleNotFoundError:
    import tomli as tomllib  # Python <3.11

import genecircuitry


def _get_pixi_pythonwarnings() -> str:
    """Read PYTHONWARNINGS specifically from pixi.toml [activation].env."""
    pixi_toml = Path(__file__).resolve().parent.parent / "pixi.toml"
    with pixi_toml.open("rb") as fh:
        data = tomllib.load(fh)
    return data["activation"]["env"]["PYTHONWARNINGS"]


def test_pythonwarnings_env_propagated():
    """Ensure importing genecircuitry propagates both warning filters from a clean env."""
    env = os.environ.copy()
    env.pop("PYTHONWARNINGS", None)
    cmd = [
        sys.executable,
        "-c",
        "import os, genecircuitry; print(os.environ.get('PYTHONWARNINGS', ''))",
    ]
    res = subprocess.run(cmd, env=env, capture_output=True, text=True, check=True)
    filters = [f for f in res.stdout.strip().split(",") if f]
    assert "ignore:pkg_resources is deprecated as an API:UserWarning" in filters
    assert "ignore:is_categorical_dtype is deprecated:FutureWarning" in filters


def test_pixi_activation_pythonwarnings_filters():
    """Ensure pixi.toml [activation].env.PYTHONWARNINGS uses literal prefixes for both warnings."""
    pixi_pw = _get_pixi_pythonwarnings()
    filters = [f for f in pixi_pw.split(",") if f]
    assert "ignore:pkg_resources is deprecated as an API:UserWarning" in filters
    assert "ignore:is_categorical_dtype is deprecated:FutureWarning" in filters
    assert all(".*" not in f for f in filters)


def test_pkg_resources_warning_ignored_in_process():
    """Ensure pkg_resources warning is filtered in current process."""
    with warnings.catch_warnings(record=True) as recorded:
        warnings.warn(
            "pkg_resources is deprecated as an API. See https://setuptools.pypa.io/",
            UserWarning,
        )
    assert len(recorded) == 0


def test_pkg_resources_warning_ignored_in_subprocess():
    """Ensure child processes inherit warning suppression via PYTHONWARNINGS."""
    cmd = [
        sys.executable,
        "-c",
        "import warnings; warnings.warn('pkg_resources is deprecated as an API.', UserWarning)",
    ]
    res = subprocess.run(cmd, capture_output=True, text=True, check=True)
    assert "pkg_resources is deprecated as an API" not in res.stderr


def test_pixi_pythonwarnings_suppresses_both_warnings_before_import():
    """Ensure pixi.toml PYTHONWARNINGS suppresses both warnings before genecircuitry is imported."""
    env = os.environ.copy()
    env["PYTHONWARNINGS"] = _get_pixi_pythonwarnings()
    cmd = [
        sys.executable,
        "-c",
        (
            "import warnings; "
            "warnings.warn('pkg_resources is deprecated as an API.', UserWarning); "
            "warnings.warn('is_categorical_dtype is deprecated and will be removed in a future version.', FutureWarning)"
        ),
    ]
    res = subprocess.run(cmd, env=env, capture_output=True, text=True, check=True)
    assert "pkg_resources is deprecated as an API" not in res.stderr
    assert "is_categorical_dtype is deprecated" not in res.stderr
