from importlib.metadata import PackageNotFoundError, version
from pathlib import Path
import subprocess

def get_full_version(package_name: str, anchor_file: str) -> str:
    """Return PEP 440 version with Git hash if running from a Git checkout.

    Examples:
        - Clean tagged release or wheel install: "2.1.0"
        - Local checkout on commit 8a3f1c2: "2.1.0+g8a3f1c2"
        - Local checkout with uncommitted edits: "2.1.0+g8a3f1c2.dirty"

    Args:
        package_name: Distribution name from `pyproject.toml`.
        anchor_file: Pass `__file__` from the calling package's `__init__.py`.

    Returns:
        A version string suitable for output files.
    """
    try:
        base_version = version(package_name)
    except PackageNotFoundError:
        base_version = "0.0.0"

    repo_dir = Path(anchor_file).resolve().parent

    try:
        # Check if HEAD exactly matches the current release tag (e.g., v2.1.0)
        exact_tag = subprocess.run(
            ["git", "describe", "--tags", "--exact-match"],
            cwd=repo_dir,
            capture_output=True,
            text=True,
            check=False,
        )
        is_dirty = bool(
            subprocess.run(
                ["git", "status", "--porcelain"],
                cwd=repo_dir,
                capture_output=True,
                text=True,
                check=True,
            ).stdout.strip()
        )

        # If on an exact release tag with no uncommitted changes, return clean version
        if exact_tag.returncode == 0 and not is_dirty:
            return base_version

        commit_hash = subprocess.run(
            ["git", "rev-parse", "--short=7", "HEAD"],
            cwd=repo_dir,
            capture_output=True,
            text=True,
            check=True,
        ).stdout.strip()

        suffix = f"+g{commit_hash}.dirty" if is_dirty else f"+g{commit_hash}"
        return f"{base_version}{suffix}"

    except (subprocess.SubprocessError, FileNotFoundError, OSError):
        # Not inside a git repo (e.g., installed from wheel/Zenodo tarball) or git not installed
        return base_version
