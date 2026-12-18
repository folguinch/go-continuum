# GoContinuum: continuum finding tool

[![DOI](https://zenodo.org/badge/177511811.svg)](https://zenodo.org/badge/latestdoi/177511811)
[![Docs](https://img.shields.io/badge/docs-passing-blue?logo=readthedocs&logoColor=white)](https://folguinch.github.io/go-continuum/)
[![CI](https://github.com/folguinch/go-continuum/actions/workflows/ci.yml/badge.svg)](https://github.com/folguinch/go-continuum/actions/workflows/ci.yml)
[![GitHub release](https://img.shields.io/github/v/release/folguinch/go-continuum?logo=github&color=blue)](https://github.com/folguinch/go-continuum/releases)
[![Python Version](https://img.shields.io/python/required-version-toml?tomlFilePath=https%3A%2F%2Fraw.githubusercontent.com%2Ffolguinch%2Fgo-continuum%2Fmaster%2Fpyproject.toml&logo=python&logoColor=white&color=3776AB)](https://www.python.org/)
[![linting: Ruff](https://img.shields.io/badge/linting-Ruff-yellowgreen?logo=ruff&logoColor=white)](https://github.com/folguinch/go-continuum)
[![arXiv](https://img.shields.io/badge/arXiv-2101.08284-B31B1B?logo=arxiv&logoColor=white)](https://arxiv.org/abs/2101.08284)

`GoContinuum` is a tool that uses the sigma clip algorithm to find line-free channels in a represenative spectrum extracted from a data cube, in addition to process the calibrated data.
The code consists of 2 Python packages: `go-continuum` and `goco-helpers`.
The former processes the data and run the major steps, while the latter consists of more general tools that can be used in other projects without installing `go-continuum`.
The code within `go-continuum` is split in several steps that can be switched off if necessary.
The main relevant step is `afoli` that runs the asymmetric sigma clipping to find line-free channels.

The order of the steps run by `go-continuum` are:

1. `dirty`: Compute a dirty cube to extract the representative spectrum.
2. `afoli`: Extract representative spectrum and identify line-free channels.
3. `continuum`: Compute the continuum visibilities from the line-free channels.
4. `pbclean`: Clean using a PB mask.
5. `clean_cont`: Clean continuum using auto-masking.
6. `contisub`: Compute continuum subtracted visibilities.
7. `cubes`: Clean continuum subtracted visibilities per SPW.

The `go-continuum` data processing tool requires a configuration file to control each step.

## Latest release installation

### Install `go-continuum` (includes `goco-helpers`)

Because `go-continuum` depends on `goco-helpers`, install `goco-helpers` first followed by `go-continuum`.
For the latest stable version:

```bash
pip install \
  "git+https://github.com/folguinch/go-continuum.git@vX.Y.Z#subdirectory=packages/goco-helpers" \
  "git+https://github.com/folguinch/go-continuum.git@vX.Y.Z#subdirectory=packages/go-continuum"
```

*(For package-specific usage examples, see [`packages/go-continuum/README.md`](packages/go-continuum/README.md) and [`packages/goco-helpers/README.md`](packages/goco-helpers/README.md).)*

### Install `goco-helpers` Only

If you only need `goco-helpers` importable utilities or command-line scripts:

```bash
pip install "git+https://github.com/folguinch/go-continuum.git#subdirectory=packages/goco-helpers"
```

---

## Developer Setup

This repository is managed as a single **Poetry** workspace with shared linting, type checking, and documentation builds.

### 1. Clone and Install Workspace
```bash
git clone https://github.com/folguinch/go-continuum.git
cd go-continuum
poetry install
poetry run pre-commit install
```

### 2. Code Quality & Documentation Commands

Run all checks from the repository root:

```bash
# Lint and format code (Ruff)
poetry run ruff check packages/
poetry run ruff format packages/

# Static type checking (Mypy)
poetry run mypy packages/go-continuum/src packages/goco-helpers/src

# Build unified API documentation (pdoc)
poetry run -t . pdoc go-continuum goco-helpers -d google -o docs/
```

### 3. Managing Dependencies & Releases
* **Add a runtime dependency:**
  ```bash
  poetry -C packages/go-continuum add <package> --lock
  poetry update
  ```
  *(Shared dependencies between `go-continuum` and `goco-helpers` are automatically synced from on commit via `scripts/check_dep_sync.py`.)*
* **Bump version & tag release (updates both packages + `CITATION.cff`):**
  ```bash
  poetry run bump-my-version bump minor  # or patch / major
  git push origin main --tags
  ```

---

## Citation

If you use this software in your research, please cite it using the metadata in [`CITATION.cff`](CITATION.cff) or the Zenodo DOI badge above.

