# goco-helpers: Helpers for go-continuum and beyond

A set of tools for [`go-continuum`](https://github.com/folguinch/GoContinuum/packages/go-continuum)
but that can be useful in other projects.

* **Full Documentation:** [https://folguinch.github.io/GoContinuum/goco-helpers.html]

## Installation

### Using `pip`

```bash
pip install "git+https://github.com/folguinch/GoContinuum.git#subdirectory=packages/goco-helpers"
```

### Using `poetry`

```bash
poetry add "git+https://github.com/folguinch/GoContinuum.git#subdirectory=packages/goco-helpers"
```

## Scripts for `go-continuum` inputs

### Generating a config file

Configuration files are needed for `go-continuum` to operate. The script
`config_generator.py` provide an easy way to generate configuration files
for as many sources as needed.

To generate configuration files for several fields with their own MSs:
```bash
python -m goco_helpers.config_generator --outdir output_directory template.cfg uvdata1.ms uvdata2.ms ...
```
A template example can be found in the [`examples` directory](packages/goco-helpers/examples), and contains all
the available options to set default values. All the needed parameters that are
not in the default file are determined from the `uvdata` and filled by the
script.

Additional input options can be listed by running:
```bash
python -m goco_helpers.config_generator --help
```

To determine the 75 percentile baseline for `auto-masking` parameters as recommended by the [CASA guides](
https://casaguides.nrao.edu/index.php/Automasking_Guide_CASA_6.6.1),
[Analysis Utilities](https://casaguides.nrao.edu/index.php/Analysis_Utilities)
will be imported if available in the `PYTHONPATH` environmental variable.

### Concatenating MSs and generating a config file

Alternatively, to merge information from several MSs (including 12m and 7m data) and generate a joint configuration file and concatenated MS:
```bash
python -m goco_helpers.merge_configs template.cfg ../../template.cfg uvdata1.ms uvdata2.ms ...
```

> [!IMPORTANT]
> Check the `neb` option in the `DEFAULT` section of the config file indicate the correct number of execution blocks in the data.

Additional input options can be listed by running:
```bash
python -m goco_helpers.merge_configs --help
```
