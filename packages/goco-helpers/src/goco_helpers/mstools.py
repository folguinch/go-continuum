"""Interferometry tools.

Includes a calculator to compute:

- Bin sizes for channel averaging
- Pixel sizes
- Image sizes
"""

from __future__ import annotations

from typing import (
    TYPE_CHECKING,
    Any,
    NotRequired,
    Optional,
    TypedDict,
    Union,
    overload,
)
from typing_extensions import Unpack
import argparse
import sys
from collections.abc import Callable
from datetime import datetime

import astropy.units as u
import numpy as np
import numpy.typing as npt
from astropy.time import Time
from casatools import ms, msmetadata, synthesisutils, table

try:
    import analysisUtils as AnalysisUtils
except ImportError:
    AnalysisUtils = None

import goco_helpers.argparse_actions as actions
import goco_helpers.argparse_parents as parents

if TYPE_CHECKING:
    import pathlib


class SPWInfo(TypedDict, total=True):
    """SPW information dictionary type."""

    min: u.Quantity
    """Lower frequency."""
    max: u.Quantity
    """Upper frequency."""
    bandwidth: u.Quantity
    """Bandwidth."""
    nchans: int
    """Number of channels."""


class UVDataInfo(TypedDict):
    """UV data information dictionary."""

    max_baseline: u.Quantity
    """Maximum baseline."""
    diameters: tuple[u.Quantity, ...]
    """Antenna diameters."""
    spw_info: dict[int, SPWInfo]
    """SPW information."""
    b75: NotRequired[u.Quantity | None]
    """Baseline at 75 percentile."""


def get_fields(
    msname: pathlib.Path, intent: str = 'OBSERVE_TARGET#ON_SOURCE'
) -> list[str]:
    """Get fields from MS."""
    metadata = msmetadata()
    metadata.open(f'{msname}')
    fields = metadata.fieldsforintent(intent, asnames=True)
    metadata.close()

    return fields


def spws_for_names(
    msname: pathlib.Path,
) -> list[npt.NDArray[np.int_]]:
    """SPW indices per each SPW name."""
    # Get names
    metadata = msmetadata()
    metadata.open(f'{msname}')
    names = metadata.spwsfornames()
    metadata.close()

    # Organize
    organized: dict[tuple[int, int], npt.NDArray] = {}
    for name, vals in names.items():
        # Extract information
        units = name.split('#')
        if 'BB' not in units[-3]:
            raise NotImplementedError('SPW name format not implemented: BB')
        if 'SW' not in units[-2]:
            raise NotImplementedError('SPW name format not implemented: SW')
        baseband = int(units[-3].split('_')[-1])
        spw = int(units[-2].split('-')[-1])

        # Record spws
        key = (baseband, spw)
        if key in organized:
            organized[key] = np.sort(np.append(organized[key], vals))
        else:
            organized[key] = vals

    # Sort keys
    organized = dict(sorted(organized.items(), key=lambda x: x[0]))

    return list(organized.values())


def spws_per_eb(msname: pathlib.Path) -> dict[int, list[int]]:
    """Determine the spws for each EB in input MS."""
    spws: dict[int, list[int]] = {}
    names = spws_for_names(msname)
    for val in names:
        for i, spw in enumerate(val):
            try:
                spws[i + 1].append(spw)
            except KeyError:
                spws[i + 1] = [spw]

    return spws


def masked_spectral_axis(
    spw: int, flags: list[tuple[u.Quantity]], uvdata: pathlib.Path
) -> np.ma.MaskedArray:
    """Extract a masked spectral axis in LSRK frame.

    Args:
      spw: Spectral window selected.
      flags: Frequency ranges for flags.
      uvdata: MS file name.

    Returns:
      A masked array of spectral axis frequencies in LSRK.
    """
    # Open with MS tool
    mstool = ms()
    mstool.open(f'{uvdata}')

    # MS frequency axis to masked array
    freqs = mstool.cvelfreqs(spwids=[int(spw)], outframe='LSRK') * u.Hz
    masked_freqs = np.ma.array(freqs.to(u.GHz).value)
    mstool.close()

    # Iterate over ranges
    for freq_range in flags:
        freq_low = min(freq_range).to(u.GHz).value
        freq_high = max(freq_range).to(u.GHz).value
        masked_freqs = np.ma.masked_where(
            (masked_freqs >= freq_low) & (masked_freqs <= freq_high),
            masked_freqs,
        )

    return masked_freqs


def flag_freqs_to_channels(
    spw: int,
    flags: list[tuple[u.Quantity]],
    uvdata: pathlib.Path,
    invert: bool = False,
    extend_to_border: bool = False,
) -> str:
    """Convert flags in LSRK frequencies to channels.

    Extracts the spectral axis from the `uvdata` in LSRK frame for a given
    `spw` and then masks all the frequency ranges in `flags`. If `invert` is
    specified the mask is inverted (i.e. the frequency ranges represent valid
    data).

    The frequency ranges are converted to masked channels in CASA format.

    Args:
      spw: Spectral window selected.
      flags: Frequency ranges for flags.
      uvdata: MS file name.
      invert: Optional. Invert channel selection.
      extend_to_border: Optional. Ensure the borders are masked?

    Returns:
      A string with the selected channel ranges in CASA format.
    """
    # Get masked frequencies
    freqs = masked_spectral_axis(spw, flags, uvdata)

    # Check border with a first pass
    if extend_to_border:
        clumps = np.ma.clump_masked(freqs)
        if clumps[0].start != 0:
            freqs[0 : clumps[0].start] = np.ma.masked
        if clumps[-1].stop != len(freqs):
            freqs[clumps[-1].stop : len(freqs)] = np.ma.masked

    # Invert selection
    if invert:
        clumps = np.ma.clump_unmasked(freqs)
    else:
        clumps = np.ma.clump_masked(freqs)

    # Convert to indices
    spw_flags = []
    min_start = len(freqs)
    max_stop = 0
    for clump in clumps:
        spw_flags.append(f'{clump.start}~{clump.stop - 1}')
        min_start = min(min_start, clump.start)
        max_stop = max(max_stop, clump.stop)

    return ';'.join(spw_flags)


def uvdata_info(msname: pathlib.Path, log: Callable = print) -> UVDataInfo:
    """Extract information from input uv data."""
    # Open MS
    log(f'Opening MS: {msname}')
    mstool = ms()
    mstool.open(f'{msname}')
    metadata = mstool.metadata()

    # Get information
    info = mstool.range(['chan_freq', 'uvdist'])
    max_baseline = np.max(info['uvdist']) * u.m
    log(f'Maximum baseline: {max_baseline:.0f}')

    # Antenna diameters
    diameters = tuple(
        set(
            [
                val['value'] * u.Unit(val['unit'])
                for val in metadata.antennadiameter().values()
            ]
        )
    )
    # is12m = all(int(val['value']) == 12
    #            for val in metadata.antennadiameter().values())
    # diameter = 12 * u.m if is12m else 7 * u.m
    log(f'Antennae diameters: {diameters}')

    # Info per spw
    nspw = metadata.nspw()
    bandwidths = metadata.bandwidths()
    log(f'Number of spectral windows: {nspw}')
    log('Spectral windows:')
    freq_ranges: dict[int, SPWInfo] = {}
    for i in range(nspw):
        chan_freqs = mstool.cvelfreqs(spwids=[i], outframe='LSRK')
        # chan_freqs = metadata.chanfreqs(i)
        freq_ranges[i] = {
            'min': np.min(chan_freqs) * u.Hz,
            'max': np.max(chan_freqs) * u.Hz,
            'bandwidth': bandwidths[i] * u.Hz,
            'nchans': metadata.nchan(i),
        }
        log(
            f'{i}: {freq_ranges[i]["min"].to(u.GHz):.4f} - '
            f'{freq_ranges[i]["max"].to(u.GHz):.4f} '
            f'({freq_ranges[i]["bandwidth"].to(u.GHz):.3f} - '
            f'{freq_ranges[i]["nchans"]} chans)'
        )

    # Close MS
    mstool.close()
    return {
        'max_baseline': max_baseline,
        'diameters': diameters,
        'spw_info': freq_ranges,
    }


def write_history(msname: pathlib.Path, message: str, origin: str = 'goco'):
    """Write message to MS history."""
    # Open history table and add one row
    tb = table()
    tb.open(f'{msname}/HISTORY', nomodify=False)
    row = tb.nrows()
    tb.addrows(1)

    # Time
    mjd_seconds = Time.now().mjd * 86400.0

    # Write data
    tb.putcell('TIME', row, mjd_seconds)
    tb.putcell('OBSERVATION_ID', row, 0)
    tb.putcell('MESSAGE', row, message)
    tb.putcell('PRIORITY', row, 'INFO')
    tb.putcell('ORIGIN', row, origin)
    tb.putcell('OBJECT_ID', row, 0)
    tb.putcell('APPLICATION', row, 'python')
    tb.putcell('CLI_COMMAND', row, [''])
    tb.putcell('APP_PARAMS', row, [''])

    # Save and close
    tb.flush()
    tb.close()


def max_chan_width(
    freq: u.Quantity,
    diameter: u.Quantity,
    max_baseline: u.Quantity,
    reduction: float = 0.99,
) -> tuple[u.Quantity, u.Quantity]:
    """Calculate the maximum channel width.

    Given the desired reduction in peak response value, it calculates the
    maximum channel width accepted. The maximum channel width is calculated by
    solving the equations in [CASA guides]
    (https://safe.nrao.edu/wiki/pub/Main/RadioTutorial/BandwidthSmearing.pdf).

    Args:
      freq: Frequency.
      diameter: Antenna diameter.
      max_baseline: Maximum baseline.
      reduction: Optional. Reduction in peak response.

    Returns:
      Maximum channel width using a Gaussian response.
      Maximum channel width using a square bandpass.
    """
    chan_width = (
        freq
        * 2
        * np.sqrt(np.log(2))
        * diameter
        / max_baseline
        * np.sqrt(1 / reduction**2 - 1)
    )

    return chan_width.to(u.MHz), 1.46664 * chan_width.to(u.MHz)


def find_near_exact_denominator(
    num: int, den: int, direction: str = 'up'
) -> tuple[int, int]:
    """Find a closer common denominator to the input one."""
    if num % den == 0:
        return den, num // den
    else:
        if direction == 'up':
            inc = 1
        else:
            inc = -1
        return find_near_exact_denominator(num, den + inc, direction=direction)


def gaussian_primary_beam(freq: u.Quantity, diameter: u.Quantity) -> u.Quantity:
    """Calculate the angular size of a Gaussian primary beam."""
    b = 1 / np.sqrt(np.log(2))
    wvl = freq.to(u.m, equivalencies=u.spectral())
    pb = b * wvl / diameter * u.rad
    return pb.to(u.arcsec)


def gaussian_beam(freq: u.Quantity, baseline: u.Quantity) -> u.Quantity:
    """Estimate the synthetize Gaussian beam size."""
    wvl = freq.to(u.m, equivalencies=u.spectral())
    beam = wvl / baseline * u.rad

    return beam.to(u.arcsec)


def round_sigfig(val: u.Quantity, sigfig: int = 1) -> Union[u.Quantity]:
    """Round number to given number of significant figures."""
    # logval = np.rint(np.log10(val.value))
    # newval =  np.round(val.value / 10**logval, sigfig-1) * 10**logval
    newval = float(f'{val.value:.{sigfig}g}')

    return newval * val.unit


def baseline_percentile(
    msname: pathlib.Path, percentile: float
) -> u.Quantity | None:
    """Get the baseline length at `percentile`."""
    if AnalysisUtils is None or msname is None:
        return None
    vals = AnalysisUtils.getBaselineStats(f'{msname}', percentile=percentile)

    return vals[0] * u.m


@overload
def get_widths(
    msname: Optional[pathlib.Path] = None,
    reduction: float = 0.99,
    log: Callable = print,
) -> list[int]: ...


@overload
def get_widths(
    msname: Optional[pathlib.Path] = None,
    reduction: float = 0.99,
    log: Callable = print,
    **ms_info: Unpack[UVDataInfo],
) -> list[int]: ...


def get_widths(
    msname: Optional[pathlib.Path] = None,
    reduction: float = 0.99,
    log: Callable = print,
    **uv_info: Any,
) -> list[int]:
    """Calculate optimal widths for channel binning.

    Values accepted keyword arguments:
    - `diameters`: sequence of antenna diameters.
    - `max_baseline`: longest baseline.
    - `spw_info`: frequency `min` and `max`, and `nchans` per SPW.

    Args:
      msname: Optional. MS file name.
      reduction: Optional. Reduction in peak response.
      log: Optional. Logging function.
      uv_info: Optional. Parameters in case `msname` is not given.
    """
    # Get info value
    ms_info: UVDataInfo
    if msname is not None:
        ms_info = uvdata_info(msname, log=log)
    else:
        ms_info = uv_info  # type: ignore[assignment]

    # Extract some quantities
    diameters = ms_info['diameters']
    max_baseline = ms_info['max_baseline']

    # Iterate over spws
    log(f'Using reduction in peak response: {reduction}')
    log(f'Using antenna diameter: {min(diameters)}')
    widths = []
    for spw, info in ms_info['spw_info'].items():
        # Get values
        max_width_min = max_chan_width(
            info['min'], min(diameters), max_baseline, reduction=reduction
        )
        max_width_max = max_chan_width(
            info['max'], min(diameters), max_baseline, reduction=reduction
        )

        # Log
        print('-' * 80)
        log(f'SPW: {spw}')
        log(f'Range: {max_width_min[0]:.3f} - {max_width_max[0]:.3f}')

        # Find number of channels per bin
        max_width = min(max_width_min[0], max_width_max[0])
        ngroups = info['bandwidth'] / max_width
        ngroups = int(np.ceil(ngroups.to(1).value))
        if ngroups <= 1:
            binsize = info['nchans']
        else:
            ngroups, binsize = find_near_exact_denominator(
                info['nchans'], ngroups
            )
        log(f'Minumum value of maximum widths: {max_width:.3f}')
        log(
            f'SPW bandwidth: {info["bandwidth"]} '
            f' ({ngroups} groups of {binsize} channels)'
        )

        # Store value
        widths.append(binsize)

    return widths


@overload
def imaging_parameters(
    msname: Optional[pathlib.Path] = None,
    oversample: float = 5.0,
    pbcoverage: float = 2.0,
    log: Callable[..., Any] = print,
) -> dict[str, Any]: ...


@overload
def imaging_parameters(
    msname: Optional[pathlib.Path] = None,
    oversample: float = 5.0,
    pbcoverage: float = 2.0,
    log: Callable[..., Any] = print,
    **ms_info: Unpack[UVDataInfo],
) -> dict[str, Any]: ...


def imaging_parameters(
    msname: Optional[pathlib.Path] = None,
    oversample: float = 5.0,
    pbcoverage: float = 2.0,
    log: Callable[..., Any] = print,
    **uv_info: Any,
) -> dict[str, Any]:
    """Determine imaging parameters from uv data.

    Values accepted for keyword arguments:
    - `diameters`: sequence of antenna diameter.
    - `max_baseline`: longest baseline.
    - `spw_info`: frequency `min` and `max` per SPW.

    Args:
      msname: Optional. MS file name.
      oversample: Optional. Number of pixels per beam.
      pbcoverage: Optional. Image size in terms of primary beam size.
      log: Optional. Logging function.
      uv_info: Optional. Parameters in case `msname` is not given.
    """
    # Get info value
    ms_info: UVDataInfo
    if msname is not None:
        ms_info = uvdata_info(msname, log=log)
    elif msname is None:
        missing = UVDataInfo.__required_keys__ - uv_info.keys()
        if missing:
            raise TypeError(
                f'Missing required keyword arguments: {sorted(missing)}'
            )
        else:
            ms_info = uv_info  # type: ignore[assignment]
    else:
        raise ValueError('Cannot determine imaging paramters')

    # Get some values
    su = synthesisutils()
    diameters = ms_info['diameters']
    max_baseline = ms_info['max_baseline']

    # Iterate over spws
    log(f'Using beam overample: {oversample}')
    params = {'cell': np.inf * u.arcsec, 'imsize': 0}
    spws = []
    for spw, info in ms_info['spw_info'].items():
        # Get values
        beam = round_sigfig(gaussian_beam(info['max'], max_baseline))
        pbsize = np.round(gaussian_primary_beam(info['min'], min(diameters)), 1)
        pixsize = beam / oversample
        imsize = int(pbsize * pbcoverage / pixsize)

        # Optimal size
        imsize_opt = su.getOptimumSize(imsize)

        # Log
        print('-' * 80)
        log(f'SPW: {spw}')
        log(f'Estimated highest resolution: {beam}')
        log(f'Estimated largest pb size: {pbsize}')
        log(f'Estimated pixel size: {pixsize}')
        log(f'Estimated imsize: {imsize}')
        log(f'Optimal estimated imsize: {imsize_opt}')

        # Update params
        params['cell'] = min(params['cell'], pixsize)
        params['imsize'] = max(params['imsize'], imsize_opt)
        spws.append(f'{spw}')
    params['spws'] = ','.join(spws)

    # Get b75
    b75: u.Quantity | None
    if msname is not None:
        b75 = baseline_percentile(msname, 75)
    else:
        b75 = ms_info.get('b75')
    if b75 is not None:
        params['b75'] = f'{b75.value:.1f} {b75.unit}'

    # Arrays
    arrays = [f'{int(val.value)}{val.unit}' for val in diameters]
    params['arrays'] = ''.join(arrays)

    return params


def _get_uvdata_info(args: argparse.Namespace):
    args.info = uvdata_info(args.uvdata[0], log=args.log.info)


def _max_chan_width(args: argparse.Namespace):
    get_widths(reduction=args.reduction[0], log=args.log.info, **args.info)


def _imaging_parameters(args: argparse.Namespace):
    imaging_parameters(
        oversample=args.oversample[0],
        pbcoverage=args.pbcoverage[0],
        log=args.log.info,
        **args.info,
    )


def calculator(args: Optional[list] = None) -> None:
    """Collect UV data information and claculate imaging parameters."""
    # Steps
    steps = [_get_uvdata_info, _max_chan_width, _imaging_parameters]

    # Command line options
    logfile = datetime.now().isoformat(timespec='milliseconds')
    logfile = f'debug_mstools_{logfile}.log'
    args_parents = [parents.logger(logfile)]
    parser = argparse.ArgumentParser(
        description='Imaging calculator',
        add_help=True,
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        parents=args_parents,
        conflict_handler='resolve',
    )
    parser.add_argument(
        '--oversample',
        nargs=1,
        type=float,
        default=[5.0],
        help='Number of pixels per beam',
    )
    parser.add_argument(
        '--pbcoverage',
        nargs=1,
        type=float,
        default=[2.0],
        help='Image size in terms of primary beam size',
    )
    parser.add_argument(
        '-r',
        '--reduction',
        nargs=1,
        type=float,
        default=[0.99],
        help='reduction in the peak response',
    )
    parser.add_argument(
        'uvdata', nargs=1, action=actions.CheckDir, help='uv data MS name'
    )
    parser.set_defaults(info=None)

    # Check args
    if args is None:
        args = sys.argv[1:]
    parsed_args = parser.parse_args(args)

    # Run through steps
    for step in steps:
        step(parsed_args)


if __name__ == '__main__':
    calculator(sys.argv[1:])
