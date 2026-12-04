#!python3
"""Script for continuum finding and data processing pipeline.

Available options:
```bash
python goco.py -h
```
"""

from typing import Optional
import argparse
import os
import sys
from collections.abc import Sequence
from pathlib import Path

import goco_helpers.argparse_actions as actions
import goco_helpers.argparse_parents as parents

from go_continuum import __version__
from go_continuum.data_handler import DataManager
from go_continuum.environment import GoCoEnviron


def _prep_steps(args: argparse.Namespace):
    """Set step flags."""
    if len(args.skip) > 0:
        args.log.info('These steps will be skipped:')
        for step in args.skip:
            args.log.info('\t%s', step)
            args.steps[step] = False


def _get_data_manager(args: 'argparse.Namespace') -> None:
    """Generate a data manager."""
    environ = GoCoEnviron(basedir=args.base, check_env=True)
    args.manager = DataManager(
        args.configfile[0], environ=environ, log=args.log
    )


def _goco_pipe(args: 'argparse.Namespace') -> None:
    """Run the GoCo pipeline."""
    # Concatenate data
    args.log.info(f'Starting GoCo pipe ({__version__})')
    args.manager.concat_data()

    # Dirty images
    if args.steps['dirty']:
        args.log.info('*' * 15)
        args.log.info('Dirty images:')
        args.log.info('*' * 15)
        dirty_images = args.manager.get_imagenames('dirty', fits=False)
        for spw, image in enumerate(dirty_images):
            args.log.info('-' * 15)
            if args.resume and image.exists():
                args.log.info('Skipping dirty for spw%i', spw)
                continue
            elif not args.resume and image.exists():
                target = image.with_suffix('.*')
                args.log.warning('Deleting dirty: %s', target)
                os.system(f'rm -rf {target}')
            args.log.info('Calculating dirty for spw%s', spw)
            args.manager.clean_cube('dirty', spw, nproc=args.nproc[0])

    # AFOLI
    if args.steps['afoli']:
        args.log.info('*' * 15)
        args.log.info('AFOLI:')
        args.log.info('*' * 15)
        args.manager.afoli(resume=args.resume)

    # Continuum
    if args.steps['continuum']:
        args.log.info('*' * 15)
        args.log.info('Continuum visibilities:')
        args.log.info('*' * 15)
        args.manager.get_continuum_vis(
            pbclean=args.steps['pbclean'],
            clean_cont=args.steps['clean_cont'],
            nproc=args.nproc[0],
            resume=args.resume,
        )

    # Contsub
    if args.steps['contsub'] or args.steps['cubes']:
        args.log.info('*' * 15)
        args.log.info('Contsub visibilities:')
        args.log.info('*' * 15)
        contsub_vis = args.manager.get_contsub_vis(resume=args.resume)
        if args.steps['cubes']:
            args.log.info('*' * 15)
            args.log.info('Cleaning cubes:')
            args.log.info('*' * 15)
            spws = args.manager.config.get('clean_cubes', 'spws', fallback=None)
            if spws is None:
                spws = range(args.manager.nspws)
            else:
                spws = map(int, spws.split(','))
            for spw in spws:
                args.log.info('-' * 15)
                args.log.info('Calculating cube for spw%s', spw)
                args.manager.clean_cube(
                    'clean_cubes',
                    spw,
                    uvdata=[contsub_vis],
                    nproc=args.nproc[0],
                    resume=args.resume,
                    resume_clean=args.resume_clean,
                )

    args.log.info('GoCo pipe finished, bye bye!')


def goco(args: Optional[Sequence] = None) -> None:
    """GoContinuum main program.

    Args:
      args: Optional. Command line args.
    """
    # Pipe and steps
    pipe = [_prep_steps, _get_data_manager, _goco_pipe]
    steps = {
        'dirty': True,
        #'selfcal': True,
        'afoli': True,
        'continuum': True,
        'pbclean': True,
        'clean_cont': True,
        'contsub': True,
        'cubes': True,
    }

    # Argparse configuration
    args_parents = [parents.logger('debug_goco.log')]
    parser = argparse.ArgumentParser(
        description='Continuum finding and data processing pipeline.',
        add_help=True,
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        parents=args_parents,
        conflict_handler='resolve',
    )
    parser.add_argument(
        '-l', '--list_steps', action='store_true', help='List available steps'
    )
    parser.add_argument(
        '--resume', action='store_true', help='Resume unfinished steps'
    )
    parser.add_argument(
        '--resume_clean',
        action='store_true',
        help='Continue cleaning if image is found',
    )
    parser.add_argument(
        '-b',
        '--base',
        action=actions.NormalizePath,
        default=Path('./'),
        help='Base directory',
    )
    parser.add_argument(
        '-n',
        '--nproc',
        type=int,
        nargs=1,
        default=[5],
        help='Number of processes for parallel steps',
    )
    parser.add_argument(
        '--skip',
        nargs='+',
        choices=list(steps.keys()),
        default=[],
        help='Skip these steps',
    )
    parser.add_argument(
        '--pos',
        metavar=('X', 'Y'),
        nargs=2,
        type=int,
        help='Position of the representative spectrum',
    )
    # parser.add_argument('--uvdata', action=actions.NormalizePath, nargs='*',
    #                    default=None,
    #                    help='Measurement sets')
    parser.add_argument(
        'configfile',
        action=actions.CheckFile,
        nargs=1,
        help='Configuration file name',
    )
    parser.set_defaults(manager=None, steps=steps)

    # Read and process
    if args is None:
        args = sys.argv[1:]
    parsed_args = parser.parse_args(args)
    if parsed_args.list_steps:
        parsed_args.log('Available steps: %s', list(steps.keys()))
        sys.exit(0)
    for step in pipe:
        step(parsed_args)
        parsed_args.log.info('=' * 80)


if __name__ == '__main__':
    goco(sys.argv[1:])
