"""Concatenate data and generate a merged configuration file."""

from typing import Optional
import argparse
import sys
from datetime import datetime

from casatasks import concat

import goco_helpers.argparse_actions as actions
import goco_helpers.argparse_parents as parents
from goco_helpers.config_generator import config_gen, get_parser


def _concat_data(args: argparse.Namespace):
    uvdata = [str(uv) for uv in args.input_uvdata]
    concatvis = str(args.output_uvdata[0])
    if args.output_uvdata[0].exists():
        raise ValueError(f'{concatvis} already created')
    concat(uvdata, concatvis=concatvis)

    args.uvdata = args.output_uvdata


def _generate_config(args: argparse.Namespace):
    config_gen(parsed_args=args)


def merge_configs(args: Optional[list] = None) -> None:
    """Generate config file from command line arguments."""
    # Steps
    steps = [_concat_data, _generate_config]

    # Command line options
    logfile = datetime.now().isoformat(timespec='milliseconds')
    logfile = f'debug_merge_configs_{logfile}.log'
    args_parents = [parents.logger(logfile)]
    description = 'MS merger and config generator'
    parser = get_parser(args_parents, description)
    parser.add_argument(
        'input_uvdata',
        nargs='+',
        action=actions.CheckDir,
        help='MS data to concat',
    )
    parser.add_argument(
        'output_uvdata',
        nargs=1,
        action=actions.NormalizePath,
        help='Concatenated uvdata',
    )
    parser.set_defaults(uvdata=None)

    # Check args
    if args is None:
        args = sys.argv[1:]
    parsed_args = parser.parse_args(args)

    # Run through steps
    for step in steps:
        step(parsed_args)


if __name__ == '__main__':
    merge_configs(sys.argv[1:])
