"""Script to run tclean in parallel with mpicasa."""

import argparse
import json
import sys
from pathlib import Path


def main(args: list):
    """Run tclean."""
    # Argument parser
    parser = argparse.ArgumentParser()
    parser.add_argument('-c', action='store_true')
    parser.add_argument('imagename', nargs=1, type=str)
    parser.add_argument('paramsfile', nargs=1, type=str)
    parser.add_argument('uvdata', nargs='*', type=str)
    parsed_args = parser.parse_args(args)

    # Load params
    paramsfile = Path(parsed_args.paramsfile[0])
    tclean_params = json.loads(paramsfile.read_text())

    # Visibilities
    if len(parsed_args.uvdata) == 1:
        vis = parsed_args.uvdata[0]
    else:
        vis = parsed_args.uvdata

    # Run tclean
    tclean(vis=vis, imagename=parsed_args.imagename[0], **tclean_params)


if __name__ == '__main__':
    main(sys.argv[1:])
