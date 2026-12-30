"""Fit a titer model for antibody landscapes and either predict new titers or annotate phylogenetic trees with existing models.
"""
from augur.argparse_ import add_command_subparsers
from augur.utils import first_line
from . import fit, predict, advance

SUBCOMMANDS = [
    fit,
    predict,
    advance
]


def register_parser(parent_subparsers):
    parser = parent_subparsers.add_parser("landscape", help=first_line(__doc__))
    # Add subparsers for subcommands
    subparsers = parser.add_subparsers(dest='subcommand')
    add_command_subparsers(subparsers, SUBCOMMANDS)
    return parser
