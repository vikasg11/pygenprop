"""Shared, dependency-free utility functions."""

from os import path

from pygenprop.constants import (GENOME_PROPERTY_IDENTIFIER_PREFIX,
                                 GENOME_PROPERTY_IDENTIFIER_WIDTH)


def sanitize_cli_path(cli_path):
    """Expand a user's home-directory and environment-variable path syntax."""
    return path.expanduser(path.expandvars(cli_path))


def format_genome_property_identifier(property_number):
    """Format a numeric property accession using the canonical identifier width."""
    return "{}{:0{}d}".format(GENOME_PROPERTY_IDENTIFIER_PREFIX, property_number,
                              GENOME_PROPERTY_IDENTIFIER_WIDTH)
