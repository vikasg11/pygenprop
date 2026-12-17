#!/usr/bin/env python

"""
Created by: Lee Bergstrand (2019)

Description: A parser for parsing genome properties longform, InterProScan and FASTA files.
"""
import csv
from os.path import basename, splitext
from typing import Iterator, Optional, TextIO

from pygenprop.assign import AssignmentCache, AssignmentCacheWithMatches
from pygenprop.constants import (DEFAULT_SAMPLE_NAME, INTERPROSCAN_DELIMITER,
                                 INTERPROSCAN_MATCH_COLUMNS, INTERPROSCAN_SIGNATURE_COLUMN,
                                 NO_INTERPROSCAN_MATCH)
from pygenprop.fasta import read_fasta


def parse_genome_property_longform_file(longform_file):
    """
    Parses longform genome properties assignment files.

    :param longform_file: A longform genome properties assignment file handle object.
    :return: An assignment cache object.
    """
    property_id = ''
    step_number = ''

    assignment_cache = AssignmentCache(sample_name=splitext(basename(longform_file.name))[0])

    for line in longform_file:
        if 'PROPERTY:' in line:
            property_id = line.split(':')[1].strip()
        elif 'STEP NUMBER:' in line:
            step_number = int(line.split(':')[1].strip())
        elif 'RESULT:' in line:
            assignment = line.split(':')[1].strip().upper()

            if 'STEP' in line:
                assignment_cache.cache_step_assignment(property_id, step_number, assignment)
            else:
                assignment_cache.cache_property_assignment(property_id, assignment)
        else:
            continue

    return assignment_cache


def parse_interproscan_file(interproscan_file, sample_name: Optional[str] = None):
    """
    Parses InterProScan TSV files into an assignment cache.

    :param interproscan_file: A InterProScan file handle object.
    :return: An assignment cache object.
    """
    identifiers = list(iter_interproscan_signature_accessions(interproscan_file))

    return AssignmentCache(interpro_signature_accessions=identifiers,
                           sample_name=_sample_name(interproscan_file, sample_name))


def parse_interproscan_file_and_fasta_file(interproscan_file, fasta_file, sample_name: Optional[str] = None):
    """
    Parses InterProScan TSV files into an assignment cache with match information.

    :param interproscan_file: A InterProScan file handle object.
    :param fasta_file: An assignment cache with match information object.
    """
    signatures_and_basic_match_info = create_match_dataframe(interproscan_file)
    sequence_info = create_sequence_dataframe(fasta_file)

    return AssignmentCacheWithMatches(match_info_frame=signatures_and_basic_match_info,
                                      sequence_frame=sequence_info,
                                      sample_name=_sample_name(interproscan_file, sample_name))


def iter_interproscan_signature_accessions(interproscan_file: TextIO) -> Iterator[str]:
    """Yield InterPro member accessions from column five of an InterProScan TSV."""
    for line_number, row in enumerate(csv.reader(interproscan_file, delimiter=INTERPROSCAN_DELIMITER), start=1):
        if not row:
            continue
        if len(row) <= INTERPROSCAN_SIGNATURE_COLUMN:
            raise ValueError("InterProScan TSV row {} has fewer than five columns".format(line_number))
        accession = row[INTERPROSCAN_SIGNATURE_COLUMN].strip()
        if accession and accession != NO_INTERPROSCAN_MATCH:
            yield accession


def _sample_name(file_handle, sample_name: Optional[str]) -> str:
    if sample_name:
        return sample_name
    file_name = getattr(file_handle, 'name', None)
    if file_name:
        return splitext(basename(str(file_name)))[0]
    return DEFAULT_SAMPLE_NAME


def create_match_dataframe(interproscan_file):
    """
    Parses InterProScan TSV files

    :param interproscan_file: A InterProScan file handle object.
    :return: A pandas DataFrame with InterProScan information.
    """
    import pandas as pd

    # Grab just columns 0, 4, 8 as these are the only ones we need.
    return pd.read_csv(interproscan_file, sep=INTERPROSCAN_DELIMITER, header=None,
                       usecols=INTERPROSCAN_MATCH_COLUMNS, na_values=NO_INTERPROSCAN_MATCH,
                       names=['Protein_Accession', 'Signature_Accession', 'E-value'])


def create_sequence_dataframe(fasta_file):
    """
    Creates a DataFrame containing a series of protein sequences and their matches.

    :param fasta_file: A FASTA file handle object.
    :return: A pandas DataFrame with sequence information.
    """
    import pandas as pd

    return pd.DataFrame(data=yield_identifier_sequence_mappings(fasta_file),
                        columns=['Protein_Accession', 'Sequence'])


def yield_identifier_sequence_mappings(fasta_file):
    """
    Yields identifier sequence pairings from a FASTA file.

    :param fasta_file: A FASTA file handle object.
    :return: A
    """
    for identifier, sequence in read_fasta(fasta_file):
        yield identifier, sequence
