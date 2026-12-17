"""Handlers and command registration for Micromeda compatibility commands."""

import logging
import os

from pygenprop.constants import DEFAULT_MICROMEDA_FILENAME, FASTA_INPUT_EXTENSIONS

def load_genome_properties_tree(path):
    from pygenprop.database_file_parser import parse_genome_properties_flat_file
    with open(path, encoding="utf-8") as handle:
        return parse_genome_properties_flat_file(handle)

def add_micromeda_database_argument(parser):
    parser.add_argument('-d', '--input_genome_properties_flat_file', metavar='DB', required=True,
                        help='path to a genome properties database release flat file')

def add_micromeda_output_argument(parser):
    parser.add_argument('-o', '--output_file_path', metavar='OUT', default=DEFAULT_MICROMEDA_FILENAME,
                        help='output path with the new filename')


log = logging.getLogger(__name__)


def main(args):
    """
    Collects input arguments and selects a command to perform.
    :param args: The command line arguments.
    """

    logging.basicConfig(level=os.environ.get("LOGLEVEL", "INFO"))
    from pygenprop.lib import sanitize_cli_path

    if hasattr(args, 'output_file_path'):
        output_file_path = args.output_file_path
        if output_file_path:
            output_file_path = sanitize_cli_path(output_file_path)
    else:
        output_file_path = None

    if hasattr(args, 'build'):
        genome_properties_tree, sanitized_input_file_paths = get_shared_args(args)
        add_proteins = args.add_protein_sequences
        build_micromeda_file(genome_properties_tree, sanitized_input_file_paths, output_file_path, add_proteins)
    elif hasattr(args, 'merge'):
        genome_properties_tree, sanitized_input_file_paths = get_shared_args(args)
        merge_micromeda_files(genome_properties_tree, sanitized_input_file_paths, output_file_path)
    elif hasattr(args, 'info'):
        micromeda_file_info(args.input_file_path)
    elif hasattr(args, 'preprocess'):
        input_file_path = sanitize_cli_path(args.input_file_path)
        preprocess_fasta(input_file_path, output_file_path)


def get_shared_args(args):
    """
    Extracts and prepares CLI arguments that are shared between build and merge commands.

    :param args: The command line arguments!
    :return: A genome properties tree and a list of sanitized input file paths.
    """
    from pygenprop.lib import sanitize_cli_path

    genome_property_flat_file_path = sanitize_cli_path(args.input_genome_properties_flat_file)

    genome_properties_tree = load_genome_properties_tree(genome_property_flat_file_path)

    sanitized_input_file_paths = [sanitize_cli_path(path) for path in args.input_file_paths]

    return genome_properties_tree, sanitized_input_file_paths


def build_micromeda_file(genome_properties_tree, interproscan_tsv_file_paths, output_file_path, add_proteins=False):
    """
    Takes a series of input InterProScan TSV files and uses their contents to build a Micromeda file.

    :param genome_properties_tree: A global genome properties tree object.
    :param interproscan_tsv_file_paths: One or more paths to InterProScan TSV files.
    :param output_file_path: The path and name of the output Micromeda file.
    :param add_proteins: Add protein from FASTA files with the same basenames and directory as the input IPR5 TSVs.'
    """
    import sqlalchemy
    from pygenprop.assignment_file_parser import parse_interproscan_file, parse_interproscan_file_and_fasta_file
    from pygenprop.results import GenomePropertiesResults, GenomePropertiesResultsWithMatches

    assignments_caches = []
    for interproscan_path in interproscan_tsv_file_paths:
        log.info('Opening {}'.format(interproscan_path))
        with open(interproscan_path) as tsv_file:
            # If the add protein sequences
            if add_proteins:

                path_with_no_extension = os.path.splitext(interproscan_path)[0]
                fasta_path = next((path_with_no_extension + extension
                                   for extension in FASTA_INPUT_EXTENSIONS
                                   if os.path.exists(path_with_no_extension + extension)),
                                  path_with_no_extension + FASTA_INPUT_EXTENSIONS[-1])

                with open(fasta_path) as fasta_file:
                    assignments_caches.append(parse_interproscan_file_and_fasta_file(tsv_file, fasta_file))
            else:

                assignments_caches.append(parse_interproscan_file(tsv_file))

    if output_file_path:
        output_file_path = os.path.abspath(output_file_path)
    else:
        output_file_path = os.path.join(os.path.dirname(os.path.abspath(interproscan_tsv_file_paths[0])),
                                        DEFAULT_MICROMEDA_FILENAME)

    if add_proteins:
        log.info('Joining protein sequence information and InterProScan matches with pathway annotations')
        results = GenomePropertiesResultsWithMatches(*assignments_caches, properties_tree=genome_properties_tree)
    else:
        log.info('Only adding pathway annotations')
        results = GenomePropertiesResults(*assignments_caches, properties_tree=genome_properties_tree)

    log.info('Writing output Micromeda file to {}'.format(output_file_path))
    engine = sqlalchemy.create_engine("sqlite:///" + output_file_path)
    results.to_assignment_database(engine)
    engine.dispose()
    log.info('Writing complete')


def merge_micromeda_files(genome_properties_tree, micromeda_file_paths, output_file_path):
    """
    Merges the results found in multiple Micromeda files and writes their contents to new Micromeda file.

    :param genome_properties_tree: A global genome properties tree object.
    :param micromeda_file_paths: The path to two or more Micromeda files.
    :param output_file_path: The path and name of the output Micromeda file.
    """
    import sqlalchemy
    from pygenprop.assign import AssignmentCache, AssignmentCacheWithMatches
    from pygenprop.results import (GenomePropertiesResults, GenomePropertiesResultsWithMatches,
                                   load_assignment_caches_from_database,
                                   load_assignment_caches_from_database_with_matches)

    if len(micromeda_file_paths) < 2:
        raise Exception('There must be at least two input Micromeda files.')

    assignment_caches = []
    for micromeda_file_path in micromeda_file_paths:
        log.info('Opening {}'.format(micromeda_file_path))
        input_engine = sqlalchemy.create_engine("sqlite:///" + micromeda_file_path)
        matches = does_micromeda_file_have_matches(input_engine)

        if matches:
            current_assignment_caches = load_assignment_caches_from_database_with_matches(input_engine)
        else:
            current_assignment_caches = load_assignment_caches_from_database(input_engine)

        assignment_caches.extend(current_assignment_caches)

    if all(isinstance(cache, AssignmentCacheWithMatches) for cache in assignment_caches):
        results = GenomePropertiesResultsWithMatches(*assignment_caches, properties_tree=genome_properties_tree)
    elif all(isinstance(x, AssignmentCache) for x in assignment_caches):
        results = GenomePropertiesResults(*assignment_caches, properties_tree=genome_properties_tree)
    else:
        raise Exception('All input Micromeda files must either have protein sequences or not.')

    log.info('Writing output Micromeda file to {}'.format(output_file_path))
    output_engine = sqlalchemy.create_engine("sqlite:///" + output_file_path)
    results.to_assignment_database(output_engine)
    output_engine.dispose()
    log.info('Writing complete')


def does_micromeda_file_have_matches(engine):
    """
    Checks if a Micromeda contains match information.

    :param engine: An SQLAlchemyEngine connection object of a Micromeda SQLite3 file.
    :return: True if the file contains matches.
    """
    from pygenprop.assignment_database import Sequence
    from sqlalchemy.orm import sessionmaker

    session = sessionmaker(bind=engine)()
    # If the length of the sequence table is longer not equal 0 then there are protein
    # sequences stored in the Micromeda file an the contains match information.
    has_matches = session.query(Sequence).count() != 0
    return has_matches


def micromeda_file_info(micromeda_file_path):
    """
    List basic information about the contents of a Micromeda files.

    :param micromeda_file_path: The path to a micromeda file.
    """
    import sqlalchemy
    from pygenprop.assignment_database import Sample, PropertyAssignment, StepAssignment, InterProScanMatch, Sequence
    from sqlalchemy.orm import sessionmaker

    log.info('Opening {}'.format(micromeda_file_path))
    input_engine = sqlalchemy.create_engine("sqlite:///" + micromeda_file_path)
    session = sessionmaker(bind=input_engine)()

    sample_count = session.query(Sample).count()
    property_count = session.query(PropertyAssignment).count()
    step_count = session.query(StepAssignment).count()
    match_count = session.query(InterProScanMatch).count()
    sequence_count = session.query(Sequence).count()

    output = """
    The Micromeda file contains the following:
    
    Samples: {}
    Property Assignments: {}
    Step Assignments: {}
    InterProScan Matches: {}
    Protein Sequences: {}
    """.format(sample_count, property_count, step_count, match_count, sequence_count)

    print(output)


def preprocess_fasta(input_file_path, output_file_path):
    """
    Replaces FASTA header accessions with a numeric identifiers.

    :param input_file_path: The path and name of the input FASTA file.
    :param output_file_path: The path and name of the output FASTA file.
    """
    from pygenprop.fasta import read_fasta_records, write_fasta

    log.info('Opening {}'.format(input_file_path))

    if not output_file_path:
        base_file_path, extension = os.path.splitext(input_file_path)
        output_file_path = base_file_path + "_numeric_ids" + extension

    log.info('Writing to {}'.format(output_file_path))
    counter = 1
    with open(output_file_path, 'w') as output_fasta_file:
        with open(input_file_path) as input_fasta_file:
            for _identifier, sequence, description in read_fasta_records(input_fasta_file):
                write_fasta(output_fasta_file, "Prot_{}".format(counter), sequence, description)
                counter = counter + 1
    log.info('Wrote {} sequences'.format(counter))


def register_commands(subparsers):
    """Register Micromeda compatibility commands on the shared parser."""
    # =========================
    # Declare Build Sub-command
    build_help = """Generate a Micromeda file containing pathway annotations for one or more genomes. Supporting 
    InterProScan and protein sequence information can also be optionally incorporated."""
    parser_build = subparsers.add_parser('build', help=build_help)

    parser_build.add_argument('-i', '--input_file_paths', metavar='TSV', nargs='+', required=True,
                              help='paths to one or more InterProScan (IPR5) TSV files in a space-separated list')
    add_micromeda_output_argument(parser_build)
    add_micromeda_database_argument(parser_build)
    parser_build.add_argument('-p', '--add_protein_sequences', action='store_true',
                              help='Add protein sequences from the FASTA files used for the generation of input IPR5 ' +
                                   'TSVs to the output Micromeda file. These FASTA files must be in the same ' +
                                   'directory as and share the same basename as the input IPR5 TSVs.')

    # Add attribute to tell main() what sub-command was called.
    parser_build.set_defaults(build=True, run=main)

    # =========================
    # Declare Merge Sub-command
    merge_help = """Merge multiple Micromeda files into a single output Micromeda file."""
    parser_build = subparsers.add_parser('merge', help=merge_help)

    parser_build.add_argument('-i', '--input_file_paths', metavar='MICRO', nargs='+', required=True,
                              help='paths to one or more Micromeda files in a space-separated list')
    add_micromeda_output_argument(parser_build)
    add_micromeda_database_argument(parser_build)
    parser_build.set_defaults(merge=True, run=main)

    # ========================
    # Declare Info Sub-command
    info_help = """Summarize the contents of a Micromeda file."""
    parser_build = subparsers.add_parser('info', help=info_help)

    parser_build.add_argument('-i', '--input_file_path', metavar='MICRO', required=True,
                              help='path to a Micromeda file')
    parser_build.set_defaults(info=True, run=main)

    # ========================
    # Declare Preprocess Sub-command
    preprocess_help = """Replace FASTA header accessions with a numeric identifiers."""
    parser_build = subparsers.add_parser('preprocess', help=preprocess_help)

    parser_build.add_argument('-i', '--input_file_path', metavar='FASTA', required=True,
                              help='path to a FASTA file')
    parser_build.add_argument('-o', '--output_file_path', metavar='OUT',
                              help='output path with the new FASTA filename')
    parser_build.set_defaults(preprocess=True, run=main)

    # argparse's command help is shown in the shared root parser.
