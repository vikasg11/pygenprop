"""Unified PyGenProp command line for flat-file and Micromeda operations."""

import argparse
import json
import sys
from typing import Any, Dict, Optional

from pygenprop.constants import (ASSIGNMENT_RESULT_SCHEMA_VERSION, DEFAULT_CATALOGUE_FILENAME,
                                 DEFAULT_JSON_OUTPUT)
from pygenprop.assignment_file_parser import parse_interproscan_file
from pygenprop.catalogue import catalogue_to_dict, property_to_dict, search_properties


def add_database_argument(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("-d", "--database", required=True, help="genomeProperties.txt flat file")


def add_json_output_argument(parser: argparse.ArgumentParser, default: str = DEFAULT_JSON_OUTPUT, help_text: Optional[str] = None) -> None:
    if help_text is None:
        help_text = "JSON output path (default: stdout)"
    parser.add_argument("-o", "--output", default=default, help=help_text)


def load_genome_properties_tree(path: str) -> Any:
    from pygenprop.database_file_parser import parse_genome_properties_flat_file
    with open(path, encoding="utf-8") as handle:
        return parse_genome_properties_flat_file(handle)


def _load_tree(path: str) -> Any:
    return load_genome_properties_tree(path)


def _write_json(payload: Any, destination: Optional[str]) -> None:
    if destination and destination != DEFAULT_JSON_OUTPUT:
        with open(destination, "w", encoding="utf-8") as handle:
            json.dump(payload, handle, indent=2, ensure_ascii=False)
            handle.write("\n")
    else:
        json.dump(payload, sys.stdout, indent=2, ensure_ascii=False)
        sys.stdout.write("\n")


def assign(args: argparse.Namespace) -> None:
    tree = _load_tree(args.database)
    with open(args.tsv, encoding="utf-8") as handle:
        cache = parse_interproscan_file(handle)
    cache.bootstrap_assignments(tree)
    payload: Dict[str, Any] = {
        "schema_version": ASSIGNMENT_RESULT_SCHEMA_VERSION,
        "sample": cache.sample_name,
        "properties": [
            {"id": prop.id, "assignment": cache.get_property_assignment(prop.id),
             "steps": [{"number": step.number,
                        "assignment": cache.get_step_assignment(prop.id, step.number)}
                       for step in prop.steps]}
            for prop in tree
        ],
    }
    _write_json(payload, args.output)


def export(args: argparse.Namespace) -> None:
    _write_json(catalogue_to_dict(_load_tree(args.database)), args.output)


def list_properties(args: argparse.Namespace) -> None:
    tree = _load_tree(args.database)
    properties = list(tree)
    if args.type:
        properties = [prop for prop in properties if prop.type == args.type]
    if args.query:
        found = {prop.id for prop in search_properties(tree, args.query)}
        properties = [prop for prop in properties if prop.id in found]
    _write_json([{"id": prop.id, "name": prop.name, "type": prop.type}
                 for prop in properties], args.output)


def show_property(args: argparse.Namespace) -> None:
    tree = _load_tree(args.database)
    prop = tree[args.identifier]
    if prop is None:
        raise SystemExit("Genome Property not found: {}".format(args.identifier))
    _write_json(property_to_dict(prop), args.output)


def search(args: argparse.Namespace) -> None:
    tree = _load_tree(args.database)
    _write_json([property_to_dict(prop) for prop in search_properties(tree, args.query)], args.output)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Assign, inspect, and export Genome Properties data.")
    commands = parser.add_subparsers(dest="command", required=True)

    assign_parser = commands.add_parser("assign", help="Assign properties from an InterProScan TSV.")
    add_database_argument(assign_parser)
    assign_parser.add_argument("-i", "--tsv", required=True, help="InterProScan TSV input")
    add_json_output_argument(assign_parser)
    assign_parser.set_defaults(run=assign)

    export_parser = commands.add_parser("export", help="Export the complete catalogue as JSON.")
    add_database_argument(export_parser)
    add_json_output_argument(export_parser, default=DEFAULT_CATALOGUE_FILENAME, help_text="JSON output path")
    export_parser.set_defaults(run=export)

    list_parser = commands.add_parser("list", help="List properties, optionally filtered by type or text.")
    _add_catalogue_arguments(list_parser)
    list_parser.add_argument("--type", help="Exact property type filter")
    list_parser.add_argument("-q", "--query", help="Substring filter across ID, name and description")
    list_parser.set_defaults(run=list_properties)

    show_parser = commands.add_parser("show", help="Show one property and its full metadata.")
    _add_catalogue_arguments(show_parser)
    show_parser.add_argument("identifier", help="Genome Property identifier, e.g. GenProp0001")
    show_parser.set_defaults(run=show_property)

    search_parser = commands.add_parser("search", help="Search IDs, names and descriptions.")
    _add_catalogue_arguments(search_parser)
    search_parser.add_argument("query", help="Case-insensitive search text")
    search_parser.set_defaults(run=search)

    from pygenprop.micromeda_commands import register_commands
    register_commands(commands)
    return parser


def _add_catalogue_arguments(parser: argparse.ArgumentParser) -> None:
    add_database_argument(parser)
    add_json_output_argument(parser)


def main(argv: Optional[list] = None) -> int:
    args = build_parser().parse_args(argv)
    args.run(args)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
