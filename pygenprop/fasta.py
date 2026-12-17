"""Small, dependency-free FASTA reader and writer for protein files."""

from typing import Iterator, TextIO

from pygenprop.constants import DEFAULT_FASTA_FORMAT, FASTA_LINE_WIDTH


class ProteinRecord:
    """Minimal protein record used by the legacy supporting-sequence API."""

    def __init__(self, sequence: str, identifier: str, description: str = "") -> None:
        self.sequence = sequence
        self.metadata = {"id": identifier, "description": description}

    def __str__(self) -> str:
        return self.sequence

    def write(self, file_handle: TextIO, format: str = DEFAULT_FASTA_FORMAT) -> None:
        if format != DEFAULT_FASTA_FORMAT:
            raise ValueError("Unsupported sequence format: {}".format(format))
        write_fasta(file_handle, self.metadata["id"], self.sequence,
                    self.metadata.get("description", ""))


def read_fasta(file_handle: TextIO) -> Iterator[tuple]:
    """Yield ``(identifier, sequence)`` records from a FASTA text stream."""
    for identifier, sequence, _description in read_fasta_records(file_handle):
        yield identifier, sequence


def read_fasta_records(file_handle: TextIO) -> Iterator[tuple]:
    """Yield identifiers, sequences and optional descriptions from FASTA."""
    identifier = None
    description = ""
    sequence_parts = []
    for line_number, raw_line in enumerate(file_handle, start=1):
        line = raw_line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if identifier is not None:
                yield identifier, "".join(sequence_parts), description
            header = line[1:].strip()
            if not header:
                raise ValueError("Empty FASTA header on line {}".format(line_number))
            header_parts = header.split(None, 1)
            identifier = header_parts[0]
            description = header_parts[1] if len(header_parts) > 1 else ""
            sequence_parts = []
        elif identifier is None:
            raise ValueError("FASTA sequence encountered before header on line {}".format(line_number))
        else:
            sequence_parts.append(line)
    if identifier is not None:
        yield identifier, "".join(sequence_parts), description


def write_fasta(file_handle: TextIO, identifier: str, sequence: str, description: str = "") -> None:
    """Write one FASTA record with a conventional 60-character line width."""
    header = identifier + ((" " + description) if description else "")
    file_handle.write(">{}\n".format(header))
    for offset in range(0, len(sequence), FASTA_LINE_WIDTH):
        file_handle.write(sequence[offset:offset + FASTA_LINE_WIDTH] + "\n")
