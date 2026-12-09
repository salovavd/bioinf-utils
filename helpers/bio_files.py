from typing import TextIO, Iterator, Iterable

def read_fasta(file: TextIO) -> Iterator[tuple[str, str]]:
    """
    Reads records from a FASTA file.

    Args:
    file: Open FASTA file.

    Yields:
    Tuples containing a sequence header and its concatenated sequence.

    Raises:
    ValueError: If a sequence is found before its header.
    """
    header = None
    sequence = []

    for line in file:
        line = line.strip()

        if not line:
            continue

        if line.startswith(">"):
            if header is not None:
                yield header, "".join(sequence)

            header = line
            sequence = []
        else:
            if header is None:
                raise ValueError("FASTA sequence has no header")

            sequence.append(line)

    if header is not None:
        yield header, "".join(sequence)


def write_fasta(file: TextIO, records: Iterable[tuple[str, str]]) -> None:
    """
    Writes FASTA records to an open file.

    Args:
    file: Open output file.
    records: Iterable of tuples containing sequence headers and sequences.
    """
    for header, sequence in records:
        file.write(header + "\n")
        file.write(sequence + "\n")


def read_blast_output(file: TextIO) -> list[str]:
    """
    Extracts the first significant alignment description for each QUERY from a BLAST text report.

    Args:
    file: Open BLAST output file.

    Returns:
    A list of protein descriptions, one for each QUERY.
    """
    
    proteins = []
    in_table = False
    scientific_start = None
    description_end = None

    for line in file:

        if line.startswith("Sequences producing significant alignments:"):
            in_table = True
            scientific_start = None
            description_end = None
            continue

        if not in_table:
            continue

        if line.startswith(("Alignments:", "Query #")):
            in_table = False
            continue

        if description_end is None:

            if scientific_start is None and "Scientific" in line:
                scientific_start = line.find("Scientific")
                continue

            if scientific_start is not None and "Description" in line:
                description_end = scientific_start
                continue

            continue

        if not line.strip():
            continue

        description = line[:description_end].strip()

        if description:
            proteins.append(description)
            in_table = False

    return proteins


def write_blast_output(file: TextIO, proteins: Iterable[str]) -> None:
    """
    Writes protein descriptions to an open file in alphabetical order.

    Args:
    file: Open output file.
    proteins: Iterable of protein descriptions.

    """
    for protein in sorted(proteins, key=str.casefold):
        file.write(protein + "\n")


