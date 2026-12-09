from typing import TextIO

def read_fastq(file: TextIO) -> tuple[str, str, str, str] | None:
    """
    Reads one FASTQ record from an open file.

    Args:
    file: Open FASTQ file.

    Returns:
    A tuple containing the header, sequence, separator,
    and quality lines, or None if the end of the file is reached.
    """
    header = file.readline()

    if not header:
        return None

    sequence = file.readline()
    separator = file.readline()
    quality = file.readline()

    return header, sequence, separator, quality
    

def write_fastq(file: TextIO, record: tuple[str, str, str, str]) -> None:
    """
    Writes one FASTQ record to an open file.

    Args:
    file: Open output file.
    record: Tuple containing the header, sequence,
            separator, and quality lines.
    """
    header, sequence, separator, quality = record

    file.write(header)
    file.write(sequence)
    file.write(separator)
    file.write(quality)
    

def check_gc(sequence: str, gc_bounds: tuple[int | float, int | float] | int | float) -> bool:
    """
    Checks whether the GC content falls within the specified bounds.

    Args:
    sequence: DNA sequence.
    gc_bounds: GC content range in percent (0-100), or a single number specifying the upper bound.

    Returns:
    True if the GC content is within the bounds, False otherwise.
    """
    if isinstance(gc_bounds, (int, float)):
        gc_bounds = (0, gc_bounds)

    lower_bound, upper_bound = gc_bounds

    if not sequence:
        return False

    gc_percent = ((sequence.count("G") + sequence.count("C")) / len(sequence)) * 100

    return lower_bound <= gc_percent <= upper_bound

    
def check_length(sequence: str, length_bounds: tuple[int, int] | int) -> bool:
    """
    Checks whether the sequence length falls within the specified bounds.

    Args:
    sequence: DNA sequence.
    length_bounds: Sequence length range, or a single number specifying the upper bound.

    Returns:
    True if the sequence length is within the bounds, False otherwise.
    """
    if isinstance(length_bounds, (int, float)):
        length_bounds = (0, length_bounds)

    lower_bound, upper_bound = length_bounds

    length = len(sequence)

    return lower_bound <= length <= upper_bound
    

def check_quality(quality: str, quality_threshold: float) -> bool:
    """
    Checks whether the mean Phred quality score meets the threshold.

    Args:
    quality: FASTQ quality string encoded with Phred+33.
    quality_threshold: Minimum acceptable mean quality score.

    Returns:
    True if the mean quality score meets the threshold, False otherwise.
    """
    if not quality:
        return False

    mean_quality = sum(ord(char) - 33 for char in quality) / len(quality)

    return mean_quality >= quality_threshold
    