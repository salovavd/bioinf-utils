import os

from helpers.fastq import (
    read_fastq,
    write_fastq,
    check_gc,
    check_length,
    check_quality
)

def filter_fastq(
    input_fastq,
    output_fastq,
    gc_bounds=(0, 100),
    length_bounds=(0, 2**32),
    quality_threshold=0
):
    os.makedirs("filtered", exist_ok=True)

    output_path = os.path.join("filtered", output_fastq)

    with open(input_fastq, "r") as infile, open(output_path, "w") as outfile:
        while True:
            record = read_fastq(infile)

            if record is None:
                break

            header, sequence, separator, quality = record

            sequence = sequence.rstrip("\r\n")
            quality = quality.rstrip("\r\n")

            if not check_gc(sequence, gc_bounds):
                continue

            if not check_length(sequence, length_bounds):
                continue

            if not check_quality(quality, quality_threshold):
                continue

            write_fastq(outfile, record)