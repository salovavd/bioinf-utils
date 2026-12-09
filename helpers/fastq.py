def read_fastq(file):
    header = file.readline()

    if not header:
        return None

    sequence = file.readline()
    separator = file.readline()
    quality = file.readline()

    return header, sequence, separator, quality
    

def write_fastq(file, record):
    header, sequence, separator, quality = record

    file.write(header)
    file.write(sequence)
    file.write(separator)
    file.write(quality)
    

def check_gc(sequence, gc_bounds):
    if isinstance(gc_bounds, (int, float)):
        gc_bounds = (0, gc_bounds)

    lower_bound, upper_bound = gc_bounds

    if not sequence:
        return False

    gc_percent = ((sequence.count("G") + sequence.count("C")) / len(sequence)) * 100

    return lower_bound <= gc_percent <= upper_bound

    
def check_length(sequence, length_bounds):
    if isinstance(length_bounds, (int, float)):
        length_bounds = (0, length_bounds)

    lower_bound, upper_bound = length_bounds

    length = len(sequence)

    return lower_bound <= length <= upper_bound
    

def check_quality(quality, quality_threshold):
    if not quality:
        return False

    mean_quality = sum(ord(char) - 33 for char in quality) / len(quality)

    return mean_quality >= quality_threshold
    

def check_sequence(sequence):
    if not sequence:
        return False

    dna = set("ATGC")
    rna = set("AUGC")

    sequence = sequence.upper()

    return set(sequence).issubset(dna) or set(sequence).issubset(rna)