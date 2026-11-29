
#!/usr/bin/env python3

import sys
import pysam
from itertools import zip_longest


# Input arguments

bam_file = sys.argv[1]

r1_file = sys.argv[2]
r2_file = sys.argv[3]

out1_file = sys.argv[4]
out2_file = sys.argv[5]

min_coverage = float(sys.argv[6])
min_identity = float(sys.argv[7])
max_unaligned = int(sys.argv[8])


# Normalize read identifiers

def read_id(name):

    name = name.split()[0].lstrip("@")

    if name.endswith(("/1", "/2")):
        name = name[:-2]

    return name


# Determine whether a read is confidently human

def is_human(read):

    if read.is_unmapped:
        return False

    if not read.cigartuples:
        return False

    if not read.has_tag("NM"):
        return False

    cigar = read.cigartuples

    # M, =, X: query bases aligned to reference

    aligned = sum(
        length
        for op, length in cigar
        if op in (0, 7, 8)
    )

    # I: inserted query bases

    inserted = sum(
        length
        for op, length in cigar
        if op == 1
    )

    # D: deleted reference bases

    deleted = sum(
        length
        for op, length in cigar
        if op == 2
    )

    # S, H: clipped query bases

    clipped = sum(
        length
        for op, length in cigar
        if op in (4, 5)
    )

    # Original query length

    query_length = aligned + inserted + clipped

    if query_length == 0:
        return False

    # Fraction of query aligned to human reference

    coverage = aligned / query_length

    # Alignment identity using NM edit distance

    alignment_length = aligned + inserted + deleted

    if alignment_length == 0:
        return False

    nm = read.get_tag("NM")

    identity = 1 - nm / alignment_length

    # Largest insertion or clipped segment

    largest_unaligned = max(
        (
            length
            for op, length in cigar
            if op in (1, 4, 5)
        ),
        default=0
    )

    return (
        coverage >= min_coverage
        and identity >= min_identity
        and largest_unaligned <= max_unaligned
    )


# Identify confidently human mates

human_r1 = set()
human_r2 = set()

chimeric = set()

with pysam.AlignmentFile(bam_file, "rb") as bam:

    for read in bam.fetch(until_eof=True):

        name = read_id(read.query_name)

        # Preserve evidence of split/chimeric alignments

        if (
            read.is_supplementary
            or read.has_tag("SA")
            or read.has_tag("ch")
        ):
            chimeric.add(name)

        # Evaluate primary alignments only

        if read.is_secondary or read.is_supplementary:
            continue

        if is_human(read):

            if read.is_read1:
                human_r1.add(name)

            elif read.is_read2:
                human_r2.add(name)


# Remove pairs only if both mates are human
# and neither has evidence of a chimeric alignment

discard = (human_r1 & human_r2) - chimeric


# Read FASTQ records

def fastq_records(handle):

    while True:

        header = handle.readline()

        if not header:
            break

        sequence = handle.readline()
        separator = handle.readline()
        quality = handle.readline()

        if (
            not header.startswith("@")
            or not separator.startswith("+")
            or not quality
            or len(sequence.rstrip()) != len(quality.rstrip())
        ):
            raise ValueError("Invalid FASTQ record")

        yield header, sequence, separator, quality


# Write retained pairs from original FASTQ files

total = 0
removed = 0
retained = 0

with open(r1_file) as r1, \
     open(r2_file) as r2, \
     open(out1_file, "w") as out1, \
     open(out2_file, "w") as out2:

    for record1, record2 in zip_longest(
        fastq_records(r1),
        fastq_records(r2)
    ):

        if record1 is None or record2 is None:
            raise ValueError("FASTQ files have unequal lengths")

        name1 = read_id(record1[0])
        name2 = read_id(record2[0])

        if name1 != name2:
            raise ValueError(
                f"Unpaired reads: {name1}, {name2}"
            )

        total += 1

        if name1 in discard:

            removed += 1
            continue

        out1.writelines(record1)
        out2.writelines(record2)

        retained += 1


# Validate read identifier matching

if removed != len(discard):
    raise ValueError(
        "BAM and FASTQ identifiers do not match "
        "or fragment identifiers are duplicated."
    )


# Filtering statistics

print(f"Input pairs: {total}")
print(f"Removed human pairs: {removed}")
print(f"Retained pairs: {retained}")
print(f"Potential chimeric IDs: {len(chimeric)}")

if total > 0:
    print(f"Retention: {100 * retained / total:.4f}%")
