"""Regenerate the test fixtures with Sylph 1.0.0 on PATH.

Pass the target test-data directory as the only argument.
"""
import gzip
import random
import subprocess
import sys
import tempfile
import textwrap
from pathlib import Path

target = Path(sys.argv[1]).resolve()
rng = random.Random(2142)
reference = "".join(rng.choices("ACGT", k=230_000))
contigs = ["".join(rng.choices("ACGT", k=22_000)) for _ in range(2)]


def fasta(records):
    return "".join(
        f">{name}\n{textwrap.fill(sequence, 80)}\n"
        for name, sequence in records
    )


def write_gzip(filename, content):
    (target / filename).write_bytes(gzip.compress(content.encode(), mtime=0))


reference_fasta = fasta([("synthetic_reference", reference)])
reference_name = "synthetic_reference.fasta.gz"
write_gzip(reference_name, reference_fasta)
write_gzip("synthetic_contigs.fasta.gz", fasta([
    ("synthetic_contig_A", contigs[0]),
    ("synthetic_contig_B", contigs[1]),
]))
read_sequences = [reference[i:i + 12_000] for i in range(0, 120_000, 12_000)]
for contig in contigs:
    read_sequences.extend([contig[:11_000], contig[11_000:]])
write_gzip("synthetic_reads.fastq.gz", "".join(
    f"@synthetic_read_{i}\n{sequence}\n+\n{'I' * len(sequence)}\n"
    for i, sequence in enumerate(read_sequences, 1)
))

with tempfile.TemporaryDirectory() as work:
    Path(work, reference_name).write_bytes(
        (target / reference_name).read_bytes()
    )
    subprocess.run(
        ["sylph", "sketch", "-t", "1", "-c", "200", "-o",
         "synthetic_reference", "-g", reference_name],
        cwd=work,
        check=True,
    )
    subprocess.run(
        ["sylph", "convert-db-two-screen", "-t", "1", "-o",
         str(target / "synthetic_reference"), "synthetic_reference.syldb"],
        cwd=work,
        check=True,
    )
