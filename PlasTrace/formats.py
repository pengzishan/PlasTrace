"""Streaming structural checks; do not certify biological or tool compatibility."""

import gzip
import math
from pathlib import Path

FASTA_SUFFIXES = {".fa", ".fna", ".fasta"}
READ_SUFFIXES = (".fastq.gz", ".fq.gz", ".fastq", ".fq")
DNA = set("ACGTRYSWKMBDHVNacgtryswkmbdhvn")


def text_file(path):
    return gzip.open(path, "rt", encoding="ascii") if str(path).lower().endswith(".gz") else Path(path).open(encoding="ascii")


def check_fasta(path):
    ids = set()
    length = 0
    total = 0
    record = None
    with text_file(path) as handle:
        for number, raw in enumerate(handle, 1):
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if record is not None and length == 0:
                    raise ValueError(f"Empty FASTA record: {record}")
                header = line[1:].split()
                if not header or header[0] == "NA" or header[0] in ids:
                    raise ValueError(f"Empty, reserved or duplicate FASTA ID at line {number}")
                record = header[0]
                ids.add(record)
                length = 0
            else:
                if record is None or not set(line) <= DNA:
                    raise ValueError(f"Invalid FASTA DNA sequence at line {number}")
                length += len(line)
                total += len(line)
    if record is None or length == 0:
        raise ValueError("FASTA contains no complete sequence record")
    return {"record_count": len(ids), "length_bp": total}


def read_fastq(handle):
    number = 0
    while True:
        header = handle.readline()
        if not header:
            return
        number += 1
        sequence = handle.readline().rstrip("\r\n")
        plus = handle.readline().rstrip("\r\n")
        quality = handle.readline().rstrip("\r\n")
        if not header.startswith("@") or not plus.startswith("+"):
            raise ValueError(f"Invalid four-line FASTQ record {number}")
        if not sequence or not set(sequence) <= DNA or len(sequence) != len(quality):
            raise ValueError(f"Invalid sequence/quality lengths in FASTQ record {number}")
        if any(not 33 <= ord(char) <= 126 for char in quality):
            raise ValueError(f"Invalid FASTQ quality at record {number}")
        parts = header[1:].strip().split()
        if not parts:
            raise ValueError(f"Empty FASTQ ID at record {number}")
        name = parts[0]
        mate = None
        if name.endswith(("/1", "/2")):
            mate = int(name[-1])
            name = name[:-2]
        if len(parts) > 1 and parts[1].startswith(("1:", "2:")):
            illumina_mate = int(parts[1][0])
            if mate is not None and mate != illumina_mate:
                raise ValueError(f"Conflicting mate labels in record {number}")
            mate = illumina_mate
        if not name:
            raise ValueError(f"Empty FASTQ ID at record {number}")
        yield name, mate


def check_paired_fastq(first, second):
    from itertools import zip_longest

    count = 0
    with text_file(first) as left, text_file(second) as right:
        for count, pair in enumerate(zip_longest(read_fastq(left), read_fastq(right)), 1):
            a, b = pair
            if a is None or b is None or a[0] != b[0]:
                raise ValueError(f"Unmatched paired FASTQ IDs/counts at record {count}")
            if a[1] not in {None, 1} or b[1] not in {None, 2}:
                raise ValueError(f"Wrong FASTQ mate orientation at record {count}")
    if count == 0:
        raise ValueError("Paired FASTQ files are empty")
    return {"read_pairs": count, "validation_scope": "all_records"}


def check_gfa(path):
    segments = set()
    zero_length_segments = set()
    links = []
    unicycler_tags = True
    total = 0
    with Path(path).open(encoding="ascii") as handle:
        for number, raw in enumerate(handle, 1):
            if not raw.strip() or raw.startswith("#"):
                continue
            fields = raw.rstrip("\r\n").split("\t")
            if fields[0] == "S":
                if len(fields) < 3 or not fields[1] or fields[1] == "NA" or fields[1] in segments:
                    raise ValueError(f"Invalid/duplicate GFA segment at line {number}")
                sequence = fields[2]
                if not set(sequence) <= DNA:
                    raise ValueError(f"GFA segment lacks explicit DNA sequence at line {number}")
                segments.add(fields[1])
                total += len(sequence)
                compatible = fields[1].isascii() and fields[1].isdigit() and len(fields) >= 5
                if compatible:
                    try:
                        compatible = (
                            fields[3] == f"LN:i:{len(sequence)}" and fields[4].startswith("dp:f:")
                            and math.isfinite(float(fields[4][5:])) and float(fields[4][5:]) > 0
                        )
                    except ValueError:
                        compatible = False
                # Unicycler can retain zero-length connectors with real links.
                # Accept only the explicit numeric LN:0/dp form; never invent
                # sequence, discard the connector or accept a '*' placeholder.
                if not sequence:
                    if not compatible or len(fields) != 5:
                        raise ValueError(f"Unsupported zero-length GFA connector at line {number}")
                    zero_length_segments.add(fields[1])
                unicycler_tags = unicycler_tags and compatible
            elif fields[0] == "L":
                if len(fields) < 6 or fields[2] not in {"+", "-"} or fields[4] not in {"+", "-"}:
                    raise ValueError(f"Malformed GFA link at line {number}")
                links.append((fields[1], fields[3], fields[5]))
    if not segments or total == 0:
        raise ValueError("GFA contains no sequence-bearing segments")
    if any(a not in segments or b not in segments for a, b, _ in links):
        raise ValueError("GFA link points to a missing segment")
    if any(overlap != "0M" for a, b, overlap in links
           if a in zero_length_segments or b in zero_length_segments):
        raise ValueError("Zero-length GFA connectors require 0M links")
    return {
        "segments": len(segments), "links": len(links), "length_bp": total,
        "zero_length_node_ids": sorted(zero_length_segments),
        "graph_adapter": "unicycler_candidate" if unicycler_tags else "unverified",
        "tool_compatibility_verified": False,
    }
