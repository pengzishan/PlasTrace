"""Schema and safe serialization. These are project contracts, not tool outputs."""

import csv
import hashlib
import json
import math
from pathlib import Path
import re

SCHEMA = json.loads(Path(__file__).with_name("schema_v01.json").read_text(encoding="utf-8"))
SCHEMA_VERSION = SCHEMA["schema_version"]
ZERO_LENGTH_CONNECTOR_REASON = "unicycler_zero_length_connector_not_classified"


def valid_id(value):
    return (
        bool(value) and value != "NA" and len(value) <= 200 and value[0].isalnum()
        and all(char.isalnum() or char in "_.-" for char in value)
    )


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def can_transition(previous, current):
    return current in SCHEMA["stage_transitions"].get(previous, [])


def configuration_record(args):
    """Keep the exact parsed configuration and reject a changed source file."""
    record = getattr(args, "configuration", None)
    if record and record["file"]:
        origin = record["file"]
        if sha256(origin["path"]) != origin["sha256"]:
            raise ValueError("Configuration file changed during execution; use a fresh run")
    return record


def deserialize(value, datatype):
    """Read a standard cell and apply the same type checks as the writer."""
    if value is None:
        raise ValueError("Missing table cell")
    if value == "NA" and datatype.endswith("?"):
        return None
    base = datatype.removesuffix("?")
    if base == "bool":
        if value not in {"true", "false"}:
            raise ValueError("Expected true or false")
        result = value == "true"
    elif base == "int":
        if not re.fullmatch(r"-?[0-9]+", value):
            raise ValueError("Expected integer")
        result = int(value)
    elif base in {"float", "probability"}:
        result = float(value)
    elif base == "json":
        result = json.loads(value)
    else:
        result = value
    serialize(result, datatype)
    return result


def read_table(path, name, *, check_semantics=True):
    """Load a standard TSV; reject extra/missing cells, columns and duplicate keys."""
    definition = SCHEMA["tables"][name]
    columns = definition["columns"]
    rows, seen = [], set()
    with Path(path).open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t", strict=True)
        if reader.fieldnames != list(columns):
            raise ValueError(f"{name}: expected exact standard header {list(columns)}")
        for number, raw in enumerate(reader, 2):
            if None in raw:
                raise ValueError(f"{name}:{number}: extra cells")
            try:
                row = {key: deserialize(raw[key], kind) for key, kind in columns.items()}
                if check_semantics:
                    validate_semantics(name, row)
                key = tuple(row[column] for column in definition["primary_key"])
                if key in seen:
                    raise ValueError(f"duplicate key {key}")
                seen.add(key)
                rows.append(row)
            except (ValueError, TypeError) as error:
                raise ValueError(f"{name}:{number}: {error}") from error
    return rows


def serialize(value, datatype):
    optional = datatype.endswith("?")
    base = datatype.removesuffix("?")
    if value is None:
        if optional:
            return "NA"
        raise ValueError(f"Missing required {datatype}")
    if base == "bool":
        if type(value) is not bool:
            raise ValueError("Expected boolean")
        return "true" if value else "false"
    if base == "json":
        return json.dumps(value, ensure_ascii=False, sort_keys=True, separators=(",", ":"), allow_nan=False)
    if base == "int":
        if type(value) is not int:
            raise ValueError("Expected integer")
        return str(value)
    if base in {"float", "probability"}:
        if type(value) not in {int, float} or not math.isfinite(value):
            raise ValueError("Expected finite number")
        if base == "probability" and not 0 <= value <= 1:
            raise ValueError("Expected number between 0 and 1")
        return str(value)
    if not isinstance(value, str) or not value or any(c in value for c in "\t\r\n"):
        raise ValueError("Expected nonempty single-line string")
    if value == "NA":
        raise ValueError("NA is reserved for missing values; use None internally")
    if base == "sha256" and not re.fullmatch(r"[0-9a-f]{64}", value):
        raise ValueError("Invalid SHA256")
    choices = SCHEMA.get(base) if base in {"sample_status", "stage_status"} else SCHEMA["enums"].get(base)
    if choices is not None and value not in choices:
        raise ValueError(f"Unexpected {base}: {value}")
    return value


def write_table(path, name, rows):
    definition = SCHEMA["tables"][name]
    columns = definition["columns"]
    keys = set()
    with Path(path).open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(columns), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            if set(row) != set(columns):
                raise ValueError(f"{name}: missing or extra columns")
            encoded = {column: serialize(row[column], kind) for column, kind in columns.items()}
            validate_semantics(name, row)
            key = tuple(row[column] for column in definition["primary_key"])
            if key in keys:
                raise ValueError(f"{name}: duplicate key {key}")
            keys.add(key)
            writer.writerow(encoded)


def validate_semantics(name, row):
    if "sample_id" in row and not valid_id(row["sample_id"]):
        raise ValueError(f"{name}: invalid sample_id")
    for column in ("length", "length_bp", "contig_count", "cluster_size"):
        if column in row and (type(row[column]) is not int or row[column] <= 0):
            if (name == "predictions" and column == "length" and type(row[column]) is int
                    and row[column] == 0 and row.get("prediction") == "filtered"
                    and row.get("reason") == ZERO_LENGTH_CONNECTOR_REASON
                    and row.get("score_type") == "not_scored"
                    and row.get("classifier_record_id") is None):
                continue
            raise ValueError(f"{name}: {column} must be a positive integer")
    for column in ("size_bytes", "bin_count"):
        if column in row and row[column] is not None and (type(row[column]) is not int or row[column] < 0):
            raise ValueError(f"{name}: {column} must be a nonnegative integer")
    if name == "predictions":
        if row.get("reason") == ZERO_LENGTH_CONNECTOR_REASON and not (
            type(row.get("length")) is int and row["length"] == 0
            and row.get("prediction") == "filtered" and row.get("score_type") == "not_scored"
            and row.get("classifier_record_id") is None
        ):
            raise ValueError("Zero-length connector reason requires an unclassified, unscored length-0 structural node")
        if row["prediction"] in {"unclassified", "filtered", "not_reported"} and not row["reason"]:
            raise ValueError("Uncertain/filtered predictions require a reason")
        if row["prediction"] in {"filtered", "not_reported"} and any(
            row[column] is not None for column in ("score_chromosome", "score_plasmid", "prob_chromosome", "prob_plasmid")
        ):
            raise ValueError("Filtered/not-reported nodes cannot have invented scores")
        if row["score_type"] == "centrifuge_fraction_with_unclassified_override":
            if row["prob_chromosome"] is not None or row["prob_plasmid"] is not None:
                raise ValueError("Centrifuge fractions must not be serialized as probabilities")
            for column in ("score_chromosome", "score_plasmid"):
                if row[column] is not None and not 0 <= row[column] <= 1:
                    raise ValueError("Centrifuge fractions must be within 0..1")
    if name in {"edges", "distances"} and not row["bin_a"] < row["bin_b"]:
        raise ValueError("Normalized pairs must be ordered bin_a < bin_b; no self-pairs")
    if name == "clusters" and ((row["cluster_size"] == 1) != (row["cluster_type"] == "singleton")):
        raise ValueError("Cluster size and type disagree")
    if name == "samples" and row["status"] == "success_zero_bins" and row["bin_count"] != 0:
        raise ValueError("success_zero_bins requires a confirmed zero count")
    if name == "sample_selection" and row["included"] != (row["reason"] is None):
        raise ValueError("Excluded samples require a reason; included samples must have no exclusion reason")
    if name == "samples" and "capabilities" in row:
        capabilities = row["capabilities"]
        if not isinstance(capabilities, list) or any(value not in {"classify", "bin", "cluster", "matrix", "report"} for value in capabilities):
            raise ValueError("Unexpected capabilities")
        if len(capabilities) != len(set(capabilities)):
            raise ValueError("Duplicate capability")
    if name == "stage_status" and row["status"] == "success_zero_bins" and row["stage"] != "bin":
        raise ValueError("Only a validated bin stage can report success_zero_bins")
