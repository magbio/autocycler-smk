import csv
from dataclasses import dataclass
from pathlib import Path


FASTQ_SUFFIXES = (".fastq.gz", ".fq.gz", ".fastq", ".fq")


@dataclass(frozen=True)
class Sample:
    reads: tuple[str, ...]
    genome_size: int | None = None


def parse_genome_size(value):
    if value is None or value == "":
        return None
    if isinstance(value, str) and value.isdecimal():
        value = int(value)
    if type(value) is not int or value < 1:
        raise ValueError(f"Genome size must be a positive whole number of bases, got {value!r}")
    return value


def validate_sample_name(name):
    if not isinstance(name, str) or not name.strip() or name in {".", ".."} or Path(name).name != name:
        raise ValueError(f"Invalid sample name: {name!r}")


def resolve_reads(paths, directory, sample):
    reads = tuple(str((directory / Path(path).expanduser()).resolve()) for path in paths)
    if len(set(reads)) != len(reads):
        raise ValueError(f"Duplicate FASTQ paths for sample {sample!r}")
    return reads


def load_samples(sample_sheet):
    samples = {}
    with Path(sample_sheet).open(newline="") as table:
        rows = csv.DictReader(table)
        if not {"sample", "nanopore"} <= set(rows.fieldnames or ()):
            raise ValueError(f"{sample_sheet} must include sample and nanopore columns")
        additional_columns = [
            column for column in rows.fieldnames
            if column.startswith("nanopore_") and column.removeprefix("nanopore_").isdecimal()
        ]
        for row in rows:
            if row.get("data_type", "nanopore") not in {"nanopore", "hybrid"}:
                continue
            sample = (row.get("sample") or "").strip()
            reads = (row.get("nanopore") or "").strip()
            validate_sample_name(sample)
            if sample in samples or not reads:
                raise ValueError(f"Duplicate sample or missing FASTQ for {sample} in {sample_sheet}")
            additional_reads = [(row.get(column) or "").strip() for column in additional_columns]
            paths = [reads, *(path for path in additional_reads if path)]
            try:
                genome_size = parse_genome_size((row.get("genome_size") or "").strip())
            except ValueError as error:
                raise ValueError(f"{sample_sheet}, sample {sample}: {error}") from error
            samples[sample] = Sample(resolve_reads(paths, Path(sample_sheet).parent, sample), genome_size)
    if not samples:
        raise ValueError(f"No samples with ONT reads in {sample_sheet}")
    return samples


def write_sample_sheet(path, samples):
    read_count = max(len(sample.reads) for sample in samples.values())
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        read_columns = ["nanopore", *(f"nanopore_{index}" for index in range(2, read_count + 1))]
        writer.writerow(["sample", *read_columns, "genome_size"])
        for name, sample in samples.items():
            padding = [""] * (read_count - len(sample.reads))
            writer.writerow([name, *sample.reads, *padding, sample.genome_size])


def load_input_samples(inputs, sample_name=None):
    """Accept a sample CSV or one sample's FASTQ files."""
    paths = [Path(path).expanduser() for path in inputs]
    if not paths:
        raise ValueError("Provide a sample CSV or at least one FASTQ file")
    if len(paths) == 1 and not paths[0].name.lower().endswith(FASTQ_SUFFIXES):
        if sample_name is not None:
            raise ValueError("Use --sample-name only with direct FASTQ input. A CSV supplies its own sample names.")
        sample_sheet = paths[0].resolve()
        return sample_sheet, load_samples(sample_sheet)

    for path in paths:
        if not path.name.lower().endswith(FASTQ_SUFFIXES):
            raise ValueError(f"Expected a FASTQ file: {path}. Supply the CSV by itself for multiple samples.")
    if sample_name is None:
        first = paths[0].name
        suffix = next(suffix for suffix in FASTQ_SUFFIXES if first.lower().endswith(suffix))
        sample_name = first[:-len(suffix)]
    if isinstance(sample_name, str):
        sample_name = sample_name.strip()
    validate_sample_name(sample_name)
    return None, {sample_name: Sample(resolve_reads(paths, Path.cwd(), sample_name))}
