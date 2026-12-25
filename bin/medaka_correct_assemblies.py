#!/usr/bin/env python3
"""Polish existing assemblies with the ONT reads listed in a sample CSV."""

import argparse
import fcntl
import gzip
import shlex
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import yaml

PROJECT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PROJECT / "workflow" / "scripts"))

from sample_sheet import load_samples


FASTA_SUFFIXES = (".fasta", ".fa", ".fna", ".fasta.gz", ".fa.gz", ".fna.gz")


def find_assembly(directory, sample):
    candidates = [directory / f"{sample}{suffix}" for suffix in FASTA_SUFFIXES]
    matches = [path for path in candidates if path.is_file()]
    if len(matches) != 1:
        found = ", ".join(path.name for path in matches) or "none"
        raise ValueError(f"Expected one FASTA named for {sample} in {directory}. Found {found}.")
    return matches[0]


def run_logged(command, log):
    print(shlex.join(command), file=log, flush=True)
    subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=True)


def needs_staging(path):
    # The pinned medaka_consensus shell script expands its input paths unquoted.
    return any(char.isspace() or char in "*?[" for char in str(path))


def polish_sample(sample, reads, args):
    log_path = args.outdir / "logs" / f"{sample}.log"
    destination = args.outdir / f"{sample}.fasta"
    with log_path.open("a", encoding="utf-8") as log:
        fcntl.flock(log, fcntl.LOCK_EX)
        if destination.exists():
            return "existing"
        draft = find_assembly(args.assemblies, sample)
        missing = [path for path in reads if not Path(path).is_file()]
        if missing:
            raise ValueError(f"Missing ONT FASTQ files: {', '.join(missing)}")
        work = Path(tempfile.mkdtemp(prefix="medaka-", dir=args.temp_dir))
        print(f"\nSample: {sample}\nDraft: {draft}\nModel: {args.model}\nWork directory: {work}",
              file=log, flush=True)

        # Stage a private copy so indexes created during polishing stay out of the assembly folder.
        staged_draft = work / "draft.fasta"
        open_draft = gzip.open if draft.name.endswith(".gz") else open
        with open_draft(draft, "rb") as source, staged_draft.open("wb") as target:
            shutil.copyfileobj(source, target)

        pixi = ["pixi", "run", "--manifest-path", str(PROJECT / "pixi.toml"), "--locked"]
        read_input = reads[0]
        if len(reads) > 1 or needs_staging(read_input):
            read_input = str(work / "reads.fastq.gz")
            run_logged(
                [*pixi, "seqkit", "rename", "--quiet", "-j", str(args.threads),
                 "-o", read_input, "--", *reads],
                log,
            )
        model = args.model
        model_path = Path(model).expanduser()
        if model_path.is_file():
            model_path = model_path.resolve()
            if needs_staging(model_path):
                suffix = ".tar.gz" if model_path.name.endswith(".tar.gz") else model_path.suffix
                staged_model = work / f"model{suffix}"
                shutil.copyfile(model_path, staged_model)
                model_path = staged_model
            model = str(model_path)

        medaka_out = work / "polished"
        run_logged(
            [*pixi, "-e", "medaka", "medaka_consensus",
             "-i", read_input, "-d", str(staged_draft), "-o", str(medaka_out),
             "-m", model, "-t", str(args.threads)],
            log,
        )
        consensus = medaka_out / "consensus.fasta"
        if not consensus.is_file() or consensus.stat().st_size == 0:
            raise ValueError(f"Medaka produced no consensus FASTA in {medaka_out}")

        # Publish only a complete FASTA, even when scratch is on a different filesystem.
        with tempfile.NamedTemporaryFile(dir=args.outdir, prefix=".medaka-", delete=False) as staged:
            with consensus.open("rb") as source:
                shutil.copyfileobj(source, staged)
        Path(staged.name).replace(destination)
        print(f"Polished assembly: {destination}", file=log, flush=True)
        return "success"


def main():
    with (PROJECT / "config" / "config.yaml").open() as handle:
        model = yaml.safe_load(handle)["polishing"]["medaka"]["model"]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--assemblies", type=Path, required=True, help="Folder of existing sample FASTAs")
    parser.add_argument("--samples", type=Path, required=True, help="CSV with sample and nanopore columns")
    parser.add_argument("--outdir", type=Path, required=True, help="Separate folder for polished FASTAs and logs")
    parser.add_argument("--sample", action="append", metavar="ID", help="Polish this sample only. Repeat for more.")
    parser.add_argument("--threads", type=int, default=8, help="CPU threads per sample (default: 8)")
    parser.add_argument("--model", default=model, help=f"Medaka model name or file (default: {model})")
    parser.add_argument("--temp-dir", type=Path, help="Retained working files (default: <outdir>/temp)")
    args = parser.parse_args()
    if args.threads < 1:
        parser.error("--threads must be positive")
    args.assemblies = args.assemblies.expanduser().resolve()
    args.outdir = args.outdir.expanduser().resolve()
    args.temp_dir = (args.temp_dir or args.outdir / "temp").expanduser().resolve()
    if not args.assemblies.is_dir():
        parser.error(f"Assembly folder does not exist: {args.assemblies}")
    if args.assemblies == args.outdir:
        parser.error("--outdir must be separate from --assemblies")
    if needs_staging(args.temp_dir):
        parser.error("Choose --temp-dir with no spaces or glob characters for medaka_consensus")
    try:
        samples = load_samples(args.samples.expanduser().resolve())
        selected = list(dict.fromkeys(args.sample)) if args.sample else list(samples)
        unknown = set(selected) - samples.keys()
        if unknown:
            parser.error(f"Sample IDs absent from the CSV: {', '.join(sorted(unknown))}")
        (args.outdir / "logs").mkdir(parents=True, exist_ok=True)
        args.temp_dir.mkdir(parents=True, exist_ok=True)
    except (OSError, ValueError) as error:
        parser.error(str(error))

    counts = {"success": 0, "existing": 0, "failed": 0}
    for index, sample in enumerate(selected, start=1):
        log_path = args.outdir / "logs" / f"{sample}.log"
        print(f"[{index}/{len(selected)}] {sample} | log {log_path}", flush=True)
        try:
            status = polish_sample(sample, samples[sample].reads, args)
        except (OSError, ValueError, subprocess.CalledProcessError) as error:
            status = "failed"
            print(f"{sample} failed: {error}", file=sys.stderr, flush=True)
        counts[status] += 1
        print(f"{sample} | {status}", flush=True)
    print(f"Polished {counts['success']}, already present {counts['existing']}, failed {counts['failed']}",
          flush=True)
    return 1 if counts["failed"] else 0


if __name__ == "__main__":
    sys.exit(main())
