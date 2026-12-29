#!/usr/bin/env python3
# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026, M. Abdel-Glil
# Part of autocycler-smk. It also runs on its own and needs only Python 3.8 or later.
"""Select the complete draft assemblies for Autocycler, and leave out the fragmented ones.

Run it after the assemblers and before "autocycler compress". A draft is complete when its longest
contig covers at least 80% of the genome size. For species with several large chromosomes, use
--chromosomes: with 2, the two longest contigs together must cover at least 90%. If fewer than two
drafts are complete, all drafts are used. The table on the standard output lists every draft and
whether it is used.
"""
import argparse
import csv
import fnmatch
import gzip
import re
import shutil
import sys
from pathlib import Path

MIN_COMPLETE_DRAFTS = 2
FIELDS = ("draft", "contigs", "total_bp", "longest_contig_bp", "chromosome_pct", "complete", "used")


def parse_arguments():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("drafts", nargs="+", type=Path, metavar="FASTA", help="draft assemblies of one genome")
    parser.add_argument("--genome_size", type=int, required=True, help="genome size in bp")
    parser.add_argument("--chromosomes", type=int, default=1,
                        help="number of large chromosomes of the species (default: 1)")
    parser.add_argument("--min_percent", type=float,
                        help="minimum length of the chromosomes, in %% of the genome size "
                             "(default: 80 for one chromosome, 90 for two or more)")
    parser.add_argument("--always_use", default="plassembler*", metavar="PATTERN",
                        help="names of drafts that contain only plasmids and are always used (default: plassembler*)")
    parser.add_argument("--out_dir", type=Path, help="copy the selected drafts to this new directory")
    parser.add_argument("--report_only", action="store_true", help="check the drafts, but use all of them")
    args = parser.parse_args()
    if args.genome_size < 1 or args.chromosomes < 1:
        parser.error("--genome_size and --chromosomes must be at least 1")
    if args.min_percent is None:
        args.min_percent = 80 if args.chromosomes == 1 else 90
    if not 0 <= args.min_percent <= 100:
        parser.error("--min_percent must be between 0 and 100")
    for draft in args.drafts:
        if not draft.is_file():
            parser.error(f"no such file: {draft}")
    if args.out_dir and args.out_dir.exists():
        parser.error(f"--out_dir already exists: {args.out_dir}")
    return args


def contig_lengths(path):
    """Return the contig lengths of a FASTA, longest first. Failed assemblies are empty files."""
    lengths = []
    with (gzip.open if path.suffix == ".gz" else open)(path, "rt") as handle:
        for line in handle:
            if line.startswith(">"):
                lengths.append(0)
            elif line.strip():
                lengths[-1] += len(line.strip())
    return sorted(lengths, reverse=True)


def main():
    args = parse_arguments()
    drafts = []
    for path in args.drafts:
        name = re.sub(r"\.(fasta|fna|fa)(\.gz)?$", "", path.name)
        lengths = contig_lengths(path)
        only_plasmids = fnmatch.fnmatch(name, args.always_use)
        chromosome_percent = 100 * sum(lengths[:args.chromosomes]) / args.genome_size
        complete = bool(lengths) and not only_plasmids and chromosome_percent >= args.min_percent
        drafts.append((path, name, lengths, chromosome_percent, only_plasmids, complete))

    complete_drafts = sum(complete for *_, complete in drafts)
    use_all = args.report_only or complete_drafts < MIN_COMPLETE_DRAFTS

    table = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    table.writerow(FIELDS)
    selected = []
    for path, name, lengths, chromosome_percent, only_plasmids, complete in drafts:
        used = bool(lengths) and (complete or only_plasmids or use_all)
        if used:
            selected.append(path)
        table.writerow((name, len(lengths), sum(lengths), lengths[0] if lengths else 0, f"{chromosome_percent:.1f}",
                        "NA" if only_plasmids else "yes" if complete else "no", "yes" if used else "no"))

    print(f"Complete drafts: {complete_drafts} of {len(drafts)}, drafts used: {len(selected)}", file=sys.stderr)
    if complete_drafts < MIN_COMPLETE_DRAFTS and not args.report_only:
        print(f"Fewer than {MIN_COMPLETE_DRAFTS} drafts are complete, so all drafts are used", file=sys.stderr)

    if args.out_dir:
        args.out_dir.mkdir(parents=True)
        for path in selected:
            shutil.copy(path, args.out_dir)


if __name__ == "__main__":
    main()
