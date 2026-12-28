"""List the changes that Medaka made to an assembly, and mark large or clustered ones."""
import argparse
import csv
import re
import sys

# Changes with at most this many unchanged bases between them belong to the same region.
MAX_GAP = 100
# Alignments that are shorter are ignored, because they can be matches between repeats.
MIN_ALIGNMENT = 200
CS_OPERATION = re.compile(r"([:*+-])([0-9]+|[a-z]+)")
FIELDS = ("contig", "start", "end", "substitutions", "insertions", "deletions", "largest_indel_bp",
          "replaced_bp", "warning")


def read_fasta(path):
    sequences = {}
    with open(path) as handle:
        for line in handle:
            if line.startswith(">"):
                name = line[1:].split()[0]
                sequences[name] = []
            else:
                sequences[name].append(line.strip().upper())
    return {name: "".join(parts) for name, parts in sequences.items()}


def read_alignments(path):
    """Return the alignments between contigs of the same name as {contig: [(start, end, start, end, cs)]}.

    Positions are given in the draft first and in the polished contig second.
    """
    alignments = {}
    with open(path) as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if fields[0] != fields[5] or fields[4] != "+" or int(fields[10]) < MIN_ALIGNMENT:
                continue
            cs = next(tag[5:] for tag in fields[12:] if tag.startswith("cs:Z:"))
            alignments.setdefault(fields[0], []).append(
                (int(fields[7]), int(fields[8]), int(fields[2]), int(fields[3]), cs))
    return alignments


def collinear(alignments):
    """Keep the longest alignments that follow each other in both contigs."""
    kept = []
    for new in sorted(alignments, key=lambda item: item[0] - item[1]):
        if all((new[1] <= old[0] and new[3] <= old[2]) or (new[0] >= old[1] and new[2] >= old[3])
               for old in kept):
            kept.append(new)
    return sorted(kept)


def list_changes(alignments, draft_length, polished_length):
    """Yield (start, end, kind, size) in draft positions.

    Sequence between two alignments was replaced: the draft and polished versions differ too much
    to be aligned. The difference in length is the size of the insertion or deletion.
    """
    draft_end = polished_end = 0
    for start, end, polished_start, next_polished_end, cs in [
            *alignments, (draft_length, draft_length, polished_length, polished_length, "")]:
        replaced = max(start - draft_end, polished_start - polished_end)
        if replaced:
            difference = (polished_start - polished_end) - (start - draft_end)
            yield draft_end, start, "replaced", replaced
            if difference:
                yield draft_end, start, "insertion" if difference > 0 else "deletion", abs(difference)
        position = start
        for operation, value in CS_OPERATION.findall(cs):
            if operation == ":":
                position += int(value)
            elif operation == "*":
                yield position, position + 1, "substitution", 1
                position += 1
            elif operation == "+":
                yield position, position, "insertion", len(value)
            else:
                yield position, position + len(value), "deletion", len(value)
                position += len(value)
        draft_end, polished_end = end, next_polished_end


def group_changes(changes):
    regions = []
    for change in changes:
        if regions and change[0] - regions[-1][-1][1] <= MAX_GAP:
            regions[-1].append(change)
        else:
            regions.append([change])
    return regions


def summarize(contig, region, min_indel, min_changes):
    counts = {kind: sum(change[2] == kind for change in region)
              for kind in ("substitution", "insertion", "deletion")}
    largest = max((size for _, _, kind, size in region if kind in ("insertion", "deletion")), default=0)
    replaced = max((size for _, _, kind, size in region if kind == "replaced"), default=0)
    warning = (min_indel > 0 and max(largest, replaced) >= min_indel
               or min_changes > 0 and sum(counts.values()) >= min_changes)
    start = region[0][0] + 1
    end = max(start, *(change[1] for change in region))
    return dict(zip(FIELDS, (contig, start, end,
                             counts["substitution"], counts["insertion"], counts["deletion"],
                             largest, replaced, "yes" if warning else "no")))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--draft", required=True)
    parser.add_argument("--polished", required=True)
    parser.add_argument("--paf", required=True, help="Polished contigs aligned to the draft with minimap2 -c --cs")
    parser.add_argument("--min-indel", type=int, default=50, help="Warn from this length. 0 disables the warning")
    parser.add_argument("--min-changes", type=int, default=10, help="Warn from this number. 0 disables the warning")
    args = parser.parse_args()

    draft, polished = read_fasta(args.draft), read_fasta(args.polished)
    alignments = read_alignments(args.paf)
    writer = csv.DictWriter(sys.stdout, fieldnames=FIELDS, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    for contig, sequence in draft.items():
        if contig not in polished or polished[contig] == sequence:
            continue
        changes = list_changes(collinear(alignments.get(contig, [])), len(sequence), len(polished[contig]))
        for region in group_changes(changes):
            writer.writerow(summarize(contig, region, args.min_indel, args.min_changes))


if __name__ == "__main__":
    main()
