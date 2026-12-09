#!/usr/bin/env python3
"""Turn FasTAN tandem repeat calls into a trash-py style monomer table.

Usage:
    fastan_to_trash.py [options] GENOME.1ano GENOME.fa[.gz] OUTPUT.csv

GENOME.1ano must come from `FasTAN -mp` (mask + parse). It is read with
ONEview (from FASTGA), which must be on the PATH or given with --oneview.
FASTA headers are matched to FasTAN's scaffolds by their first word.

Options:
    --oneview PATH          ONEview binary (default: ONEview on the PATH)
    --adjacent-divergence   also report the edit distance between each unit
                            and the next, as a percentage (slower)
    --keep-overlaps         keep overlapping arrays that share a period

Each row is one repeat unit (monomer). FasTAN's parse (P record) gives the
cut points between units, so units carry their real lengths, indels included.
Only whole units between two cut points are written; partial units at the
ends of an array are left out. Arrays FasTAN did not parse (it skips some
near-tandem calls) are skipped and counted.

The trash-py columns come first (seqID, arrayID, start, end, strand, score,
eval, width, class, score_template, sequence; 1-based inclusive start/end).
FasTAN does not report strand, e-values or templates, so strand is "+", and
eval and score_template are -1. score is 100 minus FasTAN's array divergence.
class is <period>_<rank>, ranking periods by the bp they cover. Three extra
columns follow: array_divergence_pct, adjacent_divergence_pct and
boundary_method.

FasTAN looks for each next cut within unit +/- ceil((unit - 1) / 3). A few
parses contain cut points outside that window (non-monotonic offsets); those
intervals are dropped rather than written out as huge monomers.
"""

import collections
import csv
import gzip
import bisect
import subprocess
import sys
from dataclasses import dataclass


STANDARD_FIELDS = [
    "seqID",
    "arrayID",
    "start",
    "end",
    "strand",
    "score",
    "eval",
    "width",
    "class",
    "score_template",
    "sequence",
]
EXTRA_FIELDS = [
    "array_divergence_pct",
    "adjacent_divergence_pct",
    "boundary_method",
]


@dataclass
class Array:
    seq_id: str
    start: int
    end: int
    period: int
    array_divergence: int
    strand: str
    array_id: int
    cuts: list[int]


def read_arrays(path, oneview="ONEview"):
    """Read FasTAN masks (M/L/X/P records) from a .1ano via ONEview.

    M records are in scaffold coordinates; the scaffold index refers to the
    S records of the embedded GDB skeleton, in order. P offsets are from the
    start of the mask. Strand is not recorded by FasTAN.
    """
    try:
        view = subprocess.run([oneview, "-h", path], check=True,
                              capture_output=True, text=True).stdout
    except FileNotFoundError:
        sys.exit(f"ONEview not found ({oneview}): it is built with FASTGA; "
                 "put it on the PATH or pass --oneview")
    except subprocess.CalledProcessError as error:
        sys.exit(f"ONEview failed on {path}:\n{error.stderr}")
    names, arrays, current = [], [], None
    for line in view.splitlines():
        fields = line.split()
        if not fields:
            continue
        kind = fields[0]
        if kind == "S":
            # S <length> <name ...>: keep the first word, as FASTA tools do
            names.append(fields[2] if len(fields) > 2 else "")
        elif kind == "M":
            scaffold, start, end = map(int, fields[1:4])
            current = Array(seq_id=names[scaffold], start=start, end=end, period=0,
                            array_divergence=0, strand="+",
                            array_id=len(arrays) + 1, cuts=[])
            arrays.append(current)
        elif current is None:
            continue
        elif kind == "L":
            current.period = int(fields[-1])
        elif kind == "X":
            current.array_divergence = int(fields[1])
        elif kind == "P":
            current.cuts = [current.start + int(v) for v in fields[2:]]
    return [a for a in arrays if a.period >= 1 and a.end > a.start]


def fasta_records(path):
    if path == "-":
        source = sys.stdin
        close_source = False
    else:
        opener = gzip.open if path.endswith((".gz", ".bgz")) else open
        source = opener(path, "rt")
        close_source = True
    try:
        name, parts = None, []
        for line in source:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(parts)
                name, parts = line[1:].split()[0], []
            else:
                parts.append(line.strip())
        if name is not None:
            yield name, "".join(parts)
    finally:
        if close_source:
            source.close()


def edit_distance(pattern, text):
    """Return exact Levenshtein distance using Myers' bit-vector algorithm."""
    if not pattern:
        return len(text)
    if not text:
        return len(pattern)
    if len(pattern) > len(text):
        pattern, text = text, pattern

    equality = {}
    for index, base in enumerate(pattern):
        equality[base] = equality.get(base, 0) | (1 << index)

    positive = ~0
    negative = 0
    score = len(pattern)
    last = 1 << (len(pattern) - 1)
    for base in text:
        matches = equality.get(base, 0)
        xv = matches | negative
        xh = (((matches & positive) + positive) ^ positive) | matches
        ph = negative | ~(xh | positive)
        mh = positive & xh
        if ph & last:
            score += 1
        elif mh & last:
            score -= 1
        ph = (ph << 1) | 1
        mh <<= 1
        positive = mh | ~(xv | ph)
        negative = ph & xv
    return score


def adjacent_divergences(sequences):
    """Compare unit i to i+1; use the same pair for the final unit."""
    if len(sequences) < 2:
        return [None] * len(sequences)
    values = []
    for left, right in zip(sequences, sequences[1:]):
        distance = edit_distance(left.upper(), right.upper())
        values.append(100.0 * distance / max(len(left), len(right)))
    values.append(values[-1])
    return values


def period_families(arrays):
    coverage = collections.Counter()
    for array in arrays:
        coverage[array.period] += sum(
            right - left for left, right in plausible_bounds(array.cuts, array.period)
        )
    order = sorted(coverage, key=lambda period: (-coverage[period], period))
    return {period: rank for rank, period in enumerate(order, start=1)}


def plausible_bounds(cuts, period):
    """Return increasing P-cut pairs within FasTAN's own width search window."""
    variation = (period - 2) // 3 + 1
    minimum = max(1, period - variation)
    maximum = period + variation
    return [
        (left, right)
        for left, right in zip(cuts, cuts[1:])
        if minimum <= right - left <= maximum
    ]


def partition_span(array):
    bounds = plausible_bounds(array.cuts, array.period)
    if not bounds:
        return None
    return bounds[0][0], bounds[-1][1], sum(right - left for left, right in bounds)


def resolve_same_period_overlaps(arrays):
    """Select maximum-coverage non-overlapping arrays per sequence and period."""
    grouped = collections.defaultdict(list)
    without_partition = []
    for array in arrays:
        span = partition_span(array)
        if span is None:
            without_partition.append(array)
        else:
            grouped[(array.seq_id, array.period)].append((array, span))

    selected = []
    for candidates in grouped.values():
        candidates.sort(
            key=lambda item: (
                item[1][1],
                item[1][0],
                item[0].array_divergence,
                item[0].array_id,
            )
        )
        ends = [span[1] for _, span in candidates]
        previous = [
            bisect.bisect_right(ends, span[0], hi=index) - 1
            for index, (_, span) in enumerate(candidates)
        ]

        # Score is retained P-bounded bp, then lower total divergence, then
        # fewer calls. The final tuple of IDs makes ties deterministic.
        scores = [(0, 0, 0, ())]
        choices = [False] * len(candidates)
        for index, (array, span) in enumerate(candidates):
            base = scores[previous[index] + 1]
            take = (
                base[0] + span[2],
                base[1] - array.array_divergence,
                base[2] - 1,
                base[3] + (array.array_id,),
            )
            skip = scores[index]
            if take > skip:
                scores.append(take)
                choices[index] = True
            else:
                scores.append(skip)

        index = len(candidates) - 1
        while index >= 0:
            if choices[index] and scores[index + 1] != scores[index]:
                selected.append(candidates[index][0])
                index = previous[index]
            else:
                index -= 1

    selected.extend(without_partition)
    selected.sort(key=lambda array: array.array_id)
    return selected


def main():
    import argparse
    parser = argparse.ArgumentParser(
        description="FasTAN .1ano -> trash-py style monomer CSV",
        usage="%(prog)s [options] GENOME.1ano GENOME.fa[.gz] OUTPUT.csv")
    parser.add_argument("ano")
    parser.add_argument("fasta")
    parser.add_argument("output")
    parser.add_argument("--oneview", default="ONEview")
    parser.add_argument("--adjacent-divergence", action="store_true")
    parser.add_argument("--keep-overlaps", action="store_true")
    args = parser.parse_args()
    output = args.output
    calculate_adjacent = args.adjacent_divergence
    arrays = read_arrays(args.ano, args.oneview)
    input_array_count = len(arrays)
    if not args.keep_overlaps:
        arrays = resolve_same_period_overlaps(arrays)
    families = period_families(arrays)
    by_sequence = collections.defaultdict(list)
    for array in arrays:
        by_sequence[array.seq_id].append(array)

    emitted_arrays = monomers = skipped_without_parse = 0
    with open(output, "w", newline="") as destination:
        writer = csv.DictWriter(
            destination,
            fieldnames=STANDARD_FIELDS + EXTRA_FIELDS,
            quoting=csv.QUOTE_NONNUMERIC,
        )
        writer.writeheader()
        for seq_id, reference in fasta_records(args.fasta):
            for array in sorted(
                by_sequence.get(seq_id, []), key=lambda item: (item.start, item.end)
            ):
                valid_cuts = [
                    cut for cut in array.cuts if 0 <= cut <= len(reference)
                ]
                if len(valid_cuts) < 2:
                    skipped_without_parse += 1
                    continue
                bounds = plausible_bounds(valid_cuts, array.period)
                units = [reference[left:right].lower() for left, right in bounds]
                if not units:
                    skipped_without_parse += 1
                    continue
                divergences = (
                    adjacent_divergences(units)
                    if calculate_adjacent
                    else [None] * len(units)
                )
                class_name = f"{array.period}_{families[array.period]}"
                emitted_arrays += 1
                for (left, right), unit, divergence in zip(
                    bounds, units, divergences
                ):
                    # FasTAN X is an integer percent divergence for the
                    # first-wave array alignment. Its complement is a useful
                    # non-placeholder score available at no conversion cost.
                    similarity = 100.0 - array.array_divergence
                    writer.writerow(
                        {
                            "seqID": seq_id,
                            "arrayID": array.array_id,
                            "start": left + 1,
                            "end": right,
                            "strand": array.strand,
                            "score": f"{similarity:.3f}",
                            "eval": -1,
                            "width": right - left,
                            "class": class_name,
                            "score_template": -1,
                            "sequence": unit,
                            "array_divergence_pct": array.array_divergence,
                            "adjacent_divergence_pct": (
                                "" if divergence is None else f"{divergence:.3f}"
                            ),
                            "boundary_method": "fastan_P",
                        }
                    )
                    monomers += 1

    print(
        f"{emitted_arrays} partitioned arrays -> {monomers} internal monomers; "
        f"{skipped_without_parse} arrays skipped without >=2 P cuts; "
        f"{input_array_count - len(arrays)} same-period overlapping arrays removed "
        f"-> {output}"
    )


if __name__ == "__main__":
    main()
