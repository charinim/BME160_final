#!/usr/bin/env python3
"""
calculate_summary_stats_v3.py

Assignment version – complete, self-contained script.

What this script does
=====================
Given one or more Oxford Nanopore Dorado *sequencing summary* files
(TSV, plain or gzipped), it computes:

Per-file metrics
----------------
* total_reads                – number of reads
* total_bases               – sum of sequence_length_template
* read_N50                  – N50 of read lengths (in bases)
* Gb                        – total_bases / 1e9
* coverage                  – total_bases / genome_size (genome_size given in Gb)
* coverage_100kb_plus       – coverage contributed by reads >= 100,000 bp
* coverage_200kb_plus       – same for >= 200,000 bp
* coverage_300kb_plus
* coverage_400kb_plus
* coverage_500kb_plus
* coverage_1Mb_plus         – coverage from reads >= 1,000,000 bp
* whales                    – number of reads >= 1,000,000 bp
* q20_cov / q25_cov / q30_cov (if mean_qscore_template column is present)

It can operate in two modes:

1. **File mode** – pass file paths on the command line.
2. **Directory mode** – pass --dir <pattern> and it will recursively
   find files starting with "sequencing_summary" or ending
   with "_summary.txt.gz".

It always prints a CSV table to stdout; you can redirect this to a file.

Example usage
-------------
# Human genome (~3.3 Gb) on a single summary file
python calculate_summary_stats_v3.py --size 3.3 sequencing_summary.txt > stats.csv

# Many samples, recursively under runs/
python calculate_summary_stats_v3.py --size 3.3 --dir runs --shortname yes --append fast > all_runs_fast.csv
"""

from __future__ import annotations
import argparse
import csv
import gzip
import glob
import os
import sys
from typing import Dict, Iterable, List, Optional, Tuple


# ----------------------------
# Utility helpers
# ----------------------------

def open_maybe_gzip(path: str):
    """Open plain text or .gz transparently in text mode."""
    if path.endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path, "rt")


def calc_n50(lengths: List[int]) -> int:
    """Compute N50 from a list of read lengths (in bases)."""
    if not lengths:
        return 0
    total = sum(lengths)
    # sort descending
    lengths_sorted = sorted(lengths, reverse=True)
    running = 0
    for L in lengths_sorted:
        running += L
        if running >= total / 2.0:
            return L
    return 0


def transform_file_field(path_str: str, shortname: bool) -> str:
    """
    Apply the 'shortname' behavior from the assignment:

    * If shortname is False: return the original string.
    * If shortname is True:
        - If path_str contains commas (aggregated mode), treat it as a list of paths
          and shorten each one.
        - Otherwise, shorten a single path.

    "Shortening" a path:
      - Split on "/" and, if there are >= 2 parts, return "parts[-2]/parts[-1]"
        (i.e., directory/sample, which is usually what you want).
      - Otherwise return the original path_str.
    """
    if not shortname:
        return path_str

    def _short_one(p: str) -> str:
        parts = p.split("/")
        if len(parts) >= 2:
            return "/".join(parts[-2:])
        return p

    if "," in path_str:
        return ",".join(_short_one(p) for p in path_str.split(","))
    else:
        return _short_one(path_str)


def genome_bases_from_gb(genome_size_gb: float) -> float:
    """Convert genome size from Gb to bases."""
    return genome_size_gb * 1e9


# ----------------------------
# Core parsing + metrics
# ----------------------------

def parse_summary_file(path: str) -> Tuple[List[int], List[float], List[str]]:
    """
    Parse a Dorado sequencing summary file.

    Returns:
        lengths  – list of read lengths (ints)
        qscores  – list of per-read mean Q scores (floats); empty if column missing
        fnames   – list of per-read filename fields (str); used for flowcell_id extraction
    """
    lengths: List[int] = []
    qscores: List[float] = []
    fnames: List[str] = []

    with open_maybe_gzip(path) as fh:
        header_line = fh.readline()
        if not header_line:
            raise ValueError(f"{path}: empty file")

        header = header_line.strip().split()
        # Try to locate the columns we care about
        try:
            len_idx = header.index("sequence_length_template")
        except ValueError:
            raise ValueError(f"{path}: 'sequence_length_template' column not found in header")

        q_idx: Optional[int] = None
        for cand in ("mean_qscore_template", "mean_qscore"):
            if cand in header:
                q_idx = header.index(cand)
                break

        fname_idx: Optional[int] = None
        for cand in ("filename_pod5", "filename"):
            if cand in header:
                fname_idx = header.index(cand)
                break

        for line in fh:
            if not line.strip():
                continue
            fields = line.rstrip("\n").split()
            # Some lines may be malformed; skip them defensively.
            if len(fields) <= len_idx:
                continue
            try:
                L = int(fields[len_idx])
            except ValueError:
                continue
            lengths.append(L)

            if q_idx is not None and len(fields) > q_idx:
                try:
                    qscores.append(float(fields[q_idx]))
                except ValueError:
                    qscores.append(float("nan"))
            else:
                # Keep qscores list aligned with lengths
                qscores.append(float("nan"))

            if fname_idx is not None and len(fields) > fname_idx:
                fnames.append(fields[fname_idx])
            else:
                fnames.append("NA")

    return lengths, qscores, fnames


def extract_flowcell_id(fnames: List[str]) -> str:
    """
    Heuristic to derive a 'flowcell_id' from filename fields.

    Dorado usually stores something like:
      FLO-MIN123_ABC123/0/0.pod5
    We take the first token before "_" as the flowcell, e.g. "FLO-MIN123".

    If multiple flowcells occur, we join unique IDs with ";".
    """
    ids = set()
    for f in fnames:
        if not f or f == "NA":
            continue
        # take basename first
        base = os.path.basename(f)
        # now take token before first "_"
        token = base.split("_")[0]
        ids.add(token)
    if not ids:
        return "NA"
    if len(ids) == 1:
        return next(iter(ids))
    return ";".join(sorted(ids))


def compute_metrics_for_lengths(
    lengths: List[int],
    qscores: List[float],
    genome_size_gb: float
) -> Dict[str, float]:
    """
    Given a list of lengths and matching qscores, compute all metrics.
    """
    stats: Dict[str, float] = {}

    total_bases = float(sum(lengths))
    total_reads = len(lengths)
    genome_bases = genome_bases_from_gb(genome_size_gb)

    stats["total_reads"] = total_reads
    stats["total_bases"] = total_bases

    n50 = calc_n50(lengths)
    stats["read_N50"] = n50

    # basic coverage
    gb = total_bases / 1e9
    stats["Gb"] = round(gb, 3)
    stats["coverage"] = round(total_bases / genome_bases, 3) if genome_bases > 0 else 0.0

    # long-read coverage thresholds
    thresholds = [100_000, 200_000, 300_000, 400_000, 500_000, 1_000_000]
    cov_labels = [
        "coverage_100kb_plus",
        "coverage_200kb_plus",
        "coverage_300kb_plus",
        "coverage_400kb_plus",
        "coverage_500kb_plus",
        "coverage_1Mb_plus",
    ]

    for thr, label in zip(thresholds, cov_labels):
        bases = sum(L for L in lengths if L >= thr)
        stats[label] = round(bases / genome_bases, 3) if genome_bases > 0 else 0.0

    # whales: reads >= 1 Mb
    stats["whales"] = sum(1 for L in lengths if L >= 1_000_000)

    # Q-score coverage bins (if qscores present)
    # We'll compute coverage from reads with Q >=20, >=25, >=30
    if any(not (q != q) for q in qscores):  # a bit hacky, but checks if we have any non-NaN
        for thr, label in [(20.0, "q20_cov"), (25.0, "q25_cov"), (30.0, "q30_cov")]:
            bases = sum(L for L, q in zip(lengths, qscores) if q >= thr and not (q != q))
            stats[label] = round(bases / genome_bases, 3) if genome_bases > 0 else 0.0
    else:
        stats["q20_cov"] = ""
        stats["q25_cov"] = ""
        stats["q30_cov"] = ""

    return stats


def process_single_file(path: str, genome_size_gb: float) -> Dict[str, object]:
    """
    High-level wrapper: parse a single summary file and compute metrics.
    """
    lengths, qscores, fnames = parse_summary_file(path)
    if not lengths:
        raise ValueError(f"{path}: no valid length records")

    flowcell_id = extract_flowcell_id(fnames)
    metrics = compute_metrics_for_lengths(lengths, qscores, genome_size_gb)

    result: Dict[str, object] = {}
    result["File"] = path
    result["flowcell_id"] = flowcell_id
    result.update(metrics)
    return result


def aggregate_over_files(paths: Iterable[str], genome_size_gb: float) -> Dict[str, object]:
    """
    Combine reads from multiple summary files and compute a single set of metrics.
    """
    all_lengths: List[int] = []
    all_qs: List[float] = []
    all_fnames: List[str] = []

    for p in paths:
        lengths, qscores, fnames = parse_summary_file(p)
        all_lengths.extend(lengths)
        all_qs.extend(qscores)
        all_fnames.extend(fnames)

    if not all_lengths:
        raise ValueError("aggregate_over_files: no valid reads across input files")

    flowcell_id = extract_flowcell_id(all_fnames)
    metrics = compute_metrics_for_lengths(all_lengths, all_qs, genome_size_gb)

    result: Dict[str, object] = {}
    result["File"] = ",".join(paths)
    result["flowcell_id"] = flowcell_id
    result.update(metrics)
    return result


# ----------------------------
# Command-line interface
# ----------------------------

def build_arg_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        description="Compute coverage and long-read statistics from Dorado sequencing summary files."
    )
    p.add_argument(
        "--size",
        type=float,
        required=True,
        help="Genome size in gigabases (e.g. 3.3 for human).",
    )
    p.add_argument(
        "--dir",
        dest="directory",
        default=None,
        help="Directory or glob pattern to search recursively for summary files.",
    )
    p.add_argument(
        "--shortname",
        choices=["yes", "no"],
        default="yes",
        help="If 'yes' (default), shorten the 'File' field to directory/sample; if 'no', keep full path.",
    )
    p.add_argument(
        "--append",
        dest="append_str",
        default="fast",
        help="String to append to File label (e.g. fast / hac). Use with --no-append to disable.",
    )
    p.add_argument(
        "--no-append",
        dest="no_append",
        action="store_true",
        help="If set, do not append anything to File label.",
    )
    p.add_argument(
        "files",
        nargs="*",
        help="Sequencing summary files (TSV or TSV.GZ). Ignored if --dir is used.",
    )
    return p


def find_summary_files(root_pattern: str) -> List[str]:
    """
    Recursively find summary files under directories matching root_pattern.

    We look for:
      * any file starting with 'sequencing_summary'
      * any file ending with '_summary.txt.gz'
    """
    result: List[str] = []
    dirs = glob.glob(root_pattern)
    for d in dirs:
        if not os.path.isdir(d):
            continue
        for path in glob.glob(os.path.join(d, "**", "sequencing_summary*"), recursive=True):
            if os.path.isfile(path):
                result.append(path)
        for path in glob.glob(os.path.join(d, "**", "*_summary.txt.gz"), recursive=True):
            if os.path.isfile(path):
                result.append(path)
    # remove duplicates while preserving order
    seen = set()
    uniq: List[str] = []
    for p in result:
        if p not in seen:
            uniq.append(p)
            seen.add(p)
    return uniq


def main(argv: Optional[List[str]] = None) -> None:
    parser = build_arg_parser()
    args = parser.parse_args(argv)

    genome_size_gb: float = args.size
    shortname_flag = args.shortname == "yes"
    append_str: Optional[str] = None if args.no_append else args.append_str

    # Build list of (mode, files)
    if args.directory:
        files = find_summary_files(args.directory)
        if not files:
            sys.stderr.write(f"No summary files found under pattern '{args.directory}'.\n")
            sys.exit(1)
    else:
        files = args.files

    if not files:
        parser.print_help()
        sys.exit(1)

    # Define output columns (header)
    header = [
        "File",
        "flowcell_id",
        "total_reads",
        "total_bases",
        "read_N50",
        "Gb",
        "coverage",
        "coverage_100kb_plus",
        "coverage_200kb_plus",
        "coverage_300kb_plus",
        "coverage_400kb_plus",
        "coverage_500kb_plus",
        "coverage_1Mb_plus",
        "whales",
        "q20_cov",
        "q25_cov",
        "q30_cov",
    ]

    writer = csv.writer(sys.stdout)
    writer.writerow(header)

    # Per-file rows
    for path in files:
        try:
            stats = process_single_file(path, genome_size_gb)
        except Exception as e:
            sys.stderr.write(f"WARNING: skipping {path}: {e}\n")
            continue

        # Transform File label
        stats["File"] = transform_file_field(stats["File"], shortname_flag)
        if append_str:
            stats["File"] = f"{stats['File']}_{append_str}"

        row = [stats.get(col, "") for col in header]
        writer.writerow(row)

    # Aggregated across all files (optional but useful for the assignment)
    if len(files) > 1:
        try:
            agg = aggregate_over_files(files, genome_size_gb)
            agg["File"] = transform_file_field("ALL_FILES", shortname_flag)
            if append_str:
                agg["File"] = f"{agg['File']}_{append_str}"
            row = [agg.get(col, "") for col in header]
            writer.writerow(row)
        except Exception as e:
            sys.stderr.write(f"WARNING: could not compute aggregate over all files: {e}\n")


if __name__ == "__main__":
    main()
