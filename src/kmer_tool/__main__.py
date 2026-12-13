"""Standard interface for k-mer counting."""

import argparse
import json
from pathlib import Path
import gzip

from concurrent.futures import ProcessPoolExecutor, wait, FIRST_COMPLETED

from .counter import count_kmers


def get_config(k):
    """Choose processing configuration based on k."""
    if k <= 11:
        return 4, 100000
    else:
        return 1, 5000


def merge_counts(total: dict[str, int], partial: dict[str, int]) -> None:
    """Add a batch's partial counts to the total counts."""
    for kmer, count in partial.items():
        total[kmer] = total.get(kmer, 0) + count


def read_batches(input_file: Path, batch_size: int):
    """Read FASTQ sequences and yield batches."""
    batch = []

    with gzip.open(input_file, "rt") as handle:
        header = handle.readline()

        while header:
            seq = handle.readline().strip()

            # Skip the plus line and quality scores.
            handle.readline()
            handle.readline()

            if set(seq) - set("ACGTN"):
                raise ValueError(
                    "input must contain uppercase A/C/G/T, N, and whitespace only"
                )

            batch.append(seq)

            if len(batch) >= batch_size:
                yield batch
                batch = []

            header = handle.readline()

    # Yield any remaining sequences.
    if batch:
        yield batch


def main():
    parser = argparse.ArgumentParser(
        description="Count overlapping DNA k-mers"
    )
    parser.add_argument("--input", required=True, type=Path)
    parser.add_argument("--k", required=True, type=int)

    args = parser.parse_args()

    if args.k < 1:
        parser.error("k must be positive")

    NUM_WORKERS, BATCH_SIZE = get_config(args.k)

    counts = {}

    if args.k <= 11:
        # Parallel processing for smaller k.
        with ProcessPoolExecutor(max_workers=NUM_WORKERS) as executor:
            pending = set()

            for batch in read_batches(args.input, BATCH_SIZE):
                future = executor.submit(count_kmers, batch, args.k)
                pending.add(future)

                # Limit outstanding tasks to avoid excessive memory use.
                if len(pending) >= NUM_WORKERS * 2:
                    done, pending = wait(
                        pending, return_when=FIRST_COMPLETED
                    )

                    for future in done:
                        merge_counts(counts, future.result())

            # Collect remaining worker results.
            while pending:
                done, pending = wait(
                    pending, return_when=FIRST_COMPLETED
                )

                for future in done:
                    merge_counts(counts, future.result())

    else:
        # Sequential processing for larger k.
        for batch in read_batches(args.input, BATCH_SIZE):
            partial_counts = count_kmers(batch, args.k)
            merge_counts(counts, partial_counts)

    print(json.dumps(counts))


if __name__ == "__main__":
    main()
