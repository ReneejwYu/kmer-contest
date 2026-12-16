import argparse
import json
import sys
from pathlib import Path
import gzip

from concurrent.futures import (
    ProcessPoolExecutor,
    wait,
    FIRST_COMPLETED
)

from .counter import count_kmers


NUM_WORKERS = 4
BATCH_SIZE = 50000


def merge_counts(total, partial):

    if not total:
        return partial

    for kmer, count in partial.items():
        total[kmer] = total.get(kmer, 0) + count

    return total


def main():
    parser = argparse.ArgumentParser(
        description="Count overlapping DNA k-mers"
    )

    parser.add_argument("--input", required=True, type=Path)
    parser.add_argument("--k", required=True, type=int)
    parser.add_argument("--workers", type=int, default=NUM_WORKERS)
    parser.add_argument( "--batch-size",type=int)
    args = parser.parse_args()

    if args.k < 1:
        parser.error("k must be positive")

    if args.k <= 11:
        batch_size = 50000
    elif args.k <= 13:
        batch_size = 10000
    else:
        batch_size = 5000

    counts = {}
    batch = []

    with ProcessPoolExecutor(
        max_workers=NUM_WORKERS
    ) as executor:

        pending = set()

        with gzip.open(args.input, "rt") as handle:

            header = handle.readline()

            while header:

                seq = handle.readline().strip()
                handle.readline()
                handle.readline()

                if set(seq) - set("ACGTN"):
                    raise ValueError(
                        "input must contain uppercase "
                        "A/C/G/T, N, and whitespace only"
                    )

                batch.append(seq)

                if len(batch) >= batch_size:

                    future = executor.submit(
                        count_kmers, batch, args.k
                    )

                    pending.add(future)
                    batch = []

                    # Reduce outstanding tasks
                    if len(pending) >= NUM_WORKERS:

                        done, pending = wait(
                            pending,
                            return_when=FIRST_COMPLETED
                        )

                        # Release completed results sooner
                        while done:
                            future = done.pop()
                            counts = merge_counts(counts, future.result())
                            del future

                header = handle.readline().strip()

        if batch:
            future = executor.submit(
                count_kmers, batch, args.k
            )
            pending.add(future)

        while pending:

            done, pending = wait(
                pending,
                return_when=FIRST_COMPLETED
            )

            while done:
                future = done.pop()
                counts = merge_counts(counts, future.result())
                del future

    # Avoid creating one enormous JSON string
    json.dump(counts, sys.stdout)
    print()


if __name__ == "__main__":
    main()