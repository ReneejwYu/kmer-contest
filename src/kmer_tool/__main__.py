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


def merge_counts(total: dict[str, int],
                 partial: dict[str, int]) -> None:

    # Faster first merge
    if not total:
        total.update(partial)
        return

    get = total.get

    for kmer, count in partial.items():
        total[kmer] = get(kmer, 0) + count


def main():
    parser = argparse.ArgumentParser(
        description="Count overlapping DNA k-mers"
    )

    parser.add_argument("--input", required=True, type=Path)
    parser.add_argument("--k", required=True, type=int)

    args = parser.parse_args()

    if args.k < 1:
        parser.error("k must be positive")

    # Smaller batches for larger k
    batch_size = BATCH_SIZE if args.k <= 11 else 20000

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
                            merge_counts(counts, future.result())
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
                merge_counts(counts, future.result())
                del future

    # Avoid creating one enormous JSON string
    json.dump(counts, sys.stdout)
    print()


if __name__ == "__main__":
    main()