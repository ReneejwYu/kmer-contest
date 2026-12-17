import argparse
import json
import sys
import gzip

from pathlib import Path
from concurrent.futures import ProcessPoolExecutor

from .counter import count_kmers, merge_counts


NUM_WORKERS = 4


def parallel_merge(dictionaries, executor):
    """Merge dictionaries using parallel tree reduction."""

    while len(dictionaries) > 1:

        futures = []
        remaining = []

        # Merge dictionaries in pairs
        for i in range(0, len(dictionaries) - 1, 2):

            future = executor.submit(
                merge_counts,
                dictionaries[i],
                dictionaries[i + 1]
            )

            futures.append(future)

        # Keep the last dictionary if the number is odd
        if len(dictionaries) % 2 == 1:
            remaining.append(dictionaries[-1])

        # Release references to submitted dictionaries
        dictionaries.clear()

        # Collect merged dictionaries
        for future in futures:
            remaining.append(future.result())

        dictionaries = remaining

    return dictionaries[0] if dictionaries else {}


def main():

    parser = argparse.ArgumentParser(
        description="Count overlapping DNA k-mers"
    )

    parser.add_argument("--input", required=True, type=Path)
    parser.add_argument("--k", required=True, type=int)

    args = parser.parse_args()

    if args.k < 1:
        parser.error("k must be positive")

    # Keep your existing adaptive batch sizes
    if args.k <= 11:
        batch_size = 100000
    elif args.k <= 13:
        batch_size = 10000
    else:
        batch_size = 5000

    counts = {}
    batch = []
    pending = []

    with ProcessPoolExecutor(
        max_workers=NUM_WORKERS
    ) as executor:

        with gzip.open(args.input, "rt") as handle:

            header = handle.readline()

            while header:

                seq = handle.readline().strip()

                handle.readline()
                handle.readline()

                if set(seq) - set("ACGTN"):
                    raise ValueError(
                        "Input must contain uppercase A/C/G/T/N"
                    )

                batch.append(seq)

                if len(batch) >= batch_size:

                    pending.append(
                        executor.submit(
                            count_kmers, batch, args.k
                        )
                    )

                    batch = []

                    # Collect four completed batches
                    if len(pending) >= NUM_WORKERS:

                        dictionaries = [
                            future.result()
                            for future in pending
                        ]

                        pending.clear()

                        # Parallel tree reduction
                        merged = parallel_merge(
                            dictionaries, executor
                        )

                        # Update global dictionary
                        counts = merge_counts(counts, merged)
                        del merged

                header = handle.readline()

        # Submit remaining reads
        if batch:
            pending.append(
                executor.submit(
                    count_kmers, batch, args.k
                )
            )

        # Merge remaining results
        if pending:

            dictionaries = [
                future.result()
                for future in pending
            ]

            pending.clear()

            merged = parallel_merge(
                dictionaries, executor
            )

            counts = merge_counts(counts, merged)

    json.dump(counts, sys.stdout)
    print()


if __name__ == "__main__":
    main()