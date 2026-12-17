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

# Number of worker processes used for parallel counting
NUM_WORKERS = 4
BATCH_SIZE = 50000


def merge_counts(total, partial):
    
    # Reuse the first returned dictionary directly to avoid unnecessarily copying its contents into an empty dictionary.
    if not total:
        return partial
    
    # Add each k-mer's frequency to its existing global count. If the k-mer has not been observed before, start from zero.
    for kmer, count in partial.items():
        total[kmer] = total.get(kmer, 0) + count

    return total


def main():
    parser = argparse.ArgumentParser(
        description="Count overlapping DNA k-mers"
    )

    parser.add_argument("--input", required=True, type=Path)
    parser.add_argument("--k", required=True, type=int)
    args = parser.parse_args()

    if args.k < 1:
        parser.error("k must be positive")

    # Adjust batch size according to k.
    if args.k <= 11:
        batch_size = 100000
    elif args.k <= 13:
        batch_size = 10000
    else:
        batch_size = 5000

    # Global dictionary storing accumulated k-mer frequencies.
    counts = {}
    # Temporary list storing sequencing reads for the next task.
    batch = []

    # Create a pool of worker processes for parallel k-mer counting. Each worker independently processes an assigned batch of reads.
    with ProcessPoolExecutor(
        max_workers=NUM_WORKERS
    ) as executor:

        # Track submitted tasks whose results have not yet been collected.
        pending = set()

        # Read the compressed FASTQ file without loading the entire dataset into memory.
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

                # Add the current sequencing read to the batch.
                batch.append(seq)

                # Submit the batch to an available worker once it reaches the specified batch size.
                if len(batch) >= batch_size:

                    future = executor.submit(
                        count_kmers, batch, args.k
                    )
                    
                    # Track the submitted task and start a new batch.
                    pending.add(future)
                    batch = []

                    # Limit outstanding tasks to prevent too many intermediate dictionaries from occupying memory.
                    if len(pending) >= NUM_WORKERS:
                        
                        # Wait until at least one worker finishes, allowing other workers to continue counting.
                        done, pending = wait(
                            pending,
                            return_when=FIRST_COMPLETED
                        )

                        # Merge completed results into the global dictionary.
                        while done:

                            # Remove one completed task from the set.
                            future = done.pop()
                            counts = merge_counts(counts, future.result())

                            # Release the reference to the completed task so its intermediate result can be reclaimed.
                            del future

                header = handle.readline().strip()

        # Submit any remaining reads that did not form a complete batch.
        if batch:
            future = executor.submit(
                count_kmers, batch, args.k
            )
            pending.add(future)

        # Collect and merge all outstanding worker results after reaching the end of the input file.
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