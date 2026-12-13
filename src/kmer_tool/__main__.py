"""Standard interface. You will likely need to tweak this to develop your final application"""
import argparse
import json
from pathlib import Path
import gzip

#things needed for parallel programming
from concurrent.futures import ProcessPoolExecutor, wait, FIRST_COMPLETED

from .counter import count_kmers

# Setting
def get_config(k):
    if k <= 11:
        return 4, 100000
    elif k <= 16:
        return 4, 5000
    else:
        return 2, 5000


#Add a worker's partial counts to the total counts.
def merge_counts(total: dict[str, int], partial: dict[str, int]) -> None:
    for kmer, count in partial.items():
        total[kmer] = total.get(kmer, 0) + count

def main():
    parser = argparse.ArgumentParser(description="Count overlapping DNA k-mers")
    parser.add_argument("--input", required=True, type=Path)
    parser.add_argument("--k", required=True, type=int)
    
    args = parser.parse_args()
    if args.k < 1:
        parser.error("k must be positive")

    NUM_WORKERS, BATCH_SIZE = get_config(args.k)

    counts = {} # if you are using direct addressing, you'll want to change this to a list
    batch = []

    # Parallel k-mer counting
    with ProcessPoolExecutor(max_workers=NUM_WORKERS) as executor:
        
        # empty set to track submitted tasks but whose results haven't yet been collected
        pending = set()

        # Read the FASTQ file
        with gzip.open(args.input, "rt") as handle:
            # Read first line
            header = handle.readline()

            # While there is more data to process
            while header:
                # first line is sequence, which we need
                seq = handle.readline().strip()
                # then skip a plus sign
                handle.readline()
                # then skip the scores
                handle.readline()

                if set(seq) - set("ACGTN"):
                    raise ValueError(
                        "input must contain uppercase A/C/G/T, N, and whitespace only"
                    )

                batch.append(seq)

                # Submit a batch when it reaches the fixed batch size.
                if len(batch) >= BATCH_SIZE:
                    future = executor.submit(count_kmers, batch, args.k)
                    pending.add(future)
                    batch = []

                    # Limit outstanding tasks to avoid excessive memory use.
                    if len(pending) >= NUM_WORKERS * 2:
                        done, pending = wait(pending, return_when=FIRST_COMPLETED)

                        for future in done:
                            merge_counts(counts, future.result())
                
                header = handle.readline().strip()

        # Submit any remaining reads.
        if batch:
            future = executor.submit(count_kmers, batch, args.k)
            pending.add(future)

        # Collect all remaining worker results.
        while pending:
            done, pending = wait(pending,return_when=FIRST_COMPLETED)

            for future in done:
                merge_counts(counts, future.result())

    print(json.dumps(counts))



if __name__ == "__main__":
    main()