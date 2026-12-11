"""Standard interface. You will likely need to tweak this to develop your final application"""
import argparse
import json
from pathlib import Path
import gzip
import sys

from .counter import count_kmers


def main():
    parser = argparse.ArgumentParser(description="Count overlapping DNA k-mers")
    parser.add_argument("--input", required=True, type=Path)
    parser.add_argument("--k", required=True, type=int)
    args = parser.parse_args()
    if args.k < 1:
        parser.error("k must be positive")

    counts = {} # if you are using direct addressing, you'll want to change this to a list
    # Read fastq
    with gzip.open(args.input, "rt") as handle:
        # Read first line
        header = handle.readline().strip()

        # While there is more data to process
        while header:
            # first line is sequence, which we need
            seq = handle.readline().strip()
            # then skip a plus sign
            handle.readline()
            # then skip the scores
            handle.readline()

            if set(seq) - set("ACGTN"):
                exit("input must contain uppercase A/C/G/T, N, and whitespace only")

            print(f"ID: {header[1:]} | Length: {len(seq)}", file=sys.stderr)

            for kmer, count in count_kmers(seq, args.k).items():
                counts[kmer] = counts.get(kmer, 0) + count
            
            # read the next line
            header = handle.readline().strip()

    # You probably don't want to print them! Think about what we want to do with these counts.
    print(json.dumps(counts))


if __name__ == "__main__":
    main()
