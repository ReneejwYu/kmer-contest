from collections import Counter

BASE_MAP = {"A": 0, "C": 1, "G": 2, "T": 3}
INT_TO_BASE = "ACGT"


def count_kmers(reads: list[str], k: int) -> Counter[int]:
    counts: Counter[int] = Counter()
    mask = (1 << (2 * k)) - 1

    for seq in reads:
        val = 0
        valid_len = 0
        for ch in seq:
            code = BASE_MAP.get(ch)
            if code is None:
                if ch == "N":
                    val = 0
                    valid_len = 0
                    continue
                raise ValueError(
                    "input must contain uppercase A/C/G/T, N, and whitespace only"
                )
            val = ((val << 2) | code) & mask
            valid_len += 1
            if valid_len >= k:
                counts[val] += 1

    return counts


def decode_kmer(val: int, k: int) -> str:
    chars = []
    for _ in range(k):
        chars.append(INT_TO_BASE[val & 3])
        val >>= 2
    return "".join(reversed(chars))