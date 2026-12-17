def count_kmers(reads: list[str], k: int) -> dict[str, int]:

    freqDic = {}
    get = freqDic.get

    for text in reads:
        for i in range(len(text) - k + 1):
            pattern = text[i:i + k]
            freqDic[pattern] = get(pattern, 0) + 1

    return freqDic


def merge_counts(dict1, dict2):
    """Merge two frequency dictionaries."""

    # Always merge the smaller dictionary into the larger one
    if len(dict1) < len(dict2):
        dict1, dict2 = dict2, dict1

    get = dict1.get

    for kmer, count in dict2.items():
        dict1[kmer] = get(kmer, 0) + count

    return dict1