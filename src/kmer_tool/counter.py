def count_kmers(reads: list[str], k: int) -> dict[str, int]:
    """Count overlapping, case-sensitive k-mers in uppercase DNA text.

    Return only observed k-mers with positive integer counts. Return an empty
    dictionary if k exceeds len(text). The CLI guarantees k >= 1 and A/C/G/T/N input.
    Reverse complements are counted separately.
    """

    freqDic = {}
    get = freqDic.get

    for text in reads:
        for i in range(len(text) - k + 1):
            pattern = text[i:i + k]
            freqDic[pattern] = get(pattern, 0) + 1

    return freqDic