def count_kmers(text: str, k: int) -> dict[str, int]:
    """Count overlapping, case-sensitive k-mers in uppercase DNA text.

    Return only observed k-mers with positive integer counts. Return an empty
    dictionary if k exceeds len(text). The CLI guarantees k >= 1 and A/C/G/T input.
    Reverse complements are counted separately.
    """
    freqDic = {}
    for i in range(len(text) - k + 1):
        pattern = text[i:i+k]
        freqDic[pattern] = freqDic.get(pattern, 0) + 1

    return freqDic