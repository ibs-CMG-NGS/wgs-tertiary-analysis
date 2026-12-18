def load_chrom_offsets(fai_path):
    """참조 .fai에 나온 순서 그대로 누적 오프셋 계산 (x축 정렬용)."""
    chrom_order, chrom_len = [], {}
    with open(fai_path) as f:
        for line in f:
            cols = line.rstrip("\n").split("\t")
            chrom_order.append(cols[0])
            chrom_len[cols[0]] = int(cols[1])

    chrom_offset = {}
    cum = 0
    for c in chrom_order:
        chrom_offset[c] = cum
        cum += chrom_len[c]
    return chrom_order, chrom_offset, cum
