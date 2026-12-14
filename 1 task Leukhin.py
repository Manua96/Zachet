import sys


def read_fasta(path):
    """Читает FASTA и возвращает последовательность одной строкой."""
    parts = []
    with open(path, encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith(">"):   # пропускаем заголовок и пустые строки
                continue
            parts.append(line.upper())
    return "".join(parts)


def read_reads(path):
    """Читает прочтения: одно на строку, без заголовков."""
    with open(path, encoding="utf-8") as f:
        return [line.strip().upper() for line in f if line.strip()]


def reverse_complement(seq):
    """Обратный комплемент: заменяем A<->T, C<->G и разворачиваем строку."""
    comp = {"A": "T", "T": "A", "C": "G", "G": "C", "N": "N"}
    return "".join(comp.get(b, "N") for b in reversed(seq))


def map_read(ref, read):
    """Возвращает (направление, позиция с 1) или None.
    Сначала ищем в прямом направлении, затем в обратном комплементе.
    str.find возвращает самое левое (первое) точное вхождение."""
    pos = ref.find(read)
    if pos != -1:
        return "+", pos + 1
    pos = ref.find(reverse_complement(read))
    if pos != -1:
        return "-", pos + 1
    return None


def main():
    ref_path = sys.argv[1] if len(sys.argv) > 1 else "ref.fa"
    reads_path = sys.argv[2] if len(sys.argv) > 2 else "reads.txt"

    ref = read_fasta(ref_path)
    reads = read_reads(reads_path)

    for i, read in enumerate(reads, start=1):
        res = map_read(ref, read)
        if res is None:
            print(f"{i}\tunmapped")
        else:
            strand, pos = res
            print(f"{i}\t{strand}\t{pos}")


if __name__ == "__main__":
    main()
