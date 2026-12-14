import os
import sys
from collections import defaultdict


def parse_attributes(attr_str):
    """Разбирает 9-й столбец GFF3 ('ID=gene1;Name=x') в словарь."""
    attrs = {}
    for item in attr_str.strip().split(";"):
        if "=" in item:
            key, value = item.split("=", 1)
            attrs[key.strip()] = value.strip()
    return attrs


def read_gff(path):
    """Читает GFF3 и возвращает: список ID генов, число экзонов и суммарную длину CDS по генам."""
    genes = []                      # ID генов в порядке появления в файле
    exon_count = defaultdict(int)   # ID гена -> число экзонов
    cds_length = defaultdict(int)   # ID гена -> суммарная длина CDS

    with open(path, encoding="utf-8") as f:
        for line in f:
            line = line.rstrip("\n")
            if not line or line.startswith("#"):    # пропускаем комментарии и директивы
                continue
            cols = line.split("\t")
            if len(cols) < 9:                        # некорректная строка
                continue

            feature = cols[2]
            start, end = int(cols[3]), int(cols[4])
            attrs = parse_attributes(cols[8])

            if feature == "gene":
                if "ID" in attrs:
                    genes.append(attrs["ID"])
            elif feature == "exon":
                # у одной записи Parent может содержать несколько ID через запятую
                for parent in attrs.get("Parent", "").split(","):
                    if parent:
                        exon_count[parent] += 1
            elif feature == "CDS":
                length = end - start + 1             # обе границы включены
                for parent in attrs.get("Parent", "").split(","):
                    if parent:
                        cds_length[parent] += length

    return genes, exon_count, cds_length


def main():
    base = os.path.dirname(os.path.abspath(__file__))
    path = sys.argv[1] if len(sys.argv) > 1 else os.path.join(base, "annotation.gff3")

    genes, exon_count, cds_length = read_gff(path)

    print(f"{'Gene ID':<12}{'Exons':>8}{'CDS length':>14}")
    for g in genes:
        print(f"{g:<12}{exon_count[g]:>8}{cds_length[g]:>14}")

    if genes:
        best = max(genes, key=lambda g: cds_length[g])   # при равенстве берётся первый
        print(f"\nГен с наибольшей суммарной длиной CDS: {best} ({cds_length[best]} п.н.)")


if __name__ == "__main__":
    main()
