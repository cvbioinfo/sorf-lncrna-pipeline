#!/usr/bin/env python3

import argparse
import csv
from collections import Counter, defaultdict
from urllib.parse import unquote


CONTEXT_ORDER = [
    "protein_coding",
    "lncRNA",
    "pseudogene",
    "other_ncRNA",
    "other_genic",
]


def parse_attributes(text):
    attrs = {}

    for item in text.split(";"):
        item = item.strip()

        if not item or "=" not in item:
            continue

        key, value = item.split("=", 1)
        attrs[key] = unquote(value)

    return attrs


def relevant_feature(feature_type):
    low = feature_type.lower()

    return (
        feature_type in {"gene", "pseudogene", "mRNA", "transcript"}
        or "rna" in low
    )


def classify_feature(feature_type, attrs):
    values = " ".join([
        feature_type,
        attrs.get("gene_biotype", ""),
        attrs.get("transcript_biotype", ""),
        attrs.get("gene_type", ""),
        attrs.get("gbkey", ""),
    ]).lower()

    if "pseudogene" in values:
        return "pseudogene"

    if feature_type == "mRNA" or "protein_coding" in values:
        return "protein_coding"

    if (
        feature_type == "lnc_RNA"
        or "lncrna" in values
        or "long_noncoding" in values
        or "long_non_coding" in values
    ):
        return "lncRNA"

    if (
        "rna" in feature_type.lower()
        or "ncrna" in values
        or "noncoding" in values
        or "non_coding" in values
    ):
        return "other_ncRNA"

    return "other_genic"


def extract_gene_ids(feature_type, attrs):
    ids = []

    if feature_type in {"gene", "pseudogene"} and attrs.get("ID"):
        ids.append(attrs["ID"])

    for key in ("gene", "gene_id"):
        if attrs.get(key):
            ids.append(attrs[key])

    if feature_type not in {"gene", "pseudogene"}:
        parent = attrs.get("Parent", "")
        if parent:
            ids.extend(parent.split(","))

    return sorted(set(ids))


def normalize_contexts(records):
    contexts = {record["context"] for record in records}

    # Uma anotação genérica de gene não deve gerar "mixed" quando
    # existe uma classificação mais específica para o mesmo locus.
    if len(contexts) > 1 and "other_genic" in contexts:
        contexts.remove("other_genic")

    return sorted(
        contexts,
        key=lambda value: (
            CONTEXT_ORDER.index(value)
            if value in CONTEXT_ORDER
            else len(CONTEXT_ORDER),
            value,
        ),
    )


def primary_context(records):
    contexts = normalize_contexts(records)

    if not contexts:
        return "intergenic"

    if len(contexts) == 1:
        return contexts[0]

    return "mixed"


def read_annotations(path):
    annotations = defaultdict(list)

    with open(path) as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue

            fields = line.rstrip("\n").split("\t")

            if len(fields) != 9:
                continue

            chrom, _, feature_type, start, end, _, strand, _, attr_text = fields

            if not relevant_feature(feature_type):
                continue

            attrs = parse_attributes(attr_text)

            annotations[chrom].append({
                "start": int(start) - 1,
                "end": int(end),
                "strand": strand,
                "feature_type": feature_type,
                "context": classify_feature(feature_type, attrs),
                "gene_ids": extract_gene_ids(feature_type, attrs),
            })

    for chrom in annotations:
        annotations[chrom].sort(key=lambda record: record["start"])

    return annotations


def read_candidates(path):
    candidates = defaultdict(list)
    seen = set()

    with open(path) as handle:
        for line in handle:
            if not line.strip():
                continue

            fields = line.rstrip("\n").split("\t")

            if len(fields) < 6:
                raise SystemExit(
                    f"BED invalido: esperado >=6 colunas, encontrado {len(fields)}"
                )

            sorf_id = fields[3]

            if sorf_id in seen:
                raise SystemExit(f"sorf_id duplicado no BED: {sorf_id}")

            seen.add(sorf_id)

            candidates[fields[0]].append({
                "chrom": fields[0],
                "start": int(fields[1]),
                "end": int(fields[2]),
                "sorf_id": sorf_id,
                "strand": fields[5],
            })

    return candidates


def annotate_chromosome(candidates, annotations):
    candidates = sorted(candidates, key=lambda record: record["start"])

    active = []
    ann_index = 0

    for candidate in candidates:
        while (
            ann_index < len(annotations)
            and annotations[ann_index]["start"] < candidate["end"]
        ):
            active.append(annotations[ann_index])
            ann_index += 1

        active = [
            annotation
            for annotation in active
            if annotation["end"] > candidate["start"]
        ]

        overlaps = [
            annotation
            for annotation in active
            if annotation["start"] < candidate["end"]
            and annotation["end"] > candidate["start"]
        ]

        same = [
            annotation
            for annotation in overlaps
            if annotation["strand"] in {candidate["strand"], "."}
        ]

        opposite = [
            annotation
            for annotation in overlaps
            if (
                annotation["strand"] in {"+", "-"}
                and candidate["strand"] in {"+", "-"}
                and annotation["strand"] != candidate["strand"]
            )
        ]

        same_contexts = normalize_contexts(same)
        antisense_contexts = normalize_contexts(opposite)

        feature_types = sorted({
            annotation["feature_type"]
            for annotation in same
        })

        gene_ids = sorted({
            gene_id
            for annotation in same
            for gene_id in annotation["gene_ids"]
        })

        yield {
            "sorf_id": candidate["sorf_id"],
            "genomic_context": primary_context(same),
            "same_strand_contexts": (
                ";".join(same_contexts) if same_contexts else "NA"
            ),
            "overlap_feature_types": (
                ";".join(feature_types) if feature_types else "NA"
            ),
            "overlap_gene_ids": (
                ";".join(gene_ids) if gene_ids else "NA"
            ),
            "antisense_overlap": "yes" if opposite else "no",
            "antisense_contexts": (
                ";".join(antisense_contexts)
                if antisense_contexts
                else "NA"
            ),
        }


def main():
    parser = argparse.ArgumentParser(
        description="Anota contexto genomico de sORFs sem filtrar candidatos"
    )

    parser.add_argument("--bed", required=True)
    parser.add_argument("--gff", required=True)
    parser.add_argument("--output", required=True)

    args = parser.parse_args()

    annotations = read_annotations(args.gff)
    candidates = read_candidates(args.bed)

    records = []

    for chrom, chrom_candidates in candidates.items():
        records.extend(
            annotate_chromosome(
                chrom_candidates,
                annotations.get(chrom, []),
            )
        )

    fields = [
        "sorf_id",
        "genomic_context",
        "same_strand_contexts",
        "overlap_feature_types",
        "overlap_gene_ids",
        "antisense_overlap",
        "antisense_contexts",
    ]

    counts = Counter()

    with open(args.output, "w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            delimiter="\t",
            fieldnames=fields,
        )

        writer.writeheader()

        for record in records:
            writer.writerow(record)
            counts[record["genomic_context"]] += 1

    print(f"sORFs anotados: {len(records)}")

    print("\nContexto genomico:")
    for context, count in sorted(counts.items()):
        print(f"  {context}: {count}")

    print(f"\nSaida: {args.output}")


if __name__ == "__main__":
    main()
