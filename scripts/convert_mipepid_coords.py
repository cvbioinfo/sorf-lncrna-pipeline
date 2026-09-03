#!/usr/bin/env python3
"""
Converte as coordenadas de sORFs preditas pelo MiPepid (relativas a cada
FRAGMENTO gerado pelo split_genome_by_gaps.py) para coordenadas absolutas
do CROMOSSOMO ORIGINAL, usando o coordinate_mapping.tsv gerado naquele passo.

Formato de entrada esperado (colunas do MiPepid, confirmado no README oficial):
    sORF_ID, sORF_seq, transcript_DNA_sequence_ID, start_at, end_at,
    classification, probability
  - transcript_DNA_sequence_ID = fragment_id (bate com coordinate_mapping.tsv)
  - start_at, end_at = 1-based, INCLUSIVE em ambas as pontas
    (comprimento da sORF = end_at - start_at + 1)

Suporta predicoes de AMBAS as fitas: se voce rodou o MiPepid duas vezes
(uma no genome_split_no_N.fa normal, outra no reverso complementar gerado
por generate_revcomp_fasta.py), pode passar os dois CSVs de output -- o
script detecta automaticamente pelo sufixo "_rc" no fragment_id qual
formula de conversao usar (fita '+' ou fita '-').

ATENCAO - fita (strand): confirmado que o MiPepid so varre a fita senso
do FASTA fornecido. Para capturar sORFs da fita '-', rode o MiPepid
tambem no arquivo gerado por generate_revcomp_fasta.py, e passe o CSV
resultante como segundo argumento (--revcomp-csv) deste script.

Saida: BED (0-based, half-open) com colunas extras de classificacao/score,
pronto para ser usado nas etapas de filtro por tamanho e consenso com o
CPPred-sORF.

Uso:
    # Só fita senso:
    python3 convert_mipepid_coords.py \
        --sense-csv mipepid_predictions.csv \
        --mapping coordinate_mapping.tsv \
        --output mipepid_genomic.bed

    # Senso + reverso complementar (recomendado, ja que o MiPepid so varre
    # a fita senso do arquivo fornecido):
    python3 convert_mipepid_coords.py \
        --sense-csv mipepid_predictions.csv \
        --revcomp-csv mipepid_predictions_revcomp.csv \
        --mapping coordinate_mapping.tsv \
        --output mipepid_genomic.bed
"""
import argparse
import csv


def load_mapping(mapping_path):
    """fragment_id -> (original_chrom, original_start_0based, fragment_length)"""
    mapping = {}
    with open(mapping_path) as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            mapping[row["fragment_id"]] = (
                row["original_chrom"],
                int(row["original_start_0based"]),
                int(row["fragment_length"]),
            )
    return mapping


def convert_row(row, mapping, is_revcomp):
    """Retorna (chrom, genomic_start, genomic_end, strand, base_fragment_id) ou None"""
    raw_fragment_id = row["transcript_DNA_sequence_ID"]
    base_fragment_id = raw_fragment_id[:-3] if is_revcomp else raw_fragment_id  # remove sufixo "_rc"

    if base_fragment_id not in mapping:
        return None

    original_chrom, frag_offset, frag_length = mapping[base_fragment_id]
    start_at = int(row["start_at"])
    end_at = int(row["end_at"])

    if not is_revcomp:
        # Fita '+': posicao 1-based X -> indice 0-based (X-1); fim inclusive 1-based
        # Y -> fim exclusivo 0-based = Y (sem subtrair)
        genomic_start = frag_offset + (start_at - 1)
        genomic_end = frag_offset + end_at
        strand = "+"
    else:
        # Fita '-': a sequencia dada ao MiPepid ja era o revcomp do fragmento.
        # Posicao i (1-based) no revcomp corresponde a posicao (L - i + 1) no
        # fragmento senso original. Como start_at <= end_at no revcomp, a
        # ordem se inverte ao voltar para o senso:
        #   original_start_1based = frag_length - end_at + 1
        #   original_end_1based   = frag_length - start_at + 1
        original_start_1based = frag_length - end_at + 1
        original_end_1based = frag_length - start_at + 1
        genomic_start = frag_offset + (original_start_1based - 1)
        genomic_end = frag_offset + original_end_1based
        strand = "-"

    return original_chrom, genomic_start, genomic_end, strand, base_fragment_id


def process_csv(csv_path, mapping, is_revcomp, fout, stats):
    with open(csv_path) as fin:
        reader = csv.DictReader(fin)
        for row in reader:
            stats["total"] += 1
            result = convert_row(row, mapping, is_revcomp)

            if result is None:
                stats["missing"] += 1
                continue

            chrom, genomic_start, genomic_end, strand, base_fragment_id = result
            start_at = int(row["start_at"])
            end_at = int(row["end_at"])
            length_nt = end_at - start_at + 1

            fout.write(
                f"{chrom}\t{genomic_start}\t{genomic_end}\t{row['sORF_ID']}\t"
                f"{row['probability']}\t{strand}\t{row['classification']}\t"
                f"{length_nt}\t{base_fragment_id}\t{start_at}\t{end_at}\n"
            )
            stats["converted"] += 1


def main():
    parser = argparse.ArgumentParser(
        description="Converte coordenadas de sORFs do MiPepid (fragmento) para o cromossomo original"
    )
    parser.add_argument("--sense-csv", required=True, help="CSV do MiPepid rodado na fita senso")
    parser.add_argument("--revcomp-csv", default=None, help="CSV do MiPepid rodado no reverso complementar (opcional)")
    parser.add_argument("--mapping", required=True, help="coordinate_mapping.tsv gerado pelo split_genome_by_gaps.py")
    parser.add_argument("--output", required=True, help="BED de saída, coordenadas genômicas absolutas")
    args = parser.parse_args()

    mapping = load_mapping(args.mapping)
    print(f"Mapeamento carregado: {len(mapping)} fragmentos")

    stats = {"total": 0, "converted": 0, "missing": 0}

    with open(args.output, "w") as fout:
        process_csv(args.sense_csv, mapping, is_revcomp=False, fout=fout, stats=stats)
        if args.revcomp_csv:
            process_csv(args.revcomp_csv, mapping, is_revcomp=True, fout=fout, stats=stats)
        else:
            print("AVISO: --revcomp-csv não fornecido -- sORFs da fita '-' NÃO "
                  "estão incluídas nesta saída.")

    print(f"Total de sORFs processadas: {stats['total']}")
    print(f"Convertidas com sucesso: {stats['converted']}")
    if stats["missing"]:
        print(f"AVISO: {stats['missing']} sORFs descartadas por fragment_id "
              f"não encontrado no mapeamento")
    print(f"Saída: {args.output}")


if __name__ == "__main__":
    main()
