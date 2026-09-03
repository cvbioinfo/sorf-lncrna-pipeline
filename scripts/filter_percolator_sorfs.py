#!/usr/bin/env python3
"""
Filtra o arquivo percolator.target.peptides.txt (saida do crux percolator)
por dois criterios combinados:
  1. q-value <= threshold
  2. exclusividade: nenhuma das proteinas listadas em proteinIds pode ser
     CANONICAL_ (peptideo precisa mapear so a sORF_, nao a proteina ja
     anotada)

Formato de entrada esperado (TSV, gerado pelo crux percolator):
    PSMId  filename  score  q-value  posterior_error_prob  peptide  proteinIds
A coluna proteinIds pode conter multiplas proteinas separadas por virgula,
quando o peptideo e compartilhado entre mais de uma sequencia do banco.

Uso:
    python3 filter_percolator_sorfs.py \
        percolator.target.peptides.txt \
        sorfs_ms_validated.tsv \
        --q-value-threshold 0.01
"""
import argparse
import sys


def main():
    parser = argparse.ArgumentParser(
        description="Filtra resultados do Percolator por q-value + exclusividade sORF"
    )
    parser.add_argument("input_percolator")
    parser.add_argument("output_tsv")
    parser.add_argument(
        "--q-value-threshold",
        type=float,
        default=0.01,
        help="q-value maximo aceito (default: 0.01, criterio rigoroso)",
    )
    args = parser.parse_args()

    n_total = 0
    n_passed = 0
    distinct_sorfs = set()

    with open(args.input_percolator) as fin, open(args.output_tsv, "w") as fout:
        header = fin.readline().rstrip("\n").split("\t")
        try:
            qval_idx = header.index("q-value")
        except ValueError:
            sys.exit(f"Erro: coluna 'q-value' nao encontrada no header: {header}")
        proteins_idx = len(header) - 1  # proteinIds e sempre a ultima coluna

        fout.write("\t".join(header) + "\n")

        for line in fin:
            n_total += 1
            fields = line.rstrip("\n").split("\t")
            qval = float(fields[qval_idx])
            proteins = fields[proteins_idx].split(",")

            if qval > args.q_value_threshold:
                continue
            if any(p.startswith("CANONICAL_") for p in proteins):
                continue

            fout.write(line)
            n_passed += 1
            for p in proteins:
                if p.startswith("sORF_"):
                    distinct_sorfs.add(p[len("sORF_"):])

    print(f"Linhas processadas: {n_total}")
    print(f"Linhas que passaram no filtro (q<={args.q_value_threshold}, exclusivo sORF): {n_passed}")
    print(f"sORFs distintas validadas: {len(distinct_sorfs)}")
    print(f"Saida: {args.output_tsv}")

    if args.q_value_threshold > 0.01:
        print(
            f"\nATENCAO: threshold usado ({args.q_value_threshold}) e mais permissivo "
            "que o criterio rigoroso padrao (0.01). Resultado deve ser tratado "
            "como EXPLORATORIO, nao como validacao estatistica robusta."
        )


if __name__ == "__main__":
    main()
