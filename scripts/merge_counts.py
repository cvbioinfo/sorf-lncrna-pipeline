#!/usr/bin/env python3
"""
Mescla N arquivos de saida do featureCounts (um por biblioteca, gerados
separadamente porque cada BAM pode precisar de flags diferentes -- ex:
-p --countReadPairs so se aplica a paired-end) num unico arquivo, no
mesmo formato que o featureCounts produz nativamente quando roda varios
BAMs de uma vez (linha de comentario + header + Geneid/Chr/Start/End/
Strand/Length + uma coluna de contagem por biblioteca).

Necessario porque compute_tpm_and_filter_streaming.py espera esse
formato combinado (um arquivo por grupo biotico/abiotico), nao N
arquivos separados.

Uso:
    python3 merge_counts.py output.txt nome1:arquivo1.txt nome2:arquivo2.txt ...

Cada entrada de amostra e "nome:caminho", onde nome vira o cabecalho da
coluna de contagem correspondente no arquivo final.
"""
import sys


def read_counts(path):
    with open(path) as f:
        comment = f.readline()
        header = f.readline().rstrip("\n").split("\t")
        rows = [line.rstrip("\n").split("\t") for line in f]
    return comment, header, rows


def main():
    if len(sys.argv) < 3:
        sys.exit(
            "Uso: python3 merge_counts.py output.txt nome1:arquivo1.txt nome2:arquivo2.txt ..."
        )
    output_path = sys.argv[1]
    sample_entries = sys.argv[2:]

    base_comment = None
    base_meta_header = None
    base_rows = None
    sample_names = []
    count_columns = []  # uma lista por amostra, alinhada a base_rows

    for entry in sample_entries:
        if ":" not in entry:
            sys.exit(f"Erro: entrada '{entry}' nao esta no formato nome:caminho")
        name, path = entry.split(":", 1)
        comment, header, rows = read_counts(path)

        if base_rows is None:
            base_comment = comment
            base_meta_header = header[:6]  # Geneid Chr Start End Strand Length
            base_rows = rows
        elif len(rows) != len(base_rows):
            sys.exit(
                f"Erro: {path} tem {len(rows)} linhas, esperado {len(base_rows)} "
                "(todas as amostras devem usar o mesmo SAF de entrada)"
            )

        sample_names.append(name)
        count_columns.append([r[6] for r in rows])

    with open(output_path, "w") as fout:
        fout.write(base_comment)
        fout.write("\t".join(base_meta_header + sample_names) + "\n")
        for i, row in enumerate(base_rows):
            meta = row[:6]
            counts = [count_columns[s][i] for s in range(len(sample_names))]
            fout.write("\t".join(meta + counts) + "\n")

    print(f"Mesclado {len(sample_names)} amostras ({', '.join(sample_names)}) em {output_path}")


if __name__ == "__main__":
    main()
