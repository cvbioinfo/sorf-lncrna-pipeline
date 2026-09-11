#!/usr/bin/env python3
"""
Mescla N arquivos featureCounts, um por biblioteca, em streaming.

Nao carrega os milhoes de sORFs na memoria. As linhas dos arquivos sao
percorridas simultaneamente, preservando inclusive contagens fracionarias
produzidas por featureCounts -O --fraction.

Uso:
    python3 merge_counts.py output.txt nome1:arquivo1.txt nome2:arquivo2.txt ...
"""

import sys
from contextlib import ExitStack


def main():
    if len(sys.argv) < 3:
        sys.exit(
            "Uso: python3 merge_counts.py "
            "output.txt nome1:arquivo1.txt nome2:arquivo2.txt ..."
        )

    output_path = sys.argv[1]
    sample_entries = sys.argv[2:]

    sample_names = []
    paths = []

    for entry in sample_entries:
        if ":" not in entry:
            sys.exit(
                f"Erro: entrada '{entry}' nao esta no formato nome:caminho"
            )

        name, path = entry.split(":", 1)
        sample_names.append(name)
        paths.append(path)

    with ExitStack() as stack:
        handles = [stack.enter_context(open(path)) for path in paths]

        # Comentario inicial e cabecalhos.
        comments = [f.readline() for f in handles]
        headers = [
            f.readline().rstrip("\n").split("\t")
            for f in handles
        ]

        if not comments[0] or len(headers[0]) < 7:
            sys.exit(f"Erro: arquivo featureCounts invalido: {paths[0]}")

        base_meta_header = headers[0][:6]

        for path, header in zip(paths[1:], headers[1:]):
            if header[:6] != base_meta_header:
                sys.exit(
                    f"Erro: cabecalho de metadados incompativel em {path}"
                )

        with open(output_path, "w") as fout:
            fout.write(comments[0])
            fout.write(
                "\t".join(base_meta_header + sample_names) + "\n"
            )

            n_rows = 0

            while True:
                lines = [f.readline() for f in handles]

                # Todos chegaram ao EOF.
                if all(line == "" for line in lines):
                    break

                # Um arquivo terminou antes dos outros.
                if any(line == "" for line in lines):
                    sys.exit(
                        "Erro: arquivos featureCounts possuem "
                        "numeros diferentes de linhas"
                    )

                rows = [
                    line.rstrip("\n").split("\t")
                    for line in lines
                ]

                # Confirma que estamos combinando a mesma sORF.
                base_meta = rows[0][:6]

                for sample_name, row in zip(sample_names[1:], rows[1:]):
                    if row[:6] != base_meta:
                        sys.exit(
                            "Erro: ordem/conteudo das features difere "
                            f"na amostra {sample_name}, linha {n_rows + 3}"
                        )

                # Mantem a contagem como string:
                # valores fracionarios nao sao arredondados.
                counts = [row[6] for row in rows]

                fout.write(
                    "\t".join(base_meta + counts) + "\n"
                )

                n_rows += 1

                if n_rows % 1_000_000 == 0:
                    print(f"  mescladas {n_rows:,} sORFs...")

    print(
        f"Mescladas {n_rows:,} sORFs de {len(sample_names)} amostras "
        f"({', '.join(sample_names)}) em {output_path}"
    )


if __name__ == "__main__":
    main()