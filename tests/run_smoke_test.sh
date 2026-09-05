#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"

echo "[1/3] Conferindo a referencia sintetica..."
for f in \
    tests/data/reference/test_genome.fna \
    tests/data/reference/test_annotation.gff3 \
    tests/data/reference/test_protein.faa
do
    if [ ! -s "$f" ]; then
        echo "ERRO: arquivo de teste ausente ou vazio: $f" >&2
        exit 1
    fi
done

echo "[2/3] Validando o DAG minimo com Snakemake..."
# --configfile aceita um ou mais valores no Snakemake 9; por isso ele fica
# no final do comando para nao consumir o target como segundo config file.
snakemake \
    --use-conda \
    --cores 1 \
    -n -p \
    results/00_reference/split_no_N/genome_split_no_N.fa \
    --configfile tests/config.test.yaml

echo "[3/3] Validando sintaxe dos scripts basicos..."
python3 -m py_compile \
    scripts/split_genome_by_gaps.py \
    scripts/generate_revcomp_fasta.py \
    scripts/convert_mipepid_coords.py

echo
echo "Smoke test concluido com sucesso."
echo "O teste valida parsing/configuracao e o DAG inicial."
echo "MiPepid, RNA-seq e MS permanecem fora deste smoke test."
