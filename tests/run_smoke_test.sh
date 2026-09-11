#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"

echo "[1/4] Conferindo a referencia sintetica..."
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

echo "[2/4] Validando o DAG minimo com Snakemake..."
# --configfile aceita um ou mais valores no Snakemake 9; por isso ele fica
# no final do comando para nao consumir o target como segundo config file.
snakemake \
    --use-conda \
    --cores 1 \
    -n -p \
    results/00_reference/split_no_N/genome_split_no_N.fa \
    --configfile tests/config.test.yaml

echo "[3/4] Validando sintaxe dos scripts basicos..."
python3 -m py_compile \
    scripts/split_genome_by_gaps.py \
    scripts/generate_revcomp_fasta.py \
    scripts/convert_mipepid_coords.py \
    scripts/build_rnaseq_report.py \
    scripts/compute_tpm_and_filter_streaming.py \
    scripts/merge_counts.py
echo "[4/4] Validando anotacao de contexto genomico..."

TMP_CONTEXT="$(mktemp)"
trap 'rm -f "$TMP_CONTEXT"' EXIT

python3 scripts/annotate_genomic_context.py \
    --bed tests/data/reference/test_candidates.bed \
    --gff tests/data/reference/test_annotation.gff3 \
    --output "$TMP_CONTEXT"

grep -q $'test_sorf_lncrna\tlncRNA' "$TMP_CONTEXT"
grep -q $'test_sorf_protein\tprotein_coding' "$TMP_CONTEXT"
grep -q $'test_sorf_antisense\tintergenic' "$TMP_CONTEXT"
grep -q $'test_sorf_intergenic\tintergenic' "$TMP_CONTEXT"

grep $'^test_sorf_antisense\t' "$TMP_CONTEXT" \
    | grep -q $'\tyes\tprotein_coding$'
echo
echo "Smoke test concluido com sucesso."
echo "O teste valida parsing/configuracao e o DAG inicial."
echo "MiPepid, RNA-seq e MS permanecem fora deste smoke test."
