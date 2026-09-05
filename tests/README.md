# Smoke test

Este diretório contém uma referência sintética mínima destinada apenas à validação estrutural do repositório.

Os arquivos não representam Theobroma cacao e não devem ser usados para interpretação biológica.

## Executar

Na raiz do repositório, execute `bash tests/run_smoke_test.sh`.

## O que é validado

O smoke test verifica:

1. presença dos arquivos sintéticos de referência;
2. carregamento de `tests/config.test.yaml`;
3. parsing do `Snakefile`;
4. construção do DAG mínimo para `split_genome`;
5. associação de `rule split_genome` ao ambiente `envs/bioinfo.yaml`;
6. sintaxe dos scripts básicos de pré-processamento.

## O que não é executado

O smoke test não executa MiPepid, downloads SRA, STAR, featureCounts, ThermoRawFileParser, Comet, Crux, Percolator ou o pipeline completo.

Essas etapas dependem de ferramentas de terceiros e/ou dados externos não versionados no repositório.

## Referência sintética

Os arquivos de teste estão em `tests/data/reference/`:

- `test_genome.fna`
- `test_annotation.gff3`
- `test_protein.faa`

A configuração correspondente está em `tests/config.test.yaml`.

Para uma análise real, utilize `config.yaml` e consulte:

- `data/input/reference/README.md`
- `data/input/ms_raw/README.md`
- `tools/README.md`
