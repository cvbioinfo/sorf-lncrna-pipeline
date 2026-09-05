# Arquivos de referência

Os arquivos biológicos reais não são versionados neste repositório.

Por padrão, `config.yaml` espera:

```text
data/input/reference/genoma.fna
data/input/reference/annotation.gff3
data/input/reference/protein.faa
```

Os nomes e caminhos podem ser alterados no próprio `config.yaml`.

## Requisitos de consistência

Genoma, anotação e proteoma devem corresponder à mesma referência/assembly sempre que possível.

Antes de executar o pipeline, confirme que:

- o FASTA do genoma está completo;
- o GFF/GFF3 usa os mesmos identificadores de sequência do FASTA;
- o proteoma corresponde à mesma anotação de referência;
- a anotação contém as features necessárias para identificar `lnc_RNA`.

## Teste do repositório

Não copie os arquivos sintéticos de `tests/data/reference/` para uma análise real.

Eles existem apenas para o smoke test:

```bash
bash tests/run_smoke_test.sh
```
