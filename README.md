# sORF / micropeptide pipeline

Pipeline Snakemake para identificar sORFs, exigir suporte transcriptômico por RNA-seq e, opcionalmente, avaliar evidência de tradução por espectrometria de massas.

## Critério transcriptômico

Uma sORF recebe suporte transcriptômico quando sua região apresenta **TPM >= `tpm_threshold` em pelo menos `min_libraries` bibliotecas de pelo menos um conjunto de RNA-seq analisado**.

Configuração principal atual:

```yaml
analysis_scope: "genome"
tpm_threshold: 1.0
min_libraries: 3
enable_ms: true
```

Não há mais classificação `strict / relaxed / other`. Esse esquema era uma regra de presença em tratado/controle e não um teste estatístico de expressão diferencial. Se expressão diferencial for necessária no futuro, ela deve ser implementada como módulo estatístico separado usando counts apropriados.

## Output principal

O arquivo que deve ser aberto primeiro é sempre:

```text
results/08_final/sorfs_final.tsv
```

Ele contém apenas informação diretamente interpretável:

- identificador da sORF;
- cromossomo/contig, início, fim e fita;
- comprimento e sequência da microproteína prevista;
- probabilidade do MiPepid;
- contexto genômico e gene(s) sobreposto(s);
- número de bibliotecas com suporte RNA-seq e TPM médio em cada conjunto;
- testabilidade por MS;
- confiança e especificidade da evidência de MS;
- melhor sequência peptídica observada;
- peptide-level q-value usado para classificar a evidência;
- corte atingido (`q<=0.01` ou `q<=0.05`);
- fração de MS;
- posição genômica do peptídeo observado.

## Outputs de auditoria

```text
results/08_final/sorfs_final_full.tsv
```

Tabela completa: TPM por biblioteca, informações detalhadas de contexto e métricas auxiliares de MS.

```text
results/08_final/ms_peptides.tsv
```

Uma linha por associação sORF-peptídeo com `peptide q-value <= 0.05`. Preserva sequência, sequência modificada, PEP, especificidade, proteínas associadas, PSMs, frações e coordenadas dentro da sORF/genoma.

Os arquivos brutos do Percolator continuam preservados em `results/07_ms_validation/percolator/`.

## Interpretação da evidência MS

A decisão principal usa **peptide-level q-value**:

- `q <= 0.01`: `rigorous`;
- `0.01 < q <= 0.05`: `exploratory`;
- acima de 0.05: não entra como evidência no resumo final.

A especificidade é registrada separadamente:

- `unique_sorf`: peptídeo mapeia para uma única sORF e nenhuma proteína canônica;
- `shared_sorfs`: peptídeo é compartilhado entre sORFs;
- `shared_with_canonical`: peptídeo também ocorre em proteína canônica.

PSM q-value é mantido como informação complementar no output detalhado; ele não substitui o peptide-level q-value na classificação final.

`not_testable` e `no_ms_evidence` não são equivalentes: o primeiro indica que a estratégia de busca não oferece peptídeo pesquisável; o segundo indica uma sORF pesquisável sem identificação dentro do limite adotado.

## Coordenadas

Arquivos BED internos continuam em `0-based, half-open`. O relatório final usa coordenadas humanas explícitas:

```text
sorf_start_1based
sorf_end_1based
peptide_genomic_start_1based
peptide_genomic_end_1based
```

Todas são `1-based, inclusive`.

## Validação de referência

Antes de `split_genome` e STAR, o workflow valida FASTA e GFF e grava:

```text
results/00_reference/reference_validation.ok
```

Para cacao, recomenda-se:

```yaml
expected_assembly: "Criollo_cocoa_genome_V2"
```

A validação verifica seqIDs compartilhados, coordenadas do GFF dentro dos contigs, assembly esperado e hashes SHA256 das referências. Isso evita processar silenciosamente uma referência de outra espécie/assembly.

## MiPepid

O modelo distribuído com MiPepid foi serializado com scikit-learn 0.19.1. O ambiente `envs/mipepid.yaml` é deliberadamente legado e isolado:

```text
Python 3.6
scikit-learn 0.19.1
```

O workflow também verifica a versão antes de executar o MiPepid. O restante do pipeline continua em ambientes modernos independentes.

## RNA-seq e sobreposição de sORFs

No modo `analysis_scope: "genome"`, as sORFs se sobrepõem extensamente. A quantificação usa `featureCounts -O --fraction`, de modo que fragmentos compatíveis com múltiplas features sejam fracionados em vez de contados integralmente para todas elas.

TPM aqui deve ser interpretado como **suporte transcriptômico da região candidata**, e não como prova de tradução nem como teste de expressão diferencial.

## SRA

O workflow usa `prefetch` antes de `fasterq-dump`. O `fasterq-dump` usa o comportamento `split-3` padrão: reads pareados vão para `_1.fastq`/`_2.fastq` e reads sem par podem ir para `.fastq`. Isso corresponde à lógica de detecção automática do layout do pipeline.

## Execução

```bash
snakemake --use-conda --cores 6 --resources sra_download=1 --rerun-triggers mtime -p
```

Para testar o DAG sem executar:

```bash
snakemake --use-conda --cores 1 --resources sra_download=1 -n -p
```

<!-- FINAL_PIPELINE_V2_BEGIN -->
## Outputs finais

A analise transcriptomica usa um criterio unico de suporte: TPM >= 1 em pelo menos 3 bibliotecas do conjunto analisado. Nao existem mais as categorias `strict`, `relaxed` ou `other` no nucleo do workflow.

Com `enable_ms: true`, os outputs oficiais sao:

```text
results/08_final/sorfs_final.tsv
results/08_final/sorfs_final_full.tsv
results/08_final/ms_peptides.tsv
results/08_final/rigorous_unique.tsv
results/08_final/exploratory_unique.tsv
```

`rigorous_unique.tsv` contem sORFs com `ms_confidence=rigorous`, `ms_specificity=unique_sorf` e peptide-level q-value <= 0.01. `exploratory_unique.tsv` contem sORFs exclusivas com 0.01 < peptide-level q-value <= 0.05. Os dois arquivos sao derivados automaticamente de `sorfs_final.tsv` pelo Snakemake.
<!-- FINAL_PIPELINE_V2_END -->
