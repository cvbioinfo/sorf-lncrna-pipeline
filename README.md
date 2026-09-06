# sORF Pipeline

Pipeline em Snakemake para predição de sORFs em escala genômica ou restrita a lncRNAs, integração com RNA-seq, anotação de contexto genômico e avaliação por espectrometria de massas.

Desenvolvido e testado em *Theobroma cacao*, com configuração centralizada em `config.yaml`.

## Objetivo

O workflow integra:

1. predição computacional de sORFs;
2. evidência transcriptômica por RNA-seq;
3. evidência proteômica por espectrometria de massas.

A classificação de RNA-seq é usada para interpretação, mas **não exclui candidatas da proteômica**. Todas as sORFs mantidas após a etapa transcriptômica são traduzidas e avaliadas por MS.

## Visão geral

```text
Genoma + GFF3
    │
    ├─ split em regiões sem N
    ├─ MiPepid senso + reverso complementar
    ├─ conversão de coordenadas
    ├─ filtro por comprimento
    └─ seleção do escopo de análise
       ├─ analysis_scope = "lncrna": restringe a lncRNAs
       └─ analysis_scope = "genome": mantém todos os candidatos
            │
            ▼
      sORFs candidatas
            │
            └─ anotação de contexto genômico
            │
            ├───────────────┐
            ▼               ▼
       RNA-seq biótico   RNA-seq abiótico
       STAR              STAR
       featureCounts     featureCounts
       TPM               TPM
            └──────┬────────┘
                   ▼
        classificação por tratamento
        strict / relaxed / other
                   │
                   ▼
         tradução de todas as sORFs
                   │
          ┌────────┴─────────┐
          ▼                  ▼
   testabilidade por MS   banco target
                          sORF_ + CANONICAL_
          │                   │
          │                   ▼
          │                 Comet
          │                   │
          │                   ▼
          │              Crux make-pin
          │                   │
          │                   ▼
          │                Percolator
          └──────────┬────────┘
                     ▼
           evidência MS por sORF
                     │
                     ▼
          relatório final integrado
```

Principal output:

```text
results/08_final/sorfs_final_report.tsv
```

## Requisitos

Testado em Linux/WSL2.

Ferramentas principais:

- Snakemake
- Conda/Micromamba
- Python
- STAR
- featureCounts
- samtools
- bedtools
- MiPepid
- Comet
- Crux Toolkit
- Percolator
- ThermoRawFileParser
- Mono

Ambientes Conda:

```text
envs/
├── bioinfo.yaml
├── mipepid.yaml
└── ms.yaml
```

O ThermoRawFileParser usa Mono instalado no sistema.

## Estrutura

```text
.
├── Snakefile
├── config.yaml
├── README.md
├── docs/
│   └── MS_VALIDATION.md
├── envs/
├── scripts/
├── tools/
├── data/
│   └── input/
└── results/
    ├── 05_quantification/
    ├── 06_results/
    ├── 07_ms_validation/
    └── 08_final/
```

## Configuração básica

Referências:

```yaml
genome_fasta: "data/input/reference/genoma.fna"
annotation_gff: "data/input/reference/annotation.gff3"
proteome_fasta: "data/input/reference/protein.faa"
```

Parâmetros principais:

```yaml
min_aa_length: 3
max_aa_length: 100
tpm_threshold: 1.0
min_libraries: 1
read_length: 150
threads: 4
```

Tratamento:

```yaml
treatment_specificity:
  relaxed_min_treated: 2
  strict_min_treated: 3
  max_control: 0
```

## Escopo da análise

O pipeline suporta dois modos definidos por `analysis_scope` em `config.yaml`.

### `analysis_scope: "lncrna"`

Mantém apenas candidatos que se sobrepõem, na mesma fita, a anotações compatíveis com lncRNA. Esse modo preserva o comportamento utilizado no piloto original.

### `analysis_scope: "genome"`

Mantém todos os candidatos classificados como `coding` pelo MiPepid que passam pelo filtro de comprimento, independentemente de sua associação com lncRNAs.

Nos dois modos, o arquivo operacional consumido pelas etapas downstream é:

```text
results/03_consensus/sorfs_candidates.bed
```

No modo genome-wide, a anotação de referência não exclui candidatos. Ela é usada para descrever o contexto genômico de cada sORF.

A tabela de contexto é:

```text
results/03_consensus/sorfs_genomic_context.tsv
```

Ela inclui:

- `genomic_context`;
- `same_strand_contexts`;
- `overlap_feature_types`;
- `overlap_gene_ids`;
- `antisense_overlap`;
- `antisense_contexts`.

As principais classes de contexto são `protein_coding`, `lncRNA`, `pseudogene`, `other_ncRNA`, `other_genic`, `intergenic` e `mixed`. Sobreposições na fita oposta são registradas separadamente e não alteram automaticamente a classificação principal.

## RNA-seq

As bibliotecas e seus metadados são definidos em `config.yaml`.

Fluxo:

```text
SRA → FASTQ → STAR → featureCounts → TPM
```

Categorias:

```text
both_treated_strict
biotic_treated_strict
abiotic_treated_strict
both_treated_relaxed
biotic_treated_relaxed
abiotic_treated_relaxed
other
```

`other` não significa ausência de expressão.

Output:

```text
results/06_results/sorfs_final_report.tsv
```

No conjunto piloto, 22.462 sORFs foram mantidas.

## Espectrometria de massas

As frações são configuradas assim:

```yaml
ms_fractions:
  - "fracao_1"
  - "fracao_2"

ms_raw_files:
  fracao_1: "data/input/ms_raw/arquivo_1.raw"
  fracao_2: "data/input/ms_raw/arquivo_2.raw"
```

O número de frações é arbitrário. Cada uma é processada independentemente:

```text
RAW → indexed mzML → Comet → pepXML
```

A documentação técnica completa está em:

```text
docs/MS_VALIDATION.md
```

## Banco de busca

Todas as sORFs do relatório de RNA-seq são traduzidas:

```text
results/07_ms_validation/sorfs_translated.faa
```

O banco combina:

```text
sORF_<id>
CANONICAL_<id>
```

No conjunto piloto:

```text
22.462 sORFs
30.854 proteínas canônicas
53.316 sequências target
```

Os decoys são gerados pelo próprio Comet.

## Testabilidade por MS

`assess_ms_testability.py` verifica se cada sORF gera ao menos um peptídeo compatível com as restrições da busca.

Output:

```text
results/07_ms_validation/sorfs_ms_testability.tsv
```

Resultado:

```text
19.319 testáveis por MS
3.143 não testáveis
```

Isso permite distinguir `not_testable` de `no_ms_evidence`.

`not_testable` é uma limitação operacional da estratégia proteômica e não evidência de ausência de tradução.

## Evidência MS

`summarize_ms_evidence.py` integra resultados de peptídeo e PSM do Percolator.

Classes:

```text
rigorous_unique
rigorous_shared_sorf
exploratory_unique
exploratory_shared_sorf
shared_with_canonical
no_ms_evidence
not_testable
```

Critérios:

```text
q <= 0.01  → rigoroso
q <= 0.05  → exploratório
```

Peptídeos compartilhados com proteínas canônicas não são evidência específica de uma nova microproteína. Peptídeos compartilhados entre várias sORFs também não resolvem inequivocamente uma única candidata.

Output:

```text
results/07_ms_validation/sorfs_ms_evidence.tsv
```

## Resultado proteômico do conjunto piloto

```text
rigorous_unique:             2
rigorous_shared_sorf:        0
exploratory_unique:          4
exploratory_shared_sorf:     9
shared_with_canonical:       1
no_ms_evidence:         19.303
not_testable:             3.143
```

Assim:

```text
2 sORFs têm evidência exclusiva rigorosa
6 sORFs têm evidência exclusiva até q <= 0.05
```

Os dois candidatos `rigorous_unique` pertencem a:

```text
treatment_pattern = other
```

Isso reforça a decisão de não filtrar a proteômica apenas por `strict`/`relaxed`.

## Relatório final

`build_final_report.py` integra:

```text
results/06_results/sorfs_final_report.tsv
+
results/07_ms_validation/sorfs_ms_evidence.tsv
```

e produz:

```text
results/08_final/sorfs_final_report.tsv
```

O relatório preserva todas as 22.462 sORFs e reúne RNA-seq, padrão de tratamento, comprimento, testabilidade por MS, classe de evidência, q-values, peptídeos, PSMs e frações.

## Execução

Dry-run:

```bash
snakemake --use-conda --cores 1 -n -p
```

Execução:

```bash
snakemake --use-conda --cores 4 -p
```

Alvo final:

```bash
snakemake --use-conda --cores 4 -p     results/08_final/sorfs_final_report.tsv
```

## Principais outputs

```text
results/03_consensus/sorfs_candidates.bed
    candidatos após seleção do escopo

results/03_consensus/sorfs_genomic_context.tsv
    contexto genômico dos candidatos

results/06_results/sorfs_final_report.tsv
    relatório transcriptômico

results/07_ms_validation/sorfs_translated.faa
    sORFs traduzidas

results/07_ms_validation/target_database.fasta
    banco target

results/07_ms_validation/sorfs_ms_testability.tsv
    testabilidade por MS

results/07_ms_validation/sorfs_ms_evidence.tsv
    evidência proteômica por sORF

results/08_final/sorfs_final_report.tsv
    relatório integrado final
```

## Limitações principais

- TPM não substitui análise estatística de expressão diferencial.
- `strict`, `relaxed` e `other` são categorias operacionais.
- A classificação do contexto genômico depende da qualidade e da nomenclatura da anotação de referência. No modo `lncrna`, a anotação também determina quais candidatos são mantidos.
- Ausência de evidência MS não demonstra ausência de tradução.
- `not_testable` deve ser separado de `no_ms_evidence`.
- Peptídeos compartilhados entre sORFs não resolvem uma candidata individual.
- Peptídeos compartilhados com proteínas canônicas não são evidência específica de nova microproteína.
- q-values de PSM e de peptídeo representam níveis estatísticos diferentes.
- q <= 0.05 é considerado exploratório.
- Parâmetros de MS devem ser revisados para cada novo experimento.

Detalhes da validação proteômica:

```text
docs/MS_VALIDATION.md
```

## Estado atual

O workflow foi testado com:

```text
12 bibliotecas de RNA-seq
2 frações de espectrometria de massas
22.462 sORFs no relatório final
```

Principal produto:

```text
results/08_final/sorfs_final_report.tsv
```
