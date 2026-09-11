# sORF Pipeline

Pipeline em Snakemake para predição de sORFs em escala genômica ou restrita a lncRNAs, integração com RNA-seq, anotação de contexto genômico e validação opcional por espectrometria de massas.

Desenvolvido e testado em *Theobroma cacao*, com configuração centralizada em `config.yaml`.

## Objetivo

O workflow integra:

1. predição computacional de sORFs;
2. evidência transcriptômica por RNA-seq;
3. evidência proteômica opcional por espectrometria de massas.

O pipeline pode terminar após a etapa de RNA-seq (`enable_ms: false`) ou seguir para validação proteômica (`enable_ms: true`). Quando MS está habilitado, a classificação de RNA-seq é usada para interpretação, mas **não exclui candidatas da proteômica**: todas as sORFs mantidas após a etapa transcriptômica são traduzidas e avaliadas por MS.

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
       relatório final de RNA-seq
       sorfs_rnaseq_report.tsv
                   │
             enable_ms ?
              /      \
           false      true
             │          │
             │          ▼
             │   tradução das sORFs
             │          │
             │   ┌──────┴──────────┐
             │   ▼                 ▼
             │ testabilidade    banco target
             │ por MS           sORF_ + CANONICAL_
             │                     │
             │                     ▼
             │                   Comet
             │                     │
             │                     ▼
             │                Crux make-pin
             │                     │
             │                     ▼
             │                  Percolator
             │          └──────────┬──────────┘
             │                     ▼
             │           evidência MS por sORF
             │                     │
             └─────────────────────┴──► relatório integrado
```

Outputs finais, conforme a configuração:

```text
enable_ms: false → results/06_results/sorfs_rnaseq_report.tsv
enable_ms: true  → results/08_final/sorfs_final_report.tsv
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

Quando `enable_ms: true`, também são necessários:

- Comet
- Crux Toolkit / Percolator
- ThermoRawFileParser
- Mono

Ambientes Conda:

```text
envs/
├── bioinfo.yaml
├── mipepid.yaml
└── ms.yaml
```

O ThermoRawFileParser usa Mono instalado no sistema e só é necessário quando a etapa de MS está habilitada.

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

Referências básicas:

```yaml
genome_fasta: "data/input/reference/genoma.fna"
annotation_gff: "data/input/reference/annotation.gff3"
```

O proteoma canônico só é obrigatório quando `enable_ms: true`:

```yaml
proteome_fasta: "data/input/reference/protein.faa"
```

Parâmetros principais:

```yaml
analysis_scope: "genome"
min_aa_length: 3
max_aa_length: 100
tpm_threshold: 1.0
min_libraries: 3
enable_ms: false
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

No modo `analysis_scope: "genome"`, os sORFs podem se sobrepor extensamente. Por isso, a quantificação principal usa `featureCounts -O --fraction`: fragmentos que sobrepõem múltiplos sORFs têm sua contribuição dividida entre as features compatíveis, evitando inflação artificial das contagens. No modo `lncrna`, o workflow preserva o comportamento histórico com `-O`.

As contagens fracionárias são preservadas durante o merge das bibliotecas e o cálculo de TPM é feito com valores `float`. As etapas de merge e TPM operam em streaming para limitar o uso de memória em análises genome-wide com milhões de candidatos.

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

Outputs:

```text
results/06_results/sorfs_final_report.tsv
    tabela transcriptômica intermediária

results/06_results/sorfs_rnaseq_report.tsv
    relatório final de RNA-seq com contexto genômico
```

Com `min_libraries: 3`, um sORF precisa apresentar TPM >= 1 em pelo menos três bibliotecas do grupo para permanecer no conjunto robusto. `min_libraries: 1` pode ser usado como configuração exploratória, por exemplo em testes.

## Espectrometria de massas

A etapa de MS é opcional e controlada por:

```yaml
enable_ms: false
```

Com `enable_ms: false`, o workflow termina em:

```text
results/06_results/sorfs_rnaseq_report.tsv
```

Para executar também a validação proteômica:

```yaml
enable_ms: true
```

Nesse modo, `proteome_fasta`, `ms_fractions` e `ms_raw_files` também precisam estar configurados.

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

Dry-run do alvo configurado:

```bash
snakemake --use-conda --cores 1 -n -p
```

Execução do alvo configurado:

```bash
snakemake --use-conda --cores 4 --resources sra_download=1 -p
```

Com `enable_ms: false`, `rule all` termina em:

```text
results/06_results/sorfs_rnaseq_report.tsv
```

Com `enable_ms: true`, `rule all` termina em:

```text
results/08_final/sorfs_final_report.tsv
```

Também é possível solicitar explicitamente apenas o relatório de RNA-seq:

```bash
snakemake --use-conda --cores 4 --resources sra_download=1 -p \
  results/06_results/sorfs_rnaseq_report.tsv
```

## Principais outputs

```text
results/03_consensus/sorfs_candidates.bed
    candidatos após seleção do escopo

results/03_consensus/sorfs_genomic_context.tsv
    contexto genômico dos candidatos

results/06_results/sorfs_final_report.tsv
    tabela transcriptômica intermediária

results/06_results/sorfs_rnaseq_report.tsv
    relatório final de RNA-seq com contexto genômico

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

### Execução genome-wide de RNA-seq

Com `analysis_scope: "genome"`, `tpm_threshold: 1.0` e `min_libraries: 3`, o workflow foi executado com 12 bibliotecas de RNA-seq de *Theobroma cacao*.

```text
7.270.398  candidatos após MiPepid + filtro de comprimento
250.365    sORFs com suporte transcriptômico robusto
```

Distribuição do contexto genômico entre as 250.365 sORFs:

```text
protein_coding   132.110
intergenic       116.315
lncRNA             1.038
pseudogene           733
mixed                140
other_ncRNA           29
```

Considerando também contextos `mixed`, 1.121 sORFs do conjunto robusto apresentam associação com lncRNA na mesma fita.

O produto final desse modo, quando `enable_ms: false`, é:

```text
results/06_results/sorfs_rnaseq_report.tsv
```

### Piloto original com espectrometria de massas

A validação proteômica original foi executada com 22.462 sORFs transcriptomicamente suportadas e duas frações de MS. Os resultados proteômicos descritos acima correspondem a esse conjunto piloto. Com `enable_ms: true`, o produto final integrado é:

```text
results/08_final/sorfs_final_report.tsv
```
