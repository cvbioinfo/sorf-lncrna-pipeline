# Pipeline de Predição e Validação de Micropeptídeos em lncRNAs

Pipeline automatizado em **Snakemake** para identificar sORFs (*small Open Reading Frames*) candidatas a micropeptídeos codificados em regiões de lncRNA e priorizá-las por evidências independentes de expressão por RNA-seq e espectrometria de massas.

O pipeline foi originalmente desenvolvido e testado em *Theobroma cacao* (GCF_000208745.1), mas foi estruturado para ser adaptável a outras espécies de plantas com genoma, anotação e proteoma de referência disponíveis.

A configuração do experimento, incluindo referências, bibliotecas de RNA-seq, metadados de tratamento e dados de espectrometria de massas, é controlada pelo arquivo `config.yaml`.

---

## Visão geral do pipeline

```text
Genoma + GFF3
    │
    ├─► Split em fragmentos sem N
    │
    ▼
MiPepid
(senso + reverso complementar)
    │
    ▼
Conversão de coordenadas
(fragmento → genoma)
    │
    ▼
Filtro por tamanho
+ classificação "coding"
    │
    └───────────────────────────────┐
                                    ▼
                         Extração de regiões lnc_RNA
                                    │
                                    ▼
                     Interseção por fita (bedtools -s)
                                    │
                                    ▼
                       sORFs candidatas em lncRNAs
                                    │
                 ┌──────────────────┴──────────────────┐
                 ▼                                     ▼
        RNA-seq biótico                         RNA-seq abiótico
        STAR → featureCounts → TPM              STAR → featureCounts → TPM
                 │                                     │
                 └──────────────────┬──────────────────┘
                                    ▼
                       Preservação dos TPMs individuais
                                    │
                                    ▼
                  Classificação por tratamento/estressor
                                    │
                    ┌───────────────┴────────────────┐
                    ▼                                ▼
             strict: 3/3 tratados              relaxed: ≥2/3 tratados
                    │                                │
             0/3 controles                     0/3 controles
                    └───────────────┬────────────────┘
                                    ▼
                      Priorização das candidatas
                                    │
                                    ▼
                    Tradução + banco de dados alvo
                     (sORF_ + CANONICAL_)
                                    │
                                    ▼
                      Comet + decoy nativo
                                    │
                                    ▼
                           Crux make-pin
                                    │
                                    ▼
                          Crux percolator
                                    │
                                    ▼
                     Lista final de candidatas
                   com q-value e evidências
```

A etapa de RNA-seq mantém os valores de TPM de cada biblioteca individual. Isso permite distinguir expressão geral de padrões associados especificamente ao tratamento dentro de cada tipo de estressor.

---

## Requisitos

### Sistema

O pipeline requer um ambiente Linux.

Testado em Linux/WSL2.

Para gerenciamento dos ambientes, recomenda-se `micromamba` ou `conda`.

### Ferramentas externas ao conda

O `ThermoRawFileParser` não é instalado pelo conda neste pipeline e é necessário apenas quando os dados de espectrometria de massas estão em formato `.raw` compatível.

Em sistemas Debian/Ubuntu:

```bash
sudo apt install mono-complete
```

Em Fedora:

```bash
sudo dnf install mono-devel
```

Em alguns sistemas Fedora, pode ser necessário também:

```bash
sudo dnf install libxcrypt-compat
```

O MiPepid também é mantido fora dos ambientes principais e deve ser instalado em:

```text
tools/MiPepid/
```

### Ferramentas gerenciadas por conda/micromamba

As definições dos ambientes estão em `envs/`.

Entre as ferramentas utilizadas estão:

- STAR
- subread / featureCounts
- sra-tools
- gffread
- bedtools
- Biopython
- pandas
- samtools
- comet-ms
- crux-toolkit

---

## Estrutura de diretórios

```text
projeto/
├── Snakefile
├── config.yaml
├── envs/
│   ├── bioinfo.yaml
│   ├── mipepid.yaml
│   └── ms.yaml
├── scripts/
│   ├── bed_to_saf.py
│   ├── build_decoy_database.py
│   ├── build_target_database.py
│   ├── compute_tpm_and_filter_streaming.py
│   ├── convert_mipepid_coords.py
│   ├── filter_percolator_sorfs.py
│   ├── filter_sorfs_by_length.py
│   ├── generate_revcomp_fasta.py
│   ├── intersect_biotic_abiotic.py
│   ├── intersect_...
│   ├── merge_counts.py
│   ├── split_genome_by_gaps.py
│   └── translate_validated_sorfs.py
├── tools/
│   ├── MiPepid/
│   └── ThermoRawFileParser/
├── data/
│   └── input/
│       ├── reference/
│       └── ms_raw/
└── results/
```

O diretório `results/` é gerado progressivamente pelo Snakemake.

---

## Referências de entrada

O pipeline requer três referências principais:

```yaml
genome_fasta: "data/input/reference/genoma.fna"
annotation_gff: "data/input/reference/annotation.gff3"
proteome_fasta: "data/input/reference/protein.faa"
```

O genoma e o GFF3 devem corresponder à mesma montagem.

O proteoma é utilizado para separar as sequências candidatas de regiões anotadas como proteínas canônicas e construir o banco de dados utilizado na etapa de proteômica.

---

## Anotação de lncRNAs

A etapa de filtragem de lncRNAs assume, por padrão, que os lncRNAs estão anotados como:

```text
lnc_RNA
```

na coluna 3 do GFF3.

Antes de adaptar o pipeline para uma nova espécie, verifique os tipos de feature presentes:

```bash
awk -F'\t' '{print $3}' annotation.gff3 | sort -u
```

Caso a anotação utilize outra convenção, como `ncRNA`, a regra `filter_lncrna` do `Snakefile` deve ser ajustada.

A interseção é feita considerando a orientação da fita:

```text
bedtools intersect -s
```

Isso evita classificar como lncRNA uma sORF que esteja sobreposta apenas à fita oposta.

---

## RNA-seq

As bibliotecas de RNA-seq são especificadas em:

```yaml
rnaseq:
  biotic:
    - "SRR..."
    - "SRR..."

  abiotic:
    - "ERR..."
    - "ERR..."
```

Cada biblioteca também deve possuir metadata:

```yaml
metadata:
  SRRXXXX:
    condition: "biotic"
    treatment: "control"

  SRRYYYY:
    condition: "biotic"
    treatment: "treated"
```

Os valores esperados para `condition` são:

```text
biotic
abiotic
```

e para `treatment`:

```text
control
treated
```

O pipeline usa essa metadata para separar as réplicas em quatro grupos:

```text
biotic_control
biotic_treated
abiotic_control
abiotic_treated
```

Essa separação é importante porque simplesmente detectar uma sORF em RNA-seq biótico ou abiótico não demonstra que ela está associada ao tratamento.

---

## Download e processamento das bibliotecas

As bibliotecas SRA/ENA são baixadas usando `prefetch` e convertidas com `fasterq-dump`.

O cache pode ser configurado em:

```yaml
sra_cache_dir: "/home/caio/sra_cache"
```

Quando:

```yaml
cleanup_sra: true
```

o arquivo `.sra` é removido após a conclusão bem-sucedida do processamento da biblioteca.

Os FASTQ temporários também são removidos após o alinhamento, enquanto os resultados permanentes, como BAM, logs e arquivos de junção do STAR, são preservados.

---

## Alinhamento com STAR

O alinhamento é realizado com STAR.

O comprimento dos reads é definido em:

```yaml
read_length: 150
```

e utilizado para calcular:

```text
sjdbOverhang = read_length - 1
```

Por exemplo:

```text
read_length = 150
sjdbOverhang = 149
```

O número de threads do STAR é configurado por:

```yaml
threads: 4
```

A quantidade efetiva de jobs simultâneos também deve ser escolhida de acordo com a memória disponível.

A construção do índice STAR pode exigir vários gigabytes de RAM, especialmente para genomas vegetais.

---

## Quantificação da expressão

A quantificação das sORFs é realizada com:

```text
STAR
  ↓
featureCounts
  ↓
contagens por sORF
  ↓
TPM
```

O pipeline utiliza featureCounts em modo não estratificado por fita:

```text
-s 0
```

Esse valor foi utilizado no conjunto de dados piloto.

Para um dataset novo, a escolha de strandedness deve ser verificada experimentalmente.

As três possibilidades principais são:

```text
-s 0
-s 1
-s 2
```

Uma estratégia recomendada é comparar a porcentagem de reads atribuídos por cada configuração em uma biblioteca representativa contra os genes anotados.

---

## TPM e réplicas biológicas

O pipeline calcula TPM individualmente para cada biblioteca.

Os arquivos:

```text
results/05_quantification/biotic_tpm_filtered.tsv
results/05_quantification/abiotic_tpm_filtered.tsv
```

preservam as colunas:

```text
TPM_<biblioteca>
```

para cada uma das bibliotecas do grupo.

Além disso, são registrados:

```text
n_libraries_expressed
libraries_expressed
```

onde uma biblioteca é considerada expressa quando:

```text
TPM >= tpm_threshold
```

O valor atual é:

```yaml
tpm_threshold: 1.0
```

Portanto:

```text
TPM >= 1
```

é considerado expressão detectável para essa etapa de triagem.

---

## Filtro inicial de bibliotecas

O parâmetro:

```yaml
min_libraries: 1
```

é mantido permissivo na etapa de geração do conjunto filtrado.

A razão é evitar que candidatas sejam eliminadas antes de serem avaliadas em relação ao padrão de tratamento.

A especificidade entre controle e tratamento é determinada posteriormente, na etapa `intersect_conditions`.

Em outras palavras:

```text
min_libraries
```

não é o critério final de especificidade.

---

## Especificidade por tratamento

A etapa `intersect_conditions` combina as informações de expressão biótica e abiótica e preserva os TPMs individuais das 12 bibliotecas.

Os critérios são definidos no `config.yaml`:

```yaml
treatment_specificity:
  relaxed_min_treated: 2
  strict_min_treated: 3
  max_control: 0
```

### Classificação strict

Uma sORF é `strict` quando apresenta:

```text
>= 3 bibliotecas tratadas expressas
<= 0 bibliotecas controle expressas
```

Com três réplicas tratadas e três réplicas controle, isso corresponde a:

```text
3/3 tratados
0/3 controles
```

São produzidas três categorias possíveis:

```text
biotic_treated_strict
abiotic_treated_strict
both_treated_strict
```

`both_treated_strict` significa que o padrão foi observado simultaneamente nos grupos biótico e abiótico.

### Classificação relaxed

Uma sORF é `relaxed` quando apresenta:

```text
>= 2 bibliotecas tratadas expressas
<= 0 bibliotecas controle expressas
```

Com três réplicas, o caso não estrito corresponde a:

```text
2/3 tratados
0/3 controles
```

São produzidas:

```text
biotic_treated_relaxed
abiotic_treated_relaxed
both_treated_relaxed
```

As candidatas `strict` são classificadas primeiro. Portanto, uma sORF expressa em 3/3 tratadas não aparece também na categoria `relaxed`.

### Significado de "0/3 controles"

`0/3 controles` significa:

> nenhuma das três bibliotecas controle atingiu o limiar de expressão definido por `tpm_threshold`.

Isso não significa necessariamente que o TPM seja exatamente zero nas três bibliotecas.

Por exemplo, com:

```yaml
tpm_threshold: 1.0
```

os valores:

```text
0.6
0.7
0.2
```

resultam em:

```text
0/3 controles expressos
```

mesmo que nenhum deles seja literalmente zero.

---

## Interpretação biológica da classificação

As categorias `strict` e `relaxed` são critérios de triagem baseados na consistência de expressão entre réplicas.

Elas permitem priorizar candidatas que:

1. aparecem consistentemente nas bibliotecas tratadas;
2. não atingem o limiar de detecção nas bibliotecas controle;
3. podem estar associadas ao estressor analisado.

Entretanto, essas categorias não constituem, isoladamente, uma prova de expressão diferencial.

Uma candidata `strict` deve ser interpretada como:

```text
padrão de expressão compatível com especificidade de tratamento
```

e não automaticamente como:

```text
expressão diferencial estatisticamente significativa
```

A demonstração formal de indução ou repressão requer uma análise estatística apropriada das contagens brutas, por exemplo utilizando DESeq2, edgeR ou método equivalente, com desenho experimental adequado.

---

## Categorias de expressão

Além da classificação por tratamento, o pipeline preserva a categoria ampla original:

```text
both
biotic_only
abiotic_only
```

Essa categoria descreve a presença da sORF nos conjuntos biótico e abiótico após o filtro de expressão.

Ela é complementar à classificação:

```text
biotic_treated_strict
abiotic_treated_strict
both_treated_strict
biotic_treated_relaxed
abiotic_treated_relaxed
both_treated_relaxed
other
```

A classificação por tratamento é mais informativa para priorização de candidatos associados a estresse.

---

## Espectrometria de massas

As frações de espectrometria são configuradas em:

```yaml
ms_fractions:
  - "fracao_1"
  - "fracao_2"
```

e associadas aos arquivos reais:

```yaml
ms_raw_files:
  fracao_1: "data/input/ms_raw/arquivo1.raw"
  fracao_2: "data/input/ms_raw/arquivo2.raw"
```

Caso os arquivos já estejam em `.mzML`, a conversão por `ThermoRawFileParser` pode ser pulada quando aplicável.

Quando os dados são `.raw`, o pipeline utiliza o `ThermoRawFileParser` antes da pesquisa espectrométrica.

---

## Banco de dados de proteínas

O pipeline constrói um banco contendo as sequências candidatas e as proteínas canônicas da referência.

As sequências candidatas recebem identificadores do tipo:

```text
sORF_
```

enquanto as sequências canônicas são identificadas como:

```text
CANONICAL_
```

Essa separação permite rastrear posteriormente se uma identificação de peptídeo está associada a uma sORF candidata ou a uma proteína já anotada.

---

## Comet

A busca de espectros é realizada com Comet.

A configuração atual utiliza:

```text
digestão por tripsina
```

e modificação fixa:

```text
carbamidometilação de cisteína
```

A escolha da enzima e das modificações deve ser conferida de acordo com o protocolo experimental utilizado na geração dos espectros.

Uma limitação importante é que sORFs muito curtas podem produzir poucos peptídeos detectáveis após digestão tríptica.

Portanto, ausência de evidência por MS não implica necessariamente ausência do micropeptídeo.

---

## Decoy nativo

O pipeline constrói um banco decoy associado ao banco alvo antes da etapa de pesquisa espectrométrica.

A construção e os relatórios de colisões entre alvo e decoy são realizados pelo script:

```text
scripts/build_decoy_database.py
```

Candidatas muito curtas podem produzir sequências cuja reversão resulte na mesma sequência do alvo.

Essas situações são reportadas e devem ser consideradas na interpretação.

---

## Crux e Percolator

Após a busca do Comet, o pipeline utiliza:

```text
Crux make-pin
        ↓
Crux percolator
        ↓
FDR / q-value
```

O limiar final é configurado por:

```yaml
ms_qvalue_threshold: 0.05
```

Como referência interpretativa:

```text
0.01 = critério mais rigoroso
0.05 = critério exploratório
```

O valor `0.05` pode ser utilizado para gerar um conjunto mais amplo de candidatas para etapas posteriores de validação, mas não deve ser apresentado como equivalente a um critério de evidência mais rigoroso.

---

## Adaptação para outra espécie

Em princípio, a maior parte da adaptação pode ser realizada no `config.yaml`, mas alguns aspectos devem ser verificados manualmente.

| Parâmetro | O que verificar |
|---|---|
| `genome_fasta` | Genoma da nova espécie |
| `annotation_gff` | Anotação correspondente à mesma montagem do genoma |
| `proteome_fasta` | Proteoma da mesma referência |
| Feature `lnc_RNA` | Confirmar a nomenclatura usada no GFF3 |
| `rnaseq.biotic` | Accessions das bibliotecas bióticas |
| `rnaseq.abiotic` | Accessions das bibliotecas abióticas |
| `rnaseq.metadata` | Associação de cada biblioteca a condição e tratamento |
| `read_length` | Comprimento dos reads |
| `min_aa_length` | Tamanho mínimo das sORFs |
| `max_aa_length` | Tamanho máximo das sORFs |
| `tpm_threshold` | Limiar para considerar uma biblioteca expressa |
| `min_libraries` | Filtro inicial permissivo de bibliotecas |
| `treatment_specificity` | Critérios strict/relaxed |
| `ms_fractions` | Frações de espectrometria disponíveis |
| `ms_raw_files` | Localização dos arquivos de MS |
| `ms_qvalue_threshold` | Limiar final de q-value |

---

## Decisões que exigem checagem específica por dataset

Algumas decisões não devem ser assumidas automaticamente para uma nova espécie ou experimento.

### Strandedness

O pipeline atualmente utiliza:

```text
-s 0
```

no featureCounts.

Esse valor deve ser validado para cada novo conjunto de RNA-seq.

### Comprimento dos reads

O valor:

```yaml
read_length
```

deve corresponder ao comprimento real dos reads utilizados.

### Organização das réplicas

A metadata deve representar corretamente:

```text
controle
tratado
```

e os dois tipos de estressor:

```text
biótico
abiótico
```

Uma classificação incorreta da metadata propagará diretamente para a classificação final das sORFs.

### Correspondência entre RNA-seq e MS

A evidência de RNA-seq e a evidência de MS devem ser interpretadas levando em conta tecido, tratamento, condição experimental e material biológico utilizado.

Se o RNA-seq foi obtido de um tecido diferente daquele utilizado para MS, isso deve ser explicitado como uma limitação experimental.

---

## Como executar

Após configurar o projeto:

```bash
snakemake --cores <N> --use-conda
```

Uma execução inicial pode ser feita com:

```bash
snakemake --cores 4 --use-conda
```

Antes de uma execução completa, recomenda-se verificar o DAG:

```bash
snakemake --cores 4 --use-conda -n
```

Para visualizar os comandos:

```bash
snakemake --cores 4 --use-conda -n -p
```

Uma regra específica pode ser executada diretamente:

```bash
snakemake --cores 1 --use-conda intersect_conditions
```

---

## Resultados principais

Entre os principais arquivos produzidos estão:

```text
results/
├── ...
├── 05_quantification/
│   ├── biotic_counts.txt
│   ├── abiotic_counts.txt
│   ├── biotic_tpm_filtered.tsv
│   ├── abiotic_tpm_filtered.tsv
│   ├── per_sample/
│   └── sorfs.saf
│
└── 06_results/
    └── sorfs_final_report.tsv
```

O arquivo:

```text
results/06_results/sorfs_final_report.tsv
```

é o principal relatório integrado da etapa de RNA-seq.

Ele contém:

- identificação da sORF;
- comprimento;
- categoria ampla biótico/abiótico;
- classificação `strict`/`relaxed`;
- número de bibliotecas expressas;
- média de TPM por grupo;
- número de controles expressos;
- número de tratados expressos;
- TPM individual de todas as bibliotecas.

Os TPMs individuais permitem auditoria direta da classificação de cada candidata.

---

## Exemplo de interpretação

Considere uma candidata com:

```text
biótico controle:
0.0
0.4
0.7

biótico tratado:
2.1
3.5
4.2
```

e:

```text
tpm_threshold = 1.0
```

Nesse caso:

```text
controle: 0/3
tratado: 3/3
```

portanto a candidata satisfaz:

```text
biotic_treated_strict
```

Se, por outro lado, os tratados fossem:

```text
2.1
0.8
4.2
```

teríamos:

```text
controle: 0/3
tratado: 2/3
```

e a candidata seria:

```text
biotic_treated_relaxed
```

---

## Limitações conhecidas

- O pipeline depende da anotação de referência para definir quais regiões são consideradas `lnc_RNA`.
- A classificação de tratamento é baseada em limiar de TPM e consistência entre réplicas, não em teste estatístico de expressão diferencial.
- Uma sORF abaixo do limiar de TPM em controles não deve ser interpretada automaticamente como biologicamente ausente nesses controles.
- A ausência de identificação por MS não demonstra necessariamente ausência do micropeptídeo.
- sORFs muito curtas podem produzir poucos peptídeos detectáveis após digestão tríptica.
- A validação por MS depende da compatibilidade entre tecido, condição experimental e material utilizado para RNA-seq.
- O pipeline não distingue automaticamente pseudogenes transcritos de lncRNAs verdadeiros; essa distinção depende da anotação.
- A escolha de strandedness do RNA-seq deve ser validada para cada dataset.
- As categorias `strict` e `relaxed` são destinadas à priorização e triagem de candidatas. A confirmação de especificidade de expressão requer análise estatística apropriada.
- Não há substituição automática de parâmetros de digestão e modificação do Comet com base no protocolo experimental; esses valores devem ser revisados para cada experimento.
- Sequências decoy que colidem com a própria sequência alvo, particularmente em sORFs muito curtas, devem ser consideradas na interpretação da evidência proteômica.

---

## Scripts principais

Os scripts próprios do pipeline incluem:

```text
scripts/
├── bed_to_saf.py
├── build_decoy_database.py
├── build_target_database.py
├── compute_tpm_and_filter_streaming.py
├── convert_mipepid_coords.py
├── filter_percolator_sorfs.py
├── filter_sorfs_by_length.py
├── generate_revcomp_fasta.py
├── intersect_biotic_abiotic.py
├── merge_counts.py
├── split_genome_by_gaps.py
└── translate_validated_sorfs.py
```

O script:

```text
intersect_biotic_abiotic.py
```

é responsável pela integração dos conjuntos biótico e abiótico e pela classificação das candidatas segundo os padrões de expressão de tratamento.

---

## Ferramentas de terceiros

[MiPepid](https://github.com/MindAI/MiPepid) · [STAR](https://github.com/alexdobin/STAR) · [subread/featureCounts](http://subread.sourceforge.net/) · [bedtools](https://bedtools.readthedocs.io/) · [sra-tools](https://github.com/ncbi/sra-tools) · [ThermoRawFileParser](https://github.com/compomics/ThermoRawFileParser) · [Comet](https://uwpr.github.io/Comet/) · [Crux](https://crux-toolkit.github.io/) · [Snakemake](https://snakemake.readthedocs.io/)

---

## Status do pipeline

O pipeline foi testado em *Theobroma cacao* com bibliotecas de RNA-seq distribuídas entre condições bióticas e abióticas, preservando os TPMs individuais das réplicas para permitir a classificação por tratamento.

A etapa de RNA-seq produz um relatório integrado com categorias:

```text
both_treated_strict
biotic_treated_strict
abiotic_treated_strict
both_treated_relaxed
biotic_treated_relaxed
abiotic_treated_relaxed
other
```

Essas categorias servem como camada de priorização antes da integração com a evidência proteômica.

A interpretação final de uma microproteína candidata deve considerar conjuntamente:

```text
predição de sORF
        +
localização em lncRNA
        +
expressão por RNA-seq
        +
especificidade de tratamento
        +
evidência por espectrometria de massas
        +
q-value / FDR
```
