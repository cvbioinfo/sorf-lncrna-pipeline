# Pipeline de Predição e Validação de Micropeptídeos em lncRNAs

Pipeline automatizado (Snakemake) para identificar sORFs (*small Open Reading Frames*) candidatos a micropeptídeos codificados em regiões de lncRNA do genoma de uma planta, e validar essas candidatas com duas camadas de evidência independentes: expressão por RNA-seq (sob estresse biótico e abiótico) e espectrometria de massas (shotgun proteômica).

O pipeline foi desenhado e testado originalmente em *Theobroma cacao* (GCF_000208745.1), mas é genérico o suficiente para rodar em qualquer espécie de planta com genoma e anotação de referência disponíveis — bastando alterar os caminhos e parâmetros no `config.yaml`.

## Visão geral do pipeline

```
Genoma + GFF3
    │
    ├─► Split em fragmentos sem N ─► MiPepid (senso + reverso complementar)
    │                                          │
    │                                          ▼
    │                          Conversão de coordenadas (fragmento → genoma)
    │                                          │
    │                                          ▼
    │                    Filtro por tamanho (aa) + classificação "coding"
    │                                          │
    └─► Extração de regiões lnc_RNA ─► Interseção por fita (bedtools intersect -s)
                                                │
                                                ▼
                                   sORFs candidatas (dentro de lncRNA)
                                                │
        ┌───────────────────────────────────────┴────────────────────────────┐
        ▼                                                                    ▼
  RNA-seq (biótico)                                                  RNA-seq (abiótico)
  STAR → featureCounts → TPM                                    STAR → featureCounts → TPM
        └───────────────────────────────┬────────────────────────────────────┘
                                         ▼
                    Interseção biótico × abiótico (both / biotic_only / abiotic_only)
                                         │
                                         ▼
                          Tradução + banco de dados alvo (sORF_ + CANONICAL_)
                                         │
                                         ▼
                  Comet (decoy nativo) → Crux make-pin → Crux percolator (FDR)
                                         │
                                         ▼
                       Lista final de sORFs candidatas, com q-value e
                            classificação de evidência transcricional
```

## Requisitos

### Sistema
- Linux (testado em Pop!_OS e Fedora)
- [micromamba](https://mamba.readthedocs.io/en/latest/installation/micromamba-installation.html) ou conda
- `mono` instalado via gerenciador de pacotes do sistema (não vem pelo conda) — necessário para o ThermoRawFileParser
  - Debian/Ubuntu/Pop!_OS: `sudo apt install mono-complete`
  - Fedora: `sudo dnf install mono-devel` (e, se aparecer erro `libcrypt.so.1` em ferramentas do bioconda, `sudo dnf install libxcrypt-compat`)

### Ferramentas gerenciadas via conda/mamba (ver `envs/*.yaml`)
STAR, subread (featureCounts), sra-tools, gffread, bedtools, biopython, pandas, samtools, comet-ms, crux-toolkit — todas disponíveis via bioconda.

### Ferramentas que precisam ser baixadas manualmente (não estão no conda)
- **[MiPepid](https://github.com/MindAI/MiPepid)** — clonar em `tools/MiPepid/`. Requer Python 3.9 (ambiente conda separado, ver `envs/mipepid.yaml`).
- **[ThermoRawFileParser](https://github.com/compomics/ThermoRawFileParser)** — baixar release em `tools/ThermoRawFileParser/`. Só necessário se os dados de MS estiverem em formato `.raw` (Thermo); se já tiver `.mzML`, essa etapa pode ser pulada.

## Estrutura de diretórios esperada

```
projeto/
├── Snakefile
├── config.yaml
├── envs/                      # definições de ambiente conda (mipepid.yaml, bioinfo.yaml, ms.yaml)
├── scripts/                   # scripts próprios do pipeline (ver lista abaixo)
├── tools/
│   ├── MiPepid/
│   └── ThermoRawFileParser/
├── data/input/
│   ├── reference/              # genoma.fa, anotação.gff3, proteoma.faa
│   └── ms_raw/                 # espectros .raw ou .mzML
└── results/                    # gerado automaticamente pelo Snakemake
```

## Adaptando para outra espécie

Em teoria, só o `config.yaml` precisa mudar. Checklist do que revisar:

| Parâmetro | O que verificar |
|---|---|
| `genome_fasta`, `annotation_gff`, `proteome_fasta` | Caminhos para os arquivos de referência da nova espécie |
| `annotation_gff` — nomenclatura de features | **Confirme antes de rodar**: o pipeline assume que lncRNAs estão anotados como `lnc_RNA` na coluna 3 do GFF3. Algumas anotações usam `ncRNA` ou outra convenção — rode `awk -F'\t' '{print $3}' anotacao.gff3 \| sort -u` para conferir, e ajuste a regra `filter_lncrna` no `Snakefile` se necessário |
| `rnaseq.biotic` / `rnaseq.abiotic` | Accessions SRA/ENA das bibliotecas de RNA-seq da nova espécie/condição |
| `read_length` | Comprimento do read das bibliotecas (usado para `--sjdbOverhang` do STAR) |
| `ms_fractions` / `ms_raw_files` | Frações de MS disponíveis e seus caminhos reais |
| `min_aa_length` / `max_aa_length` | Faixa de tamanho de sORF considerada (default: 3–100 aa) |
| `tpm_threshold` / `min_libraries` | Critério de expressão mínima para validar uma sORF por RNA-seq |
| `ms_qvalue_threshold` | 0.01 = critério rigoroso; 0.05 = exploratório (gera mais candidatas, confiança estatística menor) |

### Decisões que o pipeline NÃO decide sozinho — exigem checagem manual por dataset

- **Strandedness do RNA-seq** (`-s 0/1/2` no featureCounts): o pipeline está fixo em `-s 0` (unstranded), confirmado empiricamente para o piloto em cacau. Para um dataset novo, rode uma checagem rápida antes de assumir esse valor: compare a taxa de `Successfully assigned` do featureCounts com `-s 0`, `-s 1` e `-s 2` numa única biblioteca contra os genes anotados (não as sORFs) — a configuração correta se destaca claramente das outras duas.
- **Enzima de digestão no Comet**: fixo em tripsina. sORFs muito curtas podem gerar peptídeos abaixo do limite detectável por MS após digestão tríptica — isso é uma limitação conhecida da técnica, não do pipeline.
- **Modificação fixa de cisteína** (`add_C_cysteine` no Comet, carbamidometilação): assumida como ativada por padrão. Válido para a maioria dos protocolos de proteômica shotgun, mas vale confirmar no método do estudo de origem dos espectros de MS.

## Como rodar

```bash
snakemake --cores <N> --use-conda --conda-frontend mamba
```

## Limitações conhecidas

- O pipeline não distingue automaticamente entre pseudogenes transcritos e lncRNAs verdadeiros — depende inteiramente da anotação `lnc_RNA` do GFF3 de entrada.
- A validação por MS depende da disponibilidade de dados de espectrometria de massas do tecido de interesse; um descompasso de tecido entre o RNA-seq e o MS (por exemplo, folha vs. semente) deve ser documentado como limitação do estudo, não ocultado.
- Não há checagem automática de colisão entre peptídeos decoy e alvo além da etapa de relatório em `build_target_database.py` — sORFs muito curtas têm maior chance de gerar decoys palíndromos (idênticos ao próprio alvo revertido), o que é reportado mas não corrigido automaticamente.

## Ferramentas de terceiros utilizadas

[MiPepid](https://github.com/MindAI/MiPepid) · [STAR](https://github.com/alexdobin/STAR) · [subread/featureCounts](http://subread.sourceforge.net/) · [bedtools](https://bedtools.readthedocs.io/) · [sra-tools](https://github.com/ncbi/sra-tools) · [ThermoRawFileParser](https://github.com/compomics/ThermoRawFileParser) · [Comet](https://uwpr.github.io/Comet/) · [Crux](https://crux-toolkit.github.io/) · [Snakemake](https://snakemake.readthedocs.io/)
