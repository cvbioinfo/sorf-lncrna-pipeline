# Validação proteogenômica por MS

## Princípio

O banco de busca combina sORFs traduzidas (`sORF_`) e proteínas canônicas (`CANONICAL_`). Isso permite distinguir evidência específica de uma candidata de peptídeos compartilhados com outras sORFs ou proteínas anotadas.

## Unidade estatística usada no relatório final

A classificação de evidência usa **peptide-level q-value** produzido pelo Percolator:

- `q <= 0.01`: rigoroso;
- `0.01 < q <= 0.05`: exploratório.

PSM-level q-value é complementar e permanece no output detalhado. Os dois níveis não devem ser tratados como intercambiáveis.

## Especificidade

- `unique_sorf`: uma sORF, nenhuma proteína canônica;
- `shared_sorfs`: múltiplas sORFs, nenhuma proteína canônica;
- `shared_with_canonical`: pelo menos uma proteína canônica.

Confiança estatística e especificidade são colunas separadas no novo relatório (`ms_confidence`, `ms_specificity`).

## Outputs

```text
results/07_ms_validation/sorfs_ms_evidence_v2.tsv
```

Uma linha por sORF, incluindo a melhor evidência representativa.

```text
results/08_final/ms_peptides.tsv
```

Uma linha por associação sORF-peptídeo com q <= 0.05. É a tabela indicada para auditoria dos peptídeos identificados.

```text
results/08_final/sorfs_final.tsv
```

Resumo final enxuto.

## Coordenadas do peptídeo

A sequência não modificada é procurada na microproteína traduzida. Quando ocorre uma única vez, o pipeline registra a posição em aminoácidos e converte para coordenadas genômicas respeitando a fita. Quando a sequência ocorre múltiplas vezes, a tabela marca `multiple_within_sorf` e não inventa uma posição única.

## Ausência de evidência

`no_ms_evidence`: a sORF produz ao menos um peptídeo compatível com a busca, mas não houve identificação até q <= 0.05.

`not_testable`: nenhum peptídeo teórico satisfaz as restrições operacionais da busca. Isso não prova ausência de tradução.

## Parâmetros experimentais

Enzima, tolerâncias, modificações, analyzer de MS1/MS2, fragmentação, missed cleavages, faixa de comprimento e faixa de massa devem ser revisados sempre que o conjunto de MS mudar. Os parâmetros high-low usados no piloto são específicos do experimento Orbitrap Fusion atual.

<!-- FINAL_PIPELINE_V2_BEGIN -->
## Outputs MS finais

A classificacao principal continua baseada no q-value no nivel de peptideo: q <= 0.01 e rigoroso; 0.01 < q <= 0.05 e exploratorio. A especificidade (`unique_sorf`, `shared_sorfs`, `shared_with_canonical`) e registrada separadamente da confianca estatistica.

O workflow gera automaticamente `ms_peptides.tsv` com uma linha por associacao sORF-peptideo e os subconjuntos `rigorous_unique.tsv` e `exploratory_unique.tsv`.
<!-- FINAL_PIPELINE_V2_END -->
