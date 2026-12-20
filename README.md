# Tree-based scan na mortalidade por câncer (Minas Gerais × Brasil, 2024)

Código da Monografia II de David Souza do Nascimento (Ciência da Computação, UFOP, 2026), orientada pelo Prof. Ivair Ramos Silva.

Implementação em R do *tree-based scan* (Kulldorff, Fang e Walsh, 2003), com a árvore da CID-10 representada por uma matriz de incidência e o teste de Monte Carlo feito em lotes.

## Como rodar

Usei o R 4.6.2, só com funções nativas (nenhum pacote).

1. Deixe os arquivos de dados na pasta `dados/`.
2. Rode `treescan.R` a partir da pasta do repositório (`Rscript treescan.R`, ou abra no RStudio com essa pasta como diretório de trabalho).

No início do script:

- `MODO <- "teste"` reproduz o exemplo ilustrativo da monografia (Tabela 3.1) e confere os valores.
- `MODO <- "real"` roda a análise principal. As saídas vão para `dados/resultados/`.
- Para a análise de sensibilidade, descomente a linha `EXCLUIR_CODIGOS` com C76 a C80. As saídas vão para `dados/resultados_sensibilidade/`.

Semente: 42. Réplicas de Monte Carlo: 9.999, em lotes de 500.

## Dados

- `obitos_MG_2024.csv` e `obitos_BR_2024.csv`: óbitos por residência segundo categoria CID-10, Capítulo II, 2024, exportados do TabNet (SIM/DATASUS) em 16/11/2026.
- `CID-10-GRUPOS.CSV`, `CID-10-CATEGORIAS.CSV`, `CID-10-SUBCATEGORIAS.CSV`: tabelas da CID-10 do DATASUS, usadas para montar a árvore.

## Saídas

- `todos_os_nos.csv`: casos, esperados, razão O/E, RR, LLR e valor-p de cada nó.
- `clusters.csv` e `tabela_clusters.tex`: clusters não sobrepostos.
- `top10_categorias.csv`: categorias com mais óbitos.
- `arvore_completa` e `arvore_clusters` (.pdf e .png): árvores coloridas pela razão O/E.
- `hist_llr_nula.png`: distribuição da LLR máxima sob H0.
- `hierarquia_cid10.csv`: árvore usada na análise.
