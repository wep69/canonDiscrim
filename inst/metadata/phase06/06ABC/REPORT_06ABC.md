# canonDiscrim | 06A, 06B, 06C | 0.5.0.9003

## Escopo e proveniência

Checkpoint de desenvolvimento derivado do TAR.GZ 0.5.0_05EFG. Nesta etapa, a arquitetura gráfica é implementada sobre os estimandos e objetos existentes. Os estimadores não foram modificados. Não se reivindica execução de R, renderização ggplot2 ou execução de agentes independentes.

## 06A: contribuição sem bootstrap

`cda_graphics_catalog()` permite selecionar estimandos por método, métrica, escopo, unidade, dimensão, contraste e ponderação. `cda_plot_importance()` oferece painéis de pontos em escalas próprias, heatmap de ranks e perfis de rankings. Nenhum percentual comum é criado para métricas incompatíveis. Sinal, unidade, valores ausentes e rankings nativos são preservados; o ordenamento dos eixos é pela primeira ocorrência, não por uma importância combinada. Perfis exigem linhas completas por painel. O catálogo identifica colunas por ID, sem impor uma ordenação científica global. Há limites explícitos de painéis.

## 06B: contribuição com bootstrap

`cda_plot_bootstrap_importance()` usa a tabela de intervalos da fase 05D e os draws da fase 05C. Forest plots mostram estimativas originais e intervalos pontuais percentílicos, básicos ou normais. Intervalos indisponíveis são identificados com pontos vazios, sem imputação, e a faixa de contagens válidas é indicada. Boxplots empíricos distinguem distribuição amostral reestimada de intervalos e preservam o estimador de referência. Os limites originais dos intervalos não são recortados. O limite de células evita alocação excessiva. `cda_plot_rank_stability()` representa frequências Top-k, medianas e quantis de rankings, além de frequência de seleção e limiar escolhido. Quantis de ranking não são ICs populacionais; frequências não têm garantia de FDR. Os dados do gráfico e o dicionário de estimandos são recuperáveis.

## 06C: matrizes H, E e T

`cda_matrix_plot()` mostra SSCP em escala bruta, escala comum pela diagonal total observada ou estrutura de correlação de cada matriz. O mapa de calor diverge de zero e compartilha limites de cor entre painéis. A escala comum é uma transformação por congruência, que preserva a relação aditiva das matrizes em uma mesma geometria. A escala de correlação por matriz compara padrões, não magnitude. Diagonais nulas são tratadas como indefinidas. Em modelos de termos, H é a hipótese selecionada; H_model + E = T global, e T_effect = H + E. Na geometria ajustada H_plus_E não é rotulada como T observado. Não se atribui significância a entradas da matriz. Anotação opcional limitada a 15 variáveis.

## Evidências efetivas

- Validação estática: 236/236 (heurísticas estruturais, não parser R).
- Contratos: 99/99 (registros e fixtures, não execução R).
- Testes do validador: 5/5.
- Referencial independente Python: 23/23, incluindo identidades SSCP, invariância à escala comum, contribuição DRC, eficiência Shapley, hipótese ajustada, intervalos e rankings.
- Iris: 499 reamostragens estratificadas; ambos os eixos aceitos em todas as replicações no referencial. Não comprova cobertura de 95% nem comportamento de todos os casos.
- Seis figuras de referência em SVG e PNG a 300 dpi, inspecionadas visualmente em miniaturas; produzidas por NumPy/SciPy/Matplotlib, não pelo pacote R. CSVs com valores subjacentes. Os planos pseudoaleatórios Python e R não são idênticos.
- Cinco novos testes test_that, escritos e não executados. Incluem ggplot_build, correspondência de dados, limites, ausência de IC e fechamento matricial. As cinco novas funções têm três exemplos Rd contrastantes.

## Decisões e limitações

A implementação usa exclusivamente ggplot2 para gráficos R, sem nova dependência gráfica obrigatória. A escala padrão de matriz é a escala diagonal total, não correlação por matriz; os gráficos de contribuição evitam normalizar métricas diferentes. A versão 0.5.0.9003 reúne as três subfases, sem versões intermediárias separadas. O pacote ainda exige R CMD build/check, testes de renderização em diferentes dispositivos, tipografia final e testes de acessibilidade. HE plots geométricos, elipses/elipsoides, 3D interativo e exportação padronizada são 06D–06H. Pendências 05 (BCa, cobertura, delineamentos complexos) permanecem abertas.

## Referências metodológicas herdadas

Thomas (1992), Interpreting discriminant functions: A data analytic approach, DOI 10.1207/s15327906mbr2703_3; Thomas e Zumbo (1996), Using a measure of variable importance to investigate the standardization of discriminant coefficients, DOI 10.3102/10769986021002110. A geometria DRC e as regras de interpretação são preservadas conforme a consolidação anterior. Os PDFs fornecidos não são redistribuídos.
