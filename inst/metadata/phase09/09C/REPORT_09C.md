# canonDiscrim 0.8.0.9003 | Phase 09C

## Entrega

A versão 0.8.0.9003 tem como base o checkpoint 0.8.0.9002. Foram produzidos 40 infográficos originais em inglês, com textos editáveis, elementos vetoriais, numeração sequencial, fonte científica e funções relacionadas. O conjunto contém 37 diagramas conceituais (incluindo 10 esquemas geométricos) e três painéis numéricos baseados em referenciais Python anteriores. Nenhuma figura conceitual é apresentada como resultado observado. As três figuras numéricas identificam explicitamente o caráter independente da referência e usam CSVs congelados das fases anteriores. Não foram gerados novos resultados estatísticos em R.

Os infográficos abrangem fundamentos da CDA; diagnóstico e geometria; atribuição clássica e avançada; Shapley, dominância e commonality; bootstrap e estabilidade; interpretação gráfica; delineamentos agrícolas; predição e relatórios. Cada painel apresenta um controle de interpretação. Os DRCs assinados, a distinção entre DRC paralelo e total, as limitações inferenciais em modelos regularizados, a calibração incompleta dos intervalos e a prevenção de vazamento de dados são explicitadas. As figuras 12, 26 e 39 são os três painéis numéricos. O painel 26 representa o piloto de reamostragem de blocos, não validação de toda a classe de delineamentos em parcelas subdivididas.

## Integração

As 22 vinhetas existentes recebem uma seção de aprendizado visual; 92 vínculos figura-vinheta e 74 funções públicas distintas são mapeados. As 40 imagens estão em `vignettes/figures/infographics`, com nomes numerados curtos para portabilidade, e um índice CSV detalhado. As nove figuras de referência anteriores foram preservadas. A vinheta 20 continua integradora. Não houve alteração de estimadores, funções R ou assinaturas públicas. A fase 09D ainda deverá auditar a cobertura de exemplos contrastantes para as 104 funções públicas.

O atlas PDF contém 40 páginas vetoriais e marcadores de navegação. O atlas HTML é autocontido, com SVGs originais incorporados. As 22 prévias HTML foram atualizadas com a incorporação dos ativos da fase 09C; são prévias de leitura, não resultados de execução knitr/R. O processo de geração e validação é reproduzível pelos scripts Python e arquivos de conteúdo e dados congelados. As figuras são originais; as referências científicas são as já registradas nas fases anteriores e no índice.

## Verificação

- 325/325 verificações estruturais e 134/134 contratuais, e cinco testes do validador.
- 193/193 verificações específicas de ativos: XML, dimensões, ausência de imagens raster e ativos externos nos SVGs novos, metadados de acessibilidade, referências à API, vínculos com as vinhetas, incorporação dos 40 SVGs no atlas HTML e nas 22 prévias, integridade dos marcadores e presença de texto extraível dentro das páginas PDF.
- A regeneração dos 40 SVGs e do índice, com a mesma fonte e ambiente, reproduziu os arquivos byte a byte. A primeira comparação do índice encontrou apenas diferença de finais de linha; normalizada pelo arquivo do gerador. O Pandoc inicialmente transformava SVGs em elementos inline; o gerador de prévias foi atualizado para manter os novos ativos em URIs de dados isoladas e responsivas; a verificação posterior passou.
- Todas as páginas PDF foram rasterizadas para inspeção visual em mosaicos; a figura 26 corrigida também foi renderizada individualmente. O PDF final não possui imagens raster incorporadas. A inspeção de qualidade não constitui teste de acessibilidade formal nem certificação científica.

## Pendências

R e Rscript não estão disponíveis. Rmd, referências cruzadas no processo de knitting, gráficos do pacote, browser Shiny e R CMD check precisam de validação local. Mantêm-se as pendências de inferência, calibração, métodos não implementados e identidade do mantenedor já registradas no checkpoint anterior. A fase 09C não corrige subcobertura, não implementa métodos esparsos adicionais e não certifica as estimativas. Não publicar o pacote antes das etapas de validação final.
