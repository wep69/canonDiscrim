# canonDiscrim: roteiro de modernização

Versão congelada: 0.1.0.9000. Meta 1.0.0 condicionada à validação.

| Versão | Escopo | Entrega verificável |
|---|---|---|
| 0.1.1 | 01B–01E: auditoria, validador, contratos | riscos críticos caracterizados, testes de regressão e fonte versionada |
| 0.2.0 | 02A–02E: SSCP, espectro, pesos, regularização, CDA generalizada | identidade H/E/T quando aplicável, espectro completo, paridade e acessores |
| 0.3.0 | 03A–03G: coeficientes, estruturas, potência, DRC, Singh/Mahalanobis, critérios incrementais e tabelas | métricas com unidades, sinal, denominadores e verificações |
| 0.4.0 | 04A–04F: Shapley exato/aproximado, dominância, commonality, subespaços, comparação | estimandos definidos, testes de axiomas, custo e erro Monte Carlo |
| 0.5.0 | 05A–05G: bootstrap, alinhamento, contribuições, intervalos, rankings, seleção, regiões | refits fiéis, falhas registradas e cobertura avaliada |
| 0.6.0 | 06A–06H: figuras sem/com bootstrap, matrizes H/E, HE 2D/3D, biplots, interatividade e exportação | dados gráficos reproduzíveis, escalas explícitas, sem eixos artificiais |
| 0.7.0 | 07A–07E: delineamentos, fatoriais, contrastes, dependência e aplicações | unidade experimental, hipótese e erro apropriados |
| 0.8.0 | 08A–08E: regularização, esparsidade, resistência, validação preditiva, Shiny | capacidades distintas e validação sem vazamento |
| 0.9.0 | 09A–09F: benchmarks, vinhetas, infográficos, manual, referências, Windows 11 | documentação e scripts reproduzíveis |
| 1.0.0 | 10A–10E: validação local, correções, check, release, artigo | aprovação dos gates bloqueantes |

## Prioridades científicas

Separar importância estrutural, algébrica, geométrica, incremental, compartilhada e preditiva. Não reduzir indiscriminadamente as métricas a percentuais; contribuições assinadas devem preservar o sinal. Tabelas em formatos longo e comparativo, com e sem reamostragem; intervalos, frequência de seleção e ranking devem corresponder ao estimando. A geometria H/E deve utilizar o ajuste efetivo, não outro modelo recalculado. Em 3D, exigir posto suficiente, distinguir dispersão de confiança e informar a escala da hipótese. Métodos novos são candidatos de pesquisa, não resultados estabelecidos.

## Próxima subfase: 01B

1. Revisar os contratos matemáticos da CDA clássica e ponderada, regularização e inferência.
2. Formalizar os contraexemplos e testes de referência para R01–R09 e R14.
3. Delimitar hipóteses nulas globais e sequenciais; não certificar inferência regularizada sem calibração.
4. Registrar critérios de tolerância por escala e método.
5. Manter a fonte congelada; qualquer alteração posterior deve receber versão própria e diff rastreável.
