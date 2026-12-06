# canonDiscrim 0.4.0.9004 | Subfases 05B, 05C e 05D

## Escopo e proveniência

Base: canonDiscrim_0.4.0.9001_05A_source.tar.gz. Versão intermediária de desenvolvimento; não certificada para distribuição. Esta entrega inclui código R, documentação em inglês e testes de referência independentes. O R não está instalado no ambiente de execução. As evidências Python e estáticas não demonstram equivalência computacional em R.

## 05B: alinhamento

A nova função `cda_bootstrap_align()` usa uma métrica residual ajustada, fixa no ajuste de referência. A correspondência entre eixos simples usa o maior cosseno absoluto mútuo, com margem em relação às alternativas e sinal. Os limiares padrão são gap relativo adjacente 0,05, cosseno mínimo 0,7 e margem mínima 0,05. São critérios exploratórios, não testes de significância. A proximidade entre raízes é analisada também na fronteira do subespaço retido. Nenhum ajuste original é modificado. A escolha de correspondência mútua é conservadora, podendo descartar correspondências mesmo quando uma atribuição global seria possível. Para blocos completos de raízes próximas, são calculados ângulos principais, distância de projetores e bases ortonormais alinhadas por Procrustes, somente para diagnóstico de subespaços ordenados. Essas bases não são reinterpretadas como autovetores individuais. Em caso de perda de posto, não são fabricados eixos. O ajuste de referência é mantido intacto.

A rotina legada `cda_stability()` passa a utilizar o novo motor, preservando classes e campos essenciais. Seus ângulos permanecem em radianos para compatibilidade, mas medidos na métrica residual fixa. As estimativas de coeficientes, centroides e correlações são reorientadas somente por sinais e correspondências admitidas; não há rotação direta de correlações. Os quantis legados permanecem explicitamente descritivos. As regiões de centroides e seleção estável não estão certificadas nesta etapa.

## 05C: contribuição multimétodo

`cda_bootstrap_importance()` recalcula os estimandos de cada família em cada reajuste, com chave composta por variável, método, métrica, escopo, unidade, dimensão, contraste e ponderação. As estimativas pontuais originais e as matrizes de estimativas e rankings nativos são preservadas. Medidas assinadas lineares (coeficientes e correlações) recebem a correção de sinal equivalente ao recálculo nas direções reorientadas; DRC, quadrados e magnitudes são invariantes ao sinal. Não há Procrustes de estatísticas escalares. Uma dimensão ambígua não é usada em inferência por eixo. Agregados de subespaço que atravessam a fronteira de um bloco próximo são excluídos. Medidas globais baseadas em H/E e distâncias são independentes da correspondência de eixos e podem permanecer disponíveis. Falhas são registradas por família e replicação, sem imputação, sem gerar novas tentativas e sem substituir falhas por zero.

Famílias: coeficientes, estrutura, potência, DRC, Singh, Mahalanobis, perdas discriminantes, Shapley exato, dominância geral, commonality e participação em subespaços. Preservação das distinções entre Parallel DRC e Total DRC de Thomas (1992, apêndices A–C) e Thomas e Zumbo (1996, eqs. 17–23). A interface integrada `cda_importance(fit, bootstrap=b)` retorna a tabela com inferência pontual padrão quando o objeto de referência é idêntico. A API separada oferece configurações e dados de replicação. Para exatidão e custo, os métodos de coalizão são calculados exatamente dentro do limite previamente estabelecido; Shapley Monte Carlo aninhado não foi implementado.

## 05D: incerteza

`cda_bootstrap_intervals()` produz estimativa, média e mediana bootstrap, viés, erro-padrão, frequências de sinal, contagem solicitada/válida e intervalos percentílico (quantis tipo 7), básico e normal com correção de viés. São intervalos pontuais, condicionais ao conjunto de reajustes utilizáveis. Por padrão exige pelo menos 100 reajustes válidos, fração válida >= 0,8 e pelo menos 5 observações esperadas em cada cauda nominal; para 95%, o critério da cauda exige pelo menos 200 válidos. Ajustes demonstrativos com limiares menores não são recomendados para inferência final. A falta de identificação ou falhas podem induzir viés de seleção; esses limiares não garantem cobertura. Não há BCa, bootstrap-t ou intervalos simultâneos, pois exigem implementação e avaliação adicionais. Frequências de sinal não são valores-p. Limites não são recortados artificialmente.

## Evidências executadas

- Validador estrutural: 211/211; contratos: 89/89; testes do próprio validador: 5/5.
- Referencial independente 05BCD: 27/27; referencial 05A reexecutado: 24/24.
- 499 reamostragens estratificadas do conjunto Iris, com 499 correspondências aceitas em cada uma das duas dimensões. Ângulo principal máximo mediano de 13,4574 graus na métrica residual fixa. A tabela CSV contém estimativas e ICs de referência para seis medidas (estrutura total, DRC paralelo, DRC total, potência, Singh assinado e Shapley de Pillai). Os resultados são calculados em Python, não são saídas verificadas do R.
- 9 novos casos test_that, ainda não executados. Testes de alinhamento sintético, invariância, chaves, integração, falhas e intervalos.

## Limitações e riscos

Apenas os quatro esquemas de reamostragem da 05A; CDA de termo, modelos dependentes, reamostragem paramétrica, resíduos, wild e amostras complexas precisam de contratos próprios. As conclusões sobre estabilidade de eixos dependem dos limiares e da identificação do subespaço; raízes próximas não autorizam IC por eixo. A validação de cobertura em simulações, o R CMD check, a execução serial/paralela em Windows e os testes diferenciais em R estão pendentes. A seleção legada por RMS de coeficientes ainda requer atualização para evitar dependência de unidades. O tamanho das matrizes de contribuição é limitado a 20 milhões de células; armazenar ajustes completos e bases de diagnóstico pode demandar memória adicional. Não foram produzidas figuras nesta fase: o foco é o motor de cálculo.

## Próximas etapas

05E estabilidade dos rankings; 05F seleção estável; 05G regiões de confiança e consolidação da versão 0.5.0.
