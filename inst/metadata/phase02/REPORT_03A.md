# 03A | Coeficientes padronizados

Nova função `cda_coefficients()`: tabela longa por variável, eixo e escala, com estimativa assinada, magnitude absoluta, ranking por eixo (empates com posto mínimo), fator de escala, indicador de escala nula, unidade e métrica.

Quatro escalas: bruto; padronizado pela variabilidade residual observada; padronizado pela variabilidade residual usada no ajuste; padronizado pela variabilidade total global. Mantido `coef(fit,type="pooled")` na métrica usada. A normalização é da direção ajustada, não uma decomposição aditiva da separação. O ranking bruto é dependente de unidades; não comparar escalas como se fossem o mesmo estimando. A invariância clássica das magnitudes não implica invariância de ridge com identidade escalada, e raízes empatadas não identificam eixos individuais. O divisor nominal em pesos analíticos é descritivo.

O retorno é uma tabela de coeficientes, não a futura API unificada de contribuições com bootstrap. DRC, Singh, correlações estruturais integradas, Shapley, gráficos e intervalos permanecem nas respectivas etapas. O ranking bootstrap bruto legado ainda não foi corrigido (R07; fase 05E).

Validação independente: 6 verificações Python aprovadas. Três casos R novos não executados. Documentação em inglês com três exemplos por nova função pública.
