# 02D | Regularização nativa

Base: 0.1.1.9003; checkpoint lógico 0.2.0, consolidado em 0.2.0.9001.

- Implementação em `R/regularization.R`: mistura convexa da covariância empírica com alvo identidade escalada (ridge) ou diagonal observada (shrinkage). Intensidade explícita em [0,1] respeitada.
- Intensidade automática: menor valor analítico necessário para a condição espectral no espaço do alvo, combinado com piso heurístico anterior. Não é tuning de risco preditivo nem Ledoit-Wolf ou Schäfer-Strimmer. Para shrinkage, o teto se refere à métrica padronizada; a condição na escala original é informada separadamente. A meta é diagnóstica para lambda fixo; não modifica o parâmetro solicitado. Matriz final deve ser numericamente positiva definida.
- Covariância observada e utilizada permanecem distintas. `cda_regularization()` expõe alvo, lambda, política, diagnóstico e precisão opcional com resíduo da inversão.
- Frequências e pesos analíticos são utilizados nas SSCP antes do encolhimento; uso descritivo, não inferencial. Variância residual nula em alguma variável bloqueia alvo diagonal.
- Mudança deliberada: `method="shrinkage"` deixa de depender de corpcor instalado e deixa de ignorar lambda. Resultados anteriores não são garantidamente iguais. `condition_max` é argumento nomeado após `...`. Auto mantém roteamento clássico/ridge.
- Bloqueio de bootstrap de geometrias não clássicas até contrato de reajuste da fase 05; evita descarte de lambda. O bootstrap clássico ainda tem limitações de alinhamento.

Validação independente: 10 verificações Python aprovadas; quatro casos R novos não executados. A teoria geral de encolhimento linear e condicionamento não implica equivalência ao estimador de Won et al. ou corpcor. Referências: https://academic.oup.com/jrsssb/article/75/3/427/7075419 ; https://search.r-project.org/CRAN/refmans/corpcor/help/cov.shrink.html .
