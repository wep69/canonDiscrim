# canonDiscrim | 02C: pesos e frequências

Candidato integrado 0.1.1.9003, rumo à versão 0.2.0. A fase 02B está incluída.

## Implementação

- Validação dos vetores no comprimento original, antes da remoção de linhas ausentes. Frequências inteiras não negativas com total representável, pesos analíticos numéricos finitos não negativos, produto representável. Excluem-se linhas de massa zero, com índices originais preservados. Rejeitam-se grupos sem massa positiva. O número de observações positivas de cada grupo considera a expansão de frequências.
- Armazenamento separado dos pesos analíticos, frequências, produto, número nominal de unidades e linhas excluídas. Priors amostrais refletem massa dos grupos, não somente contagem de linhas. A contagem nominal positiva é usada como divisor de dispersão, não como tamanho amostral inferencial para pesos analíticos.
- A estrutura total, intragrupos e intergrupos usa a mesma massa do ajuste; correlações indefinidas são NA. A estrutura intergrupos pondera centroides pelas massas, inclusive com dois grupos. Essa é uma alteração intencional de semântica para grupos desbalanceados. O desvio-padrão total usado nos coeficientes padronizados deriva de T e do divisor nominal. Com frequências, esses resultados devem coincidir com a expansão física dos dados, salvo sinal dos eixos.
- Correção do tamanho efetivo de Kish para frequências (considera replicações, não pesos agregados por linha). Para pesos analíticos, círculos permanecem aproximações descritivas, não regiões com cobertura validada.
- A inferência de Bartlett usa contagem expandida para frequência inteira, condicionada à independência real das unidades e aos demais pressupostos clássicos. Não é certificação da calibração em R. Rejeitam-se pesos analíticos e métodos não clássicos. A permutação por rótulos exige dados sem ponderação não trivial; os p-valores existentes são rotulados como relativos à hipótese nula global, não testes condicionais sequenciais. A calibração permanece em aberto.
- Proteções contra descarte silencioso de pesos em MANOVA, ANOVA de seguimento, classificação, validação, comparação, seleção não estrutural, estabilidade, testes pareados e HE legado. Box M e MVN ficam desativados quando há ponderação não trivial. O backend HE de referência também recusa geometrias não clássicas para evitar refit enganoso. O suporte ponderado completo desses módulos será desenvolvido nas fases próprias. Shrinkage ponderado, métodos esparso/resistente ponderados e candisc de referência ponderado são recusados até implementação específica. Ridge descritivo usa as SSCP ponderadas.

## Evidência

26 verificações matemáticas independentes 02C passaram, incluindo equivalência por expansão de frequência e expansão de pesos combinados, raízes, coeficientes, centroides, correlações, escala total, prior e Kish. O script usa SciPy/NumPy, não a implementação R. Oito novos casos de teste R foram elaborados e não executados. Verificações estáticas: 146/146; contratuais documentais: 65/65; testes do validador: 5/5. Referenciais anteriores 01B e 02A: 20/20 cada.

## Limitações

R e Rscript não foram encontrados. Nenhuma instalação, execução de testthat, verificação de exemplos R ou R CMD check foi realizada. Os 62 casos test_that acumulados são inventário de código, não testes aprovados. A política de aceite 01D mantém a validação final de frequência pendente. A nova implementação e restrições têm de ser testadas localmente. Não se alterou o estimador shrinkage em si, nem a definição de lambda: próximo passo 02D. Não se implementou CDA por termo, contribuições avançadas ou bootstrap. Documentos de risco anteriores são históricos; consultar o registro atualizado 02BC para estado atual. A etapa de segurança HE não implementa HE nativo regularizado.
