# Contratos matemáticos e estatísticos propostos

## C01: SSCP e pesos

Para pesos w_i não negativos e massa positiva em cada grupo, usar médias ponderadas; E = soma dos produtos externos dos resíduos de grupo ponderados, H = soma dos produtos externos dos desvios das médias grupais ponderados pela massa do grupo, T = soma dos produtos externos dos desvios da média global ponderados. Testar T diretamente, simetria, semidefinitude e posto de H <= G-1. Frequência é contagem inteira, e zero equivale à exclusão; validar comprimento antes de filtrar NA. Pesos analíticos devem ter semântica declarada. Não tratar peso como frequência nem inferir automaticamente graus de liberdade efetivos.

## C02: espectro e métricas

Resolver H A = E_used A diag(lambda), com A' E_used A / df = I, se E_used for definida positiva. Armazenar E observado e E_used separadamente; armazenar todas as raízes admissíveis, incluindo zeros estruturais quando necessários aos testes. Proporção global = lambda_k / soma do espectro global; proporção retida recebe nome distinto. Verificar resíduos relativos, sinais de autovalores e posto; não truncar autovalores materialmente negativos. Em casos sem separação, saída explícita sem dimensões, não NA silencioso. Condicionamento e tolerância dependem da escala, usar critério relativo e registrar a decisão. Proposta inicial de tolerância 1e-9 em dados bem condicionados; adaptar por condicionamento e precisão da máquina, nunca usar como garantia universal.

## C03: estruturas e coeficientes

Para M em E, H, T, estrutura(j,k) = (M A)[j,k] / sqrt(M[j,j] * (A' M A)[k,k]). Denominador zero retorna NA com motivo. Entre grupos, distinguir ponderação por massa e por grupo igual. Coeficientes padronizados = a_jk vezes desvio correspondente, com metadados da métrica e divisor. Em regularização, oferecer versão observada e versão da métrica usada, sem confundi-las.

## C04: importância e seleção

| Família | Estimando | Contrato |
|---|---|---|
| Estrutural | r_jk e r_jk² | sinal original, sem soma unitária presumida |
| Coeficientes | padronizados pela métrica | não confundir peso com contribuição exclusiva |
| Alocação assinada | a_jk (M A)[j,k] / (A' M A)[k,k] | soma 1 quando denominador positivo; admitir valores negativos; igualdade E/H na solução clássica |
| DRC | variantes históricas | confirmar texto original e normalização antes de nomear |
| Potência | média ponderada de r² | explicitar pesos de dimensões e espectro usado |
| Mahalanobis | delta_j (S^-1 delta)_j | soma D², sinal preservado; não atribuir automaticamente nome Singh |
| Singh | definição publicada | verificar algoritmo original e paridade externa |
| Incremental | diferença de critério com/sem variável | mesmos dados, métrica e política de refit; não é decomposição aditiva |
| Shapley | valor marginal de subconjuntos | função de valor explícita, eficiência, simetria, variável nula; erro Monte Carlo separado |
| Preditiva | variação de perda fora da amostra | reamostragem externa; seleção e tuning internos |
| Subespaço | participação em projeção com métrica declarada | invariância à mudança de base interna, dependência de métrica documentada |

Tabelas longas: variable, method, estimand, metric, dimension, contrast, estimate, unit, signed, denominator, status, reason. Com bootstrap acrescentar intervalos, viés, erro padrão, R_requested, R_valid, falhas e ranking. Não preencher NA como zero. Percentuais só para normalizações justificadas; limiares exploratórios não são testes.

## C05: bootstrap

Preservar dados elegíveis, método, parâmetros, política de tuning fixo ou reestimado, pesos e unidade experimental. Alinhamento por sinal e correspondência para raízes distintas; alinhamento de blocos e ângulos principais em métrica de referência para raízes próximas; intervalos por eixo somente se identificável. Recalcular estruturas após alinhamento; manter autovalores não rotacionados com identificação própria. Calibrar intervalos por simulação e registrar falhas, não descartá-las silenciosamente.

## C06: inferência e HE

Separar descrição, inferência e previsão. Bartlett clássico condicionado aos pressupostos e ao espectro integral; permutação global sob intercambiabilidade apropriada e estimador consistente; testes sequenciais por permutação não habilitados sem validação. HE usa projeções A' H A e A' E A ou A' E_used A explicitamente identificadas. Escala inferencial de Roy somente quando válida; 3D exige pelo menos três dimensões estimáveis. Distinguir dispersão de observações, confiança da média e incerteza de eixos estimados.

## C07: generalizada e extensões

H de hipótese estimável e E do estrato adequado; explicitar tipo de teste e contrastes. Não igualar T observado a H de termo + E em modelos arbitrários. Extensões resistentes, esparsas, composicionais e de alta dimensão têm capacidades declaradas, sem transferência automática de inferência clássica.
