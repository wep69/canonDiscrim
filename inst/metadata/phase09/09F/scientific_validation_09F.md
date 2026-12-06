# 09F | Plano de validação científica para fase 10

Este documento define um desenho de avaliação proposto, não resultados. Os parâmetros abaixo são decisões metodológicas preliminares, a aprovar antes das simulações. Adote ADEMP: objetivos, mecanismos geradores, estimandos, métodos e medidas de desempenho. Use sementes predefinidas por cenário, e conjuntos de calibração e avaliação independentes se for necessário escolher um procedimento corretivo.

## A. Inferência experimental

Cruzamentos prioritários: DIC, DBC, parcelas subdivididas/subsubdivididas, perfis completos e irregulares; 6, 12, 20, 40 unidades/blocos independentes por cenário quando viável; duas a quatro respostas; correlações 0.2 e 0.9; dependência baixa e alta; hipótese nula e efeitos de tamanhos predefinidos. Em modelos não separáveis, inclua componentes próximos de zero e diferentes matrizes residual/aleatória, tempos irregulares e desbalanceamento compatível. Compare Pillai no estrato correto com MANOVA ingênua como controle negativo, Wald plug-in, e bootstrap paramétrico com reajuste completo quando aplicável. Não trate ausência não ignorável como resolvida. Compare matrizes H/E apenas sob mesma hipótese e escala.

## B. Cobertura e estabilidade

Defina contribuição populacional com H/E ou métrica de contraste correspondente e identifique eixo por subespaço/sinal quando identificável. Compare percentil, básico e normal disponíveis e avalie uma correção alternativa somente se cientificamente justificada; BCa por unidade/bloco e métodos simultâneos são propostas, não implementações certificadas. Inclua raízes separadas e quase empatadas, contribuições assinadas, rankings e regularização. Reporte cobertura incondicional (falhas contadas separadamente e limites), cobertura condicional, largura, viés, RMSE, probabilidade de identificar variável líder e estabilidade dos eixos. Evite seleção de método pelo resultado no mesmo conjunto de simulações.

## C. Planejamento Monte Carlo e avaliação

Piloto: 100 repetições por célula; estudo confirmatório: proposta de 2.000 ou mais por cenário crítico, com ajuste por precisão e custo. Para proporção q em N tentativas independentes, MCSE = sqrt(q(1-q)/N); com N=2000 e q=0.05 ou 0.95, MCSE aproximadamente 0.0049. Reporte IC de Wilson e denominador. Para bootstrap de p ou IC de 95%, use inicialmente B=1999 (resolução de p 1/(B+1) em desenho completo); aumente quando precisão do quantil ou decisão próxima do limiar exigir. Reporte B solicitado e válido, proporção de falhas, limites de completamento e tempo. Como triagem proposta, tamanho de teste 0.04–0.06 e cobertura 0.93–0.97 em cenários críticos; avalie também IC Monte Carlo e relevância prática. Esses intervalos não são normas universais nem autorização de aprovação automática. Declare previamente critérios para falhas (sugestão: >=99% de reajustes válidos em cenários regulares, investigação das fronteiras). Se a estimativa for insuficiente ou falhas seletivas, não certifique. O piloto existente não satisfaz evidência confirmatória.

## D. Comparações externas e previsão

Confronte stats/MASS/candisc/biotools/heplots, car e emmeans sob as mesmas codificações, unidades, pesos, estratos e hipóteses. Registre versão e tolerância antes da comparação; diferenças de estimando não são defeitos numéricos automaticamente. Compare classificadores em partições idênticas por unidade, com toda seleção e padronização dentro do treino. Use avaliação externa independente para desempenho do método escolhido. Não use fold SD como IC. Relate acurácia balanceada, macro-F1, log loss, Brier, tempo e memória; avalie calibração de probabilidades separadamente. Validação temporal/espacial específica permanece fora do escopo atual.

## E. Saída mínima

CSV por tentativa, código, sementes, ambiente, parâmetros, estimandos, número de tentativas e falhas, estimativas e MCSE/IC, tempo e memória medidos, gráficos e relatório de decisão. Compare com evidências históricas 07D.5 e 08B, sem exigir igualdade entre RNG R e NumPy. A certificação exige revisão por cenário e correções versionadas, não uma média global que oculte falhas.
