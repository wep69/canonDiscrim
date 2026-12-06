# canonDiscrim 0.6.0.9005 | Complementação da subfase 07D

## 1. Escopo e decisão científica

A versão 0.6.0.9004 tinha inferência para DIC e DBC com efeitos fixos e um erro experimental independente, além de randomização global e simulação Wishart. Essa formulação não é apropriada para subparcelas dependentes, perfis longitudinais e erros correlacionados. Esta complementação cria uma classe de objeto distinta (`cda_agri_strata`), sem substituir silenciosamente o delineamento original. O ajuste CDA usa a H da hipótese e o E de seu estrato. Os métodos clássicos antigos não são autorizados para inferência sobre os novos objetos.

Não existe um único denominador válido para todos os efeitos de um delineamento complexo. O usuário deve declarar as unidades, a estrutura da randomização e as hipóteses. A implementação abaixo é nativa R, sem novas dependências externas obrigatórias. A validação independente em Python não é execução do R.

## 2. Parcelas subdivididas (DIC e DBC)

### Modelo e matrizes

`cda_agri_splitplot(data, responses, whole, sub, unit, block=NULL)` usa uma linha por subparcela e exige IDs globalmente únicos de parcelas principais, um nível de A constante por parcela, todos os níveis de B exatamente uma vez, replicação balanceada e, no DBC, uma parcela de cada A em cada bloco. Supõe blocos aditivos fixos, interceptos aleatórios de parcela independentes e erros de subparcela independentes, normais e homocedásticos, condicionalmente aos blocos. As matrizes de covariância das duas fontes podem diferir sem exigir proporcionalidade.

Sejam r blocos, a níveis de A, b níveis de B e p respostas. Em DBC, a coordenada constante de B, obtida pela soma das respostas da parcela dividida por sqrt(b), produz H_A e E_A com GL (a-1) e (r-1)(a-1). Os b-1 contrastes de Helmert ortonormais produzem H_B, H_AB e E_B, com GL b-1, (a-1)(b-1) e a(r-1)(b-1). O efeito bloco é removido do estrato de parcela; interações bloco-subparcela são reunidas no erro de subparcela, sem efeito sistemático específico de bloco por B. Em DIC de parcelas, E_A tem w-a GL e E_B tem (w-a)(b-1), onde w é o número de parcelas principais. O modelo de cada coordenada de B inclui intercepto e A; a ortonormalidade preserva os SSCP em unidades de observação. A prova numérica compara a construção QR com as fórmulas de médias marginais e a decomposição total.

Estimadores por momentos: S_B = E_B/df_B, G_A = (E_A/df_A - S_B)/b. G_A pode ser indefinida por variabilidade amostral; a saída sinaliza PSD, não força um resultado admissível por truncamento nem afirma que é REML. Os testes de estrato não dependem da positividade dessa estimativa por momentos, mas exigem E positivo definido e graus de liberdade adequados.

Exemplo com os arquivos de referência:

```r
d <- read.csv("synthetic_splitplot.csv")
s <- cda_agri_splitplot(d,c("y","v"),"A","B","unit","block")
lapply(s$effects,function(h) c(dfH=h$hdf,dfE=h$df))
cda_agri_stratum_test(s,"A")
cda_agri_stratum_test(s,"B","gaussian","Wilks",B=999,seed=7)
f <- cda_agri_stratum_cda(s,"B")
cda_importance(f,c("drc","loss","shapley"))
```

## 3. Parcelas subsubdivididas (três estratos)

`cda_agri_splitsplit()` exige todos os níveis C dentro de cada subparcela, todos os níveis B dentro da parcela principal e alocação balanceada de A, com os IDs distintos para parcela e subparcela. A, B e C são tratados como fatores qualitativos (a ordem não define uma tendência quantitativa). Supõe interceptos aleatórios independentes de parcela e subparcela, mais erro independente de subsubparcela, com covariância de respostas comum dentro de cada fonte. A estrutura de dois níveis é aplicada às médias de C multiplicadas por sqrt(c); a terceira projeção utiliza contrastes ortonormais de C em cada subparcela, ajustados por A*B.

| Efeitos | Erro em DBC | GL de erro em DBC |
|---|---|---:|
| A | Parcela principal | (r-1)(a-1) |
| B, A:B | Subparcela | a(r-1)(b-1) |
| C, A:C, B:C, A:B:C | Subsubparcela | ab(r-1)(c-1) |

Em DIC de parcelas principais, os GL correspondentes são w-a, (w-a)(b-1) e b(w-a)(c-1). O exemplo de 8 blocos, 2 níveis de A, 2 de B e 3 de C contém 96 subsubparcelas e GL de erro 7, 14 e 56. As sete H foram comparadas com fórmulas de médias marginais; os três E foram calculados separadamente e a decomposição H + E + H_bloco foi verificada em Python. Os momentos de covariância são S_C = E_C/df_C, G_B = (E_B/df_B-S_C)/c e G_A = (E_A/df_A-E_B/df_B)/(bc). Nenhuma projeção PSD é imposta às estimativas por momentos.

```r
d <- read.csv("synthetic_splitsplit.csv")
s <- cda_agri_splitsplit(d,c("y","v"),"A","B","C","unit","subunit","block")
cda_agri_stratum_test(s,"A:B:C","gaussian",B=999,seed=8)
s$variance_components
```

## 4. Medidas repetidas multivariadas

`cda_agri_repeated()` opera sobre perfis completos e independentes, com um fator entre unidades, um fator dentro das unidades e bloco completo opcional como efeito fixo. A hipótese entre unidades usa a coordenada média ortonormal (sqrt(t) vezes a média); tempo e interação usam um vetor com p(t-1) respostas transformadas por unidade, sem empilhar observações temporais como réplicas independentes. A hipótese de tempo é o intercepto com codificação de soma, portanto marginal com pesos iguais por nível entre unidades; o efeito entre:tempo é a hipótese conjunta dos coeficientes do fator entre unidades nas respostas transformadas. Os blocos, se presentes, são incluídos também no modelo de perfis de contrastes. Não exige esfericidade, mas exige covariância de perfis comum, independência entre unidades, normalidade para inferência paramétrica e resíduos suficientes para a dimensão expandida. A contribuição das variáveis de tempo se refere às coordenadas resposta×contraste, dependentes da base; para importância por resposta original, use conjuntos de coordenadas com `cda_drc_subset()` ou compare medidas de subespaço com cautela. Não interpreta essa geometria como uma única classificação de plantas independentes por ocasião.

```r
r <- cda_agri_repeated(read.csv("synthetic_splitplot.csv"),c("y","v"),"A","B","unit","block")
cda_agri_stratum_test(r,"time")
cda_agri_stratum_test(r,"between:time","gaussian",B=999,seed=3)
```

O arquivo acima foi utilizado apenas como exemplo matemático de perfis; não é um experimento longitudinal real. Não há permutação de rótulos de tempo. Ausência de medidas, tempos irregulares por indivíduo, covariâncias diferentes por tratamento, resposta não gaussiana e inclinações aleatórias não são resolvidas por esta rota.

## 5. Modelos correlacionados e efeitos aleatórios

### 5.1 GLS com matriz de covariância conhecida

`cda_agri_gls(y,X,contrast,V)` usa a covariância separável Cov(vec(Y)) = Sigma ⊗ V com V simétrica positiva definida fornecida na ordem das linhas. Branqueamento por Cholesky de V, mínimos quadrados QR e hipótese Wald L B = 0. Permite desenho fixo desbalanceado, blocos incompletos, correlação AR(1), heterocedasticidade proporcional, efeitos aninhados/cruzados ou inclinações aleatórias *quando sua forma marginal V é conhecida de forma independente e comum às respostas*. Não estima parâmetros dessas estruturas. Substituir V por uma estimativa dos mesmos dados não autoriza a distribuição nula Wishart.

### 5.2 Intercepto aleatório estimado

`cda_agri_mixed(y,X,contrast,cluster,variance_ratio=NULL,upper=1e4)` admite grupos de tamanho desigual, covariáveis fixas e um agrupamento independente. O modelo é Y = XB + ZU + erro, com Cov(U_j) = rho Sigma e Cov(erro_i) = Sigma, rho >= 0. Trata-se de uma restrição de proporcionalidade entre as matrizes de covariância de respostas, não de um modelo multivariado de efeitos aleatórios irrestrito. A transformação V^(-1/2) é feita por grupo, por meio da média do grupo e da correção 1-1/sqrt(1+rho*m_j). Não forma inversa densa. O REML perfilado minimiza, a menos de constante independente de rho:

```
p * [log|V_rho| + log|X' V_rho^(-1) X|] + df_E * log|E_rho / df_E|
```

A matriz Sigma é perfilada por E_rho/df_E. A busca usa uma grade em log(1+rho), refinamento de mínimos locais e comparação dos extremos. O teto é configurável; a solução de fronteira é relatada. A identificabilidade da razão de covariâncias é verificada pelo espectro de ZZ' no espaço residual; razão não identificável interrompe o ajuste. Não há garantia de mínimo global para configurações arbitrárias; examinar a fronteira e sensibilidade ao teto é parte da validação. A razão conhecida pode ser fornecida explicitamente; nesse caso GLS usa a geometria conhecida. Com razão estimada, o teste clássico e a simulação Wishart são bloqueados. A inferência proposta usa bootstrap paramétrico sob a hipótese restrita: constrói base do núcleo de L, estima os efeitos fixos e a covariância sob H0, simula novos efeitos aleatórios e resíduos gaussianos, reajusta o modelo completo e calcula a estatística discriminante. O p-valor Monte Carlo usa (1 + excedências)/(B+1); o método não é um LRT de REML nem o teste do `pbkrtest`. A saída inclui razão estimada em cada replicação, classificação de fronteira e ajuste nulo. Falhas interrompem o teste; não se selecionam apenas replicações favoráveis.

```r
d <- read.csv("synthetic_mixed.csv")
X <- as.matrix(d[c("intercept","treatment","covariate")]); Y <- as.matrix(d[c("y","v")])
L <- c(intercept=0,treatment=1,covariate=0)
m <- cda_agri_mixed(Y,X,L,d$cluster)
m$variance_components
p <- cda_agri_stratum_test(m,"contrast","parametric",B=999,seed=7)
p$p_value
p$refit_diagnostics
V <- diag(nrow(d)) + .8*outer(d$cluster,d$cluster,"==")
g <- cda_agri_gls(Y,X,L,V)
cda_agri_stratum_test(g,"contrast","gaussian",B=999,seed=8)
```

Não há ajuste geral de matrizes de efeitos aleatórios não proporcionais, inclinações aleatórias estimadas, efeitos cruzados estimados, correlação temporal/espacial estimada ou inferência Kenward-Roger/Satterthwaite. Não confundir conhecida com estimada. Para modelos não separáveis, uma hipótese multivariada necessita outro estimando e matriz de covariância dos coeficientes; não se deve fabricar um E único.

## 6. Inferência, randomização e bootstrap

`cda_agri_stratum_test()` calcula Pillai clássico no estrato com E adequado (aproximação F), simulação Wishart sob normalidade e covariância comum em coordenadas independentes, e os critérios Pillai, Wilks, Hotelling-Lawley e Roy na simulação. Para Wilks usa -log(Lambda) na cauda e reporta Lambda. Randomização exige `randomized=TRUE` e confirmação do protocolo de alocação, não apenas a aparência do delineamento. A permuta perfis completos dentro de blocos ou globalmente no DIC; B permuta as subparcelas completas, incluindo C se existir, dentro da parcela; C permuta as subsubparcelas dentro da subparcela. Cada teste randomizado é de ausência de qualquer efeito daquele fator, em todos os níveis dos demais fatores. Não é teste isolado da interação quando os efeitos principais são permitidos. O teste de interação usa a hipótese paramétrica do estrato ou a simulação gaussiana. Medidas repetidas não são reordenadas temporalmente. Supõe ausência de interferência e aderência à randomização declarada. P-valores são pontuais; se fizer uma família de testes, predefina a família e ajuste `p.adjust(..., method="holm")`.

`cda_agri_strata_bootstrap()` reamostra perfis completos dentro de tratamento entre unidades em DIC ou blocos completos com IDs renovados no DBC. Exige `resample_blocks=TRUE` quando os blocos são amostras independentes de uma população de blocos. Não é inferência condicional aos blocos fixos, nem permutação nula. Entrega valores e H/E por tentativa, índices e ledger de falhas. Não produz IC automático por eixo, pois o alinhamento para perfis e estruturas de erro específicas ainda necessita de validação. Replicações singulares são registradas. Frequência de seleção e IC da fase 05 não são automaticamente transportados para estes delineamentos.

## 7. Integração com o núcleo CDA

`cda_agri_stratum_cda()` utiliza exclusivamente H e E da hipótese, guarda as matrizes e os GL, e disponibiliza os métodos de contribuição e HE nativo. O objeto herda `cda_term_fit` para compatibilidade de descrição, mas tem `method_used="stratum_he"`, proveniência e auditoria próprias. T global é a dispersão descritiva das respostas armazenadas (em A, médias escaladas; em B de split-split, médias de C escaladas; em tempo, respostas transformadas; em GLS, respostas brutas). Não se impõe T=H+E, e a auditoria de fechamento retorna NA quando H global compatível não existe. As escalas descritivas não podem ser misturadas com o espaço branqueado como se fossem o mesmo estimando. Parallel e Total DRC para termos usam H+E do efeito. HE usa o E do estrato. Não há centroides ajustados nem inferência de raízes one-way automática. Hipótese H nula pode ser testada sem exigir a existência de eixo discriminante positivo.

## 8. Evidência numérica independente

- 203/203 verificações em NumPy/SciPy: SSCP de dois e três estratos, GL, decomposição completa, transformações ortogonais, invariância a mudança de base temporal, momentos, preservação de blocos/perfis, GLS denso versus branqueamento por grupo, objetivo REML e bootstrap restrito. 99 replicações no exemplo misto: razão verdadeira 0,8; estimativa 1,3614115; GLS/REML denso 1,3614115; razão sob H0 1,4310457; Pillai 0,05868077; p Monte Carlo 0,28. Dados sintéticos, não evidência empírica.
- Cenário nulo de split-plot: 1.000 experimentos, 8 blocos, 3 A, 3 B, duas respostas, covariância do intercepto de parcela 4 vezes a covariância residual. A correto: 39/1000 (3,9%, IC Wilson 2,87-5,29%); B correto: 49/1000 (4,9%, 3,73-6,42%); A ingênuo tratando linhas como independentes: 569/1000 (56,9%, 53,81-59,94%). A simulação ilustra pseudorrepetição; não estima a taxa em qualquer estudo real.
- Cenário repetido não esférico: 1.000 perfis experimentais simulados (cada ensaio com 24 unidades, 3 ocasiões, 2 respostas); tempo 51/1000 (5,1%, 3,90-6,64%); interação 53/1000 (5,3%, 4,07-6,87%). Não certifica cobertura ou tamanho em outros cenários. As duas simulações são de tamanho do teste, não potência.
- Scripts, sementes, dados sintéticos, tabelas e resultados JSON são entregues. A comparação R-Python está preparada em `tools/validate_07D_extension.R`, mas ainda não executada.

## 9. Critério de fechamento

Implementação dos casos prioritários 07D concluída no escopo explicitado, incluindo dois/três estratos, perfis completos, GLS conhecido e intercepto aleatório separável estimado. Não declarar um motor geral de modelos mistos multivariados. A fase permanece condicionada à validação R e ao controle de riscos; no roadmap, não se contabiliza a 07D como certificada. A 07E deve incorporar tabelas agronômicas respeitando as rotas e repetir os testes. O suporte a dados incompletos/longitudinais irregulares, estruturas de covariância estimadas não separáveis, múltiplos efeitos aleatórios gerais, GLMM, reamostragem hierárquica de todos os níveis, IC alinhado em delineamentos complexos e cobertura de testes exige extensão e auditoria específicas.

## 10. Fontes consultadas

- Penn State STAT 502, *Randomization Design Part II*: https://online.stat.psu.edu/stat502/Lesson08 (estratos de split-plot e split-split-plot).
- Penn State STAT 503, *Nested and Split Plot Designs*: https://online.stat.psu.edu/stat503/Lesson14 (GL e erros de níveis de alocação).
- Purdue STAT 514, *Split-Plot Designs*: https://www.stat.purdue.edu/~zhanghao/STAT514OL/Lecture_Notes/LectureNotes21-Split-plot-Designs-.html (estrato whole-plot em DBC e subplots).
- UCLA OARC, *How can I do multivariate repeated measures in Stata?*: https://stats.oarc.ucla.edu/stata/faq/how-can-i-do-multivariate-repeated-measures-in-stata/ (contrastes das respostas dentro das unidades).
- SAS/STAT, *Repeated Measures Analysis of Variance*: https://support.sas.com/documentation/cdl/en/statug/63033/HTML/default/statug_glm_sect036.htm (testes multivariados de efeitos intraunidades).
- `lmeInfo`, *Information matrices for fitted lme() and gls() models*: https://cloud.r-project.org/web/packages/lmeInfo/vignettes/Information-matrices-for-fitted-LME-models.html (forma da verossimilhança restrita para modelo univariado; extensão separável derivada neste módulo).
- `pbkrtest`, *Calculate reference distribution using parametric bootstrap*: https://hojsgaard.github.io/pbkrtest/reference/pb-refdist.html (princípio da simulação sob nulo e reajuste; não é equivalência de estatísticas).

## 11. Auditoria desta entrega

- 287/287 verificações estruturais; 120/120 contratuais; 5/5 testes unitários do validador estrutural; 203/203 verificações matemáticas independentes.
- Oito novas funções públicas, 11 novos casos test_that, 90 exports, 174 casos test_that no pacote. A contagem é de casos declarados e não de testes R executados.
- A origem 0.6.0.9004 foi conferida integralmente contra o manifesto SHA-256 anterior antes da extração. O manifesto de alterações e os hashes do novo pacote são fornecidos.
- Não há R/Rscript disponíveis neste ambiente; apt-cache não oferece candidato R instalado nem pacote em cache. A validação não substitui parsing, execução, instalação ou R CMD check. Não foram alegadas execuções de agentes autônomos ou comparações R inexistentes.
