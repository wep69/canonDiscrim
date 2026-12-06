# canonDiscrim 0.5.0 | 05E, 05F, 05G

## Escopo e proveniência

Checkpoint interno derivado de `canonDiscrim_0.4.0.9004_05BCD_source.tar.gz`, preservando as 59 exportações anteriores. O manifesto da entrega anterior foi verificado; o arquivo de log registra o resultado. A etapa não é um release certificado. O R/Rscript não está disponível no ambiente; a validação estrutural não substitui parsing nem execução R. Não se reivindica execução independente de agentes ou de skills não disponíveis.

## 05E: estabilidade dos rankings

`cda_rank_stability()` agrupa linhas pelas chaves de método, métrica, escopo, unidade, dimensão, contraste e ponderação. Cada bloco contém todas as variáveis e somente admite a replicação quando todos os valores e rankings são válidos. Preserva o ranking nativo de cada estimando (magnitude absoluta ou valor assinado, conforme o método), inclusive empates de competição. Frequências Top-k incluem todos os empates na fronteira; o número selecionado pode exceder k. Média, mediana e quantis discretos são descritivos. Por padrão, 100 replicações e 80% de todas as tentativas são requisitos mínimos. A saída possui dicionário de colunas. `cda_rank_agreement_bootstrap()` usa as mesmas replicações completas nos dois métodos e calcula Spearman ou Kendall; rankings constantes são indefinidos. Não combina métodos nem trata medidas equivalentes como evidências independentes.

## 05F: seleção estável

`cda_stable_selection()` exige a identificação de um estimando no dicionário. Implementa Top-k, limiar na unidade original e contribuição acumulada. No último caso, somente alocações aditivas explicitamente identificadas são aceitas (quadrados normalizados, participação em subespaço, Parallel DRC, Singh, Shapley, dominância geral e Parallel DRC ponderado retido). Valores negativos materiais invalidam a seleção cumulativa na replicação; pequenas discrepâncias numéricas são truncadas a zero somente na decisão, sem modificar estimativas. Total DRC, correlações quadráticas não normalizadas e componentes compartilhados sobrepostos não são medidas cumulativas admissíveis. O limiar e a frequência mínima são configuráveis; 0,8 é uma convenção exploratória, não uma garantia de controle de erro. A seleção estável não assegura que o subconjunto final alcance a contribuição alvo. Não há votação automática entre métodos. Para predição, a seleção deve ocorrer dentro das partições de treinamento.

A API legada `cda_select(method="stability")` agora utiliza magnitude RMS de coeficientes multiplicada pelo desvio-padrão residual fixo do ajuste de referência, com replicações conjuntamente identificadas e registro do denominador; isso corrige a dependência das unidades na CDA clássica. A medida continua descritiva e não substitui frequências de seleção. Validação R pendente.

## 05G: geometria bootstrap de centroides

`cda_bootstrap_centroids()` produz vetores conjuntos por grupo e replicação. `coordinates="fixed"` projeta as médias bootstrap nos coeficientes e na origem de referência, usando contagens e pesos analíticos fixos; não exige que o reajuste CDA tenha sido bem-sucedido, pois o estimando é distinto. `coordinates="refitted"` usa centroides dos reajustes com origem e normalização de cada reajuste, aplicando apenas correspondência e sinal de eixos simples. Requer todos os eixos solicitados identificáveis; não cria coordenadas artificiais para raízes próximas. Os dois modos não são intercambiáveis: o primeiro condiciona ao eixo/origem originais e o segundo incorpora sua variação, sujeito à identificação.

`cda_centroid_regions()` produz círculo/esfera radial ou elipse/elipsoide com covariância das replicações. A região é centrada na estimativa original e sua extensão é calibrada pelo quantil empírico (tipo 1) da distância dos centroides replicados à estimativa. Para a forma elipsoidal, calcula-se a distância usando a covariância amostral das replicações, sem regularização silenciosa. Retorna matriz da forma, quantil, fração empírica incluída, coordenadas de contorno e índices de anel/vértice. A matriz de forma M satisfaz (z-c)' M^{-1}(z-c)=1 no contorno; o raio elipsoidal é adimensional. A dimensão 3 só é usada quando realmente disponível. Uma estimativa singular, raio degenerado ou número insuficiente de vetores é sinalizado, sem gerar contorno fictício. O mínimo de 100 replicações, 80% válidas e cinco esperadas acima do quantil é configurável.

A região é uma aproximação bootstrap pontual por grupo, não uma região de dispersão de indivíduos, predição ou teste simultâneo. Fração incluída no conjunto bootstrap não mede cobertura amostral. A implementação não afirma reproduzir exatamente as regiões de Krzanowski ou Ringrose. A calibração de cobertura, especialmente perto de raízes múltiplas, ainda é necessária. O novo contorno é dado numérico para os módulos gráficos da fase 06, não uma integração automática com as funções de plotagem legadas. Os círculos legados permanecem disponíveis como aproximações descritivas.

## Validação realizada

- 224/224 verificações estruturais (delimitadores, exportações, documentação e arquivos obrigatórios).
- 94/94 verificações de consistência dos contratos e fixtures.
- 5/5 testes do validador (executados antes das mudanças documentais finais).
- 37/37 testes numéricos independentes em Python, incluindo empates, ausência parcial, seleção acumulada, concordância, elipses/elipsoides e invariância às unidades.
- 24/24 testes independentes 05A e 27/27 testes 05BCD reexecutados.
- 499 reamostragens estratificadas Iris no referencial Python. Tabelas independentes de perda de Pillai e regiões de centroides fixos. Sinais dos eixos podem diferir do R; as sementes não geram necessariamente os mesmos planos.
- 9 novos casos `test_that` para execução posterior em R; não executados.

O exemplo Iris ilustra que perda de Pillai, por avaliar informação incremental condicionada, pode ordenar caracteres diferentemente de DRC, Shapley ou correlações. Nenhuma conclusão de causalidade é inferida. A geometria 2D e 3D foi testada numericamente de forma independente, e o teste R com quatro grupos sintéticos foi preparado.

## Pendências antes de publicação

R CMD build/check, execução R e validação diferencial; precisão Monte Carlo e sensibilidade aos cortes; cobertura empírica em simulações; BCa e intervalos simultâneos; bootstrap de resíduos, paramétrico, wild, hierárquico, temporal/espacial e para CDA generalizada; métodos de seleção com controle de erro; visualização integrada de todas as novas tabelas e regiões. O progresso de 30/59 (50,8%) contabiliza checkpoints do escopo atual, não gates de qualidade final aprovados.
