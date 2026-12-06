# canonDiscrim | 02B: decomposição espectral

Checkpoint 0.1.1.9002 (integrado no candidato 0.1.1.9003). Base: fonte 02A, SHA-256 verificado no empacotamento.

## Implementação

- `R/utils.R`: problema H/E simétrico em coordenadas branqueadas, com escalonamento independente das duas matrizes. E deve ser numericamente positiva definida; H simétrica e semidefinida positiva. Raízes materialmente negativas são recusadas, pequenas raízes numéricas são zeradas de acordo com corte relativo à maior magnitude espectral. Ausência de separação estimável produz erro explícito.
- `n_dims` exige inteiro positivo ou NULL; nenhum eixo artificial é criado. Sinal determinístico pelo maior coeficiente absoluto; isso não identifica eixos de raízes repetidas.
- Novo `cda_spectral()` (três exemplos) retorna espectro numérico completo de ordem p, indicadores de estimabilidade/retenção, proporções, lacunas relativas, posto, normalização, resíduo do problema branqueado e condicionamento.
- `cda_dimensions()` mantém colunas anteriores, porém `proportion` e `cumulative` passam a usar todas as raízes numericamente positivas. `proportion_retained` e `cumulative_retained` usam somente raízes retidas. Objetos antigos não são reinterpretados automaticamente. O novo accessor recusa objetos antigos sem espectro armazenado, bem como a geometria esparsa.
- Bartlett usa o espectro completo mesmo quando n_dims limita os eixos exibidos; cálculo em log evita perda desnecessária de precisão. Objetos antigos sem espectro devem ser reajustados. A subfase 02C adiciona o bloqueio de rotas não clássicas e ponderações analíticas.

## Evidência

12 verificações independentes da subfase 02B passaram no script SciPy/NumPy. Cinco casos `test_that` foram elaborados, mas não executados. Testes do referencial 01B e 02A também reexecutados. As propriedades verificadas no Python não executam o código R. Critérios de alinhamento de raízes próximas e bootstrap permanecem na 05B. A interpretação de proporções para regularização e estimadores resistentes é descritiva da geometria ajustada.

## Decisão de distribuição

A versão intermediária 0.1.1.9002 é um checkpoint lógico; a entrega inclui o código combinado em 0.1.1.9003, evitando dois TAR.GZ intermediários redundantes. A alteração de semântica das proporções foi registrada em NEWS e Rd.
