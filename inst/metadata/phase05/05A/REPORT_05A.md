# canonDiscrim 0.4.0.9001 | Subfase 05A

## Entrega

Motor unificado de planos de reamostragem e reajuste para a CDA unifatorial nativa clássica, ridge e shrinkage. A função pública `cda_bootstrap()` recebe o ajuste de referência, gera os multiplicadores inteiros e retorna o plano, o mapa de linhas, a especificação do estimador, os espectros completos, os ajustes opcionais e o registro de cada tentativa. O código de 0.4.0 foi preservado; o pipeline legado `cda_stability()` permanece separado até a 05B.

## Decisões científicas

- Estratificado: sorteio de unidades independentes dentro dos grupos. Ordinário: sorteio no conjunto total, com tamanhos de grupos aleatórios.
- Frequências inteiras: multiplicidades de unidades independentes, não conglomerados; sorteio multinomial proporcional às frequências originais. O total amostral é conservado por estrato. Não se multiplica a frequência original novamente.
- Conglomerados: unidades inteiras, com multiplicador comum às suas linhas. A variante estratificada exige conglomerados aninhados nos grupos. Blocos que atravessam tratamentos podem ser reamostrados inteiros, mas o ajuste unifatorial não equivale a uma CDA ajustada para o efeito de bloco. O pressuposto de unidades independentes e intercambiáveis deve ser justificado pelo pesquisador.
- Pesos analíticos: bloqueados por padrão. A opção `fixed_case` carrega os pesos fixos associados às unidades; não sorteia proporcionalmente ao peso analítico, nem recalcula pesos estimados. Não é um procedimento de inferência amostral complexa ou IPW. Frequências não unitárias combinadas com clusters são bloqueadas.
- Reajuste: método efetivo fixo, sem alternância automática para outro estimador; tolerância original, prior numérico de referência, limite de dimensões igual ao número retido no ajuste de referência. O ajuste usa a matriz de desenho/variáveis já preparada, não reexecuta preprocessamento ou fórmulas. A comparação opcional com candisc não é reajustada.
- Regularização: `original_policy` repete a política de condicionamento numérico se automática; conserva lambda se fixo. `fixed` mantém lambda de referência, recalculando a matriz-alvo a partir da amostra reamostrada. Não é otimização de risco preditivo. Registra lambda efetivo por replicação.
- Falhas: mantém IDs, motivos, warnings e contagens; não substitui falhas por novas amostras. Reajustes de posto reduzido são identificados separadamente, sem implicar elegibilidade para intervalos por eixo. Mesmo se todas as tentativas falharem, o objeto de auditoria é retornado com warning.
- Sementes explícitas restauram a corrente RNG; NULL avança a corrente. Planos são gerados antes da execução serial ou via future.apply. O próprio plano permite inspecionar cada amostra. Sem garantia de identidade de algoritmos de RNG entre R e Python. Não há benchmark de paralelização executado em R.
- `keep_fits=FALSE` conserva espectros, contagens e log, não os ajustes necessários para a futura atribuição. Limite de 20 milhões de células do plano; memória dos ajustes pode ser substancial.

## Escopo ainda pendente

Bootstrap paramétrico, residual, wild, hierárquico multinível, temporal e espacial não foram implementados nesta entrega. Modelos por termo/contraste, esparsos e resistentes são rejeitados explicitamente pelo motor. Alinhamento de eixos, incerteza, estimativas de contribuição por bootstrap, seleção e regiões de confiança serão desenvolvidos nas subfases 05B–05G. O pipeline antigo não deve ser interpretado como substituto do novo contrato de alinhamento.

## Validação

- SHA-256 da entrega 04DEF: verificado antes da consolidação.
- 202/202 verificações estáticas; 86/86 contratuais; 5/5 testes do validador.
- 24/24 verificações independentes Python: lei de sorteio exata em uma pequena amostra, totais por estrato, reprodutibilidade, H/E/T e raízes por expansão explícita, preservação de blocos, política numérica de ridge/shrinkage e probabilidade de grupo insuficiente.
- Oito novos casos test_that: planejados para R, não executados. Nenhum teste de equivalência entre a implementação R e o referencial Python foi executado.
- R/Rscript não disponíveis. R CMD build/check e teste efetivo de future.apply pendentes. O TAR.GZ é arquivo-fonte candidato, não resultado de R CMD build.
