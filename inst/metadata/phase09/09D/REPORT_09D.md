# canonDiscrim | Fase 09D

Versão 0.8.0.9004. Auditoria e curadoria dos exemplos das funções públicas.

## Escopo

A base foi o arquivo `canonDiscrim_0.8.0.9003_09C_source.tar.gz`, com SHA-256 conferido no manifesto da entrega anterior. Foram examinados o NAMESPACE, os tópicos de ajuda Rd, as assinaturas e implementações em R e os contratos de API. Foram mantidas todas as 104 exportações, distribuídas por 103 tópicos de ajuda: `cda_eigen()` compartilha o tópico de `cda_dimensions()`. Os métodos S3 registrados que não são exportações independentes não entram no denominador; os exemplos dos tópicos S3 existentes foram preservados.

## Resultados da curadoria

- 313 casos rotulados, no mínimo três por função. `cda_centroid_regions()` contém quatro casos, incluindo geometria 3D.
- 33 funções tinham menos de três chamadas ativas diretas no próprio tópico (contagem textual, não avaliação de qualidade). Alguns exemplos pareciam existir, mas estavam inteiramente comentados por duplicação do prefixo roxygen.
- 43 funções receberam reescrita dos casos, incluindo exemplos que tinham três chamadas, mas repetiam a mesma operação ou usavam argumentos obsoletos. As demais 61 foram mantidas e anotadas segundo o propósito da chamada.
- Os exemplos distinguem interfaces, estimandos, geometrias, esquemas de reamostragem, tipos de delineamento, critérios de comparação e opções de uso. Para funções sem argumentos ou voltadas a um aplicativo, os contrastes referem-se a consultas ou modalidades de uso. Algumas sequências compartilham preparação; devem ser executadas do início do tópico, não como trechos isolados.
- Corrigidos exemplos que solicitavam três eixos de Iris, `show_circles` inexistente, `type="stability"` inexistente em `cda_tour()`, e relatórios que confundiam geração de fonte Rmd com renderização. Exemplos SAS usam CSV de teste sintético, não pretendem reproduzir resultados de SAS.
- Acrescentados cenários agronômicos simulados para efeitos N, P, interação, médias ajustadas, doses desigualmente espaçadas e três níveis de aleatorização. Os casos que reaproveitam Iris para mostrar a interface são didáticos, não experimentos de campo.
- Exemplos de seleção, bootstrap e intervalos com R pequeno destinam-se exclusivamente à demonstração da API. Não representam calibração inferencial. Não foram incluídos resultados numéricos supostamente executados em R.

## Modos de execução documentados

| Modo | Casos |
|---|---:|
| Automático (sem guarda externa identificada no tópico) | 264 |
| Condicional à disponibilidade de dependências no tópico | 27 |
| Estendido (`donttest`, inclui requisitos de dispositivos gráficos) | 3 |
| Manual (`dontrun`, aplicativos ou ajuste intensivo) | 19 |
| Total | 313 |

A classificação de dependências é conservadora no nível do tópico: um tópico com guarda de dependência pode conter também chamadas nativas. O executor registra conclusão do tópico, não aprovação científica individual. O modo `--slow` permite os 12 casos de covariância multivariada, sem abrir aplicativos. Sete casos manuais (aplicativos, tour e relatório renderizado) exigem intervenção do usuário.

## Sincronização das fontes e preservação

Os 103 tópicos públicos Rd receberam exemplos rotulados. Em 98 tópicos com blocos roxygen preexistentes, os exemplos foram sincronizados com a fonte. Cinco tópicos (`cda_commonality`, `cda_subspace_importance`, `cda_drc_subset`, `cda_suppression`, `cda_importance_agreement`) já eram mantidos manualmente e continuam com Rd como fonte documental. A regeneração irrestrita via roxygen2 permanece sujeita à reconciliação completa das tags, não apenas dos exemplos. Os 50 arquivos R têm conteúdo idêntico ao anterior depois da remoção das linhas roxygen; NAMESPACE, testes e vinhetas estão idênticos byte a byte. Não foram alterados algoritmos, assinaturas nem estimandos.

## Verificações realizadas

- 1.728/1.728 verificações específicas: inventário, cobertura, marcadores ativos, correspondência dos exemplos Rd/roxygen (quando aplicável), delimitadores, ausência de prefixos roxygen duplicados, percentuais Rd e nomes de argumentos das chamadas às exportações sem `...`.
- 325/325 verificações estruturais e 134/134 contratuais.
- 5/5 testes unitários do validador estático.
- 50/50 arquivos R preservados exceto linhas de documentação.

As verificações Python são heurísticas estáticas. Não substituem parser R, `R CMD check`, execução dos exemplos, inspeção de gráficos ou comparação estatística externa. R e Rscript não estão disponíveis neste ambiente. O executor R fornecido foi escrito e inspecionado, mas ainda não foi executado. Funções que retornam objetos de diagnóstico com falhas internas exigem inspeção dos respectivos ledgers; terminar sem exceção não demonstra correção científica. Mantêm-se abertas as pendências de inferência, cobertura bootstrap, dependências opcionais e Shiny já documentadas.

## Próxima fase

09E: revisão bibliográfica, manual de referência, cheatsheets e preparação editorial. Incluir auditoria das tags roxygen, autoria definitiva e referências cruzadas antes da regeneração integral do manual. 09F: validação local consolidada; fase 10: certificação e publicação.
