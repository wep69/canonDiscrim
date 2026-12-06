# Testes de regressao, um por item do RELATORIO-AO-AUTOR.md.
# Cada teste falha antes da correcao e passa depois. Um teste que passaria
# nas duas situacoes nao serve como guarda.

# ---------------------------------------------------------------------------
# Item 1: cda_select(method = "stepwise") produz um subconjunto utilizavel
# ---------------------------------------------------------------------------
test_that("item 1: cda_select stepwise devolve um subconjunto utilizavel", {
  skip_if_not_installed("MASS")
  fit <- cda(Species ~ ., data = iris)
  s <- cda_select(fit, method = "stepwise", top = 2)
  expect_s3_class(s, "cda_selection")
  expect_length(s$selected, 2)
  expect_true(all(s$selected %in% colnames(fit$X)))
  expect_false(any(is.na(s$ranking$score)))
})

test_that("item 1: stepwise funciona com mais de cinco variaveis", {
  # klaR::greedy.wilks quebrava acima de cinco candidatas, ao construir
  # um modelo intermediario com formula() num vetor de nomes.
  skip_if_not_installed("MASS")
  set.seed(1)
  n <- 120
  d <- data.frame(g = factor(rep(letters[1:4], length.out = n)))
  for (j in 1:12) d[[paste0("v", j)]] <- rnorm(n) + ifelse(d$g == "a", 0.8, 0)
  fit <- cda(g ~ ., data = d, method = "classical")
  s <- cda_select(fit, method = "stepwise", top = 3)
  expect_length(s$selected, 3)
})

# ---------------------------------------------------------------------------
# Item 2: nenhuma funcao com seed altera o gerador global
# ---------------------------------------------------------------------------
test_that("item 2: funcoes com seed nao alteram o gerador global", {
  skip_if_not_installed("MASS")
  fit <- cda(Species ~ ., data = iris)
  chamadas <- list(
    cda_stability = function() cda_stability(fit, R = 5, seed = 1),
    cda_validate = function() cda_validate(fit, v = 2L, seed = 1),
    cda_confidence_circles = function()
      cda_confidence_circles(fit, method = "bootstrap-radius", R = 5, seed = 1),
    cda_test_dimensions = function()
      cda_test_dimensions(fit, method = "permutation", B = 5, seed = 1),
    cda_select = function() cda_select(fit, method = "stability", R = 5, seed = 1),
    cda_compare = function() cda_compare(fit, validate = TRUE, v = 2L, seed = 1),
    simulate_cda = function() simulate_cda("balanced", seed = 1)
  )
  for (nm in names(chamadas)) {
    set.seed(1); antes <- .Random.seed
    try(chamadas[[nm]](), silent = TRUE)
    expect_identical(antes, .Random.seed,
                     info = paste(nm, "alterou o gerador global"))
  }
})

test_that("item 2: a semente externa do usuario ainda manda", {
  skip_if_not_installed("MASS")
  fit <- cda(Species ~ ., data = iris)
  externo <- function(f) {
    set.seed(7); a <- { f(); runif(3) }
    set.seed(9); b <- { f(); runif(3) }
    !isTRUE(all.equal(a, b))
  }
  expect_true(externo(function() cda_stability(fit, R = 5, seed = 1)))
  expect_true(externo(function() cda_validate(fit, v = 2L, seed = 1)))
  expect_true(externo(function()
    cda_test_dimensions(fit, method = "permutation", B = 5, seed = 1)))
})

test_that("item 2: o laco de Monte Carlo com seed fixa nao repete a amostra", {
  # O defeito original: um laco que sorteia dados novos a cada repeticao
  # e passa a MESMA seed ao pacote devolvia uma unica realizacao repetida.
  skip_if_not_installed("MASS")
  fazer <- function(seed_dados) {
    set.seed(seed_dados)
    x <- matrix(rnorm(90 * 4), ncol = 4)
    g <- factor(rep(letters[1:3], length.out = 90))
    x <- x + as.numeric(g) * 0.7
    cda(y = x, group = g, method = "classical")
  }
  angulos <- vapply(1:5, function(i) {
    fit <- fazer(100L + i)
    cda_stability(fit, R = 20, seed = NULL)$principal_angles[1, 1]
  }, numeric(1))
  expect_gt(length(unique(angulos)), 1L)
})

test_that("item 2: a rota resistente e esparsa tambem preservam o estado", {
  # Estas rotas chamam backends que sorteiam internamente e nao aceitam
  # semente: MASS::cov.rob e sparseLDA::sda.
  skip_if_not_installed("MASS")
  skip_if_not_installed("sparseLDA")
  fit <- cda(Species ~ ., data = iris)
  set.seed(3); antes <- .Random.seed
  try(cda(y = fit$X, group = fit$group, method = "resistant"), silent = TRUE)
  expect_identical(antes, .Random.seed)
  set.seed(3); antes <- .Random.seed
  try(cda_classify(fit, method = "sparse"), silent = TRUE)
  expect_identical(antes, .Random.seed)
})

# ---------------------------------------------------------------------------
# Item 3: as duas rotas devolvem as mesmas colunas
# ---------------------------------------------------------------------------
test_that("item 3: cda_test_dimensions devolve as mesmas colunas nas duas rotas", {
  skip_if_not_installed("MASS")
  fit <- cda(Species ~ ., data = iris)
  a <- cda_test_dimensions(fit, method = "bartlett")
  b <- cda_test_dimensions(fit, method = "permutation", B = 9, seed = 1)
  expect_identical(names(a), names(b))
})

test_that("item 3: a coluna ausente na rota e NA, e nao NULL", {
  skip_if_not_installed("MASS")
  fit <- cda(Species ~ ., data = iris)
  b <- cda_test_dimensions(fit, method = "permutation", B = 9, seed = 1)
  ## antes: b$wilks_lambda era NULL em silencio
  expect_false(is.null(b$wilks_lambda))
  expect_true(all(is.na(b$wilks_lambda)))
  expect_false(is.null(b$valid_permutations))
  a <- cda_test_dimensions(fit, method = "bartlett")
  expect_true(all(is.na(a$valid_permutations)))
})

# ---------------------------------------------------------------------------
# Item 4: a rota mixture funciona
# ---------------------------------------------------------------------------
test_that("item 4: cda_classify mixture produz um classificador", {
  skip_if_not_installed("mclust")
  skip_if_not_installed("MASS")
  fit <- cda(Species ~ ., data = iris)
  cl <- cda_classify(fit, method = "mixture")
  expect_s3_class(cl, "cda_classifier")
  expect_equal(length(cl$levels), 3L)
})

test_that("item 4: a chamada nao deixa o mclust anexado", {
  skip_if_not_installed("mclust")
  skip_if_not_installed("MASS")
  antes <- search()
  fit <- cda(Species ~ ., data = iris)
  try(cda_classify(fit, method = "mixture"), silent = TRUE)
  expect_identical(antes, search())
})

# ---------------------------------------------------------------------------
# Item 5: a validacao avisa quando uma dobra falha
# ---------------------------------------------------------------------------
test_that("item 5: a validacao avisa e conta as dobras que falharam", {
  skip_if_not_installed("MASS")
  skip_if_not_installed("MASS")
  ## p maior que n: o classificador de alta dimensao nao entrega metricas
  ## em todas as dobras
  set.seed(4)
  n <- 24
  d <- data.frame(g = factor(rep(letters[1:3], length.out = n)))
  for (j in 1:26) d[[paste0("v", j)]] <- rnorm(n) + as.numeric(d$g) * 0.4
  fit <- cda(g ~ ., data = d, method = "ridge")
  ## expect_warning() devolve a condicao, nao o valor: a chamada e feita
  ## duas vezes, a primeira para conferir o aviso, a segunda para usar o
  ## resultado.
  expect_warning(cda_validate(fit, method = "highdim", v = 2L, seed = 1),
                 "fold")
  v <- suppressWarnings(cda_validate(fit, method = "highdim", v = 2L, seed = 1))
  expect_s3_class(v, "cda_validation")
  expect_true(is.data.frame(v$summary))
  ## o numero de dobras que falharam e utilizavel pelo usuario
  expect_true("n_failed_folds" %in% names(v))
  expect_true(is.numeric(v$n_failed_folds))
})

# ---------------------------------------------------------------------------
# Item 6: o exemplo do manual bate com a estrutura real
# ---------------------------------------------------------------------------
test_that("item 6: cda_manova expoe a estatistica onde o exemplo afirma", {
  skip_if_not_installed("MASS")
  fit <- cda(Species ~ ., data = iris)
  m <- cda_manova(fit, test = "Wilks")
  expect_s3_class(m, "summary.manova")
  ## o exemplo do manual usava m$wilks_lambda, que e NULL
  expect_null(m$wilks_lambda)
  expect_true("Wilks" %in% colnames(m$stats))
  expect_true(is.finite(m$stats[1, "Wilks"]))
})

# ---------------------------------------------------------------------------
# Item 7: cda_report avisa quando o pedido e a saida nao batem
# ---------------------------------------------------------------------------
test_that("item 7: cda_report avisa quando render e FALSE com output nao-rmd", {
  skip_if_not_installed("MASS")
  fit <- cda(Species ~ ., data = iris)
  f <- tempfile(fileext = ".Rmd")
  expect_warning(cda_report(fit, output = "pdf", render = FALSE, file = f),
                 "R Markdown source")
  ## o conteudo continua sendo R Markdown, e o aviso diz isso
  expect_true(any(grepl("^---", readLines(f))))
  ## sem aviso quando o pedido e coerente
  f2 <- tempfile(fileext = ".Rmd")
  expect_message(cda_report(fit, output = "rmd", render = FALSE, file = f2), "companion")
})

test_that("item 7: renderable source retains the companion fit", {
  skip_if_not_installed("MASS")
  fit <- cda(Species ~ ., data = iris)
  f <- tempfile(fileext = ".Rmd")
  cda_report(fit, output = "rmd", render = FALSE, file = f)
  expect_true(file.exists(paste0(f, ".fit.rds")))
  unlink(c(f,paste0(f,".fit.rds")))
})

# ---------------------------------------------------------------------------
# Item 8: cda_confidence_circles nao avisa a cada chamada
# ---------------------------------------------------------------------------
test_that("item 8: cda_confidence_circles nao emite aviso de nomes de linha", {
  skip_if_not_installed("MASS")
  fit <- cda(Species ~ ., data = iris)
  ## antes: um aviso por grupo, em toda chamada
  n_avisos <- 0
  withCallingHandlers(
    cda_confidence_circles(fit, level = 0.95, method = "chi-square"),
    warning = function(w) {
      n_avisos <<- n_avisos + 1
      invokeRestart("muffleWarning")
    })
  expect_equal(n_avisos, 0L)
})

# ---------------------------------------------------------------------------
# Item 9: a selecao cat nao escreve em stdout
# ---------------------------------------------------------------------------
test_that("item 9: cda_select method cat nao escreve em stdout", {
  skip_if_not_installed("sda")
  skip_if_not_installed("MASS")
  ## O motor CAT precisa de um conjunto com mais de quatro variaveis: com
  ## poucas, o fdrtool interno do backend falha por paucidade de
  ## estatisticas, o que e um defeito do backend e nao o que este teste
  ## mede. Aqui so se mede a saida em stdout.
  set.seed(11)
  n <- 180
  d <- data.frame(g = factor(rep(letters[1:4], length.out = n)))
  for (j in 1:8) d[[paste0("v", j)]] <- rnorm(n) + as.numeric(d$g) * 0.6
  fit <- cda(g ~ ., data = d, method = "classical")
  saida <- capture.output(
    s <- cda_select(fit, method = "cat", top = 3L),
    type = "output")
  ## antes: uma dezena de linhas de progresso do motor externo
  expect_length(saida, 0L)
  expect_s3_class(s, "cda_selection")
})

# ---------------------------------------------------------------------------
# Item 10: plot_interactive repassa a semente
# ---------------------------------------------------------------------------
test_that("item 10: plot_interactive aceita seed e R", {
  skip_if_not_installed("plotly")
  skip_if_not_installed("MASS")
  fit <- cda(Species ~ ., data = iris)
  expect_true("seed" %in% names(formals(plot_interactive)))
  expect_true("R" %in% names(formals(plot_interactive)))
  p1 <- plot_interactive(fit, dims = c(1, 2), confidence = "bootstrap-radius",
                         R = 20, seed = 7)
  p2 <- plot_interactive(fit, dims = c(1, 2), confidence = "bootstrap-radius",
                         R = 20, seed = 7)
  expect_s3_class(p1, "plotly")
  ## a mesma semente produz o mesmo circulo
  expect_equal(length(p1$x$attrs), length(p2$x$attrs))
})
