# Tree-based scan statistic (Kulldorff, Fang e Walsh, 2003)
# Monografia II - David Souza do Nascimento - UFOP, 2026
#
# MODO = "teste" reproduz o exemplo ilustrativo (Tabela 3.1) e confere os valores.
# MODO = "real" roda a análise com os arquivos da pasta PASTA e grava as saídas
# em PASTA/resultados (ou resultados_sensibilidade).

# ------------------------------------------------------------
# CONFIGURAÇÃO
# ------------------------------------------------------------
MODO        <- "real"                  # "teste" ou "real"

PASTA       <- "dados"

FAIXA_INI   <- "C00"                   # neoplasias malignas: C00-C97
FAIXA_FIM   <- "C97"
NIVEL_FOLHA <- "categoria"             # "categoria" ou "subcategoria"

FONTE           <- "tabnet"            # "tabnet" ou "microdados"
ARQ_CASOS       <- file.path(PASTA, "obitos_MG_2024.csv")   # grupo de interesse
ARQ_REFERENCIA  <- file.path(PASTA, "obitos_BR_2024.csv")   # grupo de referência
ARQ_MICRODADOS  <- file.path(PASTA, "DO24OPEN.csv")
UF_CODIGO       <- "31"                # 31 = MG

# TRUE: referência = Brasil - UF; FALSE: Brasil inteiro (usado na monografia)
SUBTRAIR_CASOS_DA_REFERENCIA <- FALSE

R_REPLICAS <- 9999
ALPHA      <- 0.05
SEMENTE    <- 42
LOTE       <- 500                      # réplicas por lote
N_CLUSTERS <- 10

# Análise de sensibilidade (vazio = análise principal)
#EXCLUIR_CODIGOS <- c("C76", "C77", "C78", "C79", "C80")
EXCLUIR_CODIGOS <- c()

PASTA_SAIDA <- file.path(PASTA, if (length(EXCLUIR_CODIGOS) > 0) "resultados_sensibilidade"
                                else "resultados")

# ------------------------------------------------------------
# FUNÇÕES - HIERARQUIA CID-10
# ------------------------------------------------------------

# "C34" -> 334, para comparar faixas de códigos
codigo_num <- function(cod) {
  suppressWarnings(match(substr(cod, 1, 1), LETTERS) * 100 +
                     as.integer(substr(cod, 2, 3)))
}

construir_hierarquia <- function(pasta, ini, fim, nivel_folha) {
  le <- function(f) read.csv(file.path(pasta, f), sep = ";", colClasses = "character",
                             fileEncoding = "latin1")
  grps <- le("CID-10-GRUPOS.CSV")
  cats <- le("CID-10-CATEGORIAS.CSV")
  subs <- le("CID-10-SUBCATEGORIAS.CSV")

  i0 <- codigo_num(ini); i1 <- codigo_num(fim)

  # grupos dentro da faixa (o grupo igual à faixa inteira é a raiz)
  grps$ini <- codigo_num(trimws(grps$CATINIC))
  grps$fim <- codigo_num(trimws(grps$CATFIM))
  grps <- grps[!is.na(grps$ini) & grps$ini >= i0 & grps$fim <= i1 &
                 !(grps$ini == i0 & grps$fim == i1), ]
  grps <- grps[!duplicated(grps[, c("ini", "fim")]), ]
  grps$id      <- paste0("G_", trimws(grps$CATINIC), "-", trimws(grps$CATFIM))
  grps$largura <- grps$fim - grps$ini

  # pai de um grupo: menor grupo que o contém
  grps$pai <- unname(mapply(function(a, b) {
    k <- which(grps$ini <= a & grps$fim >= b & !(grps$ini == a & grps$fim == b))
    if (length(k) == 0) "RAIZ" else grps$id[k[which.min(grps$largura[k])]]
  }, grps$ini, grps$fim))

  # pai de uma categoria: menor grupo que contém o código
  cats$CAT <- trimws(cats$CAT)
  cats$num <- codigo_num(cats$CAT)
  cats <- cats[!is.na(cats$num) & cats$num >= i0 & cats$num <= i1, ]
  cats$pai <- vapply(cats$num, function(x) {
    k <- which(grps$ini <= x & grps$fim >= x)
    if (length(k) == 0) "RAIZ" else grps$id[k[which.min(grps$largura[k])]]
  }, character(1))

  nos <- rbind(
    data.frame(no = "RAIZ", pai = NA_character_,
               descricao = paste0("Neoplasias (", ini, "-", fim, ")"), nivel = "raiz"),
    data.frame(no = grps$id, pai = grps$pai, descricao = grps$DESCRICAO, nivel = "grupo"),
    data.frame(no = cats$CAT, pai = cats$pai, descricao = cats$DESCRICAO, nivel = "categoria")
  )

  if (nivel_folha == "subcategoria") {
    subs$SUBCAT <- trimws(subs$SUBCAT)
    subs <- subs[nchar(subs$SUBCAT) == 4 & substr(subs$SUBCAT, 1, 3) %in% cats$CAT, ]
    nos <- rbind(nos, data.frame(
      no        = paste0(substr(subs$SUBCAT, 1, 3), ".", substr(subs$SUBCAT, 4, 4)),
      pai       = substr(subs$SUBCAT, 1, 3),
      descricao = subs$DESCRICAO,
      nivel     = "subcategoria"))
  }

  # remove grupos sem descendentes
  repeat {
    vazio <- nos$nivel == "grupo" & !(nos$no %in% nos$pai)
    if (!any(vazio)) break
    nos <- nos[!vazio, ]
  }
  rownames(nos) <- NULL
  nos
}

# ------------------------------------------------------------
# FUNÇÕES - LEITURA DOS DADOS
# ------------------------------------------------------------

# "C34 Neopl..." -> "C34"; "C34.1" ou "C341" -> "C34.1"
# (o TabNet marca alguns códigos com "@" ou "&")
normalizar_codigo <- function(x) {
  m <- regmatches(x, regexec("^[^A-Z0-9]*([A-Z][0-9]{2})\\.?([0-9])?", x))
  vapply(m, function(v) {
    if (length(v) == 0) NA_character_
    else if (v[3] == "") v[2]
    else paste0(v[2], ".", v[3])
  }, character(1))
}

contar <- function(x) { t <- table(x); setNames(as.numeric(t), names(t)) }

# CSV exportado do TabNet; cabeçalho e rodapé são ignorados
ler_tabnet <- function(arquivo) {
  linhas <- iconv(readLines(arquivo, warn = FALSE), "latin1", "UTF-8")
  campos <- strsplit(gsub('"', "", linhas), ";")
  rotulo <- vapply(campos, function(f) if (length(f) >= 2) f[1] else "", character(1))
  valor  <- vapply(campos, function(f) if (length(f) >= 2) trimws(f[length(f)]) else "",
                   character(1))
  cod <- normalizar_codigo(rotulo)
  ok  <- !is.na(cod) & grepl("^([0-9.]+|-)$", valor)
  v <- valor[ok]; v[v == "-"] <- "0"
  v <- as.numeric(gsub(".", "", v, fixed = TRUE))  # tira separador de milhar
  s <- tapply(v, cod[ok], sum)
  setNames(as.numeric(s), names(s))
}

# microdados do SIM: contagens da UF e do Brasil
ler_microdados <- function(arquivo, uf) {
  cab <- names(read.csv(arquivo, sep = ";", nrows = 1))
  cc  <- ifelse(cab %in% c("CAUSABAS", "CODMUNRES"), "character", "NULL")
  d   <- read.csv(arquivo, sep = ";", colClasses = cc)
  cod <- normalizar_codigo(d$CAUSABAS)
  ok  <- !is.na(cod)
  list(casos      = contar(cod[ok & substr(d$CODMUNRES, 1, 2) == uf]),
       referencia = contar(cod[ok]))
}

# soma as contagens nas folhas da árvore
dados_folhas <- function(arvore, contagem, nome) {
  folhas <- arvore$no[!(arvore$no %in% arvore$pai)]
  x <- setNames(numeric(length(folhas)), folhas)
  cods <- names(contagem)
  alvo <- ifelse(cods %in% arvore$no, cods, substr(cods, 1, 3))
  alvo[!(alvo %in% arvore$no)] <- NA
  interno <- !is.na(alvo) & alvo %in% arvore$pai
  if (any(interno))
    warning(nome, ": ", sum(contagem[interno]), " óbitos com código de nó interno (ex.: ",
            paste(head(cods[interno], 3), collapse = ", "),
            ") foram ignorados. Os dados estão no nível de categoria? Use NIVEL_FOLHA = \"categoria\".")
  alvo[interno] <- NA
  s <- tapply(contagem[!is.na(alvo)], alvo[!is.na(alvo)], sum)
  x[names(s)] <- s
  cat(sprintf("%-11s %9.0f óbitos nas folhas | %9.0f fora da faixa/ignorados\n",
              paste0(nome, ":"), sum(x), sum(contagem) - sum(x)))
  x
}

# ------------------------------------------------------------
# FUNÇÕES - TREE-BASED SCAN
# ------------------------------------------------------------

# M[l, v] = 1 se a folha l pertence à subárvore de v
matriz_incidencia <- function(arvore, folhas) {
  M <- matrix(0L, length(folhas), nrow(arvore), dimnames = list(folhas, arvore$no))
  pai <- setNames(arvore$pai, arvore$no)
  for (f in folhas) {
    v <- f
    while (!is.na(v)) { M[f, v] <- 1L; v <- pai[[v]] }
  }
  M
}

# Eq. (3.2); c pode ser vetor ou matriz (nós x réplicas).
# Se c = C, o segundo termo é 0 (0 * log 0 = 0).
llr_poisson <- function(c, E, C) {
  E <- rep_len(E, length(c))
  r <- c * 0
  k <- c > E
  ck <- c[k]; Ek <- E[k]
  resto <- ifelse(C - ck > 0, (C - ck) * log((C - ck) / (C - Ek)), 0)
  r[k] <- ck * log(ck / Ek) + resto
  r
}

tree_scan <- function(arvore, casos, refer, R, semente, lote) {
  stopifnot(identical(names(casos), names(refer)))
  sem_ref <- refer == 0 & casos > 0
  if (any(sem_ref))
    stop("Folhas com casos mas referência zero (RR infinito): ",
         paste(names(casos)[sem_ref], collapse = ", "),
         ". Use SUBTRAIR_CASOS_DA_REFERENCIA <- FALSE ou agrupe essas folhas.")

  cand <- arvore$no[!is.na(arvore$pai)]                    # raiz não é candidata
  M <- matriz_incidencia(arvore, names(casos))[, cand, drop = FALSE]

  C   <- sum(casos); N <- sum(refer)
  c_v <- as.vector(crossprod(M, casos))                     # Eq. (3.1)
  n_v <- as.vector(crossprod(M, refer))
  E_v <- C * n_v / N                                        # Eq. (3.3)
  llr <- llr_poisson(c_v, E_v, C)                           # Eq. (3.2)

  # Monte Carlo: C casos redistribuídos com prob. n_l / N, em lotes
  set.seed(semente)
  prob <- refer / N
  max_nulo <- numeric(R)
  feitos <- 0
  while (feitos < R) {
    b  <- min(lote, R - feitos)
    X  <- rmultinom(b, C, prob)
    L  <- llr_poisson(crossprod(M, X), E_v, C)
    max_nulo[feitos + seq_len(b)] <- apply(L, 2, max)
    feitos <- feitos + b
  }
  # Eq. (3.6) para cada nó, contra a LLR máxima sob H0
  pval <- vapply(llr, function(x) (sum(max_nulo >= x - 1e-9) + 1) / (R + 1), numeric(1))

  oe <- c_v / E_v                                          # Eq. (3.4)
  rr <- oe / ((C - c_v) / (C - E_v))                        # Eq. (3.5)
  idx <- match(cand, arvore$no)
  res <- data.frame(no = cand, descricao = arvore$descricao[idx], nivel = arvore$nivel[idx],
                    casos = c_v, esperados = E_v, OE = oe, RR = rr, LLR = llr, p_valor = pval)
  res <- res[order(-res$LLR, -res$casos), ]
  rownames(res) <- NULL
  list(res = res, max_nulo = max_nulo, M = M, C = C, N = N, R = R, casos = casos)
}

# clusters secundários: maiores LLR sem folhas em comum com os já escolhidos
clusters_nao_sobrepostos <- function(saida, k) {
  res <- saida$res; M <- saida$M
  escolhidos <- character(0)
  for (v in res$no[res$LLR > 0]) {
    fv <- M[, v] == 1L
    sobrepoe <- vapply(escolhidos, function(u) any(fv & M[, u] == 1L), logical(1))
    if (!any(sobrepoe)) escolhidos <- c(escolhidos, v)
    if (length(escolhidos) == k) break
  }
  res[match(escolhidos, res$no), ]
}

# ------------------------------------------------------------
# FUNÇÕES - SAÍDAS
# ------------------------------------------------------------

num_br <- function(x, d) formatC(x, format = "f", digits = d, big.mark = ".", decimal.mark = ",")

escapar_tex <- function(x) gsub("([&%_#$])", "\\\\\\1", x)

escrever_tabela_tex <- function(df, arquivo, R) {
  rotulo <- sub("^G_", "", df$no)
  rotulo <- gsub("-", "--", rotulo, fixed = TRUE)
  desc <- ifelse(nchar(df$descricao) > 45, paste0(substr(df$descricao, 1, 42), "..."), df$descricao)
  p_txt <- ifelse(df$p_valor <= 1 / (R + 1), paste0("$\\leq$ ", num_br(1 / (R + 1), 4)),
                  num_br(df$p_valor, 4))
  linhas <- sprintf("%s & %s & %s & %s & %s & %s & %s & %s \\\\",
                    escapar_tex(rotulo), escapar_tex(desc), num_br(df$casos, 0),
                    num_br(df$esperados, 1), num_br(df$OE, 2), num_br(df$RR, 2),
                    num_br(df$LLR, 2), p_txt)
  writeLines(c("% Linhas da tabela de clusters (entre \\midrule e \\bottomrule)",
               linhas), arquivo, useBytes = FALSE)
}

# ------------------------------------------------------------
# FUNÇÕES - DESENHO DA ÁRVORE
# ------------------------------------------------------------

rotulo_no  <- function(no) { r <- sub("^G_", "", no); ifelse(r == "RAIZ", "Raiz", r) }
desc_curta <- function(d, k) ifelse(nchar(d) > k, paste0(substr(d, 1, k - 3), "..."), d)

# azul (O/E < 1), branco (O/E = 1), vermelho (O/E > 1); escala de 0,5 a 2
cor_rr <- function(rr) {
  pal <- colorRampPalette(c("#2166ac", "#f7f7f7", "#b2182b"))(101)
  z <- pmax(-1, pmin(1, log2(rr)))
  ifelse(is.na(z), "grey85", pal[round((z + 1) * 50) + 1])
}

# x = profundidade; y = ordem das folhas (nó interno no meio dos filhos)
layout_arvore <- function(arvore) {
  com_pai <- !is.na(arvore$pai)
  filhos  <- split(arvore$no[com_pai], arvore$pai[com_pai])
  x <- y <- setNames(numeric(nrow(arvore)), arvore$no)
  prox <- 0
  visitar <- function(v, d) {
    x[v] <<- d
    f <- filhos[[v]]
    if (is.null(f)) { prox <<- prox + 1; y[v] <<- prox }
    else { for (u in f) visitar(u, d + 1); y[v] <<- mean(y[f]) }
  }
  visitar(arvore$no[!com_pai][1], 0)
  list(x = x, y = y, filhos = filhos, n_folhas = prox)
}

# Árvore colorida pela razão O/E; nós com p <= alpha ficam com contorno vermelho.
# 'destaque' = clusters numerados na figura. Gera .pdf e .png.
desenhar_arvore <- function(arvore, res, destaque, arquivo, titulo, alpha) {
  lay   <- layout_arvore(arvore)
  lay$y <- lay$n_folhas + 1 - lay$y              # primeira folha no topo
  nos   <- arvore$no
  idx   <- match(nos, res$no)
  rr    <- res$OE[idx]
  pv    <- res$p_valor[idx]
  sig   <- !is.na(pv) & pv <= alpha
  folha <- !(nos %in% arvore$pai)
  x <- lay$x[nos]; y <- lay$y[nos]
  n <- lay$n_folhas; prof <- max(x)
  rot    <- rotulo_no(nos)
  desc   <- desc_curta(arvore$descricao, 48)
  txt_rr <- ifelse(is.na(rr), "", paste0("O/E ", num_br(rr, 2)))
  # código CID + descrição; sem código CID (modo teste), só a descrição
  eh_cid   <- grepl("^[A-Z][0-9]{2}", rot)
  rot_leaf <- paste0(ifelse(eh_cid, paste0(rot, "  ", desc), desc), "   ", txt_rr)
  rank   <- match(nos, destaque)
  vermelho <- "#b2182b"

  plotar <- function() {
    par(mar = c(1, 0.5, 3, 0.5))
    plot.new()
    plot.window(xlim = c(-0.4, prof + 4.6), ylim = c(0.4, n + 0.6))
    title(main = titulo, cex.main = 1.1)
    for (camada in c(FALSE, TRUE))               # vermelhos por cima
      for (v in names(lay$filhos)) for (u in lay$filhos[[v]]) {
        su <- sig[match(u, nos)]
        if (su != camada) next
        xm <- lay$x[[v]] + 0.5
        lines(c(lay$x[[v]], xm, xm, lay$x[[u]]), c(lay$y[[v]], lay$y[[v]], lay$y[[u]], lay$y[[u]]),
              col = if (su) vermelho else "grey60", lwd = if (su) 1.8 else 0.9)
      }
    points(x, y, pch = 21, bg = cor_rr(rr), col = ifelse(sig, vermelho, "grey30"),
           lwd = ifelse(sig, 2, 0.8), cex = ifelse(folha, 1.1, 1.5))

    f <- which(folha)
    rot_f <- rot_leaf[f]
    text(x[f] + 0.1, y[f], rot_f, adj = c(0, 0.5), cex = 0.62,
         font = ifelse(sig[f], 2, 1), col = ifelse(sig[f], vermelho, "grey15"))
    g <- which(!folha)
    # rótulo dos grupos em uma linha, para não colidir com os vizinhos
    text(x[g], y[g], paste0(rot[g], ifelse(txt_rr[g] == "", "", paste0("  ", txt_rr[g]))),
         pos = 3, offset = 0.35, cex = 0.58, font = 2, col = ifelse(sig[g], vermelho, "grey15"))

    k <- which(!is.na(rank))
    for (i in k) {
      etiqueta <- paste0("[cluster ", rank[i], "]")
      if (folha[i]) {
        xl <- x[i] + 0.1 + strwidth(rot_leaf[i], cex = 0.62, font = 2) + 0.06
        text(xl, y[i], etiqueta, adj = c(0, 0.5), cex = 0.62, font = 2, col = vermelho)
      } else {
        text(x[i], y[i], etiqueta, pos = 1, offset = 0.5, cex = 0.62, font = 2, col = vermelho)
      }
    }

    rrs <- c(0.5, 0.75, 1, 1.5, 2)
    legend(x = prof + 2.75, y = n + 0.6, bty = "n", cex = 0.7, title = "Razão O/E (cor)",
           legend = c(num_br(rrs, 2), paste0("p <= ", num_br(alpha, 2), " (contorno vermelho)")),
           pch = 21, pt.cex = 1.3, pt.bg = c(cor_rr(rrs), "white"),
           col = c(rep("grey30", 5), vermelho), pt.lwd = c(rep(0.8, 5), 2))
  }

  alt  <- max(5, 0.17 * n + 1.6)
  larg <- if (prof <= 2) 9 else 13
  pdf(paste0(arquivo, ".pdf"), width = larg, height = alt); plotar(); dev.off()
  png(paste0(arquivo, ".png"), width = larg, height = alt, units = "in", res = 110); plotar(); dev.off()
  invisible(NULL)
}

# subárvore com os clusters, seus ancestrais e seus filhos
subarvore_clusters <- function(arvore, nos_cluster) {
  pai <- setNames(arvore$pai, arvore$no)
  manter <- character(0)
  for (v in nos_cluster) {
    u <- v
    while (!is.na(u)) { manter <- c(manter, u); u <- pai[[u]] }
    manter <- c(manter, arvore$no[!is.na(arvore$pai) & arvore$pai == v])
  }
  arvore[arvore$no %in% manter, ]
}

relatorio <- function(saida, arvore, pasta, prefixo, alpha, n_clusters) {
  dir.create(pasta, showWarnings = FALSE, recursive = TRUE)
  res <- saida$res
  arq <- function(nome) file.path(pasta, paste0(prefixo, nome))

  cat("\n=== DESCRITIVA ===\n")
  cat(sprintf("Casos (C): %s | Referência (N): %s | Folhas: %d | Folhas com casos: %d\n",
              num_br(saida$C, 0), num_br(saida$N, 0), nrow(saida$M),
              sum(saida$casos > 0)))
  if (any(res$nivel == "categoria")) {
    top <- res[res$nivel == "categoria", ]
    top <- head(top[order(-top$casos), c("no", "descricao", "casos", "esperados", "OE")], 10)
    top$perc_casos <- 100 * top$casos / saida$C
    cat("\n10 categorias com mais óbitos:\n"); print(top, row.names = FALSE, digits = 4)
    write.csv2(top, arq("top10_categorias.csv"), row.names = FALSE, fileEncoding = "UTF-8")
  }
  mal_def <- res[res$no == "G_C76-C80", ]
  if (nrow(mal_def) == 1)
    cat(sprintf("\nLocalizações mal definidas/secundárias (C76-C80): %.1f%% dos casos\n",
                100 * mal_def$casos / saida$C))

  cat("\n=== CLUSTERS NÃO SOBREPOSTOS ===\n")
  cl <- clusters_nao_sobrepostos(saida, n_clusters)
  cl$significativo <- cl$p_valor <= alpha
  print(cl[, c("no", "nivel", "casos", "esperados", "OE", "RR", "LLR", "p_valor")],
        row.names = FALSE, digits = 4)
  crit <- quantile(saida$max_nulo, 1 - alpha, names = FALSE)
  cat(sprintf("\nValor crítico da LLR (quantil %.0f%% da LLR máxima sob H0): %.3f\n",
              100 * (1 - alpha), crit))

  write.csv2(res, arq("todos_os_nos.csv"), row.names = FALSE, fileEncoding = "UTF-8")
  write.csv2(cl,  arq("clusters.csv"),     row.names = FALSE, fileEncoding = "UTF-8")
  escrever_tabela_tex(cl, arq("tabela_clusters.tex"), saida$R)

  destaque <- cl$no[cl$significativo]
  desenhar_arvore(arvore, res, destaque, arq("arvore_completa"),
                  "Árvore completa: razão O/E de cada nó", alpha)
  if (length(destaque) > 0)
    desenhar_arvore(subarvore_clusters(arvore, destaque), res, destaque, arq("arvore_clusters"),
                    "Clusters significativos e seus ramos", alpha)

  png(arq("hist_llr_nula.png"), width = 900, height = 550, res = 120)
  obs <- max(res$LLR)
  fora_escala <- obs > 1.5 * max(saida$max_nulo)
  lim_x <- if (fora_escala) c(0, max(saida$max_nulo) * 1.25) else range(c(0, saida$max_nulo, obs))
  hist(saida$max_nulo, breaks = 40, col = "grey75", border = "white", xlim = lim_x, main = "",
       xlab = "LLR máxima sob a hipótese nula", ylab = "Frequência")
  abline(v = crit, lty = 2, lwd = 1.5)
  if (fora_escala) {
    usr <- par("usr")
    arrows(usr[2] - 0.22 * diff(usr[1:2]), mean(usr[3:4]), usr[2] - 0.01 * diff(usr[1:2]),
           mean(usr[3:4]), col = "red", lwd = 2, length = 0.12)
    text(usr[2] - 0.17 * diff(usr[1:2]), mean(usr[3:4]), pos = 3, col = "red", cex = 0.9, xpd = TRUE,
         labels = sprintf("LLR observada = %s\n(fora da escala)", num_br(obs, 2)))
  } else {
    abline(v = obs, col = "red", lwd = 2)
  }
  legend("topright", bty = "n", lty = c(2, 1), col = c("black", "red"), lwd = c(1.5, 2),
         legend = c(sprintf("Valor crítico (%.0f%%) = %s", 100 * (1 - alpha), num_br(crit, 2)),
                    "LLR observada"))
  dev.off()

  cat("\nArquivos salvos em:", normalizePath(pasta), "\n")
  invisible(cl)
}

# ------------------------------------------------------------
# EXECUÇÃO
# ------------------------------------------------------------

if (MODO == "teste") {
  # exemplo ilustrativo da Seção 3.3 (Tabela 3.1)
  arvore <- data.frame(
    no        = c("Raiz", "Respiratorias", "Neoplasias", "Pele", "Pulmao"),
    pai       = c(NA, "Raiz", "Raiz", "Neoplasias", "Neoplasias"),
    descricao = c("Todas as doenças", "Respiratórias", "Neoplasias", "Pele", "Pulmão"),
    nivel     = c("raiz", "grupo", "grupo", "folha", "folha"))
  casos <- c(Respiratorias = 60,   Pele = 15,  Pulmao = 25)
  refer <- c(Respiratorias = 9000, Pele = 400, Pulmao = 600)

  saida <- tree_scan(arvore, casos, refer, R = 999, semente = SEMENTE, lote = LOTE)
  print(saida$res, row.names = FALSE, digits = 4)

  esperado <- c(Respiratorias = 0, Neoplasias = 31.12, Pele = 9.48, Pulmao = 18.74)
  obtido   <- setNames(saida$res$LLR, saida$res$no)[names(esperado)]
  stopifnot(all(abs(obtido - esperado) < 0.01),
            saida$res$no[1] == "Neoplasias",
            abs(saida$res$OE[1] - 4) < 1e-9)
  cat("\nTESTE OK: valores iguais aos da Tabela 3.1. Cluster = Neoplasias, O/E = 4,00, p =",
      saida$res$p_valor[1], "\n")

  pasta_teste <- file.path(PASTA, "resultados_teste")
  dir.create(pasta_teste, showWarnings = FALSE)
  desenhar_arvore(arvore, saida$res, "Neoplasias", file.path(pasta_teste, "arvore_teste"),
                  "Exemplo ilustrativo (Tabela 3.1)", ALPHA)
  cat("Desenho da árvore do exemplo salvo em", normalizePath(pasta_teste), "\n")

} else {
  arvore <- construir_hierarquia(PASTA, FAIXA_INI, FAIXA_FIM, NIVEL_FOLHA)
  if (length(EXCLUIR_CODIGOS) > 0) {
    arvore <- arvore[!(arvore$no %in% EXCLUIR_CODIGOS |
                         substr(arvore$no, 1, 3) %in% EXCLUIR_CODIGOS), ]
    repeat {                                   # remove grupos vazios
      vazio <- arvore$nivel == "grupo" & !(arvore$no %in% arvore$pai)
      if (!any(vazio)) break
      arvore <- arvore[!vazio, ]
    }
    rownames(arvore) <- NULL
    cat("Sensibilidade: excluídos", paste(EXCLUIR_CODIGOS, collapse = ", "), "\n")
  }
  dir.create(PASTA_SAIDA, showWarnings = FALSE, recursive = TRUE)
  write.csv2(arvore, file.path(PASTA_SAIDA, "hierarquia_cid10.csv"),
             row.names = FALSE, fileEncoding = "UTF-8")
  cat("Hierarquia:", nrow(arvore), "nós -", paste(names(table(arvore$nivel)),
      table(arvore$nivel), collapse = ", "), "\n")

  if (FONTE == "tabnet") {
    cont_casos <- ler_tabnet(ARQ_CASOS)
    cont_ref   <- ler_tabnet(ARQ_REFERENCIA)
  } else {
    md <- ler_microdados(ARQ_MICRODADOS, UF_CODIGO)
    cont_casos <- md$casos
    cont_ref   <- md$referencia
  }
  casos <- dados_folhas(arvore, cont_casos, "Casos")
  refer <- dados_folhas(arvore, cont_ref,   "Referência")
  if (SUBTRAIR_CASOS_DA_REFERENCIA) refer <- refer - casos
  if (any(refer < 0)) stop("Referência menor que os casos em alguma folha: confira os arquivos.")

  t0 <- Sys.time()
  saida <- tree_scan(arvore, casos, refer, R_REPLICAS, SEMENTE, LOTE)
  cat(sprintf("Varredura + %d réplicas em %.1f s\n", R_REPLICAS,
              as.numeric(difftime(Sys.time(), t0, units = "secs"))))

  relatorio(saida, arvore, PASTA_SAIDA, prefixo = "", alpha = ALPHA, n_clusters = N_CLUSTERS)
}
