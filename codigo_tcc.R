# ==============================================================================
# IDENTIFICAÇÃO DE PERFIS DOS TRIBUNAIS DE JUSTIÇA ESTADUAIS BRASILEIROS E SUA
# ASSOCIAÇÃO COM O TEMPO MÉDIO DE SENTENÇA NO PRIMEIRO GRAU
#
# Autor: Lucas Roberto de Castro
# Trabalho de Conclusão de Curso - Especialização em Análise de Dados como
# Método de Apoio às Políticas Públicas - UFRRJ / Instituto Três Rios, 2026
#
# Dados: relatório Justiça em Números 2025, ano-base 2024 (CNJ)
#
# Arquivos necessários na pasta de trabalho:
#   - Tpsent1_Estadual.csv : base com os 27 Tribunais de Justiça
#   - BR_UF_2025.shp (com .shx, .dbf e .prj) : malha das UFs, disponível no
#     site do IBGE. Usada somente na Figura 5.
#
# Conteúdo:
#   1. Pacotes e dados
#   2. Análise exploratória            (Tabela 2, Figuras 1 e 2)
#   3. Regressão linear múltipla       (Tabelas 3 e 4)
#   4. Componentes principais e agrupamento hierárquico (Tabela 5)
#   5. Agrupamento k-means             (Figura 3, Tabela 6)
#   6. Visualização dos grupos         (Figura 4)
#   7. Perfil dos grupos               (Tabela 7)
#   8. Comparação entre os grupos      (ANOVA e Kruskal-Wallis)
#   9. Mapa dos grupos                 (Figura 5)
# ==============================================================================


# ------------------------------------------------------------------------------
# 1. PACOTES E DADOS
# ------------------------------------------------------------------------------

# install.packages(c("tidyverse", "gridExtra", "corrplot", "car", "lmtest",
#                    "cluster", "factoextra", "sf"))

library(tidyverse)   # manipulação de dados e gráficos
library(gridExtra)   # organização dos boxplots
library(corrplot)    # correlograma
library(car)         # VIF e teste de Levene
library(lmtest)      # testes de Breusch-Pagan e Durbin-Watson
library(cluster)     # coeficiente de silhueta
library(factoextra)  # visualização dos grupos

dados <- read.csv("Tpsent1_Estadual.csv", dec = ",", encoding = "UTF-8")

# Variáveis:
#   tpsent1m  : tempo médio da sentença nos processos de 1º grau (resposta)
#   kl1       : carga de trabalho líquida dos magistrados no 1º grau
#   cm1       : casos novos por magistrado do 1º grau
#   cs1       : casos novos por servidor do 1º grau
#   ipm1      : índice de produtividade dos magistrados no 1º grau
#   ipsjud1   : índice de produtividade dos servidores judiciários
#   sajudmag1 : servidores judiciários por magistrado no 1º grau
#   scn1      : sentenças por casos novos no 1º grau
#   dpjio     : despesa total da justiça, exceto inativos e obras

dados_num <- dados %>%
  select(tpsent1m, kl1, cm1, cs1, ipm1, ipsjud1, sajudmag1, scn1, dpjio)


# ------------------------------------------------------------------------------
# 2. ANÁLISE EXPLORATÓRIA
# ------------------------------------------------------------------------------

# Tabela 2 - Estatísticas descritivas
tab_desc <- tibble(
  Variavel      = names(dados_num),
  Media         = sapply(dados_num, mean),
  Mediana       = sapply(dados_num, median),
  Desvio_Padrao = sapply(dados_num, sd),
  CV            = 100 * Desvio_Padrao / Media
)
print(tab_desc)

# Figura 1 - Boxplots das variáveis do estudo
graficos <- lapply(names(dados_num), function(var) {
  ggplot(dados_num, aes(y = .data[[var]])) +
    geom_boxplot() +
    labs(title = var, x = NULL, y = NULL) +
    theme_minimal(base_size = 12) +
    theme(
      axis.text.x        = element_blank(),
      axis.ticks.x       = element_blank(),
      panel.grid.major.x = element_blank(),
      panel.grid.minor.x = element_blank()
    )
})
grid.arrange(grobs = graficos, ncol = 3)

# Figura 2 - Correlograma das variáveis (correlação de Pearson)
corrplot(
  cor(dados_num),
  method      = "color",
  type        = "upper",
  addCoef.col = "black",
  tl.col      = "black",
  tl.srt      = 45,
  number.cex  = 0.65,
  tl.cex      = 0.70,
  col         = colorRampPalette(c("#2166AC", "white", "#B2182B"))(200)
)


# ------------------------------------------------------------------------------
# 3. REGRESSÃO LINEAR MÚLTIPLA
# ------------------------------------------------------------------------------

# 3.1 Seleção de variáveis: stepwise bidirecional pelo AIC
modelo_nulo     <- lm(tpsent1m ~ 1, data = dados_num)
modelo_completo <- lm(tpsent1m ~ ., data = dados_num)

modelo_step <- step(
  modelo_nulo,
  scope     = list(lower = modelo_nulo, upper = modelo_completo),
  direction = "both",
  trace     = FALSE
)
summary(modelo_step)
vif(modelo_step)     # ipm1 com VIF superior a 10 e não significativa

# 3.2 Tabela 3 - Modelo final em escala original, sem ipm1
modelo_final <- lm(tpsent1m ~ scn1 + kl1 + cm1, data = dados_num)
summary(modelo_final)
vif(modelo_final)

# 3.3 Tabela 4 - Modelo final com preditores padronizados (z-score)
dados_z <- dados_num %>%
  mutate(across(c(scn1, kl1, cm1), ~ as.numeric(scale(.x))))

modelo_padronizado <- lm(tpsent1m ~ scn1 + kl1 + cm1, data = dados_z)
summary(modelo_padronizado)

# 3.4 Diagnóstico dos resíduos do modelo final
bptest(modelo_final)                    # Breusch-Pagan: homocedasticidade
dwtest(modelo_final)                    # Durbin-Watson: autocorrelação
shapiro.test(residuals(modelo_final))   # Shapiro-Wilk: normalidade


# ------------------------------------------------------------------------------
# 4. COMPONENTES PRINCIPAIS E AGRUPAMENTO HIERÁRQUICO
# ------------------------------------------------------------------------------

# Variáveis explicativas padronizadas (a variável resposta não é utilizada)
dados_scaled <- dados_num %>%
  select(-tpsent1m) %>%
  scale()
rownames(dados_scaled) <- dados$UF

# Análise de componentes principais: são retidas as componentes necessárias
# para explicar ao menos 90% da variabilidade total
pca <- prcomp(dados_scaled)
summary(pca)

var_acumulada <- cumsum(pca$sdev^2) / sum(pca$sdev^2)
n_comp        <- which(var_acumulada >= 0.90)[1]   # 3 componentes (92,0%)

scores      <- pca$x[, 1:n_comp]
dist_scores <- dist(scores)   # distância euclidiana entre os escores

# Silhueta média por método de ligação, com k de 2 a 6
metodos <- c(simples = "single", completa = "complete",
             media = "average", ward = "ward.D2")

silhueta_hier <- map_dfr(names(metodos), function(nome) {
  hc <- hclust(dist_scores, method = metodos[[nome]])
  map_dfr(2:6, function(k) {
    sil <- silhouette(cutree(hc, k = k), dist_scores)
    tibble(ligacao = nome, k = k, silhueta_media = mean(sil[, 3]))
  })
})

# Comparação entre todos os métodos de ligação
silhueta_hier %>%
  arrange(desc(silhueta_media)) %>%
  print(n = Inf)

# Tabela 5 - Ligação média
silhueta_hier %>% filter(ligacao == "media")


# ------------------------------------------------------------------------------
# 5. AGRUPAMENTO K-MEANS
# ------------------------------------------------------------------------------

# Figura 3 - Método do cotovelo
set.seed(123)
wss <- sapply(1:10, function(k) {
  kmeans(scores, centers = k, nstart = 25)$tot.withinss
})
plot(1:10, wss, type = "b", pch = 19,
     xlab = "Número de clusters (k)", ylab = "WSS")

# Tabela 6 - Silhueta média do k-means, com k de 2 a 10
set.seed(123)
ks <- 2:10
sil_medios <- sapply(ks, function(k) {
  km <- kmeans(scores, centers = k, nstart = 100)
  mean(silhouette(km$cluster, dist_scores)[, 3])
})
data.frame(k = ks, silhueta_media = round(sil_medios, 3))

# Modelo final: k com a maior silhueta média
k_final <- ks[which.max(sil_medios)]

set.seed(45)
km_final <- kmeans(scores, centers = k_final, nstart = 100)

# Comparação com os grupos da ligação média (k = 4): mesma composição
table(kmeans = km_final$cluster,
      hierarquico = cutree(hclust(dist_scores, method = "average"), k = 4))

# Composição dos grupos e silhueta de cada um
split(dados$UF, km_final$cluster)
summary(silhouette(km_final$cluster, dist_scores))


# ------------------------------------------------------------------------------
# 6. VISUALIZAÇÃO DOS GRUPOS
# ------------------------------------------------------------------------------

# Grupos representados no plano das duas primeiras componentes principais
pct <- format(round(100 * pca$sdev^2 / sum(pca$sdev^2), 1),
              decimal.mark = ",", trim = TRUE)

# Figura 4 - Clusters formados pelo método k-means
# stand = FALSE evita que os escores sejam padronizados novamente
figura4 <- fviz_cluster(
  km_final,
  data        = scores,
  choose.vars = c("PC1", "PC2"),
  stand       = FALSE,
  repel       = TRUE,
  labelsize   = 10,
  ggtheme     = theme_minimal(base_size = 12),
  xlab        = paste0("CP1 (", pct[1], "%)"),
  ylab        = paste0("CP2 (", pct[2], "%)")
) +
  labs(title = NULL, colour = "Grupo", fill = "Grupo", shape = "Grupo") +
  guides(colour = guide_legend(override.aes = list(label = "")))
print(figura4)

ggsave("figura4_clusters.png", figura4, width = 16, height = 9.5,
       units = "cm", dpi = 300, scale = 1.2, bg = "white")


# ------------------------------------------------------------------------------
# 7. PERFIL DOS GRUPOS
# ------------------------------------------------------------------------------

dados_cluster <- dados_num %>%
  mutate(cluster = factor(km_final$cluster))

# Tabela 7 - Perfil médio dos clusters formados
perfil <- aggregate(. ~ cluster, data = dados_cluster, FUN = mean)
print(perfil)


# ------------------------------------------------------------------------------
# 8. COMPARAÇÃO DO TEMPO MÉDIO ATÉ A SENTENÇA ENTRE OS GRUPOS
# ------------------------------------------------------------------------------

# Análise de variância
modelo_anova <- aov(tpsent1m ~ cluster, data = dados_cluster)
summary(modelo_anova)

# Pressupostos da ANOVA
leveneTest(modelo_anova)                # homogeneidade de variâncias
dwtest(modelo_anova)                    # autocorrelação
shapiro.test(residuals(modelo_anova))   # normalidade

# Teste não paramétrico de Kruskal-Wallis
kruskal.test(tpsent1m ~ cluster, data = dados_cluster)


# ------------------------------------------------------------------------------
# 9. MAPA DOS GRUPOS
# ------------------------------------------------------------------------------

library(sf)

estados <- st_read("BR_UF_2025.shp")

clusters_uf <- data.frame(
  SIGLA_UF = dados$UF,
  cluster  = factor(km_final$cluster)
)

mapa <- left_join(estados, clusters_uf, by = "SIGLA_UF")
stopifnot(!anyNA(mapa$cluster))   # confere se as 27 UFs foram associadas

# Figura 5 - Distribuição espacial dos perfis
ggplot(mapa) +
  geom_sf(aes(fill = cluster), color = "white", linewidth = 0.2) +
  scale_fill_manual(
    name   = "Grupo",
    values = c("1" = "#F8766D", "2" = "#7CAE00",
               "3" = "#00BFC4", "4" = "#C77CFF")
  ) +
  theme_void() +
  theme(legend.position = "right")


# Versões do R e dos pacotes utilizados
sessionInfo()
