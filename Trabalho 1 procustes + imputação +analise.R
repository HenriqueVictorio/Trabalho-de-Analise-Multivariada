library(tidyverse)
library(FactoMineR)
library(factoextra)
library(vegan)      
library(corrplot)
library(car)  
library(cluster)
library(readxl)
library(mice)          
library(ggrepel)
library(mixgb)
library(psych)

set.seed(241016)
data <- readxl::read_excel("Van Giffen Measurement Data.xlsx", sheet = "vGdata")
#ver as % de na dos que eu tirei
sapply(data %>% dplyr::select(c("Plis sourc", "Erster Hypoc","SS stud", "ba", "Year collected")), function(x) sum(is.na(x)) / length(x)) * 100

#tirar colunas do data não ajudam no objetivo
data <- data %>% dplyr::select(-c('ID', `Van Giffen ID_1`, `Van Giffen ID_2`, `BAI_ID`,`Other_ID`, `RMO_ID`, 'Alternate spelling'
                                   , "Comments",   "Object location","Skeletal part"  ))
#o que na muito grande ou que eu não sei o que significa
data <- data %>% dplyr::select(-c("Plis sourc", "Erster Hypoc","SS stud", "ba", "Year collected"))
#tirei porque a data ja ta feita

data <- data %>%
  mutate(
    # Extrair A e B do Start Range
    A = parse_number(str_extract(`Start Range`, "^\\d+")),
    A = ifelse(str_detect(`Start Range`, "BC"), -A, A),
    
    B = parse_number(str_extract(`Start Range`, "\\d+(?!.*\\d)")), 
    B = ifelse(str_detect(`Start Range`, "BC"), -B, B),
    
    # Extrair C e D do End Range
    C = parse_number(str_extract(`End Range`, "^\\d+")),
    C = ifelse(str_detect(`End Range`, "BC"), -C, C),
    
    D = parse_number(str_extract(`End Range`, "\\d+(?!.*\\d)")),
    D = ifelse(str_detect(`End Range`, "BC"), -D, D),
    
    # Calcular médias
    Start_Mid = (A + B) / 2,
    End_Mid = (C + D) / 2,
    Year_Midpoint = (Start_Mid + End_Mid) / 2,
    Year_Uncertainty = D - A
  ) %>%
  dplyr::select(-A, -B, -C, -D, -Start_Mid, -End_Mid)
data <- data %>% dplyr::select(-c("Start Period", 'End Period',"End Range",'Start Range'))
colnames(data)
#transformar a coluna PM4 e  em numerica
data$PM4 <- as.numeric(data$PM4)
data$`A-S (S')` <- as.numeric(data$`A-S (S')`)
#ver porcentagem de na por coluna
sapply(data, function(x) sum(is.na(x)) / length(x)) * 100
unique(data$`End Range`)
#juntar start range e end range em uma coluna so


#data <- data %>% mutate(Range = paste(`Start Range`, `End Range`, sep = "-")) %>% dplyr::dplyr::select(-c(`Start Range`, `End Range`))

#ver os valores unicos de cada coluna
unique(data$Range)
str(data)
#renomear todas as colunas
data <- data %>%
  rename(
    C_Cx = `C-C'`,
    C_D = `C-D`,
    A_C = `A-C`,
    A_D = `A-D`,
    D_mu = `D-mu`,
    L_Lx = `L-L'`,
    J_Jx = `J-J'`,
    H_Hx = `H-H'`,
    F_Fx = `F-F'`,
    S_Qx = `S-Q'`,
    D_Qx = `D-Q'`,
    D_S = `D-S`,
    DIII = `DIII`,
    DIII_IV = `DIII-IV`,
    DII_III = `DII-III`,
    T_Tx = `T-T'`,
    E_Ex = `E-E'`,
    Eps_Epsx = `Eps-Eps’`,
    A_S_Sx = `A-S (S')`,
    C_S = `C-S`,
    B_s = `B-s`,
    PM4 = `PM4`
  )
colnames(data)
# Cluster baseado APENAS em lat/long
geo_clusters <- kmeans(data[, c("Latitude", "Longitude")], 
                       centers = 2) 
centers_df <- as.data.frame(geo_clusters$centers)
centers_df$Geo_Cluster <- as.factor(1:2)
j = ggplot(data, aes(x = Longitude, y = Latitude, color = as.factor(geo_clusters$cluster))) +
  geom_point(alpha = 0.8, size = 3) +
  geom_point(data = centers_df, aes(x = Longitude, y = Latitude), 
             color = "black", size = 5, shape = 8) +
  labs(color = "Cluster ID") +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 30, face = "bold"),
    axis.title.x = element_text(size = 25, face = "bold"),
    axis.title.y = element_text(size = 25, face = "bold"),
    axis.text.x = element_text(size = 25),
    axis.text.y = element_text(size = 23),
    legend.title = element_text(size = 25, face = "bold"),
    legend.text = element_text(size = 25),
    panel.grid = element_blank()
  ) +
  coord_quickmap(xlim = c(4, 7), ylim = c(52, 55)) +   
  coord_cartesian(ylim = c(52.5, 54.5))               

ggsave("cluster.png", plot = j, 
       width = 14, height = 6, dpi = 300)
calculate_wss <- function(k) {
  kmeans(data[, c("Latitude", "Longitude")], k, nstart = 10)$tot.withinss
}
k_values <- 1:10
wss_values <- sapply(k_values, calculate_wss)
png("cotovelo.png", width = 1800, height = 900, res = 150)
par(mfrow = c(1, 1), 
    mar = c(5, 5, 3, 2), 
    cex.main = 1.8, 
    cex.lab = 1.5, 
    cex.axis = 1.3)
plot(k_values, wss_values, type = "b", 
     lwd = 3,
     xlab = "Número de Clusters (K)",
     ylab = "Soma dos Quadrados Dentro dos Clusters (WSS)")
dev.off()


data$Geo_Cluster <- geo_clusters$cluster
data$Geo_Cluster <- factor(data$Geo_Cluster)
#tirar latitude longetude e site location para analises
data <- data %>% dplyr::select(-c('Latitude', 'Longitude', 'Site location'))
colnames(data)

#analise exploratoria

# Padrão de dados faltantes
na_pattern <- data %>%
  dplyr::select(where(is.numeric)) %>%
  is.na() %>%
  as.data.frame()

na_summary <- data %>%
  dplyr::select(where(is.numeric)) %>%
  summarise(across(everything(), ~sum(is.na(.))/n()*100)) %>%
  pivot_longer(everything(), names_to = "Variable", values_to = "NA_Percent") %>%
  arrange(desc(NA_Percent))

print("Percentual de NAs por variável:")
print(na_summary, n = 30)

# Para MANOVA
# Separar variáveis morfológicas (medidas dos crânios)
morpho_vars <- c("C_Cx", "C_D", "A_C", "A_D", "D_mu", "L_Lx", "J_Jx", 
                 "H_Hx", "F_Fx", "S_Qx", "D_Qx", "D_S", "DIII", "DIII_IV", 
                 "DII_III", "T_Tx", "E_Ex", "Eps_Epsx", "A_S_Sx", "C_S", 
                 "B_s", "PM4")
na_count <- rowSums(is.na(data %>%  dplyr::select(all_of(morpho_vars))))

# Ver quantas linhas são 100% NA
print(paste("Linhas com TODAS as medidas NA:", sum(na_count == length(morpho_vars))))

# REMOVER linhas onde TODAS as medidas morfológicas são NA
data <- data %>%
  filter(rowSums(is.na( dplyr::select(., all_of(morpho_vars)))) < length(morpho_vars))

print(paste("Linhas restantes após limpeza:", nrow(data)))
data$Geo_Cluster <- factor(data$Geo_Cluster)

print(paste("Linhas 100% NA restantes:", 
            sum(rowSums(is.na(data %>%  dplyr::select(all_of(morpho_vars)))) == length(morpho_vars))))

predictor_vars <- c("Year_Midpoint", "Year_Uncertainty", "Geo_Cluster")

#Imputação com copulas Gaussianas + PCA + Testes de Efeito

morpho_data <- data %>% dplyr::select(all_of(morpho_vars))
params_conservadores <- list(
  max_depth = 3,
  eta = 0.05,
  subsample = 0.8
)

# Rodar mixgb com os parâmetros ajustados
morpho_imputed <- mixgb(
  data = morpho_data, 
  m = 2, 
  maxit = 50, 
  xgb.params = params_conservadores,
  verbose = TRUE,
  nrounds = 200
)

set.seed(123)
morpho_complete_pca <- morpho_imputed[[1]]

pca_result <- prcomp(morpho_complete_pca, center = TRUE, scale. = TRUE)
pca_nipals <- list(scores = pca_result$x[, 1:5])
scores <- as.data.frame(pca_nipals$scores)
colnames(scores) <- paste0("PC", 1:5)

# Adicionar variáveis preditoras
scores$Year_Midpoint <- data$Year_Midpoint
scores$Year_Uncertainty <- data$Year_Uncertainty
scores$Geo_Cluster <- data$Geo_Cluster

# Remover NAs nas preditoras
scores_clean <- scores %>% drop_na()

#efeito do tempo
 
# Regressão: PC1 ~ Tempo
modelo_tempo_pc1 <- lm(PC1 ~ Year_Midpoint + Year_Uncertainty, data = scores_clean)
print(summary(modelo_tempo_pc1))

# PC2 também
modelo_tempo_pc2 <- lm(PC2 ~ Year_Midpoint + Year_Uncertainty, data = scores_clean)
print(summary(modelo_tempo_pc2))

# Visualização
p1 <- ggplot(scores_clean, aes(x = Year_Uncertainty, y = PC1)) +
  geom_point(alpha = 0.5) +
  geom_smooth(method = "lm", se = TRUE, color = "red") +
  theme_minimal() +
  labs(title = "PC1 vs Tempo",
       subtitle = paste("R² =", round(summary(modelo_tempo_pc1)$r.squared, 3)),
       x = "Ano (Year_Midpoint)",
       y = "PC1 (Principal Component 1)")

print(p1)
ggsave("pc1_vs_tempo.png", p1, width = 10, height = 6)
 
#efeito da localidade

# ANOVA: PC1 ~ Geo_Cluster
modelo_local_pc1 <- aov(PC1 ~ Geo_Cluster, data = scores_clean)
print(summary(modelo_local_pc1))
str(scores_clean)
# Visualização
p2 <- ggplot(scores_clean, aes(x = Geo_Cluster, y = PC1, fill = Geo_Cluster)) +
  geom_boxplot(alpha = 0.7) +
  theme_minimal() +
  labs(
       x = "Região (Cluster)",
       y = "PC1")

print(p2)
ggsave("pc1_vs_regiao.png", p2, width = 10, height = 2)
class(scores_clean$Geo_Cluster)

#manova

manova_data <- scores_clean %>%  dplyr::select(PC1, PC2, PC3,PC4,PC5, Year_Midpoint, Geo_Cluster,Year_Uncertainty)
manova_data$Geo_Cluster <- as.factor(manova_data$Geo_Cluster)

manova_model <- manova(cbind( Year_Midpoint,Year_Uncertainty) ~PC1+PC2+PC3+PC4+PC5, data = manova_data)
print(summary(manova_model, test = "Pillai"))
class(manova_data$Geo_Cluster)

var_exp <- summary(pca_result)$importance[2,]  
cumsum_var <- cumsum(var_exp)
print(cumsum_var)
#5PCs explicam 94%
# Scree plot
png("graficos_Scree plot.png", width = 1800, height = 800, res = 150)
par(mfrow = c(1, 1), 
    mar = c(5, 5, 3, 2), 
    cex.main = 3, 
    cex.lab = 3, 
    cex.axis = 3)
data.frame(PC = 1:length(var_exp), Var = var_exp*100) %>%
  ggplot(aes(x = PC, y = Var)) +
  geom_line(linewidth = 2) + geom_point(size = 5) +
  labs(
    y = "% Variância") +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 30, face = "bold"),
    axis.title.x = element_text(size = 25, face = "bold"),
    axis.title.y = element_text(size = 25, face = "bold"),
    axis.text.x = element_text(size = 25),
    axis.text.y = element_text(size = 23),
    legend.title = element_text(size = 25, face = "bold"),
    legend.text = element_text(size = 25),
    panel.grid = element_blank()
  )
dev.off()

# Ver quais medidas mais contribuem para PC1 até pc4
png("graficos_loadings.png", width = 1800, height = 1200, res = 150)
par(mfrow = c(2, 2), 
    mar = c(5, 5, 3, 2), 
    cex.main = 1.8, 
    cex.lab = 1.5, 
    cex.axis = 1.3)
loadings_pc1 <- pca_result$rotation[,1]
barplot(sort(abs(loadings_pc1), decreasing = TRUE),
        main = "Contribuição das Variáveis para PC1",
        las = 2, cex.names = 0.7)
loadings_pc1 <- pca_result$rotation[,2]
barplot(sort(abs(loadings_pc1), decreasing = TRUE),
        main = "Contribuição das Variáveis para PC2",
        las = 2, cex.names = 0.7)
loadings_pc1 <- pca_result$rotation[,3]
barplot(sort(abs(loadings_pc1), decreasing = TRUE),
        main = "Contribuição das Variáveis para PC3",
        las = 2, cex.names = 0.7)
loadings_pc1 <- pca_result$rotation[,4]
barplot(sort(abs(loadings_pc1), decreasing = TRUE),
        main = "Contribuição das Variáveis para PC4",
        las = 2, cex.names = 0.7)
dev.off()
#analise factorial

fa.parallel(morpho_complete_pca, fa = "fa")

fa_model <- fa(morpho_complete_pca, nfactors = 1, rotate = "none", fm = "ml")

fa_scores <- as.data.frame(fa_model$scores)
colnames(fa_scores) <- "F1"  

fa_scores$Year_Midpoint   <- data$Year_Midpoint
fa_scores$Geo_Cluster     <- data$Geo_Cluster
fa_scores$Year_Uncertainty <- data$Year_Uncertainty

fa_clean <- fa_scores %>% drop_na()
lm(F1 ~ Year_Midpoint + Year_Uncertainty, data = fa_clean)
summary(lm(F1 ~ Year_Midpoint + Year_Uncertainty, data = fa_clean))
aov(F1 ~ Geo_Cluster, data = fa_clean)
summary(lm(F1 ~ Geo_Cluster, data = fa_clean))
# Visualização
o=ggplot(fa_scores, aes(x = Year_Midpoint, y = F1)) +
  geom_point(alpha = 0.4) +
  geom_smooth(method = "lm", se = TRUE)  +
  labs(
    title = "Fator Morfológico (F1) ao Longo do Tempo",
    x = "Ano (Year Midpoint)",
    y = "Score do Fator (F1)"
  )+theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 30, face = "bold"),      
    axis.title.x = element_text(size = 25, face = "bold"),                
    axis.title.y = element_text(size = 25, face = "bold"),                
    axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 5, size = 25),        
    axis.text.y = element_text(size = 23),                                 
    legend.title = element_text(size = 25, face = "bold"),                 
    legend.text = element_text(size = 25),
    panel.grid = element_blank()
  )
ggsave("densidade_imputacao_hd.png", plot = o, 
       width = 14, height = 10, dpi = 300)
#vizualização do fator por regiao
fa_scores$Geo_Cluster <- factor(fa_scores$Geo_Cluster)

h = ggplot(fa_scores, aes(x = Geo_Cluster, y = F1, fill = Geo_Cluster)) +
  geom_boxplot(alpha = 0.7) +
  theme_minimal() +
  labs(
    title = "Distribuição do Fator Morfológico (F1) por Localidade",
    x = "Geo Cluster",
    y = "Score do Fator (F1)"
  )+ theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 30, face = "bold"),      
    axis.title.x = element_text(size = 25, face = "bold"),                
    axis.title.y = element_text(size = 25, face = "bold"),                
    axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 5, size = 25),        
    axis.text.y = element_text(size = 23),                                 
    legend.title = element_text(size = 25, face = "bold"),                 
    legend.text = element_text(size = 25),
    panel.grid = element_blank() 
  )
ggsave("vizualização do fator por regiao.png", plot = h, 
       width = 14, height = 10, dpi = 300)

#procustes

data1 <- readxl::read_excel("Van Giffen Measurement Data.xlsx", sheet = "vGdata")

data1 <- data1 %>% dplyr::select(-c('ID', `Van Giffen ID_1`, `Van Giffen ID_2`, `BAI_ID`,`Other_ID`, `RMO_ID`, 'Alternate spelling'
                                    , "Comments",   "Object location","Skeletal part"  ))
data1 <- data1 %>% mutate(Range = paste(`Start Range`, `End Range`, sep = "-")) %>% dplyr::select(-c(`Start Range`, `End Range`))

data_multi <- data1 %>%
  rename(
    C_Cx = `C-C'`, C_D = `C-D`, A_C = `A-C`, A_D = `A-D`,
    D_mu = `D-mu`, L_Lx = `L-L'`, J_Jx = `J-J'`, H_Hx = `H-H'`,
    F_Fx = `F-F'`, S_Qx = `S-Q'`, D_Qx = `D-Q'`, D_S = `D-S`,
    DIII_IV = `DIII-IV`, DII_III = `DII-III`, T_Tx = `T-T'`,
    E_Ex = `E-E'`, Eps_Epsx = `Eps-Eps’`, A_S_Sx = `A-S (S')`,
    C_S = `C-S`, B_s = `B-s`
  ) %>%
  mutate(
    PM4 = as.numeric(PM4),
    A_S_Sx = as.numeric(A_S_Sx),
    Periodo_Detalhado = case_match(Range,
                                   "800 - 13 BC-1500 - 1949 AD"    ~ "1. BC até Moderno",
                                   "500 - 250 BC-1500 - 1949 AD"   ~ "1. BC até Moderno",
                                   "250 - 13 BC-1500 - 1949 AD"    ~ "1. BC até Moderno",
                                   "250 - 13 BC-1050 - 1249 AD"    ~ "2. BC até Medieval",
                                   "500 - 250 BC-1050 - 1499 AD"   ~ "2. BC até Medieval",
                                   "250 - 13 BC-450 - 1499 AD"     ~ "2. BC até Medieval",
                                   "800 - 13 BC-450 - 1499 AD"     ~ "2. BC até Medieval",
                                   "250 - 13 BC-1050 - 1499 AD"    ~ "2. BC até Medieval",
                                   "800 - 500 BC-450 - 1499 AD"    ~ "2. BC até Medieval",
                                   "250 - 13 BC-900 - 1049 AD"     ~ "2. BC até Medieval",
                                   "12 BC - 449 AD-1050 - 1499 AD" ~ "3. Romano até Medieval",
                                   "70 - 269 AD-1050 - 1249 AD"    ~ "3. Romano até Medieval",
                                   "12 BC - 449 AD-450 - 1499 AD"  ~ "3. Romano até Medieval",
                                   "250 - 13 BC-12 BC - 449 AD"    ~ "4. Antiguidade (Curta)",
                                   "250 - 13 BC-NA"                ~ "5. Medieval em diante",
                                   "450 - 1499 AD-1500 - 1949 AD"  ~ "5. Medieval em diante",
                                   "450 - 1499 AD-450 - 1499 AD"   ~ "5. Medieval em diante",
                                   "525 - 724 AD-1250 - 1499 AD"   ~ "5. Medieval em diante",
                                   "900 - 1049 AD-1050 - 1499 AD"  ~ "5. Medieval em diante",
                                   .default = NA_character_ 
    )
  ) %>%
  filter(!is.na(Periodo_Detalhado))

morpho_vars <- c("C_Cx", "C_D", "A_C", "A_D", "D_mu", "L_Lx", "J_Jx", "H_Hx", 
                 "F_Fx", "S_Qx", "D_Qx", "D_S", "DIII", "DIII_IV", "DII_III", 
                 "T_Tx", "E_Ex", "Eps_Epsx", "A_S_Sx", "C_S", "B_s", "PM4")


morpho_data_multi <- data_multi %>% dplyr::select(all_of(morpho_vars))

params_conservadores <- list(
  max_depth = 3,
  eta = 0.05,
  subsample = 0.8
)

set.seed(123)
morpho_imputed_multi <- mixgb(
  data = morpho_data_multi, 
  m = 1,
  maxit = 50, 
  xgb.params = params_conservadores,
  verbose = TRUE,
  nrounds = 200
)

morpho_complete_multi <- morpho_imputed_multi[[1]]

data_complete <- cbind(morpho_complete_multi, 
                       Periodo_Detalhado = data_multi$Periodo_Detalhado)

cat("✓ Imputação completa!\n")

grupos_validos <- data_complete %>% 
  count(Periodo_Detalhado) %>% 
  filter(n > 10) %>% 
  pull(Periodo_Detalhado) %>%
  sort()

cat("\nGrupos qualificados (>10 amostras):\n")
print(grupos_validos)

lista_scores_pca <- list()

for(g in grupos_validos) {
  cat(paste("✓ Processando:", g, "\n"))
  
  temp_data <- data_complete %>% 
    filter(Periodo_Detalhado == g) %>% 
    dplyr::select(-Periodo_Detalhado)
  
  temp_pca <- prcomp(temp_data, scale. = TRUE, center = TRUE)
  lista_scores_pca[[g]] <- temp_pca$x[, 1:5]
}
#comparação
n_grupos <- length(grupos_validos)
matriz_similaridade <- matrix(1, nrow = n_grupos, ncol = n_grupos)
rownames(matriz_similaridade) <- colnames(matriz_similaridade) <- grupos_validos
matriz_pvalor <- matrix(0, nrow = n_grupos, ncol = n_grupos)
rownames(matriz_pvalor) <- colnames(matriz_pvalor) <- grupos_validos

for(i in 1:(n_grupos-1)) {
  for(j in (i+1):n_grupos) {
    
    nome_A <- grupos_validos[i]
    nome_B <- grupos_validos[j]
    
    scores_A <- lista_scores_pca[[nome_A]]
    scores_B <- lista_scores_pca[[nome_B]]
    
    n_min <- min(nrow(scores_A), nrow(scores_B))
    
    if(n_min < 5) {
      cat(paste("⚠️  AVISO:", nome_A, "vs", nome_B, "- apenas", n_min, "amostras. Pulando.\n"))
      matriz_similaridade[i, j] <- NA
      matriz_similaridade[j, i] <- NA
      matriz_pvalor[i, j] <- NA
      matriz_pvalor[j, i] <- NA
      next
    }
    
    set.seed(123 + i*100 + j)
    idx_A <- sample(nrow(scores_A), n_min)
    idx_B <- sample(nrow(scores_B), n_min)
    
    proc <- procrustes(scores_A[idx_A, ], scores_B[idx_B, ])
    prot <- protest(scores_A[idx_A, ], scores_B[idx_B, ], permutations = 999)
    
    matriz_similaridade[i, j] <- prot$t0
    matriz_similaridade[j, i] <- prot$t0
    
    matriz_pvalor[i, j] <- prot$signif
    matriz_pvalor[j, i] <- prot$signif
    
    cat(paste("  ✓", nome_A, "vs", nome_B, 
              "- Corr:", round(prot$t0, 3), 
              "| p:", round(prot$signif, 4), "\n"))
  }
}
#resultados

cat("\n=== MATRIZ DE SIMILARIDADE MORFOLÓGICA (Correlação de Procrustes) ===\n")
print(round(matriz_similaridade, 3))

cat("\n=== MATRIZ DE P-VALORES ===\n")
cat("(p < 0.05 = diferença significativa)\n")
print(round(matriz_pvalor, 4))

png("graficos_loadings.png", width = 1800, height = 1200, res = 150)
par(mfrow = c(1, 1), 
    mar = c(5, 5, 3, 2), 
    cex.main = 1.8, 
    cex.lab = 1.5, 
    cex.axis = 1.3)

corrplot(matriz_similaridade, 
         method = "color", 
         type = "upper", 
         tl.col = "black", 
         tl.srt = 45, 
         addCoef.col = "black", 
         mar = c(0,0,2,0),
         na.label = "X")
dev.off()

#comparação para desempenho da imputação
dados_antes <- data %>% 
  dplyr::select(all_of(morpho_vars))

dados_depois <- as.data.frame(morpho_complete_pca)

cor_antes <- cor(dados_antes, use = "pairwise.complete.obs")

cor_depois <- cor(dados_depois)

cor_diff <- cor_depois - cor_antes

png("graficos_caso_c.png", width = 1800, height = 1200, res = 150)
par(mfrow = c(1, 3), 
    mar = c(5, 5, 3, 2), 
    cex.main = 1.8, 
    cex.lab = 1.5, 
    cex.axis = 1.3) 

corrplot(cor_antes, method = "color", type = "upper", 
         tl.col = "black", tl.cex = 0.6, tl.pos = "n",
         title = "1. Original (Com NAs)", mar = c(0,0,2,0),
         cl.lim = c(-1, 1),
         cl.cex = 1.3)

corrplot(cor_depois, method = "color", type = "upper", 
         tl.col = "black", tl.cex = 0.6, tl.pos = "n",
         title = "2. Imputado (Cópulas)", mar = c(0,0,2,0),
         cl.lim = c(-1, 1),
         cl.cex = 1.3)

corrplot(cor_diff, method = "color", type = "upper", 
         tl.col = "black", tl.cex = 0.6, tl.pos = "n",
         title = "3. Diferença (Mudança)", mar = c(0,0,2,0),
         is.corr = FALSE, 
         cl.lim = c(-0.2, 0.2),
         col = colorRampPalette(c("red", "white", "blue"))(200),
         cl.cex = 1.3)
dev.off()


diff_abs <- abs(cor_diff)
mean_change <- mean(diff_abs[upper.tri(diff_abs)], na.rm = TRUE)
max_change <- max(diff_abs[upper.tri(diff_abs)], na.rm = TRUE)

cat("\n=== RESULTADO DA VALIDAÇÃO DA IMPUTAÇÃO ===\n")
cat(paste("Média da mudança nas correlações:", round(mean_change, 4), "\n"))
cat(paste("Máxima mudança observada:", round(max_change, 4), "\n"))

if(mean_change < 0.1) {
  cat("✅ SUCESSO: A imputação por Cópulas preservou a estrutura original.\n")
} else {
  cat("⚠️ ALERTA: A imputação alterou a estrutura de correlação.\n")
}



loadings_pc1 <- pca_result$rotation[,5]
barplot(sort(abs(loadings_pc1), decreasing = TRUE),
        main = "Contribuição das Variáveis para PC5",
        las = 2, cex.names = 0.7)
data_multi %>%
  dplyr::group_by(Range) %>%
  summarise(
    n = n(),
    A_D_mean = mean(A_D, na.rm=T),
    H_Hx_mean = mean(H_Hx, na.rm=T)
  )
TukeyHSD(modelo_local_pc1)
png("graficos_biplot.png", width = 1800, height = 1200, res = 150)
par(mfrow = c(1, 1), 
    mar = c(5, 5, 3, 2), 
    cex.main = 1.8, 
    cex.lab = 1.5, 
    cex.axis = 1.3)
fviz_pca_biplot(pca_result,
                geom.ind = "point",
                pointsize = 1.5,
                alpha.ind = 0.4,
                col.ind = data$Geo_Cluster,
                palette = c("#E74C3C", "#3498DB", "#2ECC71"),
                addEllipses = TRUE,
                ellipse.type = "confidence",
                select.var = list(contrib =22),
                col.var = "black",
                arrowsize = 0.8,
                labelsize = 4,
                repel = TRUE,
                ggtheme = theme_minimal()) +
  theme(legend.position = "right")+labs(title = NULL)
dev.off()

df_orig <- data %>% 
  dplyr::select(all_of(morpho_vars)) %>%
  pivot_longer(cols = everything(), names_to = "Variavel", values_to = "Valor") %>%
  mutate(Status = "Original (Com NAs)")

df_imp <- as.data.frame(morpho_complete_pca) %>%
  dplyr::select(all_of(morpho_vars)) %>%
  pivot_longer(cols = everything(), names_to = "Variavel", values_to = "Valor") %>%
  mutate(Status = "Imputado (Sem NAs)")

df_plot <- bind_rows(df_orig, df_imp)

p = ggplot(df_plot, aes(x = Valor, fill = Status, color = Status)) +
  geom_density(alpha = 0.4, size = 0.8) + 
  facet_wrap(~Variavel, scales = "free") + 
  scale_fill_manual(values = c("red", "blue")) +
  scale_color_manual(values = c("red", "blue")) +
  labs(title = "",
       subtitle = "",
       y = "Densidade", x = "Medida") +
  theme_minimal() +
  theme(
    legend.position = "top",
    plot.title = element_text(hjust = 0.5, size = 30, face = "bold"),      
    axis.title.x = element_text(size = 25, face = "bold"),                
    axis.title.y = element_text(size = 25, face = "bold"),                
    axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 5, size = 11),
    axis.text.y = element_text(size = 11),                                 
    legend.title = element_text(size = 25, face = "bold"),                 
    legend.text = element_text(size = 25),
    panel.grid = element_blank()  
  )
ggsave("densidade_imputacao_hd.png", plot = p, 
       width = 14, height = 10, dpi = 300)
