
rm(list = ls())

# Instalar paquetes
# if (!requireNamespace("BiocManager", quietly = TRUE)) {
#   install.packages("BiocManager")
# }

# BiocManager::install("UCSCXenaTools")
# install.packages("dplyr")
# install.packages("ggplot2")
# install.packages("uwot")
# install.packages("ica")



# Cargar librerías
library(UCSCXenaTools)
library(dplyr)
library(stats)
library(ggplot2)
library(uwot)
library(ica)


# Buscar el dataset de TCGA Breast Cancer
q <- XenaGenerate(subset = XenaHostNames == "tcgaHub") %>%
  XenaFilter(filterCohorts = "TCGA Breast Cancer \\(BRCA\\)") %>%
  XenaFilter(filterDatasets = "HiSeqV2$|BRCA_clinicalMatrix")

# Consultar y descargar los datos
datos <- XenaQuery(q) %>%
  XenaDownload() %>%
  XenaPrepare()

# Extraer la matriz de expresión
matriz <- datos$HiSeqV2.gz
# Extraer la información clínica
clinica <- datos$BRCA_clinicalMatrix

# ¿Hay algún hueco vacío o dato perdido (NA)?
sum(is.na(matriz))

# Guardar los nombres de los genes como nombres de fila
genes <- matriz[[1]]

# Quitar la primera columna ("sample") para quedarse solo con los valores de expresión
matriz_sin_gen <- matriz[, -1]

# Convertir todo a numérico y pasarlo a formato matriz
matriz_num <- sapply(matriz_sin_gen, as.numeric)
matriz_num <- as.matrix(matriz_num)
rownames(matriz_num) <- genes

# Transponer la matriz
datos_t <- t(matriz_num)

#  Varianza de cada columna y quitar las que sean 0
var_genes <- apply(datos_t, 2, var)
datos_limpios <- datos_t[, var_genes > 0]

# Calcular la varianza de cada gen en 'datos_limpios'
var_limpios <- apply(datos_limpios, 2, var)

# Ordenar de mayor a menor varianza y elegir los 500 primeros
indices_top500 <- order(var_limpios, decreasing = TRUE)[1:500]

# Crear la matriz final con las 1218 muestras y los 500 genes más variables
X_top500 <- datos_limpios[, indices_top500]

# Buscar la posición de cada muestra de X_top500 en la matriz clínica
posiciones <- match(rownames(X_top500), clinica$sampleID)

# Extraer las etiquetas PAM50 en el mismo orden que X_top500
etiquetas <- clinica$PAM50Call_RNAseq[posiciones]

# Comprobar las primeras muestras y sus etiquetas
head(data.frame(
  muestra = rownames(X_top500),
  PAM50 = etiquetas
))

# Contar los subtipos
table(etiquetas, useNA = "ifany")

# Identificar las muestras que tienen una etiqueta PAM50 válida
validas <- !is.na(etiquetas)

# Crear una matriz sin las muestras que no tienen PAM50
X_filtrado <- X_top500[validas, ]

# Guardar únicamente las etiquetas válidas
etiquetas_filtradas <- etiquetas[validas]

# Comprobar las dimensiones de la nueva matriz
dim(X_filtrado)

# Comprobar cuántos pacientes tenemos de cada subtipo
table(etiquetas_filtradas)

# Comprobar que coinciden las muestras y las etiquetas
length(rownames(X_filtrado))
length(etiquetas_filtradas)

## PCA

# 1.Calcular el PCA (centramos los genes con center = TRUE; no reescalamos con
#    scale. = FALSE porque todos son niveles de expresión génica en la misma escala)
pca.results <- prcomp(X_filtrado, center = TRUE, scale. = FALSE)

# Extraer las coordenadas de cada muestra en los nuevos ejes (PC1, PC2...)
pca.df <- data.frame(pca.results$x, PAM50 = etiquetas_filtradas)

# 2.Calcular qué porcentaje de varianza explica cada componente
var_pcs <- pca.results$sdev^2
varianza.explicada <- var_pcs / sum(var_pcs)
varianza.acumulada <- cumsum(varianza.explicada)

# 3.Cuántos componentes necesitamos para superar el 90 % de varianza acumulada
n.pc <- min(which(varianza.acumulada > 0.9))
n.pc

# 4.Dibujar PC1 frente a PC2
ggplot(pca.df, aes(x = PC1, y = PC2, color = PAM50)) +
  geom_point(alpha = 0.6, size = 2) +
  labs(
    title = "PCA - TCGA BRCA (500 genes más variables)",
    x = paste0("PC1 (", round(varianza.explicada[1] * 100, 2), "%)"),
    y = paste0("PC2 (", round(varianza.explicada[2] * 100, 2), "%)"),
    color = "Subtipo PAM50"
  ) +
  theme_classic() +
  theme(
    panel.grid.major = element_line(color = "gray90"),
    panel.grid.minor = element_blank(),
    panel.background = element_rect(fill = "gray95"),
    plot.title = element_text(hjust = 0.5)
  )
 

## MDS 

# 1. Calcular la distancia euclidiana entre cada pareja de los pacientes
distances <- dist(X_filtrado, method = "euclidean")

# 2. Aplicar MDS clásico 
mds.results <- cmdscale(distances, eig = TRUE, x.ret = TRUE)

# 3. Calcular qué % de varianza representa cada eje
varianza.mds <- mds.results$eig / sum(mds.results$eig) * 100

# 4. Crear la tabla (data.frame) con las coordenadas X1 y X2 para ggplot2
mds.df <- data.frame(mds.results$points, PAM50 = etiquetas_filtradas)

# 5. Dibujar las dos primeras dimensiones del MDS
ggplot(mds.df, aes(x = X1, y = X2, color = PAM50)) +
  geom_point(alpha = 0.6, size = 2) +
  labs(
    title = "MDS - TCGA BRCA (500 genes más variables)",
    x = paste0("X1 (", round(varianza.mds[1], 2), "%)"),
    y = paste0("X2 (", round(varianza.mds[2], 2), "%)"),
    color = "Subtipo PAM50"
  ) +
  theme_classic() +
  theme(
    panel.grid.major = element_line(color = "gray90"),
    panel.grid.minor = element_blank(),
    panel.background = element_rect(fill = "gray95"),
    plot.title = element_text(hjust = 0.5)
  )

## UMAP 

# 1.Fijar semilla porque UMAP tiene un componente aleatorio
set.seed(123)

# 2.Calcular UMAP en 2D sobre la matriz X_filtrado
umap.results <- umap(
  X_filtrado,
  n_neighbors = 15,
  n_components = 2,
  min_dist = 0.1
)

# 3.Crear la tabla (data.frame) para ggplot2
umap.df <- data.frame(
  UMAP1 = umap.results[, 1],
  UMAP2 = umap.results[, 2],
  PAM50 = etiquetas_filtradas
)

# 4.Dibujar el gráfico en 2D
ggplot(umap.df, aes(x = UMAP1, y = UMAP2, color = PAM50)) +
  geom_point(alpha = 0.6, size = 2) +
  labs(
    title = "UMAP - TCGA BRCA (500 genes más variables)",
    x = "UMAP1",
    y = "UMAP2", 
    color = "Subtipo PAM50"
  ) +
  theme_classic() +
  theme(
    panel.grid.major = element_line(color = "gray90"),
    panel.grid.minor = element_blank(),
    panel.background = element_rect(fill = "gray95"),
    plot.title = element_text(hjust = 0.5)
  )

## ICA 

set.seed(1234)

# 1.Aplicar ICA sobre X_filtrado (nc = 3 componentes independientes)
ica.results <- ica(X_filtrado, nc = 3)

# 2.Crear el data frame con las coordenadas de las señales independientes 
ica.df <- data.frame(
  IC1 = ica.results$S[, 1],
  IC2 = ica.results$S[, 2],
  PAM50 = etiquetas_filtradas
)

# 4.Dibujar los dos primeros componentes (IC1 e IC2) en 2D
ggplot(ica.df, aes(x = IC1, y = IC2, color = PAM50)) +
  geom_point(alpha = 0.6, size = 2) +
  labs(
    title = "ICA - TCGA BRCA (500 genes más variables)",
    x = "Componente 1",
    y = "Componente 2",
    color = "Subtipo PAM50"
  ) +
  theme_classic() +
  theme(
    panel.grid.major = element_line(color = "gray90"),
    panel.grid.minor = element_blank(),
    panel.background = element_rect(fill = "gray95"),
    plot.title = element_text(hjust = 0.5)
  )
