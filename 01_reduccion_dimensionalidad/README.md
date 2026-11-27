# Reducción de dimensionalidad en cáncer de mama (TCGA-BRCA)

Entrega de la asignatura **Algoritmos e IA**.

## Qué se hace
Se comparan cuatro métodos de reducción de dimensionalidad (PCA, MDS clásico, UMAP e ICA) sobre datos de expresión génica de cáncer de mama de TCGA (RNA-seq). Se parte de los 500 genes más variables y se colorean las muestras según su subtipo PAM50 (Basal, Her2, LumA, LumB y Normal).

Los métodos son no supervisados: solo reciben la matriz de expresión. Las etiquetas PAM50 se usan después, únicamente para colorear.

## Datos
Se descargan automáticamente desde UCSC Xena con el paquete `UCSCXenaTools` (cohorte TCGA Breast Cancer, matriz `HiSeqV2` y datos clínicos). No se incluyen en el repositorio.

## Cómo ejecutarlo
Abre `analisis.R` en RStudio. Necesita los paquetes `UCSCXenaTools`, `dplyr`, `ggplot2`, `uwot` e `ica` (las líneas de instalación están al principio del script, comentadas).

## Resultados

### PCA
![PCA](figuras/pca.png)

PC1 explica el 18,54 % de la varianza y PC2 el 13,37 %. Basal y Normal forman grupos propios en extremos opuestos; LumA y LumB se solapan como una nube continua; Her2 queda en una zona intermedia.

### MDS clásico
![MDS](figuras/mds.png)

Con distancia euclidiana, el MDS clásico es equivalente al PCA: mismos porcentajes y misma configuración, con el eje horizontal reflejado (el signo de los ejes es arbitrario).

### UMAP
![UMAP](figuras/umap.png)

Agrupa más las muestras: Basal y Normal aparecen como grupos compactos y aislados, y LumA y LumB forman una masa continua. En UMAP solo es interpretable la vecindad local, no la distancia entre grupos lejanos.

### ICA
![ICA](figuras/ica.png)

Busca señales estadísticamente independientes, sin orden de importancia ni varianza explicada. Separa Basal y Normal del resto, mientras que LumA y LumB siguen solapados.

## Conclusión
Los cuatro métodos coinciden en lo esencial: Basal y Normal son los perfiles más distintos, LumA y LumB forman un gradiente continuo y Her2 no tiene un grupo propio. Que los subtipos aparezcan agrupados sin haber usado las etiquetas indica que los 500 genes más variables contienen la señal biológica que define esos subtipos.
