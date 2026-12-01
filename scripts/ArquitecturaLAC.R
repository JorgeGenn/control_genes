
# RECONSTRUCCIÓN DE SIMILITUD ARQUITECTÓNICA DEL OPERÓN LAC Con resultados Empiricos obtenidos de la prueba de escritorio en Python

# 1. CARGA DE LIBRERÍAS
library(cluster) # Incluido en R base; provee daisy() para matrices con variables mixtas
library(ape)     # Paquete filogenético; provee nj(), root() y funciones de graficado

# 2. CONSTRUCCIÓN DE LA MATRIZ DE RASGOS COMPARATIVOS
# Importación de los resultados empíricos obtenidos en Python.

datos_operon <- read.csv(
  "data/matriz_arquitectura_lac.csv",
  stringsAsFactors = FALSE
)

# Asignación de los nombres de los organismos.
rownames(datos_operon) <- datos_operon$organismo

# Selección de los rasgos comparativos disponibles.
matriz_rasgos <- datos_operon[, c(
  "gc_pct",
  "lacI_hebra",
  "lacI_id",
  "lacZ_id",
  "lacY_id",
  "lacA_id",
  "insercion_IS"
)]

# Conversión de las variables categóricas.
matriz_rasgos$lacI_hebra <- factor(matriz_rasgos$lacI_hebra)
matriz_rasgos$insercion_IS <- factor(matriz_rasgos$insercion_IS)

# Verificación de la matriz.
print(matriz_rasgos)


# 4. VISUALIZACIÓN Y GUARDADO DEL ÁRBOL DE SIMILITUD

# Crear la carpeta de resultados si no existe.
if (!dir.exists("resultados")) {
  dir.create("resultados", recursive = TRUE)
}

# Asignar automáticamente un color a cada organismo.
colores <- hcl.colors(Ntip(arbol_arq), palette = "Dark 3")

# Función para generar el gráfico.
graficar_arbol <- function() {
  
  par(mar = c(2, 2, 4, 2))
  
  plot(
    arbol_arq,
    type = "unrooted",
    use.edge.length = FALSE,
    cex = 0.85,
    font = 3,
    edge.width = 2,
    edge.color = "#2B5C8F",
    tip.color = colores,
    main = "Similitud arquitectónica del operón lac"
  )
  
  mtext(
    "Distancia de Gower / Neighbor-Joining",
    side = 3,
    line = 0.5,
    cex = 0.8
  )
}

# Mostrar el árbol en RStudio.
graficar_arbol()

# Guardar la figura en alta resolución.
png(
  filename = "resultados/arbol_similitud_arquitectura_lac.png",
  width = 2400,
  height = 1600,
  res = 300
)

graficar_arbol()

dev.off()

# Guardar la matriz de distancias.
write.csv(
  as.matrix(dist_gower),
  "resultados/matriz_distancias_gower.csv"
)

# Guardar el árbol en formato Newick.
write.tree(
  arbol_arq,
  file = "resultados/arbol_similitud_arquitectura_lac.nwk"
)