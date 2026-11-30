
# RECONSTRUCCIÓN DE SIMILITUD ARQUITECTÓNICA DEL OPERÓN LAC Con resultados Empiricos obtenidos de la prueba de escritorio en Python

# 1. CARGA DE LIBRERÍAS
library(cluster) # Incluido en R base; provee daisy() para matrices con variables mixtas
library(ape)     # Paquete filogenético; provee nj(), root() y funciones de graficado

# 2. CONSTRUCCIÓN DE LA MATRIZ DE RASGOS COMPARATIVOS
# Cada fila representa un organismo y cada columna codifica un parámetro extraído
# del análisis de sintenia (presencia/ausencia, orientación, %GC e identidad).
datos_operon <- data.frame(
  organismo = c(
    "1. Escherichia coli K-12",
    "2. Shigella flexneri",
    "3. Citrobacter freundii",
    "4. Klebsiella pneumoniae",
    "5. Enterobacter cloacae",
    "6. Salmonella enterica",
    "7. Lactobacillus acidophilus"
  ),
  gc_pct       = c(54.8, 54.2, 53.6, 57.4, 55.9, 52.1, 34.7), # Contenido de %GC (variable continua)
  lacI_pres    = c(1, 1, 1, 1, 1, 0, 0),                      # Presencia (1) o ausencia (0) del represor lacI
  lacI_hebra   = c(1, 1, 1, 1, -1, 0, 0),                     # Orientación de lacI: +1 directa, -1 invertida, 0 ausente
  lacPO_pres   = c(1, 1, 1, 1, 1, 0, 0),                      # Presencia (1) o ausencia (0) de promotor/operador lacP/O
  lacZ_pres    = c(1, 1, 1, 1, 1, 0, 1),                      # Presencia (1) o ausencia (0) de beta-galactosidasa (lacZ)
  lacZ_id      = c(100.0, 98.9, 81.4, 82.1, 80.3, 0.0, 43.2), # % de identidad de lacZ respecto a E. coli (continua)
  lacY_intacto = c(1, 0, 1, 1, 1, 0, 0),                      # Integridad de lacY (0 en S. flexneri por corte de IS1)
  insercion_IS = c(0, 1, 0, 0, 0, 0, 0),                      # Presencia (1) de elemento móvil/transposón IS1
  lacA_pres    = c(1, 0, 1, 0, 0, 0, 0),                      # Presencia (1) o deleción (0) de transacetilasa lacA
  sistema_alt  = c(0, 0, 0, 0, 0, 0, 1),                      # Arquitectura alternativa (lacR + lacS en Firmicutes)
  stringsAsFactors = FALSE                                    # Evita convertir nombres de texto en factores categóricos
)

# Asigna los nombres de las especies como nombres de fila para etiquetar las puntas del árbol
rownames(datos_operon) <- datos_operon$organismo

# Elimina la columna 1 ('organismo') para dejar solo las 10 variables numéricas de cálculo
matriz_rasgos <- datos_operon[, -1]

# 3. CÁLCULO DE DISTANCIAS Y RECONSTRUCCIÓN TOPOLÓGICA
# Calcula la distancia de Gower entre todos los pares de organismos.
# Esta métrica normaliza cada variable al intervalo [0, 1], permitiendo combinar
# variables binarias (0/1) con variables continuas (%GC, % identidad) sin sesgo de escala.
dist_gower <- daisy(matriz_rasgos, metric = "gower")

# Construye un árbol no enraizado mediante Neighbor-Joining (NJ) a partir de la matriz de distancias
arbol_arq <- nj(dist_gower)

# Enraíza el árbol usando a Lactobacillus acidophilus (filo Bacillota/Firmicutes) como grupo externo
# frente a las Enterobacterales. resolve.root = TRUE fuerza una bifurcación basal limpia.
arbol_arq <- root(arbol_arq, outgroup = "7. Lactobacillus acidophilus", resolve.root = TRUE)

# En matrices de distancia no estrictamente aditivas, NJ puede generar ramas con valores
# ligeramente negativos; esta línea las ajusta a 0 para evitar inversiones visuales en el gráfico.
arbol_arq$edge.length[arbol_arq$edge.length < 0] <- 0

# 4. VISUALIZACIÓN DEL FILOGRAMA
# Configura los márgenes del gráfico en líneas de texto: c(abajo, izquierda, arriba, derecha)
par(mar = c(4, 1, 3, 1))

plot(
  arbol_arq,
  type = "phylogram",        # Muestra ramas con longitud proporcional a la divergencia estructural
  use.edge.length = TRUE,    # Utiliza las distancias calculadas almacenadas en arbol_arq$edge.length
  cex = 0.95,                # Escala el tamaño de fuente de las etiquetas al 95%
  font = 2,                  # Estilo tipográfico en negrita (1 = normal, 2 = negrita, 3 = cursiva)
  edge.width = 2,            # Grosor de las líneas que conectan los nodos
  edge.color = "#2B5C8F",    # Color azul para todas las ramas del árbol
  # Vector de colores para las etiquetas finales según el mecanismo evolutivo de cada especie:
  # Verde (#1B7837): operón completo | Naranja (#D95F02): pseudogenización por IS1
  # Morado (#7570B3): deleción de lacA | Rosa (#E7298A): pérdida total | Gris (#666666): outgroup
  tip.color = c("#1B7837", "#D95F02", "#1B7837", "#7570B3", "#7570B3", "#E7298A", "#666666"),
  main = "Evolución de la arquitectura del operón lac (Distancia de Gower / NJ)"
)

# Añade el eje horizontal graduado en la parte inferior para medir la distancia acumulada
axisPhylo()

# Agrega el título descriptivo debajo del eje inferior (side = 1) separado 2.5 líneas
mtext("Distancia estructural combinada", side = 1, line = 2.5, cex = 0.85)


# 4. VISUALIZACIÓN Y GUARDADO DEL FILOGRAMA
if (!dir.exists("resultados")) {
  dir.create("resultados", recursive = TRUE)
}

# Abre el dispositivo gráfico PNG en alta resolución (300 DPI)
png(
  filename = "resultados/filograma_arquitectura_lac.png",
  width = 2400,
  height = 1600,
  res = 300
)

# Configura los márgenes del gráfico en líneas de texto: c(abajo, izquierda, arriba, derecha)
par(mar = c(4, 1, 3, 1))

plot(
  arbol_arq,
  type = "phylogram",        # Muestra ramas con longitud proporcional a la divergencia estructural
  use.edge.length = TRUE,    # Utiliza las distancias calculadas almacenadas en arbol_arq$edge.length
  cex = 0.95,                # Escala el tamaño de fuente de las etiquetas al 95%
  font = 2,                  # Estilo tipográfico en negrita (1 = normal, 2 = negrita, 3 = cursiva)
  edge.width = 2,            # Grosor de las líneas que conectan los nodos
  edge.color = "#2B5C8F",    # Color azul para todas las ramas del árbol
  # Vector de colores para las etiquetas finales según el mecanismo evolutivo de cada especie:
  # Verde (#1B7837): operón completo | Naranja (#D95F02): pseudogenización por IS1
  # Morado (#7570B3): deleción de lacA | Rosa (#E7298A): pérdida total | Gris (#666666): outgroup
  tip.color = c("#1B7837", "#D95F02", "#1B7837", "#7570B3", "#7570B3", "#E7298A", "#666666"),
  main = "Evolución de la arquitectura del operón lac (Distancia de Gower / NJ)"
)

# Añade el eje horizontal graduado en la parte inferior para medir la distancia acumulada
axisPhylo()

# Agrega el título descriptivo debajo del eje inferior (side = 1) separado 2.5 líneas
mtext("Distancia estructural combinada", side = 1, line = 2.5, cex = 0.85)

# Cierra el dispositivo gráfico y escribe el archivo en disco
dev.off()
