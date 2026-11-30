
# PIPELINE FILOGENÉTICO COMPLETO DE lacZ EN R (NUCCORE/FT -> DECIPHER -> K80/NJ)

library(rentrez)    # Consultas y descargas desde NCBI
library(Biostrings) # Manejo de secuencias DNAStringSet
library(DECIPHER)   # Alineamiento múltiple nativo y estable en Bioconductor
library(ape)        # Distancias evolutivas, Neighbor-Joining y Bootstrap


# PASO 1: BUSCAR EN NUCCORE (REFSEQ) Y EXTRAER COORDENADAS DESDE FEATURE TABLE

especies <- c(
  "Escherichia_coli_K12"      = "Escherichia coli str. K-12 substr. MG1655",
  "Shigella_flexneri"         = "Shigella flexneri",
  "Citrobacter_freundii"      = "Citrobacter freundii",
  "Klebsiella_pneumoniae"     = "Klebsiella pneumoniae",
  "Enterobacter_cloacae"      = "Enterobacter cloacae",
  "Salmonella_enterica"       = "Salmonella enterica",
  "Lactobacillus_acidophilus" = "Lactobacillus acidophilus"
)

fastas_crudos <- character()

for (etiqueta in names(especies)) {
  organismo <- especies[[etiqueta]]
  
  # Busca cromosomas completos RefSeq que contengan lacZ (o lacL en Lactobacillus)
  consulta <- sprintf(
    '(lacZ[Gene] OR lacL[Gene]) AND "%s"[Organism] AND srcdb_refseq[PROP] AND "complete genome"[Title]',
    organismo
  )
  
  busqueda <- entrez_search(db = "nuccore", term = consulta, retmax = 5)
  if (length(busqueda$ids) == 0) {
    message("No se encontró genoma RefSeq con lacZ/lacL para: ", organismo)
    next
  }
  
  encontrado <- FALSE
  accesion_ok <- ""
  seq_start <- NA_real_
  seq_stop  <- NA_real_
  hebra     <- 1
  
  # Revisa la tabla de anotaciones (Feature Table) para extraer coordenadas 1-based exactas

  for (nuc_id in busqueda$ids) {
    resumen  <- entrez_summary(db = "nuccore", id = nuc_id)
    accesion <- resumen$caption
    ft_txt   <- entrez_fetch(db = "nuccore", id = accesion, rettype = "ft")
    lineas   <- strsplit(ft_txt, "\n", fixed = TRUE)[[1]]
    
    cur_start <- NA_real_
    cur_stop  <- NA_real_
    
    for (ln in lineas) {
      if (!startsWith(ln, "\t") && grepl("^[<>]?[0-9]+\t[<>]?[0-9]+\t(gene|CDS)$", ln)) {
        partes    <- strsplit(ln, "\t", fixed = TRUE)[[1]]
        cur_start <- as.numeric(gsub("[<>]", "", partes[1]))
        cur_stop  <- as.numeric(gsub("[<>]", "", partes[2]))
      } else if (!is.na(cur_start) && grepl("^\t\t\tgene\t(lacZ|lacL)$", ln, ignore.case = TRUE)) {
        hebra       <- ifelse(cur_start <= cur_stop, 1, 2)
        seq_start   <- min(cur_start, cur_stop)
        seq_stop    <- max(cur_start, cur_stop)
        accesion_ok <- accesion
        encontrado  <- TRUE
        break
      }
    }
    
    if (encontrado) break
    Sys.sleep(0.35)
  }
  
  if (!encontrado) {
    message("No se pudieron extraer coordenadas de lacZ/lacL para: ", organismo)
    next
  }
  
  # Descarga únicamente la secuencia codificante delimitada por las coordenadas
  fasta_txt <- entrez_fetch(
    db        = "nuccore",
    id        = accesion_ok,
    seq_start = seq_start,
    seq_stop  = seq_stop,
    strand    = hebra,
    rettype   = "fasta"
  )
  
  fasta_limpio  <- sub("^>[^\n]*", paste0(">", etiqueta), trimws(fasta_txt))
  fastas_crudos <- c(fastas_crudos, fasta_limpio)
  
  message(sprintf("Descargado: %s (%s:%d-%d | %d pb)",
                  etiqueta, accesion_ok, seq_start, seq_stop, seq_stop - seq_start + 1))
  Sys.sleep(0.4)
}

writeLines(fastas_crudos, "data/lacZ_sin_alinear.fasta")


# PASO 2: CARGAR EL ALINEAMIENTO YA GUARDADO COMO MATRIZ 2D ('DNAbin')

alineamiento_set <- readDNAStringSet("data/lacZ_alineado.fasta")

# as.matrix() convierte la lista de secuencias en una matriz bidimensional (filas = especies, columnas = pb)
alineamiento <- as.matrix(as.DNAbin(alineamiento_set))

# Verificación: debe imprimir dos números (ej. 6 especies x ~3100 columnas)
print(dim(alineamiento))


# PASO 3: DISTANCIAS MOLECULARES (K80), ÁRBOL NJ Y SOPORTE BOOTSTRAP

dist_mol  <- dist.dna(alineamiento, model = "K80", pairwise.deletion = TRUE)
arbol_mol <- nj(dist_mol)

if ("Lactobacillus_acidophilus" %in% arbol_mol$tip.label) {
  arbol_mol <- root(arbol_mol, outgroup = "Lactobacillus_acidophilus", resolve.root = TRUE)
}

soporte_boot <- boot.phylo(
  arbol_mol,
  alineamiento,
  FUN = function(x) {
    tr <- nj(dist.dna(x, model = "K80", pairwise.deletion = TRUE))
    if ("Lactobacillus_acidophilus" %in% tr$tip.label) {
      tr <- root(tr, outgroup = "Lactobacillus_acidophilus", resolve.root = TRUE)
    }
    tr
  },
  B = 1000,
  quiet = TRUE
)

# PASO 4: VISUALIZACIÓN CORREGIDA DEL ÁRBOL FILOGENÉTICO

max_x <- max(node.depth.edgelength(arbol_mol))
n_tips <- length(arbol_mol$tip.label)

# Convertir el soporte bootstrap (de 1000 réplicas) a porcentaje (ej. "100%")
boot_pct <- paste0(round((soporte_boot / 1000) * 100), "%")

par(mar = c(4, 1, 3, 2))
plot(
  arbol_mol,
  cex        = 0.95,
  font       = 4,                        # Cursiva y negrita (estándar para nombres científicos)
  edge.width = 2,
  edge.color = "#2B5C8F",
  x.lim      = c(0, max_x * 1.25),       # Evita que se recorten nombres largos a la derecha
  y.lim      = c(0.2, n_tips + 0.5),     # Añade espacio libre debajo de Enterobacter cloacae (y = 1)
  main       = "Filogenia molecular de lacZ (RefSeq NCBI | Modelo K80 + NJ)"
)

# Etiquetas de bootstrap en porcentaje sobre cada nodo interno
nodelabels(boot_pct, frame = "none", adj = c(1.2, -0.4), cex = 0.85, col = "#C44E52")

# Colocar la barra de escala en y = 0.35 (por debajo de la rama inferior, sin tocar el texto)
add.scale.bar(x = 0, y = 0.35, length = 0.005, cex = 0.85)

# PASO 4: VISUALIZACIÓN Y GUARDADO DEL ÁRBOL FILOGENÉTICO

# Asegura que la carpeta 'resultados' exista en la raíz del proyecto
if (!dir.exists("resultados")) {
  dir.create("resultados", recursive = TRUE)
}

# Calcular el ancho máximo del árbol para dejar margen derecho suficiente a las etiquetas
max_x <- max(node.depth.edgelength(arbol_mol))
n_tips <- length(arbol_mol$tip.label)

# Convertir el soporte bootstrap (de 1000 réplicas) a porcentaje (ej. "100%")
boot_pct <- paste0(round((soporte_boot / 1000) * 100), "%")

# Abre el dispositivo gráfico PNG en alta resolución (300 DPI)
png(
  filename = "resultados/filogenia_molecular_lacZ.png",
  width    = 2600,
  height   = 1600,
  res      = 300
)

par(mar = c(4, 1, 3, 2))
plot(
  arbol_mol,
  cex        = 0.95,
  font       = 4,                        # Cursiva y negrita (estándar para nombres científicos)
  edge.width = 2,
  edge.color = "#2B5C8F",
  x.lim      = c(0, max_x * 1.25),       # Evita que se recorten nombres largos a la derecha
  y.lim      = c(0.2, n_tips + 0.5),     # Añade espacio libre debajo de Enterobacter cloacae (y = 1)
  main       = "Filogenia molecular de lacZ (RefSeq NCBI | Modelo K80 + NJ)"
)

# Etiquetas de bootstrap en porcentaje sobre cada nodo interno
nodelabels(boot_pct, frame = "none", adj = c(1.2, -0.4), cex = 0.85, col = "#C44E52")

# Colocar la barra de escala en y = 0.35 (por debajo de la rama inferior, sin tocar el texto)
add.scale.bar(x = 0, y = 0.35, length = 0.005, cex = 0.85)

# Cierra el dispositivo gráfico y escribe el archivo en disco
dev.off()
