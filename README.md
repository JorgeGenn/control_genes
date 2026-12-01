# Visualización del operón *lac*

[![Language](https://img.shields.io/badge/Language-Python%203.14-3776AB)](#)
[![Language](https://img.shields.io/badge/Language-R-276DC3)](#)
[![Notebook](https://img.shields.io/badge/Notebook-Jupyter-F37626)](#)
[![IDE](https://img.shields.io/badge/IDE-VS%20Code-007ACC)](#)
[![Library](https://img.shields.io/badge/Package-Matplotlib-11557C)](#)
[![Library](https://img.shields.io/badge/Package-Biopython-4B8BBE)](#)
[![Library](https://img.shields.io/badge/Package-Pandas-150458)](#)
[![Library](https://img.shields.io/badge/Package-NumPy-013243)](#)
[![Library](https://img.shields.io/badge/Package-dna__features__viewer-2E8B57)](#)
[![Context](https://img.shields.io/badge/Context-UNIR%20Master's%20Project-green)](#)

Proyecto para visualizar y caracterizar secuencias de ADN y la organización del operón lac mediante Python y R, integrando análisis de arquitectura genómica, composición nucleotídica, distribución de codones y comparación entre organismos.

## Propósito

Mostrar de forma visual cómo se organizan los genes y las regiones reguladoras en una secuencia de ADN, así como caracterizar sus propiedades nucleotídicas y regiones codificantes, utilizando como modelo el operón lac de Escherichia coli.

# Fundamento biológico del operón lac

## 1. Introducción

La regulación de la expresión génica permite a los organismos responder a cambios en las condiciones ambientales. En bacterias, los operones constituyen un mecanismo mediante el cual varios genes relacionados funcionalmente pueden regularse de manera coordinada.

El operón lac de Escherichia coli es uno de los modelos clásicos para estudiar la regulación de la expresión génica en organismos procariotas. Su función está relacionada con el transporte y metabolismo de la lactosa.

## 2. Organización del operón lac

El sistema de regulación de la lactosa incluye genes estructurales y elementos reguladores que permiten controlar su expresión.

| Componente | Función biológica |
|---|---|
| lacI | Codifica la proteína represora LacI. |
| Promotor | Región de unión de la ARN polimerasa para iniciar la transcripción. |
| Operador | Secuencia de ADN reconocida por la proteína represora. |
| lacZ | Codifica la beta-galactosidasa, involucrada en la hidrólisis de la lactosa. |
| lacY | Codifica la permeasa, que facilita el transporte de lactosa al interior celular. |
| lacA | Codifica la tiogalactósido transacetilasa. |
| Terminador | Región relacionada con la finalización de la transcripción. |

El gen lacI posee su propia regulación transcripcional y no forma parte del ARN mensajero policistrónico de lacZ, lacY y lacA.

## 3. Mecanismo de regulación

En ausencia de lactosa, la proteína represora LacI se une al operador e inhibe la transcripción de los genes estructurales.

Cuando existe lactosa disponible, parte de esta se convierte en alolactosa, una molécula inductora que se une al represor y disminuye su afinidad por el operador.

La expresión del operón también depende de la disponibilidad de glucosa. Cuando la concentración de glucosa es baja, el complejo CAP-AMPc favorece la transcripción.

Por lo tanto, la expresión del operón lac es favorecida especialmente cuando existe lactosa disponible y la concentración de glucosa es baja.

## 4. Importancia del análisis bioinformático

Las herramientas bioinformáticas permiten representar gráficamente la organización de los genes, identificar regiones reguladoras y estudiar características de las secuencias de ADN.

En este proyecto se utilizan Python y R para explorar:

- La organización y orientación de los genes.
- Las anotaciones genómicas.
- Los sitios de restricción.
- El contenido de guanina y citosina (% GC).
- La asimetría composicional GC skew.
- La similitud estructural entre diferentes organismos.

## 5. Comparación entre organismos

La comparación de la arquitectura genómica permite explorar diferencias en la presencia, ausencia, orientación y organización de los genes relacionados con el metabolismo de la lactosa.

Estas diferencias pueden servir para formular hipótesis sobre conservación funcional y reorganización genómica.

Sin embargo, los valores comparativos incluidos en este proyecto requieren validación mediante registros genómicos y análisis de secuencias antes de interpretarse como evidencia de relaciones evolutivas.

## 6. Relevancia del proyecto

El proyecto integra conceptos de biología molecular, programación científica y bioinformática, utilizando el operón lac como modelo para comprender la regulación génica y la representación computacional de secuencias biológicas.

Las fuentes de consulta se encuentran en el archivo [Referencias bibliográficas](docs/referencias.md).

## 7. Objetivos

### Objetivo General

Analizar la arquitectura genómica, composición nucleotídica y evolución molecular del operón lac mediante herramientas bioinformáticas en Python y R.

### Objetivos específicos

- Graficar una secuencia de ejemplo con genes en ambas orientaciones.
- Representar el operón *lac* (`lacI`, promotor, `lacZ`, `lacY`, `lacA` y terminador).
- Analizar el registro [J01636.1 de NCBI](https://www.ncbi.nlm.nih.gov/nuccore/J01636.1): anotaciones, sitios de restricción (EcoRI, BamHI, HindIII, PstI), % GC y GC skew.
- Comparar esquemáticamente el operón entre varios organismos.
- Caracterizar la distribución de codones en las regiones codificantes de lacI, lacZ, lacY y lacA mediante el cálculo de frecuencias absolutas y relativas.

## Contenido

| Archivo | Descripción |
|---|---|
| `scripts/visual_secuen.ipynb` | Cuaderno de Jupyter con prueba de escritorio y aplicacion con datos de NCBI con las visualizaciones y análisis genómicos del operón *lac*|
| `scripts/ArquitecturaLAC.R`| Análisis de similitud arquitectónica del operón lac mediante distancia de Gower y Neighbor-Joining, utilizando los datos obtenidos en Python. |
| `scripts/NCBI_arbol_fasta.R` | Script en R para recuperación de secuencias FASTA y análisis filogenético |
| `cache_refseq/operon_lac.gb` | Registro GenBank J01636.1 de NCBI |
| `scripts/analisis_codones.py` | Caracterización de las frecuencias de codones |
| `data/frecuencia_codones.csv` | Frecuencias absolutas y relativas de codones por gen |
| `data/matriz_arquitectura_lac.csv` | Matriz de similitud estructural comparativa entre organismos |
| `resultados/mapa_calor_codones.png` | Visualización de la distribución de codones |
| `resultados/mapa_operon_lac.png` | Esquema gráfico de la arquitectura del operón *lac* |
| `docs/fundamento_biologico.md` | Regulación molecular y funciones de los genes |
| `docs/descripcion_datos.md` | Metodología e interpretación de las regiones codificantes |
| `control_genes.Rproj` | Archivo de configuración del proyecto en RStudio |
| `renv.lock`, `renv/`,`.Rprofile`| Versiones de los paquetes de R |
| `resultados/arbol_similitud_arquitectura_lac.png` | Árbol de similitud arquitectónica del operón lac entre seis organismos. |
| `resultados/matriz_distancias_gower.csv` | Matriz de distancias calculada mediante el coeficiente de Gower. |
| `resultados/arbol_similitud_arquitectura_lac.nwk` | Árbol de similitud arquitectónica en formato Newick. |
| `LICENSE` | Licencia GPL-3.0 |

## Versiones

| Herramienta | Versión | Fuente |
|---|---|---|
| Python | 3.14.4 | Metadatos del cuaderno |
| R | 4.6.2 | `renv.lock` |
| ape | 5.8-1 | `renv.lock` |
| cluster | 2.1.8.3 | `renv.lock` |
| rentrez | 1.2.4 | `renv.lock` |
| Biostrings | 2.82.0 | `renv.lock` |
| DECIPHER | 3.10.0 | `renv.lock` |
## Instrucciones de uso

### Clonar el repositorio

```bash
git clone https://github.com/JorgeGenn/control_genes.git
cd control_genes
```

### Cuaderno de Python

Instala las dependencias:

```bash
pip install jupyter matplotlib biopython pandas numpy dna_features_viewer
```

Abre el cuaderno:

```bash
jupyter notebook scripts/visual_secuen.ipynb
python scripts/analisis_codones.py
```

Notas:

- El análisis de J01636.1 requiere internet la primera vez. Escribe tu correo en `Entrez.email`.
- La celda de comparación usa la variable `organismos`, que se define en una celda posterior.
- La última celda ejecuta `git add`, `commit` y `push`. No la ejecutes si solo quieres ver los análisis.

### Análisis en R

1. Abre control_genes.Rproj en RStudio.
2. Ejecuta renv::restore() en la consola para restaurar las dependencias.
3. Verifica que existe el archivo data/matriz_arquitectura_lac.csv.
4. Ejecuta el análisis de similitud arquitectónica:

   r
   source("scripts/ArquitecturaLAC.R")
   

El script importa directamente los datos generados en Python, evitando la introducción manual de valores comparativos.

El análisis utiliza siete rasgos:

- Contenido GC (%).
- Orientación del gen lacI.
- Identidad proteica de LacI.
- Identidad proteica de LacZ/LacL.
- Identidad proteica de LacY.
- Identidad proteica de LacA.
- Indicador de elementos de inserción.

Se calcula una matriz de distancias mediante el coeficiente de Gower y se construye un árbol de similitud mediante el algoritmo Neighbor-Joining.

Los resultados se guardan automáticamente en la carpeta resultados/:

- arbol_similitud_arquitectura_lac.png
- matriz_distancias_gower.csv
- arbol_similitud_arquitectura_lac.nwk

El árbol se presenta sin enraizar y sin representar proporcionalmente las longitudes de rama, ya que su objetivo es visualizar la similitud arquitectónica entre organismos y no establecer directamente relaciones de ascendencia evolutiva.

### Análisis filogenético molecular

El script scripts/NCBI_arbol_fasta.R permite explorar las relaciones filogenéticas mediante secuencias nucleotídicas. Este análisis es independiente del árbol de similitud arquitectónica y se encuentra pendiente de validación integral.

## Resultados del análisis de similitud arquitectónica

Se integraron los resultados comparativos obtenidos mediante Python con el análisis estadístico realizado en R, utilizando una única matriz de datos procedentes de registros de NCBI RefSeq.

La matriz actual incluye seis organismos y siete rasgos comparativos. La distancia de Gower permite combinar variables numéricas y categóricas, mientras que el algoritmo Neighbor-Joining facilita la representación de las similitudes entre los organismos analizados.

![Árbol de similitud arquitectónica del operón lac](resultados/arbol_similitud_arquitectura_lac.png)

*Figura.* Árbol de similitud arquitectónica del operón lac construido mediante distancia de Gower y Neighbor-Joining.

Los agrupamientos obtenidos representan similitudes entre los rasgos analizados. No constituyen por sí mismos evidencia de parentesco filogenético ni de mecanismos evolutivos específicos.

La ejecución completa del script de R se verificó desde una sesión limpia, sin errores.

## Limitaciones

- El esquema inicial del operón y las primeras comparaciones entre organismos conservan coordenadas y valores introducidos manualmente como pruebas de escritorio.
- El análisis de similitud arquitectónica en R utiliza directamente la matriz de datos generada en Python a partir de registros de NCBI RefSeq.
- Las identidades proteicas y la ortología de las proteínas seleccionadas requieren validación adicional.
- Los valores cero de la matriz no deben interpretarse necesariamente como ausencia génica confirmada.
- Las diferencias en el contenido GC no constituyen por sí solas evidencia de transferencia horizontal de genes.
- El árbol de similitud arquitectónica no equivale a un árbol filogenético molecular.
- El número de organismos analizados está limitado por la disponibilidad y selección de los registros genómicos.
- El análisis filogenético molecular y la reproducibilidad integral del cuaderno de Python requieren validación adicional.

## Enlaces

- [Documentación de DNA Features Viewer](https://github.com/Edinburgh-Genome-Foundry/DnaFeaturesViewer)
- [Documentación de Biopython](https://biopython.org/)




**Autores**: Jorge Hurtado Soriano, Estefania Nuñez Sanchez, Javier Alejandro Villegas Aguilar, Alan Brando Díaz de la Barrera.
