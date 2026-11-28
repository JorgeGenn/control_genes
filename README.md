# Visualización del operón *lac*

[![Language](https://img.shields.io/badge/Language-Python%203.14-3776AB)](#)
[![Notebook](https://img.shields.io/badge/Notebook-Jupyter-F37626)](#)
[![IDE](https://img.shields.io/badge/IDE-VS%20Code-007ACC)](#)

Proyecto para representar gráficamente secuencias de ADN y la organización del operón *lac* con Python, junto con un proyecto de R (R Markdown y `renv`).

## Propósito

Mostrar de forma visual cómo se organizan los genes y las regiones reguladoras en una secuencia, usando como ejemplo el operón *lac* de *Escherichia coli*.

## Objetivos

- Graficar una secuencia de ejemplo con genes en ambas orientaciones.
- Representar el operón *lac* (`lacI`, promotor, `lacZ`, `lacY`, `lacA` y terminador).
- Analizar el registro [J01636.1 de NCBI](https://www.ncbi.nlm.nih.gov/nuccore/J01636.1): anotaciones, sitios de restricción (EcoRI, BamHI, HindIII, PstI), % GC y GC skew.
- Comparar esquemáticamente el operón entre varios organismos.

## Contenido

| Archivo | Descripción |
|---|---|
| `visual_secuen.ipynb` | Cuaderno de Jupyter con las visualizaciones |
| `Genes.Rmd` | Informe en R Markdown (por ahora contiene la plantilla de ejemplo) |
| `Genes.R` | Script de R (pendiente de desarrollar) |
| `renv.lock`, `renv/` | Versiones de los paquetes de R |
| `LICENSE` | Licencia GPL-3.0 |

## Instrucciones de uso

### Clonar el repositorio

```bash
git clone https://github.com/JorgeGenn/control_genes.git
cd control_genes
```

### Cuaderno de Python

Instala las dependencias:

```bash
pip install jupyter matplotlib biopython dna_features_viewer
```

Abre el cuaderno:

```bash
jupyter notebook visual_secuen.ipynb
```

Notas:

- El análisis de J01636.1 requiere internet la primera vez. Escribe tu correo en `Entrez.email`.
- La celda de comparación usa la variable `organismos`, que se define en una celda posterior.
- La última celda ejecuta `git add`, `commit` y `push`. No la ejecutes si solo quieres ver los análisis.

### Informe en R

1. Abre `control_genes.Rproj` en RStudio.
2. Ejecuta `renv::restore()` en la consola.
3. Abre `Genes.Rmd` y pulsa **Knit**.

## Limitaciones

Las coordenadas del esquema del operón y los valores de identidad y % GC de la comparación entre organismos están escritos directamente en el código; el cuaderno no los calcula. Deben verificarse con fuentes antes de usarse como resultados.

## Enlaces

- [Documentación de DNA Features Viewer](https://github.com/Edinburgh-Genome-Foundry/DnaFeaturesViewer)
- [Documentación de Biopython](https://biopython.org/)
