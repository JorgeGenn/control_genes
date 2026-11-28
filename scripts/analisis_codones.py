# Analisis del uso de codones del operon lac

from itertools import product

# Bases nitrogenadas del ADN
bases = ["A", "T", "G", "C"]

# Generar las 64 combinaciones posibles
codones = ["".join(c) for c in product(bases, repeat=3)]

# Mostrar los resultados
print("Numero total de codones:", len(codones))
print("Lista de codones:")
print(codones)

# Lectura de la secuencia GenBank

from Bio import SeqIO

registro = SeqIO.read("operon_lac.gb", "genbank")

# Genes de interes
genes_interes = ["lacI", "lacZ", "lacY", "lacA"]

print("\nRegistro analizado:", registro.id)

# Extraccion de regiones codificantes
for feature in registro.features:

    if feature.type == "CDS":

        gen = feature.qualifiers.get("gene", [""])[0]

        if gen in genes_interes:

            secuencia = feature.extract(registro.seq)

            print("\nGen:", gen)
            print("Longitud:", len(secuencia), "pb")
            print("Primeros 30 nucleotidos:", secuencia[:30])

# Conteo de codones por gen

from collections import Counter

resultados_codones = {}

for feature in registro.features:

    if feature.type == "CDS":

        gen = feature.qualifiers.get("gene", [""])[0]

        if gen in genes_interes:

            secuencia = str(feature.extract(registro.seq)).upper()

            # Ajustar el marco de lectura
            inicio = int(feature.qualifiers.get("codon_start", ["1"])[0]) - 1
            secuencia = secuencia[inicio:]

            # Dividir la secuencia en codones
            tripletes = [
                secuencia[i:i+3]
                for i in range(0, len(secuencia)-2, 3)
            ]

            # Contar los codones validos
            conteo = Counter(c for c in tripletes if c in codones)

            resultados_codones[gen] = conteo

            print("\nAnalisis de codones de:", gen)
            print("Total de codones validos:", sum(conteo.values()))
            print("Tripletes ambiguos:", len(tripletes) - sum(conteo.values()))
            print("Cinco codones mas frecuentes:")

            for codon, cantidad in conteo.most_common(5):
                print(codon, cantidad)

# Calculo de frecuencias relativas de codones

frecuencias_relativas = {}

for gen, conteo in resultados_codones.items():

    total = sum(conteo.values())

    frecuencias_relativas[gen] = {}

    for codon in codones:

        cantidad = conteo.get(codon, 0)

        frecuencia = (cantidad / total) * 100 if total else 0

        frecuencias_relativas[gen][codon] = frecuencia

    print("\nFrecuencias relativas de:", gen)

    for codon, cantidad in conteo.most_common(5):

        frecuencia = frecuencias_relativas[gen][codon]

        print(f"{codon}: {frecuencia:.2f}%")

    print("Suma de frecuencias:",
          round(sum(frecuencias_relativas[gen].values()), 2))

# Exportacion de resultados a CSV

import csv
from pathlib import Path

# Crear la carpeta de datos si no existe
Path("data").mkdir(exist_ok=True)

# Crear el archivo CSV
with open("data/frecuencia_codones.csv", "w",
          newline="", encoding="utf-8") as archivo:

    escritor = csv.writer(archivo)

    # Encabezados de la tabla
    escritor.writerow([
        "Gen",
        "Codon",
        "Recuento",
        "Frecuencia_porcentual"
    ])

    # Escribir los resultados de cada gen
    for gen, conteo in resultados_codones.items():

        for codon in codones:

            cantidad = conteo.get(codon, 0)
            frecuencia = frecuencias_relativas[gen][codon]

            escritor.writerow([
                gen,
                codon,
                cantidad,
                round(frecuencia, 4)
            ])

print("\nArchivo CSV generado correctamente:")
print("data/frecuencia_codones.csv")

# Generacion del mapa de calor de codones

import matplotlib.pyplot as plt

# Crear carpeta de resultados
Path("resultados").mkdir(exist_ok=True)

# Obtener los genes analizados
genes = list(frecuencias_relativas.keys())

# Construir la matriz de frecuencias
matriz = [
    [frecuencias_relativas[gen][codon] for codon in codones]
    for gen in genes
]

# Crear la figura
fig, ax = plt.subplots(figsize=(22, 5))

# Generar mapa de calor
imagen = ax.imshow(
    matriz,
    cmap="YlGnBu",
    aspect="auto",
    vmin=0
)

# Etiquetas de los ejes
ax.set_xticks(range(len(codones)))
ax.set_xticklabels(codones, rotation=90, fontsize=9)

ax.set_yticks(range(len(genes)))
ax.set_yticklabels(genes)

ax.set_xlabel("Codones")
ax.set_ylabel("Genes")

ax.set_title(
    "Frecuencia relativa de codones del sistema lac - J01636.1"
)

# Agregar escala de colores
barra = fig.colorbar(imagen, ax=ax)
barra.set_label("Frecuencia relativa (%)")

# Ajustar y guardar la figura
plt.tight_layout()

plt.savefig(
    "resultados/mapa_calor_codones.png",
    dpi=300,
    bbox_inches="tight"
)

plt.close(fig)

print("\nMapa de calor generado correctamente:")
print("resultados/mapa_calor_codones.png")

# Caracterización de las regiones codificantes del operón lac

## Análisis de frecuencia de codones

Como complemento a las visualizaciones de arquitectura genómica y los análisis de composición nucleotídica, se caracterizó la distribución de codones en las regiones codificantes de lacI, lacZ, lacY y lacA.

Para mantener la coherencia con los demás análisis del proyecto, se utilizó el registro de referencia J01636.1 de NCBI.

## Metodología

Mediante Python y Biopython se extrajeron las regiones codificantes respetando su orientación y marco de lectura.

Las secuencias se dividieron en tripletes y se calcularon las frecuencias absolutas y relativas de los 64 codones posibles. Los resultados se exportaron a un archivo CSV y se representaron mediante un mapa de calor utilizando Matplotlib.

La frecuencia relativa se calculó dividiendo el número de apariciones de cada codón entre el total de codones válidos del gen y multiplicando el resultado por 100.

## Resultados

Se analizaron 6,024 nucleótidos correspondientes a 2,008 codones.

| Gen | Longitud (pb) | Codones válidos | Tripletes ambiguos |
|---|---:|---:|---:|
| lacI | 1083 | 361 | 0 |
| lacZ | 3075 | 1025 | 0 |
| lacY | 1254 | 418 | 0 |
| lacA | 612 | 204 | 0 |
| Total | 6024 | 2008 | 0 |

### Distribución de codones

![Mapa de calor de frecuencias relativas de codones](../resultados/mapa_calor_codones.png)

*Figura.* Distribución de las frecuencias relativas de codones en las regiones codificantes del sistema lac. Los colores más oscuros representan frecuencias mayores.

| Gen | Codón predominante | Recuento | Frecuencia relativa |
|---|---|---:|---:|
| lacI | CTG | 25 | 6.93 % |
| lacZ | CTG | 54 | 5.27 % |
| lacY | CTG | 32 | 7.66 % |
| lacY | TTT | 32 | 7.66 % |
| lacA | GAA | 12 | 5.88 % |

## Interpretación biológica

La distribución de codones presenta diferencias entre las regiones codificantes analizadas.

CTG, correspondiente a leucina, fue el codón más frecuente en lacI y lacZ, y compartió la frecuencia máxima con TTT en lacY.

En lacY también se observaron frecuencias elevadas de codones asociados con aminoácidos hidrofóbicos, como leucina, fenilalanina e isoleucina. Esta observación es compatible con la función de LacY como proteína integral de membrana, aunque requiere análisis adicionales para establecer dicha relación.

Por su parte, lacA presentó un patrón diferente, con GAA como el codón más frecuente.

Estos resultados complementan la caracterización de la composición nucleotídica y la arquitectura genómica, permitiendo explorar la secuencia desde una perspectiva adicional relacionada con sus regiones codificantes.

## Control de calidad y limitaciones

- Los recuentos coincidieron con las longitudes de las regiones codificantes divididas entre tres.
- No se identificaron tripletes ambiguos.
- Las frecuencias relativas sumaron aproximadamente el 100 % por gen.
- Se incluyeron los codones de terminación.
- El análisis corresponde al registro de referencia J01636.1 y no a la comparación entre especies.
- Las frecuencias descriptivas no permiten demostrar por sí solas sesgo de uso de codones, eficiencia de traducción ni niveles de expresión génica.

## Recursos del análisis

- [Registro de referencia NCBI J01636.1](https://www.ncbi.nlm.nih.gov/nuccore/J01636.1)
- [Script de caracterización de codones](../scripts/analisis_codones.py)
- [Tabla de frecuencias](../data/frecuencia_codones.csv)
- [Mapa de calor](../resultados/mapa_calor_codones.png)
- [Fundamento biológico](fundamento_biologico.md)