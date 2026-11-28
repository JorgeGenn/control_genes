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