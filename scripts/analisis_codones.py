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