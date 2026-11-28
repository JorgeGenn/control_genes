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
