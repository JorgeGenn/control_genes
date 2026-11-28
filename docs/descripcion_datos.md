# Caracterización de las regiones codificantes del operón lac

## Metodología

Como complemento a los análisis de arquitectura genómica y composición nucleotídica, se caracterizaron las frecuencias de codones de las regiones codificantes de lacI, lacZ, lacY y lacA del registro J01636.1 de NCBI.

Mediante Biopython se extrajeron las secuencias codificantes respetando su orientación y marco de lectura. Las secuencias se dividieron en tripletes y se calcularon sus frecuencias absolutas y relativas mediante Python.

## Resultados

Se analizaron 6024 nucleótidos correspondientes a 2008 codones.

| Gen | Longitud (pb) | Codones válidos | Tripletes ambiguos |
|---|---:|---:|---:|
| lacI | 1083 | 361 | 0 |
| lacZ | 3075 | 1025 | 0 |
| lacY | 1254 | 418 | 0 |
| lacA | 612 | 204 | 0 |
| Total | 6024 | 2008 | 0 |

### Codones predominantes

| Gen | Codón | Recuento | Frecuencia relativa |
|---|---|---:|---:|
| lacI | CTG | 25 | 6.93 % |
| lacZ | CTG | 54 | 5.27 % |
| lacY | CTG | 32 | 7.66 % |
| lacY | TTT | 32 | 7.66 % |
| lacA | GAA | 12 | 5.88 % |

![Distribución de codones](../resultados/mapa_calor_codones.png)

*Figura.* Frecuencias relativas de los 64 codones en las regiones codificantes del sistema lac.

## Interpretación biológica

El codón CTG, correspondiente a leucina, presenta la mayor frecuencia relativa en lacI y lacZ, y comparte la frecuencia máxima con TTT en lacY.

En lacY también se observaron frecuencias elevadas de codones correspondientes a aminoácidos hidrofóbicos. Esta observación es compatible con la función de LacY como proteína integral de membrana, aunque requiere análisis adicionales para establecer dicha relación.

En lacA predomina GAA, correspondiente al ácido glutámico.

La caracterización de las regiones codificantes complementa los análisis de arquitectura genómica y composición nucleotídica del proyecto.

## Control de calidad

- Los recuentos coincidieron con las longitudes de las regiones codificantes divididas entre tres.
- No se identificaron tripletes ambiguos.
- Las frecuencias relativas sumaron aproximadamente el 100 % por gen.
- Se obtuvieron 256 registros de frecuencias correspondientes a cuatro genes y 64 codones.

## Limitaciones

El análisis se limita al registro de referencia J01636.1 e incluye los codones de terminación. Las frecuencias observadas son descriptivas y no constituyen por sí solas evidencia de sesgo de uso de codones, eficiencia de traducción o niveles de expresión génica.

## Recursos

- [Registro NCBI J01636.1](https://www.ncbi.nlm.nih.gov/nuccore/J01636.1)
- [Código de Python](../scripts/analisis_codones.py)
- [Tabla de frecuencias](../data/frecuencia_codones.csv)
- [Fundamento biológico](fundamento_biologico.md)