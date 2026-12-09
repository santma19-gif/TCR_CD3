Regiones genómicas de interés — Complejo TCR-CD3
Referencia: GRCh38
Formato: BED (0-based, half-open)

chr1	167425025	167518640	CD247
chr11	118304699	118316175	CD3E
chr11	118334535	118342713	CD3D
chr11	118344336	118355161	CD3G

Genes incluidos:
- CD247
- CD3E
- CD3D
- CD3G

Estas regiones corresponden a las coordenadas genómicas de cada gen en GRCh38 y serán utilizadas para restringir la detección y análisis de variantes al complejo TCR-CD3.

Corrección de coordenadas (Santiago, 8 de diciembre de 2026)
-------------------------------------------------------------
La primera versión de este archivo copiaba las coordenadas del encabezado de NCBI
(por ejemplo NC_000001.11:167425026-167518640), que están en base 1 y son inclusivas:
la primera base es la 167425026 y la última la 167518640. Un BED es 0-based y
semiabierto, así que la columna 2 (inicio) debe ser la primera base menos 1; el fin
no cambia. Por eso se restó 1 al inicio de cada línea (CD247 167425026 -> 167425025,
CD3E 118304700 -> 118304699, CD3D 118334536 -> 118334535, CD3G 118344337 -> 118344336).

Cómo se comprobó:
- El índice referencia/CD3/referencia_CD3_GRCh38.fasta.fai da 93615 bases para CD247,
  y 167518640 - 167425026 + 1 = 93615 (con base 0 serían 93614).
- La secuencia de referencia/CD3/referencia_CD3_GRCh38.fasta coincide base a base con la
  de Ensembl (datos/referencias/grch38_regiones_cd3.fa en la carpeta principal) solo si su
  primera base es la del encabezado (0 diferencias); corrida una base, difieren ~70 %.
- Ninguna variante de ClinVar cae justo en la base inicial, así que la corrección no cambia
  el cruce de abajo.

Variantes de ClinVar fuera de las regiones (pendiente)
------------------------------------------------------
Cruzando este BED con datos/tabla_maestra_GRCh38_CD3.txt (columnas GeneSymbol, Start y
Stop; 927 variantes en GRCh38), quedan 8 fuera de la región de su gen. "Antes" y
"después" son en coordenadas del genoma (CD3D está en la hebra -, así que "después" es su
promotor):

  Gen    Posición    Variante                            ClinVar                 Lado
  CD3E   118304670   NM_000733.3(CD3E):c.-166G>A         Uncertain significance  antes
  CD3D   118342735   NM_000732.4(CD3D):c.-128G>T         Uncertain significance  después
  CD3E   118316181   NM_000733.3(CD3E):c.*639T>C         Uncertain significance  después
  CD3D   118343086   NC_000011.10:g.118343086G>A         Likely benign           después
  CD3D   118342813   NC_000011.10:g.118342813G>A         Likely benign           después
  CD247  167518643   NC_000001.11:g.167518643C>T         Benign                  después
  CD247  167518762   NC_000001.11:g.167518762T>A         Benign                  después
  CD3D   118342917   NC_000011.10:g.118342917C>T         Benign                  después

Son variantes del promotor y de UTR descritas con transcritos viejos (NM_000733.3,
NM_000732.4). Las 3 VUS no se podrían evaluar con este BED.

Pendiente: NO se amplió el BED, porque la referencia recortada (referencia/CD3/) termina en
los mismos bordes: si se amplía el BED hay que regenerar también la referencia (FASTA, .fai
y .mmi) con las nuevas coordenadas, y actualizar los desplazamientos de
scripts/convertir_vcf_coordenadas.py. Hay que decidir cuánto promotor y UTR incluir.
