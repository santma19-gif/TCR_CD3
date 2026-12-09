# Resultados de Bioinformática traídos de Google Drive (9 dic 2026)

Origen: carpeta de Drive `proyecto_TCR_CD3` de Isabella Zarama, versión del 9 de diciembre de 2026.
Se copiaron solo los resultados pequeños que no estaban ya aquí. Los 18 archivos de `resultados/` que ya existían
(VUS_50_*, alineamientos/, secuencias/ ...) eran idénticos en Drive (mismo md5) y no se tocaron.

Ojo: `resultados/` está en el .gitignore, así que estos archivos quedan solo en este computador y no se suben a GitHub.

## Qué se agregó

| Ruta | Qué es |
|---|---|
| `resultados/NanoPlot_inicial/NanoStats.txt`, `resultados/NanoPlot_Q10/` | Control de calidad de las lecturas antes y después del filtro Q10 |
| `resultados/flagstat_CD3_ONT.txt` | Resumen del mapeo (minimap2 contra `referencia/CD3/referencia_CD3_GRCh38.fasta`) |
| `resultados/clair3_CD3/` | Salida de Clair3 2.0.6: `pileup`, `full_alignment`, `merge_output` (.vcf.gz + .tbi) y `run_clair3.log` |
| `resultados/CD3_ONT_filtrado.vcf.gz` | `merge_output` filtrado con bcftools: PASS, GQ>=10, DP>=10, AF>=0.20, AD alt>=3 (624 variantes) |
| `resultados/CD3_ONT_GRCh38.vcf.gz`, `CD3_ONT_GRCh38_sorted.vcf.gz` | El VCF filtrado pasado a coordenadas chr1/chr11 de GRCh38 (`scripts/convertir_vcf_coordenadas.py`) |
| `resultados/CD3_ONT_VEP.txt` (+ `_summary.html`) | Anotación con Ensembl VEP |
| `resultados/tabla_VEP_*.tsv`, `variantes_CD3_VEP_canonicas.tsv`, `tabla_variantes_*` | Tablas intermedias de VEP |
| `resultados/ClinVar_*.tsv`, `tabla_ClinVar_clave*.tsv` | Tablas para el cruce con ClinVar |
| `resultados/tabla_final_variantes_CD3.tsv` | Tabla final: variante + VEP + ClinVar (sin fila de encabezado) |
| `resultados/variantes_CD3_anotadas_gen.tsv`, `variantes_CD3_coordenadas_GRCh38.tsv` | Variantes con gen y coordenadas |
| `resultados/VUS_missense_*`, `VUS_ITAM_*` | BLOSUM62, Grantham, conservación (7 especies), regiones, ITAM e integración |
| `resultados/alineamientos_7especies/`, `resultados/secuencias/ortologos_7especies/*_7especies.fasta` | Ortólogos y alineamientos de 7 especies (los que necesita `scripts/analizar_conservacion_7especies.py`) |

## Qué NO se trajo (sigue en Drive)

- Lecturas: `datos_ONT/sample_cas9.tar.gz` (72 MB) y los FASTQ filtrados Q10 (~130 MB).
- Alineamientos: `CD3_ONT.sam` (149 MB) y `CD3_ONT_sorted.bam` (71 MB).
- `variant_summary.txt.gz` (dos copias de 458 MB), `referencia/GRCh38.p14_genomic.fna.gz` (60 MB, parece incompleto),
  la instalación `ensembl-vep/` y la copia del repo con su `.git`.
- Los FASTA sueltos por especie de `ortologos_7especies/` (están juntos en los `*_7especies.fasta`).
- Los gráficos sueltos de NanoPlot (están dentro de `NanoPlot-report.html`).

## Advertencia importante antes de interpretar

Las lecturas son del set de demostración del flujo `wf-cas9` de Oxford Nanopore (run_id `9b52beb8b4f9...`),
un enriquecimiento con Cas9 de loci en chr19 y chr22 (SCA6, SCA10). CD3D/CD3E/CD3G (chr11) y CD247 (chr1)
no estaban entre los objetivos. Como el mapeo se hizo contra una referencia de solo 144 kb, minimap2 forzó
ahí lecturas de otras partes del genoma: 58,7 % de lecturas primarias mapeadas (flagstat), ~4 variantes/kb,
53 % homocigotas y QUAL baja (solo 33 de 624 con QUAL>=20). Ninguna variante es codificante.

Conclusión: el pipeline funciona de punta a punta, pero estas 624 variantes no son resultados biológicos.
Hace falta otra muestra (p. ej. HG002 de Genome in a Bottle) mapeada contra GRCh38 completo.

## Verificación (9 dic 2026)

Revisión hecha sin borrar ni mover archivos. Los scripts se corrieron en una copia aparte.

### Las 624 variantes son artefactos (confirmado)

| Evidencia | Resultado |
|---|---|
| `flagstat_CD3_ONT.txt` | 4 180 de 7 116 lecturas primarias mapeadas (58,7 %), más **16 755 alineamientos secundarios** (2,4 por lectura): lecturas sin un lugar claro donde caer |
| Densidad | 3,6 variantes/kb en chr1 y 5,7/kb en chr11 (un genoma humano tiene ~1/kb); distancia mediana entre variantes consecutivas: 13 pb |
| Genotipo y QUAL | 332 de 624 homocigotas (53 %); QUAL mediana 14, solo 33 con QUAL ≥ 20 |
| VEP (transcrito canónico) | Ninguna codificante: 437 intrónicas, 252 upstream, 67 downstream, 12 en la UTR 3′, 15 no codificantes |
| gnomAD v4 (`datos/gnomad/gnomad_cd3.csv` del repositorio) | **0 de 423** variantes dentro de los genes están en gnomAD, y ninguna de las 10 variantes comunes (≥ 30 %) de los 4 genes aparece. Ojo: esa tabla cubre sobre todo exones ± ~75 pb, así que la prueba es fuerte cerca de los exones y débil en los intrones profundos |
| Exones MANE | Las 12 variantes que caen en un exón están juntas en 230 pb de la UTR 3′ de CD3G (118353580–118353810), 7 homocigotas y ninguna en gnomAD |
| ClinVar | Solo 1 coincide: CD3G c.*650C>T (VUS), dentro de ese mismo grupo de artefactos: es casualidad |

**No verificado:** el run_id `9b52beb8…` y que la muestra sea la demo de `wf-cas9` (eso está en los FASTQ, que siguen en Drive). El resto de la evidencia es coherente con esa explicación.

**Lo que sí funciona:**
- La conversión de coordenadas es correcta: las 624 REF de `CD3_ONT_GRCh38_sorted.vcf.gz` coinciden con GRCh38 (`analisis/referencia.py`), y cada posición es `inicio + pos − 1`.
- `analisis/reporte.py` lee ese VCF sin cambios: 626 filas (2 multialélicas separadas), 593 No evaluable (QUAL < 20), 22 Baja, 11 fuera de los genes, ninguna Alta o Media.

### Qué script produce cada resultado

| Resultado | Script | ¿Se reproduce? |
|---|---|---|
| `VUS_missense_BLOSUM62_GRCh38_CD3.txt` | `calcular_blosum62.py` | Sí, byte a byte |
| `VUS_missense_Grantham_GRCh38_CD3.txt` | `calcular_grantham.py` | Sí, byte a byte |
| `VUS_missense_anotadas_regiones_GRCh38_CD3.txt` | `anotar_regiones.py` | Sí, byte a byte |
| `VUS_missense_conservacion_7especies_GRCh38_CD3.txt` | `analizar_conservacion_7especies.py` | Sí, byte a byte |
| `VUS_missense_analisis_integrado_GRCh38_CD3.txt` | `integrar_analisis_missense.py` | Sí, byte a byte |
| `VUS_ITAM_conservacion_7especies_GRCh38_CD3.txt` (65 filas) | **Ninguno**: es la conservación filtrada por `Motivo_ITAM != Ninguno` (mismos 65 VariationID) | Falta el script |
| `VUS_ITAM_clasificadas_GRCh38_CD3.txt` | `clasificar_posicion_ITAM.py` | Sí, byte a byte |
| `CD3_ONT_GRCh38.vcf.gz` | `convertir_vcf_coordenadas.py` | Sí (comprobado registro a registro; el ambiente `tcrcd3` no tiene pysam) |
| `CD3_ONT_GRCh38_sorted.vcf.gz` | Ninguno (mismos registros, ordenados; la herramienta no quedó registrada) | — |
| NanoPlot, filtro Q10, `CD3_ONT.sam`/`_sorted.bam`, `flagstat` | Ninguno | Faltan los comandos |
| Las 16 tablas `tabla_*`, `variantes_CD3_*`, `ClinVar_*` | Ninguno (probablemente awk/cut en la terminal) | Faltan los comandos |

Errores en esas tablas:
- `tabla_VEP_clave.tsv` (538 filas) perdió la primera variante de `tabla_VEP_cruce.tsv` (539): chr11:118307951. Seguramente se quitó una "línea de encabezado" que no existía.
- `tabla_final_variantes_CD3.tsv` no tiene encabezado y la columna 15 cambia de significado: dice `No encontrada` o el símbolo del gen. En la fila que sí está en ClinVar las columnas quedan corridas una posición.
- El cruce con ClinVar usa la posición sin el cromosoma. Funciona aquí porque los rangos de chr1 y chr11 no se solapan, pero es frágil.

El pipeline reconstruido con los encabezados y logs, y la propuesta para HG002, están en `documentos/pipeline_nanopore.md` (carpeta principal del repositorio) y en `scripts/pipeline_nanopore.sh`.

### Conservación de 7 especies contra `analisis/conservacion.py`

Las especies son el humano y 6 mamíferos: vaca, cerdo, macaco, perro, rata y ratón. La fila humana es idéntica a la canónica de UniProt en los 4 genes.
- Coinciden en lo que comparten: las 113 VUS "Conservado 7/7" son 3/3 en los mamíferos de `conservacion.py` (ratón, rata, vaca), y las 3 del núcleo del ITAM salen conservadas en las dos.
- Con solo mamíferos casi todo parece conservado: de esas 113, **87** cambian en pollo, *Xenopus* o fugu; con la regla de la app solo 26 son conservadas. Ejemplo: CD3D p.Pro21 es P en los 7 mamíferos, pero G, C y D en pollo, rana y fugu.
- `clasificar_conservacion()` cuenta al humano entre las 7 ("7/7" = 6 especies + humano), y la categoría `Conservado con gap` nunca se asigna (0 casos: las condiciones anteriores ya la capturan). No consta el programa ni los parámetros del alineamiento.

Recomendación: que la app siga usando `analisis/conservacion.py` (especies lejanas, accesiones fijas, MAFFT registrado) y que esta tabla quede como validación cruzada en los mamíferos.
