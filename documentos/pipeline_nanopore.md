# Pipeline Nanopore → VCF (Bioinformática)

De las lecturas de Oxford Nanopore (FASTQ) al VCF de CD3D, CD3E, CD3G y CD247 que lee `analisis/reporte.py`.
Dos partes: (1) lo que se corrió el 6 de diciembre, reconstruido con los encabezados y logs, y (2) cómo dejarlo listo con una muestra correcta.

Archivos de Bioinformática en `Proyecto_Bioinfo/Carpetas_Datos_Generados/proyecto_TCR_CD3/` (abreviado `D/`). Los resultados están en `D/resultados/`, que git ignora; la verificación completa está en `D/LEEME_datos_drive.md`.

## 1. Corrida del 6 de diciembre (referencia recortada)

| Paso | Herramienta | Comando / parámetros | De dónde sale | Resultado |
|---|---|---|---|---|
| 1 | NanoPlot | no registrado | `NanoPlot_inicial/NanoStats.txt` | 7 853 lecturas, N50 20,7 kb, Q media 12,4 (ninguna > Q20) |
| 2 | Filtro Q10 | herramienta no registrada (chopper o NanoFilt) | `NanoPlot_Q10/NanoStats.txt` | 7 116 lecturas (90,6 %), 64,3 Mb |
| 3 | minimap2 → samtools | no registrado; índice `D/referencia/CD3/referencia_CD3_GRCh38.mmi` (solo las 2 regiones, 144 kb) | `flagstat_CD3_ONT.txt` | 58,7 % de primarias mapeadas, 16 755 secundarios |
| 4 | Clair3 2.0.6 (Docker) | `run_clair3.py --bam_fn CD3_ONT_sorted.bam --ref_fn referencia_CD3_GRCh38.fasta --threads 8 --platform ont --model_path /opt/models/ont --include_all_ctgs` | `##cmdline` del VCF y `clair3_CD3/run_clair3.log` | 1 152 variantes (`merge_output.vcf.gz`) |
| 5 | bcftools 1.22 | `view -i 'FILTER="PASS" && FORMAT/GQ>=10 && FORMAT/DP>=10 && FORMAT/AF>=0.20 && FORMAT/AD[0:1]>=3'` | `##bcftools_viewCommand` | 624 variantes (`CD3_ONT_filtrado.vcf.gz`) |
| 6 | `convertir_vcf_coordenadas.py` | `inicio + pos − 1` → chr1/chr11; después ordenado (herramienta no registrada) | script | `CD3_ONT_GRCh38_sorted.vcf.gz`, 624 REF iguales a GRCh38 |
| 7 | Ensembl VEP 115.2 | `--assembly GRCh38 --canonical --database --format vcf --hgvs --protein --symbol --tab` | `CD3_ONT_VEP.txt_summary.html` | 10 303 filas; ninguna variante codificante |
| 8 | awk/cut (supuesto) | no registrado | 16 tablas `tabla_*`, `ClinVar_*` | `tabla_final_variantes_CD3.tsv`: 1 de 624 en ClinVar |

**Por qué el resultado no sirve:**
- **La muestra no cubre CD3.** Según el LEEME, es la demo de `wf-cas9` (enriquecimiento con Cas9 de loci en chr19 y chr22); no se pudo verificar sin los FASTQ.
- **Mapear contra 144 kb fuerza ahí lecturas de otras partes del genoma.** Resultado: 4–6 variantes por kb (lo normal es ~1), 53 % homocigotas y 0 de 423 en gnomAD.

**Otros problemas a corregir:**
- Modelo de Clair3 genérico (`/opt/models/ont`): debe ser el de la química y el basecaller.
- VEP con `--database` consulta la base pública: con un paciente real hay que usar `--cache --offline`. Sin `--check_existing`, `Existing_variation` sale vacía.
- No quedaron registrados los comandos de los pasos 1–3 ni de las tablas del paso 8. En las tablas hay una fila perdida (`tabla_VEP_clave.tsv`) y columnas corridas (`tabla_final_variantes_CD3.tsv`, sin encabezado).

## 2. Propuesta: GRCh38 completo y una muestra que cubra CD3

Plantilla lista (sin correr): `D/scripts/pipeline_nanopore.sh lecturas.fastq.gz HG002`. Guarda cada comando y versión en `registro_pipeline.txt`.

```
FASTQ
 → 1. NanoPlot (antes)                          control de calidad
 → 2. chopper -q 10 -l 500 → NanoPlot (después)  filtro de lecturas
 → 3. minimap2 -ax map-ont GRCh38 COMPLETO → samtools sort/index/flagstat
 → 4. samtools view -L regiones_CD3 (± 1000 pb)  extraer los 4 genes
 → 5. mosdepth --by exones_MANE_GRCh38.bed --thresholds 10,20,30   cobertura por exón
 → 6. Clair3 --bed_fn regiones --model_path <química> --enable_phasing
 → 7. bcftools norm -m -any -f GRCh38.fa → bcftools view -i '<filtros>'
 → 8. python analisis/reporte.py muestra.vcf.gz --cobertura=muestra.regions.bed.gz
```

### Decisiones

1. **Muestra: HG002** (Genome in a Bottle), que tiene lecturas Nanopore públicas y un conjunto de **variantes verdaderas** (VCF + BED de regiones confiables) en GRCh38. Hay que confirmar la química y el basecaller para elegir el modelo de Clair3. Las URL exactas están en las páginas de GIAB y de los datos abiertos de ONT; no se dejan aquí porque cambian de versión.
   - **Si hay un BAM público ya alineado a GRCh38**, basta con `samtools view -b <URL del BAM> chr11:118299000-118361000 chr1:167424000-167524000` para bajar solo las 2 regiones (pocos MB).
   - Para que el mapeo sea propio, esas lecturas se vuelven a mapear contra GRCh38 completo (`samtools fastq` y luego el paso 3).
2. **Referencia: GRCh38 *no_alt analysis set*** (~3 GB). Usa `chr1`/`chr11`, así que `convertir_vcf_coordenadas.py` deja de hacer falta. Sin contigs alternativos, que duplican regiones y bajan la calidad de mapeo.
   - El `GRCh38.p14_genomic.fna.gz` de Drive (60 MB) está incompleto: el genoma comprimido pesa ~900 MB.
   - El índice de minimap2 del genoma completo necesita ~8 GB de RAM.
3. **Región con margen de 1000 pb.** Con el genoma completo, ampliar la región ya no obliga a rehacer la referencia. Así entran las 8 variantes de ClinVar que quedaban fuera del BED (la más lejana a 373 pb).
4. **Fase:** `--enable_phasing` escribe `GT` con `|` y el bloque en `PS`, que `reporte.py` usa para decidir cis o trans.
5. **Normalización:** `bcftools norm -m -any -f GRCh38.fa` (una fila por alelo, indels a la izquierda), como exige `reporte.py`.

### Justificar los filtros con datos (lo que pidió el profesor)

Los filtros de hoy (GQ ≥ 10, DP ≥ 10, AF ≥ 0,20, AD ≥ 3 en bcftools; QUAL ≥ 20 y DP ≥ 10 en `reporte.py`; cobertura ≥ 10× en el 95 % del exón) son **provisionales**. Con HG002 se pueden medir:

1. Correr el pipeline sin filtro (`*_normalizado.vcf.gz`).
2. Comparar con las variantes verdaderas de HG002 dentro de las regiones de CD3 ∩ BED confiable de GIAB, con `hap.py` (estándar de GA4GH) o, más simple, `bcftools isec`.
3. Para cada umbral (QUAL, GQ, DP, AF): sensibilidad = verdaderas encontradas / verdaderas, y precisión = verdaderas encontradas / llamadas. Por separado SNV e indels, y los indels en homopolímeros aparte, que es el error típico de Nanopore.
4. Elegir el umbral con mejor balance y anotarlo con su número.

Ojo con QUAL: Clair3 lo calcula en su propia escala, así que el `QUAL ≥ 20` de `reporte.py` podría descartar variantes reales. Con la corrida del 6 de diciembre no se puede saber, porque todas son artefactos; HG002 lo resuelve.

Límite: en las regiones de CD3, HG002 tendrá pocas decenas de variantes verdaderas. Para que los números sean estables conviene medir en una región más grande (por ejemplo todo chr11 o chr1) y aplicar el umbral a CD3.

### Anotación

`reporte.py` ya anota con ClinVar, la secuencia de GRCh38 guardada y, si se pide, VEP por API. Para un paciente real, VEP local:

```
vep --cache --offline --assembly GRCh38 --refseq --check_existing --af_gnomade --hgvs --symbol --canonical \
    --format vcf --json -i muestra.vcf.gz -o muestra_vep.json
```

`analisis/vep.py` (`leer_respuesta_vep()`) ya lee ese JSON.
