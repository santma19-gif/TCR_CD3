#!/usr/bin/env bash
# ============================================================================
# Pipeline Nanopore -> VCF de CD3D, CD3E, CD3G y CD247 (GRCh38 completo)
#
# PLANTILLA: todavía no se ha corrido. Falta una muestra que sí cubra los
# 4 genes (p. ej. HG002 de Genome in a Bottle) y la referencia GRCh38 completa.
# La explicación de cada paso está en documentos/pipeline_nanopore.md.
#
# Diferencias con la corrida del 6 de diciembre (referencia recortada):
#   - Se mapea contra GRCh38 COMPLETO: cada lectura puede ir a su lugar real.
#     Con una referencia de 144 kb, minimap2 forzó ahí lecturas de otras partes
#     del genoma y salieron 624 variantes falsas.
#   - La referencia ya usa chr1/chr11: no hace falta convertir_vcf_coordenadas.py.
#   - Clair3 usa el modelo de la química con que se secuenció, con fase (PS).
#   - El VCF se normaliza con bcftools norm (lo exige analisis/reporte.py).
#   - Se guarda la cobertura por exón (mosdepth) para el "reporte del mapeo".
#   - Cada comando y la versión de cada programa quedan en un registro.
#
# Uso (desde cualquier carpeta):
#   bash pipeline_nanopore.sh lecturas.fastq.gz HG002
#
# Programas: NanoPlot, chopper, minimap2, samtools, mosdepth, bcftools, y
# Clair3 (con Docker, imagen hkubal/clair3, o instalado con conda).
# ============================================================================
set -euo pipefail

# ---------------------------------------------------------------------------
# 0. Configuración: revisar estas variables antes de correr
# ---------------------------------------------------------------------------
LECTURAS="${1:?Falta el FASTQ de entrada (ej. lecturas.fastq.gz)}"
MUESTRA="${2:?Falta el nombre de la muestra (ej. HG002)}"

# Carpetas (relativas a este script)
CARPETA_BIOINFO="$(cd "$(dirname "$0")/.." && pwd)"           # proyecto_TCR_CD3
REPOSITORIO="$(cd "$CARPETA_BIOINFO/../../.." && pwd)"         # carpeta principal
SALIDA="$CARPETA_BIOINFO/resultados/pipeline_$MUESTRA"

# GRCh38 completo, "no_alt analysis set" (cromosomas chr1, chr2...; sin
# contigs alternativos, que duplican regiones y confunden al mapeador).
# Necesita también GRCh38.fa.fai (samtools faidx GRCh38.fa).
REFERENCIA="${REFERENCIA:-$CARPETA_BIOINFO/referencia/GRCh38/GRCh38_no_alt_analysis_set.fa}"

# Regiones de los 4 genes (BED 0-based, corregido el 8 de diciembre) y
# exones MANE (BED de Bioinformática, para mosdepth).
BED_GENES="$CARPETA_BIOINFO/datos/regiones_CD3_GRCh38.bed"
BED_EXONES="$REPOSITORIO/Proyecto_Bioinfo/Carpetas_Datos_Generados/Proyecto_Bioinfo/data/reference/exones_MANE_GRCh38.bed"

# Margen alrededor de cada gen. Con el genoma completo ampliar la región ya no
# obliga a rehacer la referencia. 1000 pb cubre las 8 variantes de ClinVar que
# quedaban fuera del BED (la más lejana, CD3D g.118343086, está a 373 pb).
MARGEN=1000

# Modelo de Clair3: DEBE corresponder a la química y al basecaller de la
# muestra (está en los metadatos de la corrida). Ejemplo para R10.4.1:
MODELO_CLAIR3="${MODELO_CLAIR3:-/opt/models/r1041_e82_400bps_sup_v500}"

HILOS=8

# Filtros (PROVISIONALES: justificarlos comparando con las variantes
# verdaderas de HG002, ver documentos/pipeline_nanopore.md, paso 9)
CALIDAD_MINIMA_LECTURA=10    # chopper -q
LONGITUD_MINIMA_LECTURA=500  # chopper -l
FILTRO_VARIANTES='FILTER="PASS" && FORMAT/GQ>=10 && FORMAT/DP>=10 && FORMAT/AF>=0.20 && FORMAT/AD[0:1]>=3'

# ---------------------------------------------------------------------------
# Registro: cada comando y cada versión quedan en registro_pipeline.txt
# ---------------------------------------------------------------------------
mkdir -p "$SALIDA"
REGISTRO="$SALIDA/registro_pipeline.txt"
echo "Pipeline Nanopore -> VCF, muestra $MUESTRA, $(date)" > "$REGISTRO"

correr() {
    # Escribe el comando en el registro y lo ejecuta
    echo "\$ $*" >> "$REGISTRO"
    "$@"
}

for programa in NanoPlot chopper minimap2 samtools mosdepth bcftools; do
    command -v "$programa" > /dev/null || { echo "Falta $programa"; exit 1; }
done
{
    echo "--- Versiones"
    echo "NanoPlot $(NanoPlot --version 2>&1 | tail -1)"
    echo "chopper $(chopper --version 2>&1 | tail -1)"
    echo "minimap2 $(minimap2 --version)"
    samtools --version | head -1
    mosdepth --version
    bcftools --version | head -1
    echo "Referencia: $REFERENCIA"
    echo "Modelo de Clair3: $MODELO_CLAIR3"
    echo "---"
} >> "$REGISTRO"

[ -f "$REFERENCIA.fai" ] || { echo "Falta $REFERENCIA.fai (samtools faidx)"; exit 1; }

# ---------------------------------------------------------------------------
# 1. Control de calidad de las lecturas, antes y después del filtro
# ---------------------------------------------------------------------------
correr NanoPlot --fastq "$LECTURAS" -t "$HILOS" -o "$SALIDA/NanoPlot_inicial"

FILTRADAS="$SALIDA/${MUESTRA}_Q${CALIDAD_MINIMA_LECTURA}.fastq.gz"
echo "\$ gzip -dc $LECTURAS | chopper -q $CALIDAD_MINIMA_LECTURA -l $LONGITUD_MINIMA_LECTURA -t $HILOS | gzip > $FILTRADAS" >> "$REGISTRO"
gzip -dc "$LECTURAS" \
    | chopper -q "$CALIDAD_MINIMA_LECTURA" -l "$LONGITUD_MINIMA_LECTURA" -t "$HILOS" \
    | gzip > "$FILTRADAS"

correr NanoPlot --fastq "$FILTRADAS" -t "$HILOS" -o "$SALIDA/NanoPlot_filtrado"

# ---------------------------------------------------------------------------
# 2. Mapeo contra GRCh38 COMPLETO
# ---------------------------------------------------------------------------
BAM="$SALIDA/${MUESTRA}_GRCh38.bam"
echo "\$ minimap2 -ax map-ont -t $HILOS $REFERENCIA $FILTRADAS | samtools sort -@ $HILOS -o $BAM" >> "$REGISTRO"
minimap2 -ax map-ont -t "$HILOS" "$REFERENCIA" "$FILTRADAS" \
    | samtools sort -@ "$HILOS" -o "$BAM"
correr samtools index "$BAM"
samtools flagstat "$BAM" > "$SALIDA/flagstat_genoma.txt"

# ---------------------------------------------------------------------------
# 3. Extraer las regiones de los 4 genes (con margen)
# ---------------------------------------------------------------------------
BED_REGION="$SALIDA/regiones_CD3_margen${MARGEN}.bed"
awk -v m="$MARGEN" 'BEGIN{OFS="\t"} {inicio=$2-m; if (inicio<0) inicio=0; print $1, inicio, $3+m, $4}' \
    "$BED_GENES" > "$BED_REGION"
echo "BED con margen de $MARGEN pb: $BED_REGION" >> "$REGISTRO"

BAM_CD3="$SALIDA/${MUESTRA}_CD3.bam"
correr samtools view -b -L "$BED_REGION" -o "$BAM_CD3" "$BAM"
correr samtools index "$BAM_CD3"
samtools flagstat "$BAM_CD3" > "$SALIDA/flagstat_CD3.txt"
samtools stats "$BAM_CD3" > "$SALIDA/stats_CD3.txt"

# ---------------------------------------------------------------------------
# 4. Cobertura por exón MANE (la lee analisis/reporte.py --cobertura)
# ---------------------------------------------------------------------------
correr mosdepth --by "$BED_EXONES" --thresholds 10,20,30 -n -t 4 \
    "$SALIDA/$MUESTRA" "$BAM_CD3"

# ---------------------------------------------------------------------------
# 5. Llamado de variantes con Clair3, solo en las regiones, con fase
#    (el VCF en fase trae GT con "|" y el bloque en PS: reporte.py lo usa
#    para decidir cis/trans)
# ---------------------------------------------------------------------------
correr run_clair3.sh \
    --bam_fn="$BAM_CD3" \
    --ref_fn="$REFERENCIA" \
    --bed_fn="$BED_REGION" \
    --threads="$HILOS" \
    --platform=ont \
    --model_path="$MODELO_CLAIR3" \
    --enable_phasing \
    --sample_name="$MUESTRA" \
    --output="$SALIDA/clair3"
# Con Docker, el mismo comando va dentro de:
#   docker run -v "$CARPETA_BIOINFO":"$CARPETA_BIOINFO" hkubal/clair3:latest \
#       /opt/bin/run_clair3.sh ...

# ---------------------------------------------------------------------------
# 6. Normalizar (una fila por alelo, indels alineados a la izquierda) y filtrar
# ---------------------------------------------------------------------------
NORMALIZADO="$SALIDA/${MUESTRA}_CD3_normalizado.vcf.gz"
correr bcftools norm -m -any -f "$REFERENCIA" -Oz -o "$NORMALIZADO" \
    "$SALIDA/clair3/phased_merge_output.vcf.gz"
correr bcftools index "$NORMALIZADO"

FINAL="$SALIDA/${MUESTRA}_CD3_filtrado.vcf.gz"
correr bcftools view -i "$FILTRO_VARIANTES" -Oz -o "$FINAL" "$NORMALIZADO"
correr bcftools index "$FINAL"

echo "--- Conteos" >> "$REGISTRO"
echo "Variantes antes del filtro: $(bcftools view -H "$NORMALIZADO" | wc -l)" >> "$REGISTRO"
echo "Variantes después del filtro: $(bcftools view -H "$FINAL" | wc -l)" >> "$REGISTRO"

# ---------------------------------------------------------------------------
# 7. Reporte con la herramienta (Programación)
# ---------------------------------------------------------------------------
cd "$REPOSITORIO"
correr python analisis/reporte.py "$FINAL" --cobertura="$SALIDA/$MUESTRA.regions.bed.gz"

echo "Listo. Registro: $REGISTRO"
