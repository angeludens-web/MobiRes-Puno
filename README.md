# MobiRes-Puno (v3)

**Movilidad de la resistencia en metagenomas de Puno: genes de resistencia a antibióticos y metales en plásmidos, fagos e integrones, con validación metodológica reproducible.**

## Resumen

Proyecto 100% computacional (costo ~S/ 0) que reanaliza 4 metagenomas públicos de Puno (lagunas de estabilización de Espinar, Bahía Interior y Captación Chimu) para:

1. **Contexto móvil:** identificar qué genes de resistencia a antibióticos (ARGs) y metales/biocidas (MRGs) residen en plásmidos, fagos/provirus, integrones o cromosoma.
2. **Comparación por pares independientes:** evaluar abundancias y fracción móvil dentro de cada par (**Par A:** Espinar Primaria vs. Secundaria; **Par B:** Bahía Interior vs. Captación Chimu), respetando los efectos de lote entre estudios.
3. **Validación metodológica:** reproducir y auditar los resultados de la tesis UCSM (CARD 3.2.6), comparar concordancia entre RGI, AMRFinderPlus y ARGs-OAP, y construir curvas de profundidad (submuestreo 10–100%, 3 semillas).
4. **(Opcional) Mobiloma desconocido:** priorizar proteínas sin anotación en plásmidos y fagos mediante ESM-2, ESMFold y Foldseek.

Documento maestro completo: [`docs/proyecto_mobiloma_resistencia_puno_roadmap_v3.md`](docs/proyecto_mobiloma_resistencia_puno_roadmap_v3.md).

---

## Muestras (ENA / NCBI)

| Par | Muestra | Run | BioSample | Pares de lecturas | Tamaño R1 + R2 |
| :-: | :--- | :--- | :--- | ---: | ---: |
| A | Espinar Primaria | `SRR41376980` | `SAMN64450795` | 11,717,354 | ~1.78 GB |
| A | Espinar Secundaria | `SRR41376979` | `SAMN64450796` | 10,641,928 | ~1.62 GB |
| B | Bahía Interior | `SRR41599513` | `SAMN64725064` | 5,643,902 | ~0.82 GB |
| B | Captación Chimu | `SRR41599514` | `SAMN64725063` | 5,863,208 | ~0.85 GB |

---

## Estructura del repositorio

```text
MobiRes-Puno/
├── README.md
├── docs/
│   └── proyecto_mobiloma_resistencia_puno_roadmap_v3.md
├── environment/                        # Entornos micromamba/conda por etapa + registro de versiones
│   ├── README.md
│   ├── local_analysis.yml
│   ├── qc_reads.yml
│   ├── resistome_reads.yml
│   ├── assembly_mobilome.yml
│   └── amr_annotation.yml
├── config/
│   ├── samples.csv                     # Metadatos públicos verificados de las 4 muestras
│   ├── urls_md5.tsv                    # URLs directas ENA + checksums MD5 (8 archivos FASTQ)
│   ├── ucsm_args_anexos.csv            # Transcripción de Anexos 2 y 3 (UCSM 2025): 71 ARGs
│   └── context_references.csv          # Fuentes bibliográficas de contexto
├── notebooks/                          # Flujo reproducible para Google Colab + Drive
│   ├── 00_descarga_verificacion.ipynb
│   ├── 01_qc_taxonomia_resistoma_lecturas.ipynb
│   ├── 02_ensamblaje_y_mobiloma.ipynb
│   ├── 03_tabla_maestra_contexto.ipynb
│   ├── 04_validacion_metodologica.ipynb
│   ├── 05_mobiloma_desconocido_esm2.ipynb
│   └── 06_figuras_finales.ipynb
├── src/
│   ├── verify_ena_fastqs.py            # Descarga ENA, verificación MD5 y auditoría de lotes
│   ├── subsample.sh                    # Submuestreo pareado con seqtk (10, 25, 50, 75% x 3 semillas)
│   ├── master_table.py                 # Tabla maestra, fracción móvil, co-localización ARG–MRG y pares — Fase 3
│   ├── context_figures.py              # Barras de contexto, mapas de contigs, fold-change por pares y red — Fase 3
│   ├── compare_tools.py                # Concordancia RGI / AMRFinderPlus / ARGs-OAP + validación UCSM
│   ├── reads_resistome.py              # Resumen fastp y MRGs / intI1 por lecturas (DIAMOND) — Fase 1
│   ├── mobilome_summary.py             # N50, % mapeo y conteos de plásmidos / virus / integrones — Fase 2
│   └── esm_extractor.py                # Extractor reanudable ESM-2 (Fase 5, opcional)
├── tests/
│   └── test_pipeline_utils.py          # Pruebas unitarias de scripts locales
└── results/                            # Tablas resumidas (CSV/TSV pequeños)
```

---

## Cómo empezar

### 1. Entorno local (tablas, validación, pruebas y figuras)

```powershell
py -3.13 -m venv .venv
.\.venv\Scripts\Activate.ps1
pip install -r requirements.txt
pytest -v
```

### 2. Ejecución de análisis pesados (Google Colab + Drive + Galaxy Europe)

Los archivos FASTQ (~5.1 GB) y las bases bioinformáticas (geNomad, CheckV, CARD, AMRFinderPlus, BacMet, MOB-suite) están diseñados para ejecutarse en **Google Colab** (con respaldo en `/content/drive/MyDrive/MobiRes_Data/`) y **Galaxy Europe** (Kraken2 + Bracken, MEGAHIT):

1. Sube o clona este repositorio en GitHub.
2. Abre `notebooks/00_descarga_verificacion.ipynb` en Google Colab para descargar los 8 FASTQ desde ENA, validar MD5 y generar `lotes_secuenciacion.txt`.
3. Completa `config/ucsm_args_anexos.csv` con los Anexos 2 y 3 de la tesis Coaquira Adco (2025, UCSM).
4. Continúa en orden con los notebooks `01` a `06`.

---

## Limitaciones declaradas y alcance

- Estudio **exploratorio y descriptivo** ($n = 1$ muestra compuesta por sitio; sin inferencia estadística entre sitios).
- Comparaciones válidas **dentro de cada par** debido a efectos de lote verificados (equipos y flowcells distintos entre Espinar y el lago).
- No se afirma un gradiente continuo Espinar → Bahía → Chimu ni causalidad por metales (no hay mediciones de metales en estas muestras).
- Se reportan abundancias relativas (por 16S, por célula y por millón de lecturas).
