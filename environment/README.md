# Entornos reproducibles y registro de versiones — MobiRes-Puno

Siguiendo el diseño del roadmap v3 (sección 3.2), cada grupo de herramientas se instala en un **entorno aislado con `micromamba`** para evitar conflictos de dependencias entre paquetes de Bioconda. En Google Colab, los entornos se pueden empaquetar con `conda-pack` y guardar en `/content/drive/MyDrive/MobiRes_Data/envs/`.

## Entornos disponibles

| Archivo | Uso principal | Dónde correr |
| :--- | :--- | :--- |
| `local_analysis.yml` | Tablas, validación metodológica, figuras, pruebas | Laptop local o Colab CPU |
| `qc_reads.yml` | `fastp`, `fastqc`, `multiqc`, `seqtk`, `pigz` | Colab CPU |
| `resistome_reads.yml` | `args_oap` v3, `rgi` (bwt/main + KMA), `diamond` | Colab CPU (alta RAM) / Galaxy |
| `assembly_mobilome.yml` | `megahit`, `minimap2`, `samtools`, `seqkit`, `prodigal`, `genomad`, `checkv`, `integron_finder`, `mob_suite` (en Colab: un entorno por herramienta) | Colab CPU alta RAM (Galaxy como alternativa) |
| `amr_annotation.yml` | `ncbi-amrfinderplus`, `diamond`, `hmmer`, `mmseqs2` | Colab CPU |

## Registro de versiones de herramientas y bases de datos (completar al ejecutar)

| Recurso | Versión exacta instalada | Fecha de descarga/ejecución | Notas |
| :--- | :--- | :--- | :--- |
| fastp / FastQC / MultiQC | fastp `1.4.0` / FastQC `0.13.0` / MultiQC `1.35` | 2026-12-13 | Fase 1 (Colab, micromamba `env_qc`) |
| ARGs-OAP / SARG | `4.0.0` (según `args_oap --version`; SARG incluida en el paquete) | 2026-12-13 | Fase 1 |
| RGI + CARD (actual) | RGI `6.0.8` + CARD `4.0.2` (bwt con KMA) | 2026-12-13 | Fase 1 / 4 |
| CARD 3.2.6 (archivada) | `3.2.6` | _YYYY-MM-DD_ | Fase 4 (reproducción UCSM) |
| BacMet2 (EXP) | EXP, 753 secuencias; DIAMOND `2.2.9`; IntI1 UniProt Q79JW0 | 2026-12-13 | Fase 1 / 3 |
| MEGAHIT (Colab; Galaxy alternativa) | MEGAHIT `1.2.9`; mapeo de vuelta con minimap2 `2.31` + samtools `1.25`; seqkit `2.14.0` | 2026-12-13 | Fase 2 (Colab, micromamba `env_asm`) |
| Kraken2 + Bracken (Galaxy Europe) | _pendiente_ | _YYYY-MM-DD_ | Fase 1 / 2 |
| Prodigal | `2.6.3` (`-p meta`) | 2026-12-13 | Fase 2 |
| geNomad + geNomad DB | geNomad `1.7.6` (con `keras<3`) + DB `1.7` | 2026-12-13 | Fase 2 |
| CheckV + CheckV DB | CheckV `0.7.0` + DB `checkv-db-v1.5` | 2026-12-13 | Fase 2 |
| MOB-suite | `3.1.9` (`mob_typer`) | 2026-12-14 | Fase 2 |
| IntegronFinder | `2.0.6` (`--linear --local-max`) | 2026-12-14 | Fase 2 |
| AMRFinderPlus + DB | AMRFinderPlus `4.2.7` + DB `2026-10-29.1` (`--plus`, `-a prodigal`); BacMet EXP por `DIAMOND blastp` 2.2.9 (id ≥ 50 %, qcov ≥ 80 %); co-localización ≤ 10 kb; bootstrap 1000 (semilla 42) | 2026-12-14 | Fase 3 (Colab, `env_amr`) / 4 |
| Pfam / ESM-2 / ESMFold (opcional) | _pendiente_ | _YYYY-MM-DD_ | Fase 5 |
