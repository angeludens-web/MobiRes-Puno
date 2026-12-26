# MobiRes-Puno (v3): Movilidad de la Resistencia en Metagenomas de Puno

> **Título de trabajo:** *Movilidad de la resistencia en metagenomas de Puno: genes de resistencia a antibióticos y metales en plásmidos, fagos e integrones, con validación metodológica reproducible.*
>
> **Resumen en una frase:** Proyecto 100% computacional (costo ~S/ 0) que reanaliza 4 metagenomas públicos de Puno (lagunas de estabilización de Espinar, Bahía Interior y Captación Chimu) para describir **qué genes de resistencia están en elementos móviles** y **qué tan robustos son esos resultados según el método y la profundidad de secuenciación**. **No requiere solicitar ningún dato:** todos los insumos fueron verificados como públicos y descargables (sección 2.4).

---

## 0. Qué cambió respecto a la versión 2

| Versión 2 (gradiente) | Versión 3 (resistencia móvil) | Motivo |
| :--- | :--- | :--- |
| Gradiente continuo Espinar → Bahía → Chimu | **Dos pares independientes:** Espinar Primaria vs. Secundaria; Bahía vs. Chimu | Las coordenadas de Chimu son contradictorias entre fuentes y la fecha del lago no es pública |
| Catálogo de genes de resistencia por sitio como resultado central | **Contexto móvil** (plásmido / fago / integrón / cromosoma) como resultado central | El catálogo de Bahía y Chimu ya existe (tesis UCSM 2025) |
| MAGs como objetivo | MAGs solo como apoyo opcional para asignar hospederos | El laboratorio depositante ya trabaja los MAGs del lago |
| Co-selección metal–antibiótico "causada" por metales | **Coexistencia** de genes de metales y antibióticos (descriptiva) | No hay metales medidos en estas muestras |
| ESM-2 sobre todo el metagenoma | ESM-2 solo sobre **proteínas desconocidas de plásmidos y fagos** (opcional) | Conjunto pequeño, pregunta clara, menos GPU |
| Solicitar datos al laboratorio antes de empezar | **No se solicita nada**; el contacto es cortesía opcional | Evitar demoras y costos |
| — | **Nuevo capítulo de validación:** reproducción de la tesis UCSM, comparación de herramientas y submuestreo de profundidad | Garantiza resultados sólidos aunque se encuentren pocos genes móviles |

---

## 1. Preguntas y alcance

### 1.1 Preguntas
1. **Contexto móvil:** ¿Qué genes de resistencia a antibióticos (ARGs) y a metales/biocidas (MRGs) aparecen en plásmidos, fagos, integrones o cromosoma en cada muestra?
2. **Comparación por pares:** ¿Cambian la abundancia del resistoma y su **fracción móvil** entre Espinar Primaria y Secundaria, y entre Bahía Interior y Chimu?
3. **Robustez metodológica:** ¿Cuántos ARGs reportados por la tesis UCSM se sostienen con criterios estrictos? ¿Cuánto coinciden RGI, AMRFinderPlus y ARGs-OAP? ¿Qué profundidad de secuenciación hace falta para detectar el resistoma y su contexto?
4. **(Opcional) Proteínas desconocidas del mobiloma:** ¿Qué llevan los plásmidos y fagos que no reconoce ninguna base de datos? Se explora con ESM-2, ESMFold y Foldseek.

### 1.2 Lo que el proyecto NO afirma
- **No** afirma un gradiente continuo ni que la contaminación "llegue" a Chimu.
- **No** afirma que los metales seleccionen la resistencia (no hay metales medidos en estas muestras).
- **No** hace inferencia estadística entre sitios (una muestra compuesta por sitio).
- **No** presenta como resultado nuevo el catálogo de ARGs de Bahía/Chimu ni la taxonomía (ya publicados en tesis).
- **No** reconstruye MAGs del lago como objetivo (trabajo en curso de los depositantes).

### 1.3 Glosario breve
* **Mobiloma:** conjunto de elementos genéticos móviles de una muestra (plásmidos, fagos, integrones, transposones).
* **Integrón:** plataforma genética que captura y expresa "casetes" de genes, a menudo de resistencia; el gen *intI1* es un marcador clásico de contaminación humana.
* **Fracción móvil:** proporción de ARGs/MRGs detectados en contigs clasificados como plásmido, fago o integrón.
* **Submuestreo (rarefacción):** usar al azar solo una parte de las lecturas (p. ej. 25%) para simular una secuenciación menos profunda.
* **Amplitud de cobertura (*coverage breadth*):** porcentaje de la longitud de un gen de referencia cubierto por la secuencia encontrada. Un 3% significa que solo se vio un fragmento pequeño del gen.

---

## 2. Datos (todos públicos y verificados)

### 2.1 Metagenomas
Verificado en NCBI y ENA (diciembre 2026). Los FASTQ se descargan **directo de ENA** con calidad completa y checksum MD5, sin `sra-tools`.

| Par | Muestra | Run | BioSample | Pares de lecturas | Tamaño R1 + R2 (ENA) | Equipo : flowcell : carril |
| :-: | :--- | :--- | :--- | ---: | ---: | :--- |
| A | Espinar Primaria | `SRR41376980` | `SAMN64450795` | 11,717,354 | 1.78 GB | `A00126 : HLGGLDSX3 : 2` |
| A | Espinar Secundaria | `SRR41376979` | `SAMN64450796` | 10,641,928 | 1.62 GB | `A00126 : HLGGLDSX3 : 2` |
| B | Bahía Interior | `SRR41599513` | `SAMN64725064` | 5,643,902 | 0.82 GB | `A01940 : HT3V3DSX3 : 3` |
| B | Captación Chimu | `SRR41599514` | `SAMN64725063` | 5,863,208 | 0.85 GB | `A01940 : HT3V3DSX3 : 3` |

* **Total a descargar:** ~5.1 GB comprimidos.
* **Efecto de lote documentado con datos públicos:** los encabezados de las lecturas muestran **equipos NovaSeq y flowcells distintos** para Espinar y para el lago. Por eso el diseño compara **dentro de cada par** y entre pares solo de forma descriptiva.
* **Lotes verificados (dic. 2026, todas las lecturas R1 de cada run, notebook 00):** cada archivo contiene una sola combinación equipo:flowcell:carril y las dos muestras de cada par la comparten (Espinar: `A00126:HLGGLDSX3:2`, 11 717 354 y 10 641 928 lecturas; lago: `A01940:HT3V3DSX3:3`, 5 643 902 y 5 863 208). Se multiplexaron en la misma corrida dentro de cada par, lo que refuerza la comparación dentro del par; el "concatenate" no mezcla flowcells ni carriles.
* **Metadatos públicos disponibles:**
  * Espinar: fecha 2024-01-17, coordenadas, pH (8.43 / 7.67), 4 estaciones por laguna, kit PureLink Microbiome.
  * Lago: 5 puntos por sitio, 0.15–0.20 m de profundidad, 100 mL filtrados, membrana de 0.2 µm, ADN 41.5 / 22.3 ng/µL (A260/280 1.72 / 1.57). La fecha y las coordenadas son contradictorias entre fuentes y se declaran como limitación.

### 2.2 Fuentes para validación y contexto
| Fuente | Qué aporta | Acceso |
| :--- | :--- | :--- |
| Tesis Coaquira Adco (2025, UCSM), Anexos 2 y 3 | Lista completa de ARGs de Bahía (28) y Chimu (35) con `drug_class`, `mechanism`, `contig_coverage_breadth` y `contig_percent_id`; CARD 3.2.6; MEGAHIT | Repositorio UCSM (PDF abierto) |
| Tesis Mayta Mendizabal (2024, UNA Puno) | Métodos de campo y laboratorio del lago; taxonomía con MetaPhlAn4 | Repositorio UNA Puno (CC BY 4.0) |
| Ferro et al. 2025, *Scientifica* | qPCR 2019 en la Bahía: 16S 2.5×10⁵–2.4×10⁶ copias/mL; *intI1* en todos los puntos; *bla*TEM y *qacEΔ1* puntuales | PMC (acceso abierto) |
| Heliyon 2021 (laguna Espinar) | Parámetros ambientales de la laguna (enero–febrero 2019) | PMC (acceso abierto) |
| Informe SINIA 2010 (Espinar) | DBO y coliformes del afluente y el efluente | SINIA (PDF abierto) |
| Metales en sedimentos de la Bahía, 2023 (Rev. Int. Contam. Ambient.) | Cu, Cr, Pb, Zn, Ni y As en temporadas de lluvia y seca de 2023 | SciELO (acceso abierto) |
| Moreno Terrazas et al. 2017 (Rev. Investig. Altoandinas) | Metales totales en agua de la Bahía | Revista UNA Puno (abierto) |
| Tesis sobre lodos de la laguna secundaria de Espinar (2019) | Metales en lodos | Repositorio abierto |

> Estas fuentes son de **otros años o matrices**. Se usan solo como **contexto bibliográfico**, nunca como mediciones de las 4 muestras.

### 2.3 Bases de datos y herramientas (todas gratuitas, verificadas como accesibles)
| Recurso | Uso | Obtención |
| :--- | :--- | :--- |
| CARD (actual) + **CARD 3.2.6 archivada** | RGI sobre lecturas y contigs; reproducción de la tesis UCSM | card.mcmaster.ca/download (versiones archivadas disponibles) |
| Base de AMRFinderPlus (NCBI) | ARGs + genes de estrés/metales en contigs | `amrfinder -u` (FTP de NCBI) |
| SARG (incluida en ARGs-OAP v3) | Resistoma por lecturas normalizado por 16S y por célula | `pip`/`conda` de ARGs-OAP |
| BacMet2 (EXP) | Genes de resistencia a metales y biocidas | bacmet.biomedicine.gu.se |
| geNomad DB | Clasificación plásmido / virus / cromosoma | `genomad download-database` |
| CheckV DB | Calidad y completitud de contigs virales | `checkv download_database` |
| IntegronFinder | Integrones y casetes | Bioconda (HMMs incluidos) |
| MOB-suite | Tipificación y movilidad de plásmidos (relaxasa, MOB, Inc) | Bioconda (descarga su base al primer uso) |
| Kraken2 estándar | Taxonomía de lecturas y de contigs (contexto) | Instalada en Galaxy Europe |
| Pfam | Definir "proteína desconocida" (Fase 5) | EBI FTP |
| ESM-2, ESMFold | Embeddings y estructuras (Fase 5) | Hugging Face (licencia MIT) |
| Foldseek | Búsqueda estructural (Fase 5) | Servidor web gratuito |
| Galaxy Europe, Google Colab, Drive, GitHub, Zenodo | Cómputo, almacenamiento, código, DOI | Cuentas gratuitas o que ya tienes |

### 2.4 Verificación: ¿falta algún dato por solicitar?

| Insumo que necesita el proyecto | ¿Disponible? | Dónde |
| :--- | :-: | :--- |
| Lecturas crudas con calidad de las 4 muestras | ✅ | ENA (FASTQ + MD5) |
| Identidad de cada muestra (sitio, tipo) | ✅ | BioSamples NCBI |
| Evidencia de lotes de secuenciación | ✅ | Encabezados de las lecturas |
| Métodos de muestreo y laboratorio (lago) | ✅ | Tesis UNA Puno, BioSamples |
| Métodos de muestreo y laboratorio (Espinar) | ✅ parcial | Descripción de la corrida en SRA (filtro 0.2 µm, kit, NovaSeq 2×151). Falta el volumen filtrado → no se usan abundancias absolutas |
| Resultados previos para validar | ✅ | Anexos 2 y 3 de la tesis UCSM |
| Versión de base usada por la tesis previa | ✅ | CARD 3.2.6 archivada |
| Todas las bases de referencia | ✅ | Sección 2.3 |
| Contexto ambiental y de metales | ✅ (otros años) | Sección 2.2 |
| Fecha y coordenadas confiables del lago | ❌ **No se necesita** | El diseño por pares no depende de ellas; se declara como limitación |
| Metales medidos en las 4 muestras | ❌ **No se necesita** | El proyecto solo describe coexistencia |
| Volumen filtrado y ADN de Espinar | ❌ **No se necesita** | Se usan abundancias relativas (por 16S, por célula, por millón de lecturas) |

**Conclusión:** con este alcance, **ningún dato es bloqueante ni hay que solicitarlo**. Los únicos riesgos de "necesitar algo después" aparecen si se amplía el alcance (gradiente, causalidad por metales, abundancias absolutas). Esas ampliaciones quedan como "trabajo futuro" (sección 7.3).

---

## 3. Arquitectura técnica

### 3.1 Diagrama

```mermaid
flowchart TD
    A["ENA: 4 FASTQ pareados<br/>(descarga directa + MD5)"] --> B["Fase 1: QC<br/>fastp + FastQC + MultiQC"]
    B --> R1["Resistoma por lecturas<br/>ARGs-OAP v3 (16S/célula) + RGI bwt (CARD)"]
    B --> R2["Metales por lecturas<br/>DIAMOND blastx vs BacMet"]
    B --> T["Taxonomía de contexto<br/>Kraken2 + Bracken"]
    B --> SUB["Submuestreo 10–100%<br/>(seqtk, 3 semillas)"]
    B --> AS["Ensamblaje por muestra<br/>MEGAHIT (≥500 pb)"]
    AS --> P["Prodigal -p meta"]
    AS --> G["geNomad<br/>plásmido / virus / cromosoma"]
    G --> CV["CheckV<br/>(calidad viral)"]
    G --> MOB["MOB-suite<br/>(movilidad de plásmidos)"]
    AS --> IF["IntegronFinder<br/>(integrones y casetes)"]
    P --> AN["AMRFinderPlus --plus<br/>+ DIAMOND vs BacMet"]
    AN --> M["Tabla maestra<br/>gen × contig × contexto × taxonomía × cobertura"]
    G --> M
    IF --> M
    MOB --> M
    CV --> M
    SUB --> V["Validación metodológica<br/>UCSM (CARD 3.2.6) · RGI vs AMRFinderPlus vs ARGs-OAP · profundidad"]
    R1 --> V
    AN --> V
    M --> X["Proteínas desconocidas del mobiloma (opcional)<br/>Pfam → ESM-2 → ESMFold + Foldseek"]
    M --> F["Integración: figuras, informe, repo, Zenodo"]
    V --> F
    R2 --> F
    T --> F
    X --> F

    classDef opt fill:#f3f0ff,stroke:#7c6fd6;
    class X opt;
```

### 3.2 Dónde correr cada cosa (costo S/ 0)
| Tarea | Dónde | Recurso |
| :--- | :--- | :--- |
| Descarga ENA + MD5, `fastp`, `seqtk` | Colab CPU (disco local → Drive) | ~0 unidades |
| ARGs-OAP, RGI bwt, DIAMOND vs BacMet | Colab CPU (alta RAM si está disponible) o Galaxy | ~0 unidades |
| Kraken2 + Bracken, MEGAHIT | Galaxy Europe | Gratis |
| Prodigal, geNomad, CheckV, IntegronFinder, MOB-suite, AMRFinderPlus | Colab CPU (bases de pocos GB) o Galaxy | ~0 unidades |
| ESM-2 / ESMFold (opcional) | Colab GPU (T4 basta para pocos miles de proteínas) | ~2–8 unidades estimadas |
| Foldseek | Servidor web | Gratis |
| Tablas, figuras, informe | Laptop o Colab CPU | 0 |

> **Tip de entorno:** instalar todo con `micromamba` en un entorno por herramienta (evita conflictos), empaquetar con `conda-pack` y guardar en Drive.

### 3.3 Estructura del repositorio y de Drive
```text
MobiRes-Puno/                          # GitHub
├── README.md
├── environment/                       # un .yml por herramienta + versiones de bases
├── config/
│   ├── samples.csv                    # run, par, sitio, BioSample, metadatos públicos
│   └── ucsm_args_anexos.csv           # transcripción de los Anexos 2 y 3 (UCSM)
├── notebooks/
│   ├── 00_descarga_verificacion.ipynb
│   ├── 01_qc_taxonomia_resistoma_lecturas.ipynb
│   ├── 02_ensamblaje_y_mobiloma.ipynb
│   ├── 03_tabla_maestra_contexto.ipynb
│   ├── 04_validacion_metodologica.ipynb
│   ├── 05_mobiloma_desconocido_esm2.ipynb   # opcional
│   └── 06_figuras_finales.ipynb
├── src/
│   ├── master_table.py                # une AMRFinderPlus + BacMet + geNomad + IntegronFinder + MOB
│   ├── subsample.sh                   # submuestreo con seqtk
│   ├── compare_tools.py               # coincidencias RGI / AMRFinderPlus / ARGs-OAP
│   └── esm_extractor.py               # opcional
└── results/                           # solo tablas resumidas (CSV pequeños)
```

```text
/content/drive/MyDrive/MobiRes_Data/
├── 00_raw/            ├── 03_mobilome/      # geNomad, CheckV, IntegronFinder, MOB-suite
├── 01_clean/          ├── 04_annotation/    # Prodigal, AMRFinderPlus, BacMet, RGI
├── 02_assembly/       ├── 05_validation/    # submuestreo, comparaciones, UCSM
└── 06_esm/ (opcional) └── 07_results/
```

---

## 4. Roadmap (8 semanas)

| Semana | Fase | Meta | Entregable verificable |
| :-: | :--- | :--- | :--- |
| **1** | Fase 0: Preparación y verificación | Descargar, verificar y documentar insumos | 4 pares FASTQ con MD5 OK, `samples.csv`, `ucsm_args_anexos.csv`, tabla de lotes |
| **2** | Fase 1: QC y resistoma por lecturas | Abundancias de ARGs, MRGs e *intI1* por muestra | MultiQC + heatmap normalizado + tabla *intI1* |
| **3–4** | Fase 2: Ensamblaje y mobiloma | Contigs clasificados por contexto | Catálogo de plásmidos, virus e integrones por muestra |
| **5** | Fase 3: Tabla maestra y comparación por pares | Contexto de cada ARG/MRG; fracción móvil | Tabla maestra + figuras de contexto + co-localización ARG–MRG |
| **6** | Fase 4: Validación metodológica | Reproducción UCSM, comparación de herramientas, curvas de profundidad | 3 tablas/figuras de validación |
| **7** | Fase 5 (opcional): proteínas desconocidas del mobiloma | Candidatas con evidencia de embedding y estructura | Lista de 10–30 candidatas |
| **8** | Fase 6: Integración y cierre | Informe, repo, DOI | Informe + GitHub + Zenodo |

**Reglas de prioridad:**
- Si en la semana 5 el núcleo (Fases 0–3) no está completo, la semana 7 se usa para terminarlo y la Fase 5 se omite.
- La Fase 4 **no** es opcional: es la que garantiza resultados defendibles.

---

### Fase 0 (Semana 1): Preparación y verificación
- [ ] Crear repo `MobiRes-Puno` y carpeta `MobiRes_Data` en Drive; cuentas en Galaxy Europe y Zenodo.
- [x] Descargar los 8 FASTQ desde ENA y verificar MD5 (sección 5.1). Verificado en Colab el 25-dic-2026: 8/8 OK, evidencia en [`results/verificacion_md5_fase0.txt`](../results/verificacion_md5_fase0.txt).
- [x] **Verificar lotes y "concatenate":** contar combinaciones equipo:flowcell:carril en cada archivo (sección 5.1). Si Espinar contiene varias flowcells o carriles, documentarlo. No crea réplicas, pero se reporta.
- [x] Transcribir los **Anexos 2 y 3** de la tesis UCSM a `config/ucsm_args_anexos.csv` (gen, clase, mecanismo, `contig_coverage_breadth`, `contig_percent_id`, sitio).
- [x] Completar `samples.csv` solo con metadatos públicos, marcando "no disponible" donde corresponda.
- [ ] Reunir en Zotero las fuentes de contexto de la sección 2.2.
- [ ] *(Opcional, no bloqueante)* Enviar un correo corto de cortesía al laboratorio depositante y a los asesores informando del reanálisis.

### Fase 1 (Semana 2): QC y resistoma por lecturas
- [x] `fastp` (`-q 20 -l 50 --detect_adapter_for_pe`) + FastQC + MultiQC.
- [x] **ARGs-OAP v3:** abundancia de ARGs normalizada por copias de 16S y por célula.
- [x] **RGI bwt** (KMA, CARD actual): ARGs por lecturas con métricas de cobertura por gen.
- [x] **MRGs por lecturas:** `DIAMOND blastx` contra BacMet EXP (umbrales declarados, p. ej. identidad ≥ 80% y alineamiento ≥ 25 aa), normalizado por millón de lecturas.
- [x] ***intI1* por lecturas:** `DIAMOND blastx` contra una secuencia de referencia de IntI1 de clase 1 (NCBI). Comparar el orden de magnitud con el qPCR de 2019 solo como contexto.
- [ ] Kraken2 + Bracken en Galaxy (contexto taxonómico, no resultado central).
- [x] **Hitos:** heatmap de clases de ARGs por muestra con abundancia normalizada por célula (ARGs-OAP v3, tabla [results/args_oap_normalized_cell.txt](../results/args_oap_normalized_cell.txt)) y heatmap de MRGs (log10 RPM); ambas figuras en [results/figuras_fase1/](../results/figuras_fase1/) (script `src/figura_heatmap_fase1.py`). Se conserva también el heatmap de presencia (nº de genes distintos por clase). Tabla de *intI1* normalizado en [results/intI1_lecturas.csv](../results/intI1_lecturas.csv).

### Fase 2 (Semanas 3–4): Ensamblaje y mobiloma
- [x] MEGAHIT por muestra (`--min-contig-len 500`) en Colab (notebook 02; Galaxy como alternativa); reportar N50, nº de contigs ≥ 1 kb y % de lecturas que mapean de vuelta (minimap2 + samtools → `ensamblaje_resumen.csv`).
- [x] `Prodigal -p meta` → `.faa`, `.fna`, `.gff`.
- [x] **geNomad** `end-to-end`: plásmidos, virus (incluye provirus) y cromosoma.
- [x] **CheckV** sobre los contigs virales: conservar los de calidad media o superior para el análisis de fagos (el resto se reporta aparte).
- [x] **MOB-suite** `mob_typer` sobre los plásmidos: tipo de relaxasa (MOB), replicón (Inc) y movilidad predicha (conjugativo / movilizable / no movilizable). Verificado el 21-dic-2026: 0 conjugativos en las cuatro muestras por la longitud de los contigs, no por un fallo de ejecución ([`nota_mobsuite_movilidad.md`](nota_mobsuite_movilidad.md)).
- [x] **IntegronFinder** (`--linear --local-max`) sobre todos los contigs: integrones completos, CALIN e *In0*, y sus casetes.
- [ ] *(Opcional)* Taxonomía de contigs con Kraken2 para sugerir hospederos de los contigs con ARG.
- [ ] **Punto de decisión:** si en una muestra hay menos de ~5 contigs móviles con ARG/MRG, es un resultado esperable con lecturas cortas. Se reporta así y el peso del análisis se apoya en la Fase 4.

### Fase 3 (Semana 5): Tabla maestra y comparación por pares
- [x] `AMRFinderPlus` combinado: `amrfinder -p prot.faa -n contigs.fna -g prot.gff -a prodigal --plus`.
- [x] `DIAMOND blastp` de las proteínas contra BacMet EXP (identidad ≥ 50%, cobertura ≥ 80%; declarar los umbrales).
- [x] `src/master_table.py`: una fila por gen detectado, con contig, contexto (plásmido / virus / provirus / integrón / cromosoma / sin clasificar), movilidad MOB, calidad CheckV, taxonomía del contig y cobertura del contig.
- [x] **Fracción móvil por muestra:** ARGs y MRGs en contexto móvil / total. La incertidumbre se estima repitiendo el cálculo sobre los submuestreos de la Fase 4.
- [x] **Co-localización ARG–MRG:** contigs que llevan ambos a ≤ 10 kb de distancia.
- [x] **Comparación por pares:** Espinar P vs. S, y Bahía vs. Chimu. Se reportan diferencias como *fold-change* descriptivo; entre pares solo comparación cualitativa.
- [x] **Figuras:** barras de contexto por muestra, mapas de contigs con genes (estilo `gggenes`) para los casos más relevantes, red gen–elemento–muestra.

### Fase 4 (Semana 6): Validación metodológica (núcleo)
- [x] **Reproducción de la tesis UCSM:**
  1. RGI `main` sobre los contigs de MEGAHIT con **CARD 3.2.6** (misma versión que la tesis).
  2. Cruzar con `ucsm_args_anexos.csv`: ¿cuántos de los 28 y 35 genes se reproducen?
  3. Aplicar criterios estrictos (RGI *Perfect/Strict*, amplitud de cobertura ≥ 80%, identidad ≥ 80%) y reportar cuántos sobreviven. Los anexos muestran que muchos genes tienen `contig_coverage_breadth` de ~2–3% (fragmentos pequeños). Es un hallazgo a explicar con respeto: es una diferencia de criterio, no un "error" de las autoras.
- [x] **Comparación de herramientas:** RGI (lecturas y contigs) vs. AMRFinderPlus vs. ARGs-OAP. Índice de Jaccard por muestra y diagrama de Venn/UpSet por clase de fármaco.
- [x] **Curvas de profundidad:** submuestrear las lecturas al 10, 25, 50 y 75% (3 semillas cada una) y repetir ARGs-OAP + RGI bwt. Graficar la riqueza de ARGs detectados vs. profundidad. Opcional: re-ensamblar una muestra de Espinar al 50% para ver cuánto contexto móvil se pierde.
- [x] **Recomendación práctica:** profundidad mínima sugerida para futuros monitoreos de resistencia en Puno.

### Fase 5 (Semana 7, OPCIONAL): Proteínas desconocidas del mobiloma
- [x] Extraer proteínas de contigs de plásmido y virus (≥ 80 aa) sin hit en Pfam (`hmmsearch`, E ≤ 1e-5), AMRFinderPlus ni BacMet. Pfam-A completo verificado (658 389 433 bytes comprimidos; 33 449 hits en `pfam_mobilome.tblout`).
- [x] Deduplicar (`MMseqs2 easy-cluster --min-seq-id 0.9 -c 0.8`). Conjunto final para embeddings: 20 625 proteínas (nr90, 80–500 aa).
- [x] Embeddings ESM-2 35M (piloto) con el extractor de la sección 5.4. El modelo 650M queda pendiente.
- [x] Referencia etiquetada: proteínas anotadas del mismo mobiloma (relaxasas, integrasas, proteínas de fago, ARGs/MRGs).
- [x] k-NN con reserva sin fuga (~10 % de la referencia por clústeres al 30 % de identidad) y control barajado. Resultado en reserva (n = 619): exactitud 0.987, barajada 0.960, clase mayoritaria 0.960.
  - **Limitación por clase:** solo fago cumple precisión ≥ 0.9 (0.990, recall 1.0). Integrasa: precisión 0.882 (n = 15). ARG_MRG: precisión 1.0 pero recall 0.25 (n = 8, 2 predicciones). Relaxasa: sin predicciones (n = 2). El umbral global de 0.887 no protege a las clases minoritarias.
- [x] ESMFold sobre las 10–30 mejores candidatas (pLDDT ≥ 70). Evidencia: 30 plegadas en T4 con precisión mixta (ESM-2 fp16, trunk fp32); 29 de 30 con pLDDT medio ≥ 70 (rango 36.7–95.8); 30 PDB y `candidatos_esmfold.csv` verificados en `06_esm/`. Solo 1 candidata (`SRR41599513_k141_109286_4`) queda por debajo de 70.
- [x] Foldseek web (AlphaFold DB / PDB) sobre las candidatas plegadas. Evidencia: 30 de 30 con hit en AFDB50 (probabilidad 1.0000 en todas; PDB100 sin hits mejores). Todos los mejores hits son proteínas de cápside, portal, terminasa o conector de fagos (p. ej., N4-gp56 major capsid, Phage portal, Terminase large subunit). Tabla en `results/candidatos_foldseek.csv`. Esto respalda la hipótesis de fago, aunque las predicciones de función son de homología estructural, no experimentales.
- [x] Reportar como **hipótesis priorizadas**, nunca como funciones confirmadas. Decisión: solo las predicciones de fago se consideran validadas; integrasa, ARG_MRG y relaxasa son exploratorias.

### Fase 6 (Semana 8): Integración y cierre
- [ ] Figuras finales y tablas de métodos (versiones de herramientas y bases con fecha).
- [ ] Informe con limitaciones (sección 7) y comunicación responsable.
- [ ] GitHub ordenado + `environment/` + README; archivar en **Zenodo** (DOI) con las tablas resumidas.
- [ ] *(Opcional)* Dashboard Streamlit con tablas resumidas.

---

## 5. Código inicial (Colab)

### 5.1 Descarga desde ENA, verificación MD5 y lotes
```bash
%%bash
set -euo pipefail
DRIVE=/content/drive/MyDrive/MobiRes_Data/00_raw
WORK=/content/work/raw; mkdir -p $WORK $DRIVE
cat > $WORK/urls_md5.tsv <<'EOF'
SRR41376980_1.fastq.gz	ftp.sra.ebi.ac.uk/vol1/fastq/SRR413/080/SRR41376980/SRR41376980_1.fastq.gz	0bd2487f6ca8e679c229e920c7af71fe
SRR41376980_2.fastq.gz	ftp.sra.ebi.ac.uk/vol1/fastq/SRR413/080/SRR41376980/SRR41376980_2.fastq.gz	3c021aef61bb60d497a19576cf2b610f
SRR41376979_1.fastq.gz	ftp.sra.ebi.ac.uk/vol1/fastq/SRR413/079/SRR41376979/SRR41376979_1.fastq.gz	e965ae7dc08c3be55bd91ee3ec174c74
SRR41376979_2.fastq.gz	ftp.sra.ebi.ac.uk/vol1/fastq/SRR413/079/SRR41376979/SRR41376979_2.fastq.gz	f410b0d58588912a076c62ac0ef92963
SRR41599513_1.fastq.gz	ftp.sra.ebi.ac.uk/vol1/fastq/SRR415/013/SRR41599513/SRR41599513_1.fastq.gz	1da1c602d0621957058086f6cb2b688f
SRR41599513_2.fastq.gz	ftp.sra.ebi.ac.uk/vol1/fastq/SRR415/013/SRR41599513/SRR41599513_2.fastq.gz	9773247c7ae46eb0205c051fefd3d948
SRR41599514_1.fastq.gz	ftp.sra.ebi.ac.uk/vol1/fastq/SRR415/014/SRR41599514/SRR41599514_1.fastq.gz	0c8750906f7612ee40f4ef807bba3d87
SRR41599514_2.fastq.gz	ftp.sra.ebi.ac.uk/vol1/fastq/SRR415/014/SRR41599514/SRR41599514_2.fastq.gz	40ab9e65f9f4d1d947a835efc4de6aa4
EOF

while IFS=$'\t' read -r name url md5; do
  [ -s "$WORK/$name" ] || wget -q -c -O "$WORK/$name" "https://$url"
  echo "$md5  $WORK/$name" | md5sum -c -
done < $WORK/urls_md5.tsv

# Lotes de secuenciación: equipo : flowcell : carril (lee todo el archivo; tarda unos minutos)
for f in $WORK/*_1.fastq.gz; do
  echo "== $(basename $f)"
  zcat "$f" | awk 'NR%4==1{split($2,a,":"); print a[1]":"a[3]":"a[4]}' | sort | uniq -c
done | tee $WORK/lotes_secuenciacion.txt

cp $WORK/*.fastq.gz $WORK/lotes_secuenciacion.txt $DRIVE/
```

### 5.2 Submuestreo para curvas de profundidad
```bash
# src/subsample.sh  — uso: bash subsample.sh R1.fq.gz R2.fq.gz SALIDA_PREFIJO
R1=$1; R2=$2; OUT=$3
for frac in 0.10 0.25 0.50 0.75; do
  for seed in 11 22 33; do
    seqtk sample -s$seed "$R1" $frac | gzip > ${OUT}_f${frac}_s${seed}_1.fastq.gz
    seqtk sample -s$seed "$R2" $frac | gzip > ${OUT}_f${frac}_s${seed}_2.fastq.gz   # misma semilla = pares sincronizados
  done
done
```

### 5.3 Comandos del mobiloma (por muestra)
```bash
S=SRR41376980; C=contigs_${S}.fna; T=8
prodigal -p meta -i $C -a ${S}.faa -d ${S}.fna -f gff -o ${S}.gff
genomad end-to-end --cleanup --threads $T $C genomad_${S} genomad_db
checkv end_to_end genomad_${S}/*_summary/*_virus.fna checkv_${S} -d checkv-db -t $T
mob_typer --multi --infile genomad_${S}/*_summary/*_plasmid.fna --out_file mobtyper_${S}.tsv
integron_finder --linear --local-max --cpu $T --outdir integrons_${S} $C
amrfinder -p ${S}.faa -n $C -g ${S}.gff -a prodigal --plus --threads $T -o amrfinder_${S}.tsv
diamond blastp -q ${S}.faa -d bacmet_exp.dmnd --id 50 --query-cover 80 -k 1 \
  --outfmt 6 qseqid sseqid pident length qcovhsp evalue -o bacmet_${S}.tsv
rgi main -i $C -o rgi_card326_${S} -t contig -a DIAMOND -n $T --local --clean   # tras: rgi load con CARD 3.2.6
```

### 5.4 Esqueleto de la tabla maestra
```python
# src/master_table.py (esqueleto; los nombres de columnas cambian entre versiones: revisar y ajustar)
import glob
import pandas as pd

def contig_of(protein_id: str) -> str:
    return protein_id.rsplit("_", 1)[0]          # Prodigal: <contig>_<n>

def load_context(sample: str) -> pd.DataFrame:
    plas = pd.read_csv(glob.glob(f"genomad_{sample}/*_summary/*_plasmid_summary.tsv")[0], sep="\t")
    vir = pd.read_csv(glob.glob(f"genomad_{sample}/*_summary/*_virus_summary.tsv")[0], sep="\t")
    plas["contig"], plas["context"] = plas["seq_name"], "plasmid"
    vir["contig"] = vir["seq_name"].str.split("|").str[0]
    vir["context"] = vir["seq_name"].str.contains(r"\|provirus").map({True: "provirus", False: "virus"})
    return pd.concat([plas[["contig", "context"]], vir[["contig", "context"]]]).drop_duplicates("contig")

def build(sample: str) -> pd.DataFrame:
    amr = pd.read_csv(f"amrfinder_{sample}.tsv", sep="\t")
    pid = "Protein id" if "Protein id" in amr.columns else "Protein identifier"
    sym = "Element symbol" if "Element symbol" in amr.columns else "Gene symbol"
    amr = amr.assign(contig=amr[pid].map(contig_of), gene=amr[sym], source="AMRFinderPlus")
    bac = pd.read_csv(f"bacmet_{sample}.tsv", sep="\t",
                      names=["protein", "hit", "pident", "length", "qcov", "evalue"])
    bac = bac.assign(contig=bac["protein"].map(contig_of), gene=bac["hit"].str.split("|").str[1], source="BacMet")
    genes = pd.concat([amr[["contig", "gene", "source"]], bac[["contig", "gene", "source"]]])
    ctx = load_context(sample)
    integ = set()
    for f in glob.glob(f"integrons_{sample}/*.integrons"):
        integ |= set(pd.read_csv(f, sep="\t", comment="#")["ID_replicon"])
    out = genes.merge(ctx, on="contig", how="left")
    out["context"] = out["context"].fillna("chromosome/unclassified")
    out["in_integron_contig"] = out["contig"].isin(integ)
    out["sample"] = sample
    return out

if __name__ == "__main__":
    runs = ["SRR41376980", "SRR41376979", "SRR41599513", "SRR41599514"]
    pd.concat([build(s) for s in runs]).to_csv("results/master_table.csv", index=False)
```

### 5.5 Extractor ESM-2 (Fase 5, opcional)
Usar el extractor reanudable del roadmap v2 (sección 5.2): ordena por longitud, excluye `<cls>`/`<eos>` y guarda por bloques en Drive. Con un mobiloma de pocos miles de proteínas basta una GPU T4.

---

## 6. Cómo se reportan los resultados

| Pregunta | Resultado | Formato | Métrica |
| :--- | :--- | :--- | :--- |
| Calidad | Lecturas retenidas, lotes | Tabla + MultiQC | % retenido, Q30, flowcell |
| Resistoma por lecturas | ARGs, MRGs, *intI1* por muestra | Heatmap + barras | Copias/16S, copias/célula, por millón de lecturas |
| Contexto móvil | Genes en plásmido, fago, integrón o cromosoma | Barras apiladas + mapas de contigs | Fracción móvil (± variación entre submuestreos) |
| Movilidad de plásmidos | Conjugativos / movilizables (0 conjugativos: no evaluable con contigs cortos, ver 7.1) | Tabla MOB-suite | Tipo MOB, replicón Inc |
| Co-localización | ARG + MRG en el mismo contig | Mapas de contigs + red | Distancia en kb |
| Comparación por pares | P vs. S; Bahía vs. Chimu | Barras pareadas | *Fold-change* descriptivo |
| Validación UCSM | Genes reproducidos / no reproducidos | Tabla + gráfico | Amplitud de cobertura, identidad |
| Comparación de herramientas | Coincidencias entre RGI, AMRFinderPlus y ARGs-OAP | UpSet | Jaccard |
| Profundidad | Detección vs. % de lecturas | Curvas | Riqueza de ARGs, contexto recuperado |
| (Opcional) Desconocidas | Candidatas del mobiloma | Tabla + UMAP | Similitud calibrada, pLDDT, TM-score |

**Productos finales:** informe o tesis; repositorio GitHub con DOI en Zenodo; preprint (bioRxiv) opcional; resumen de una página en lenguaje sencillo.

---

## 7. Limitaciones, ética y trabajo futuro

### 7.1 Limitaciones a declarar
* **Una muestra compuesta por sitio:** estudio descriptivo, sin inferencia estadística entre sitios.
* **Efecto de lote:** Espinar y el lago se secuenciaron en equipos y flowcells distintos (verificado en los encabezados) y probablemente en años distintos. Las comparaciones válidas son dentro de cada par.
* **Ubicación de Chimu:** las fuentes públicas dan coordenadas que no coinciden (~4.5 km de diferencia). Se usa la etiqueta del BioSample sin afirmar distancias.
* **Lecturas cortas y poca profundidad:** la detección de plásmidos y de contexto móvil está subestimada. Las predicciones de geNomad y MOB-suite son probabilísticas.
* **Movilidad de plásmidos no evaluable:** `mob_typer` no clasificó ningún contig como conjugativo en las cuatro muestras, porque marcar «conjugativo» exige relaxasa más un sistema MPF (T4SS) completo en la misma secuencia (~25–30 kb contiguos) y el ensamblaje tiene un N50 de 1,0–1,9 kb. La ejecución se verificó correcta (base instalada, todos los contigs clasificados, positivos de replicón IncFIB/IncFII y relaxasa MOBQ). En este contexto `non-mobilizable` significa «sin evidencia de movilidad en este fragmento», no «plásmido inmóvil»: no debe redactarse como ausencia real de plásmidos conjugativos. Detalle en [`nota_mobsuite_movilidad.md`](nota_mobsuite_movilidad.md).
* **Sin metales medidos:** solo se describe la coexistencia de genes; los estudios de metales se citan como contexto de otros años.
* **Abundancias relativas:** sin volumen filtrado de Espinar no se estiman copias por mL.
* **ADN ≠ bacterias vivas:** detectar un gen no prueba viabilidad ni expresión.
* **Fase 5:** las funciones inferidas son hipótesis.

### 7.2 Ética y comunicación
* Citar los BioProjects, la UNA Puno y las tesis de Mayta Mendizabal (2024) y Coaquira Adco (2025).
* En la validación, presentar las diferencias con la tesis UCSM como **diferencias de criterio**, con lenguaje respetuoso.
* No presentar los resultados de Chimu como riesgo para el agua potable.
* El contacto con los depositantes es **cortesía opcional**, no un requisito.

### 7.3 Trabajo futuro (solo si en algún momento hay datos nuevos)
| Ampliación | Dato que requeriría |
| :--- | :--- |
| Gradiente Espinar → Bahía → Chimu | Coordenadas y fechas confiables del lago |
| Co-selección causada por metales | Metales medidos en las mismas muestras |
| Abundancias absolutas (copias/mL) | Volumen filtrado y rendimiento de ADN de Espinar |
| Plásmidos completos | Secuenciación de lectura larga (Nanopore) |

---

## 8. Checklist de proyecto terminado
**Núcleo**
- [x] 8 FASTQ descargados con MD5 verificado y tabla de lotes ([`results/verificacion_md5_fase0.txt`](../results/verificacion_md5_fase0.txt), [`results/lotes_secuenciacion.txt`](../results/lotes_secuenciacion.txt)).
- [x] `ucsm_args_anexos.csv` transcrito.
- [x] MultiQC + resistoma por lecturas (ARGs, MRGs, *intI1*) normalizado.
- [ ] Ensamblajes con estadísticas; catálogo de plásmidos, virus e integrones.
- [ ] Tabla maestra con contexto de cada ARG/MRG; fracción móvil por muestra; co-localización.
- [ ] Comparaciones dentro de cada par.
- [x] Validación: reproducción UCSM, comparación de herramientas, curvas de profundidad, recomendación de profundidad.
- [ ] Repo GitHub + Zenodo (DOI) + informe con limitaciones.

**Opcional**
- [ ] Candidatas del mobiloma con ESM-2 + ESMFold + Foldseek.
- [ ] Dashboard Streamlit.
