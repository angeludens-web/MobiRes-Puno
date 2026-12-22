# Nota metodológica — MOB-suite y la movilidad de los plásmidos

**Fecha de la verificación:** 2026-12-21
**Herramienta:** MOB-suite 3.1.9, `mob_typer --multi` (notebook `02_ensamblaje_y_mobiloma.ipynb`, celdas 5 y 7)
**Archivos afectados:** `results/mobiloma_resumen.csv` (columnas `n_mob_*`), `results/master_table.csv` (columnas `mob_predicted_mobility`, `mob_relaxase_type`, `mob_rep_type`)

## El resultado

`mob_typer` no clasificó **ningún contig de plásmido como conjugativo** en las cuatro muestras. El reparto es:

| Muestra | Contigs de plásmido (geNomad) | Conjugativos | Movilizables | No movilizables |
| :--- | ---: | ---: | ---: | ---: |
| SRR41376980 (Espinar, río) | 699 | 0 | 0 | 699 |
| SRR41376979 (Espinar, par) | 425 | 0 | 4 | 421 |
| SRR41599513 (lago) | 30 | 0 | 0 | 30 |
| SRR41599514 (lago) | 19 | 0 | 0 | 19 |

## La ejecución fue correcta

Se descartó que el cero venga de un fallo técnico:

1. **La base de datos se instaló.** `mob_init` corre en la celda 5 con el entorno de MOB-suite en el `PATH` (necesita `makeblastdb` y `mash`) y la celda aborta mostrando el log si falla. No abortó.
2. **La herramienta no falló.** La llamada va bajo `set -euo pipefail` con `|| { tail -40 log; exit 1; }`. No abortó.
3. **Clasificó todos los contigs.** En cada muestra, conjugativos + movilizables + no movilizables suma exactamente el número de contigs de plásmido de geNomad (699, 425, 30, 19). Con un TSV vacío o sin la columna `predicted_mobility`, `src/mobilome_summary.py` habría devuelto cero en las tres categorías, no un reparto que cuadra.
4. **Las bases de replicón y relaxasa dan positivos.** En `master_table.csv` hay 6 filas con `mob_rep_type = IncFIB,IncFII` y un contig con `mob_relaxase_type = MOBQ` — precisamente el único clasificado como movilizable. Si las BLAST-DB estuvieran mal construidas, todas las celdas saldrían `-`.

## Por qué el cero es esperable

`mob_typer` marca un contig como **conjugativo** solo cuando encuentra **relaxasa más un sistema MPF (T4SS) completo en la misma secuencia**: del orden de 25–30 kb de genes contiguos. El ensamblaje metagenómico de lecturas cortas no entrega esa longitud:

| Muestra | N50 | Contigs ≥ 10 kb | Contig plasmídico con ARG, mediana |
| :--- | ---: | ---: | ---: |
| SRR41376980 | 1 925 pb | 1 291 | 4,6 kb |
| SRR41376979 | 1 753 pb | 633 | 8,1 kb |
| SRR41599513 | 1 203 pb | 373 | 3,9 kb |
| SRR41599514 | 1 041 pb | 249 | — |

Con medianas por debajo de 10 kb, un operón conjugativo completo prácticamente nunca cae entero en un contig. `mob_typer` está diseñado para plásmidos cerrados o borradores de aislados, no para fragmentos metagenómicos; es una limitación conocida de aplicarlo a este tipo de ensamblaje.

## Cómo redactarlo en la tesis

* **No escribir:** «no se detectaron plásmidos conjugativos en los lagos».
* **Escribir:** «ningún contig plasmídico reunió relaxasa y sistema T4SS en la misma secuencia, un resultado consistente con la fragmentación del ensamblaje (N50 de 1,0–1,9 kb) más que con la ausencia real de plásmidos conjugativos».
* En este contexto, `non-mobilizable` significa **«sin evidencia de movilidad en este fragmento»**, no «plásmido inmóvil».
* La evidencia de movilidad del proyecto se apoya en los integrones (4 completos y 56 CALIN en SRR41376980) y en `is_mobile` / `is_mobile_strict` de la tabla maestra, no en los conteos de MOB-suite.
* Resolverlo requeriría secuenciación de lectura larga (Nanopore) para cerrar los plásmidos; está recogido en «Trabajo futuro» del roadmap.
