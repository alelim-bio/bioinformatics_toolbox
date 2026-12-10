# Caja de herramientas de bioinformática

[![CI](https://github.com/alelim-bio/bioinformatics_toolbox/actions/workflows/ci.yml/badge.svg)](https://github.com/alelim-bio/bioinformatics_toolbox/actions/workflows/ci.yml)
[![Licencia: MIT](https://img.shields.io/badge/licencia-MIT-blue.svg)](LICENSE)

Scripts independientes y tutoriales breves para tareas frecuentes: el efecto codificante de sitios de edición de ARN, perfiles metagénicos de características de transcritos, gráficos de volcán a partir de DESeq2, descargas masivas de UniProt y comandos de shell de una línea.

[Read in English](README.md)

## Scripts

| Script | Qué hace | Tutorial (en inglés) |
|---|---|---|
| [`classify_codon_edits.py`](scripts/classify_codon_edits.py) | Consecuencia en codón, aminoácido y término de Sequence Ontology de ediciones A-a-I (o de cualquier base única) en transcritos | [Consecuencias de la edición de ARN](tutorials/Variant_classification.md) |
| [`metagene_profile.py`](scripts/metagene_profile.py) | Sitúa sitios de transcritos en un metagén 5' UTR / CDS / 3' UTR y grafica su densidad | [Perfiles metagénicos](tutorials/Profile_plots.md) |
| [`volcano_plot.py`](scripts/volcano_plot.py) | Gráfico de volcán a partir de una tabla de resultados de DESeq2 | [Gráficos de volcán](tutorials/Volcano_plot.md) |
| [`uniprot_download.py`](scripts/uniprot_download.py) | Descarga todas las entradas de UniProtKB que cumplen una consulta mediante la paginación por cursor de la API REST | [Descargas de UniProt](tutorials/uniprot_pagination.md) |

Cada script declara sus dependencias en el propio archivo ([PEP 723](https://peps.python.org/pep-0723/)), así que con [uv](https://docs.astral.sh/uv/) basta un comando para ejecutarlo en un entorno aislado:

```bash
uv run scripts/volcano_plot.py results_deseq2.csv -o volcano.png --title "KO vs WT"
```

Ejecuta cualquier script con `--help` para ver sus entradas. Sin uv, `pip install matplotlib numpy pandas requests` cubre los cuatro.

## Fragmentos de código

Los comandos de shell están en [`code_snippets/`](code_snippets/README.md): contar registros FASTA, convertir GFF3 a BED y cabeceras de SLURM.

## Desarrollo

```bash
uv sync
uv run pytest
uv run ruff check . && uv run ruff format --check .
```

## Licencia

[MIT](LICENSE). Puedes usar, modificar y redistribuir el código libremente, también con fines comerciales, siempre que conserves el aviso de copyright.
