# DeBruijn-Based Tandem Repeats Finder

Herramienta para encontrar repeticiones en tándem en secuencias de proteínas. A diferencia de los buscadores pensados para ADN, trabaja sobre aminoácidos: construye un grafo de De Bruijn, recorre las aristas en el orden de la proteína y une los ciclos cuyo espaciado se mantiene estable. Esas repeticiones importan para el plegamiento, la estabilidad y la función de la proteína.

Versión 1.1. Python 3.11 o superior. Licencia GPL-2.0.

## Instalación

```powershell
python -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install -r requirements.txt
```

`requirements.txt` está generado con pip-compile a partir de `pyproject.toml`. Las dependencias directas son Biopython, NumPy y Pandas.

## Uso

El FASTA de ejemplo es el proteoma de *Plasmodium falciparum* 3D7 que está en `resources/`.

```powershell
python Proccesor.py `
  --input_fasta_path resources\uniprotkb_proteome_UP000001450_2024_03_15.fasta `
  --output_folder_path resources\results
```

El programa crea la carpeta de salida si no existe y escribe un CSV por corrida:

```text
resources\results\uniprotkb_proteome_UP000001450_2024_03_15_YYYYMMDD_HHMMSS.csv
```

En la consola, cada proteína imprime cuántas repeticiones se reportaron y su identificador. Al terminar se imprime la ruta del CSV.

## Parámetros

| Argumento | Default | Restricción | Efecto |
|---|---:|---|---|
| `--input_fasta_path` | — | obligatorio | FASTA de proteínas. |
| `--output_folder_path` | — | obligatorio | Carpeta del CSV. |
| `--k_mer_size` | 3 | `>= 3` | Longitud del k-mer. Los nodos del grafo son subcadenas de longitud `k - 1`. |
| `--sml` | 14 | `> 0` | Separación máxima entre dos visitas del mismo nodo para seguir dentro de la misma repetición. |
| `--umbral` | 2 | `>= 0` | Tolerancia del espaciado. Una distancia nueva se acepta solo si queda a lo sumo a `umbral` de la menor y de la mayor distancia ya vista para ese nodo. |
| `--minimal_size` | 9 | `>= 9` | Longitud mínima del tramo reportado (`end - start + 1`). |
| `--max_dist_pos` | 3 | `> 0` | Al fusionar ciclos solapados, el inicio del ciclo nuevo no puede alejarse más de este valor del inicio del ciclo anterior. |
| `--min_cycles_joined` | 3 | `>= 0` | Mínimo de ciclos fusionados para reportar la región. |
| `--workers` | 4 | `> 0` | Procesos en paralelo. Una proteína por tarea. |

Ejemplo con los valores por defecto escritos de forma explícita:

```powershell
python Proccesor.py `
  --input_fasta_path resources\uniprotkb_proteome_UP000001450_2024_03_15.fasta `
  --output_folder_path resources\results `
  --k_mer_size 3 `
  --sml 14 `
  --umbral 2 `
  --minimal_size 9 `
  --max_dist_pos 3 `
  --min_cycles_joined 3 `
  --workers 4
```

## Salida

El CSV no lleva índice. `start` y `end` son posiciones de la proteína, con base 0 y `end` inclusivo: el texto de `TR` es `secuencia[start:end + 1]`. `Duration` es el tiempo de esa proteína completa, en segundos, y se repite en cada una de sus filas.

```text
TR,start,end,SequenceId,Duration
NNNNNNNNNN,60,69,sp|A0A144A2H0|AMPP_PLAF7,0.012
```

| Columna | Significado |
|---|---|
| `TR` | Tramo de aminoácidos reportado como repetición en tándem. |
| `start` | Primera posición del tramo. |
| `end` | Última posición del tramo. |
| `SequenceId` | Identificador del encabezado FASTA. |
| `Duration` | Segundos usados en esa secuencia. |

Si una repetición llega hasta el último aminoácido de la proteína, `TR` queda como `Error`: el recorte exige que la secuencia sea más larga que `end + 1`.

## Docker

La imagen usa `python:3.12-slim-bookworm`, un manifiesto multiarquitectura. Biopython, NumPy y Pandas instalan desde wheels en `linux/amd64` y `linux/arm64`, así que la construcción no necesita compilador.

Construir para la arquitectura de la máquina:

```bash
docker build -t bruijn-processor .
```

`docker buildx bake` hace ese mismo build local. Para compilar amd64 y arm64 a la vez hace falta un builder `docker-container`. El resultado queda en la caché de buildx y no aparece en `docker images`:

```bash
docker buildx create --name multiarch --driver docker-container --use
docker buildx bake multiarch
```

Para publicar el manifiesto de las dos arquitecturas:

```bash
docker buildx build --platform linux/amd64,linux/arm64 -t <registry>/bruijn-processor:1.1 --push .
```

Ejecución, montando `resources` en `/data`:

```powershell
docker run --rm -v "${PWD}/resources:/data" bruijn-processor `
  --input_fasta_path /data/uniprotkb_proteome_UP000001450_2024_03_15.fasta `
  --output_folder_path /data/results
```

Los argumentos son los mismos de la sección [Parámetros](#parámetros). La imagen no incluye el FASTA: `resources/` está fuera del contexto de build.

## Desarrollo

```powershell
python -m pip install -r requirements-dev.txt
ruff check .
ruff format .
pytest
```

`requirements-dev.txt` añade pip-tools, Ruff y pytest. Para regenerar los dos lockfiles:

```powershell
pip-compile --upgrade --strip-extras --output-file=requirements.txt pyproject.toml
pip-compile --upgrade --strip-extras --extra dev --output-file=requirements-dev.txt pyproject.toml
```

`pip install -e .` deja el comando `bruijn-processor` en el entorno. Hace lo mismo que `python Proccesor.py`.

En cada push y en cada pull request, GitHub Actions corre tres jobs: `lint` (Ruff y formato), `tests` y un build Docker de `linux/amd64` y `linux/arm64` sin publicarlo. La definición está en `.github/workflows/ci.yml`.

## Estructura

```text
Proccesor.py            línea de comandos
app/DeBruijnGraph.py    construcción del grafo
app/GraphProccesor.py   detección y fusión de ciclos
app/FastaProcessor.py   lectura del FASTA y paralelismo
app/FIlter.py           script exploratorio; el CLI no lo usa
resources/              FASTA de ejemplo y resultados
tests/                  regresión contra una muestra del proteoma
```

## Licencia

GPL-2.0. El texto está en `LICENSE`.
