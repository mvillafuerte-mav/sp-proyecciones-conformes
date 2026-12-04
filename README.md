# Proyecciones conformes óptimas para México

Situación problema de Fismat: wiki técnica sobre qué proyección conviene usar
para analizar datos geoespaciales de México (Mercator vs. Lambert de INEGI vs.
la proyección óptima de Chebyshev).

La consigna completa está en [`docs/consigna.md`](docs/consigna.md).

## Estructura

- `wiki/`: documento final en LaTeX
  - `main.tex`: archivo principal (junta las secciones)
  - `datos_portada.tex`: nombres y matrículas de la portada
  - `secciones/`: una sección por archivo
  - `figuras/` y `tablas/`: figuras y tablas que usa el documento (las genera el código)
  - `recursos/`: portada, logo y figura de la construcción estereográfica
  - `referencias.bib`: bibliografía (formato IEEE)
- `src/proyecciones/`: código en Python
  - `constantes.py`: R, paralelos de INEGI, etc. (todos usamos este)
  - `datos.py`: descarga y procesa el contorno de México y las cabeceras del INEGI
  - `clasicas.py`: Mercator y Lambert
  - `distorsion.py`: factor de escala sigma y distorsión delta
  - `dirichlet.py`: solver de Laplace y proyección óptima
  - `verificacion.py`: comparación con PROJ y con el elipsoide
  - `efecto.py`: efecto en distancias, k-means, vecinos y áreas
  - `figuras.py`: tablas y figuras de la wiki
  - `conversion.py`: herramienta para el cliente, (lat, lon) -> (x, y)
- `scripts/generar_geometria.py`: arma la Figura 1 de la wiki
- `data/raw/` y `data/processed/`: datos descargados y procesados (no se suben a git)
- `resultados/`: tablas, figuras y modelos generados por el código
- `tests/`: pruebas
- `notebooks/`: pruebas y exploración (no va al documento)
- `docs/`: consigna

## Instalación

```bash
git clone https://github.com/mvillafuerte-mav/sp-proyecciones-conformes.git
cd sp-proyecciones-conformes
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
```

Antes de empezar a trabajar: `git pull`. Commits chicos y con mensaje claro, y
todo número que aparezca en la wiki tiene que salir del código, no se copia a
mano.

## Qué funciona sin descargar datos

Al clonar el repo ya se puede, sin descargar nada:

- correr las pruebas (`python -m pytest -q`, desde la raíz),
- usar la herramienta de conversión (usa los modelos de `resultados/modelos/`),
- compilar la wiki (las tablas y figuras ya están en `wiki/`),
- consultar todos los resultados en `resultados/tablas/`.

Los datos solo hacen falta para **volver a calcular** los resultados.

## Datos

Los datos no se suben al repo porque pesan (unos 45 MB) y se pueden volver a
obtener del INEGI en cualquier momento. Para descargarlos y procesarlos:

```bash
cd src
python -m proyecciones.datos
```

Tarda unos minutos porque hace una consulta a la API del INEGI por municipio.
Si los archivos de `data/raw/` ya existen, no los vuelve a descargar.

Qué queda en cada carpeta:

| Archivo | Lo genera | Qué es |
|---|---|---|
| `data/raw/inegi_mgee.geojson` | `datos` | Polígonos de los 32 estados (Marco Geoestadístico) |
| `data/raw/inegi_cabeceras.csv` | `datos` | Coordenadas de la cabecera de cada municipio |
| `data/raw/LEEME_descarga.txt` | `datos` | Fecha de la descarga y número de cabeceras |
| `data/processed/contorno_mexico.csv` | `datos` | Contorno de México continental (sin islas), simplificado a ~1 km |
| `data/processed/cabeceras.csv` | `datos` | Cabeceras con región (Norte/Centro/Sur) y si son continentales |
| `data/processed/errores_pares.csv` | `efecto` | Error de cada par de cabeceras en cada proyección (para la Figura 3) |

`dirichlet` también lee el GeoJSON de `data/raw/`, así que esa carpeta no se
debe borrar después de procesar.

Si sale un error de certificado SSL en Mac, correr una vez
`/Applications/Python\ 3.*/Install\ Certificates.command`.

## Resultados

Cada número de la wiki sale de estos scripts. Hay que correrlos **en este
orden** (desde `src/`), porque cada uno usa lo que dejó el anterior:

```bash
python -m proyecciones.datos          # 1. descarga y procesa los datos
python -m proyecciones.distorsion     # 2. delta y errores de escala (Paso 3)
python -m proyecciones.verificacion   # 3. comparación con PROJ y con GRS80
python -m proyecciones.dirichlet      # 4. proyección óptima (Paso 4), su validación y los modelos
python -m proyecciones.efecto         # 5. distancias, k-means, vecinos, áreas (Paso 5)
python -m proyecciones.figuras        # 6. tablas y figuras de la wiki
```

Las tablas quedan en `resultados/tablas/`, los modelos en `resultados/modelos/`,
las figuras en `wiki/figuras/` y las tablas en LaTeX en `wiki/tablas/`.

La Figura 1 de la wiki junta la construcción estereográfica con las retículas.
Para regenerarla, después del paso 6, instalar PyMuPDF
(`python -m pip install pymupdf`) y correr `python scripts/generar_geometria.py`
desde la raíz.

## Herramienta para el cliente

Convierte (lat, lon) a (x, y) en metros. No necesita descargar datos: usa los
modelos ya ajustados de `resultados/modelos/`.

```bash
cd src
python -m proyecciones.conversion                               # ejemplo con 3 ciudades
python -m proyecciones.conversion clientes.csv clientes_xy.csv   # CSV con columnas lat, lon (EPSG:4326)
python -m proyecciones.conversion clientes.csv salida.csv --proyeccion optima_envolvente
```

Desde Python: `from proyecciones.conversion import latlon_a_xy`.

Las coordenadas de entrada se interpretan en EPSG:4326. Rechaza valores
infinitos, latitudes fuera de (-90, 90), longitudes fuera de [-180, 180] y que
el CSV de salida sea el mismo que el de entrada. Las filas sin coordenadas
quedan vacías. Si un punto cae fuera de la región donde se ajustó la óptima,
da un aviso. La proyección óptima se evalúa interpolando desde la malla, así
que entre celdas vecinas puede haber diferencias de unos milímetros.

En Windows, desde la raíz, las pruebas se corren con
`.\.venv\Scripts\python.exe -m pytest -q`, y los módulos entrando a `src` con
`..\.venv\Scripts\python.exe -m proyecciones.conversion`.
Se probó con Python 3.12.10; las versiones exactas de las bibliotecas están en
`requirements-lock.txt`.

## Compilar la wiki

El documento usa Times New Roman, así que se compila con **XeLaTeX**:

- En Overleaf: subir la carpeta `wiki/` (o conectar el repo), cambiar el
  compilador a XeLaTeX en Menu > Settings y compilar `main.tex`.
- En local: `cd wiki && latexmk -xelatex main.tex` (o `tectonic main.tex`).

La portada y el logo vienen de la plantilla, guardada en `wiki/recursos/`. Los
nombres de los integrantes se llenan en `wiki/datos_portada.tex`. El PDF
compilado está en [wiki/main.pdf](wiki/main.pdf).

## Convenciones

- Tierra esférica, R = 6371.0088 km.
- Las funciones que reciben puntos (lat, lon) los toman en grados; los
  parámetros internos como phi1, phi2 van en radianes.
- Notación: phi latitud, lambda longitud, q(phi) latitud isométrica,
  w = lambda + i q, sigma factor de escala, Omega región de México,
  delta(Omega) distorsión.
- Máximo 3 figuras, con pie y fuente.
- Referencias IEEE: si usas una fuente, agrégala a `referencias.bib` con DOI o enlace.
- Extensión: hasta 4000 palabras sin contar ecuaciones, código ni referencias.
