"""Herramienta para el cliente: convierte (lat, lon) a (x, y) en metros.

Uso desde Python:

    from proyecciones.conversion import latlon_a_xy
    x, y = latlon_a_xy([19.4326, 25.6866, 20.9674], [-99.1332, -100.3161, -89.5926],
                       proyeccion="optima_envolvente")

Uso desde la terminal, con un CSV que tenga columnas lat y lon:

    python -m proyecciones.conversion entrada.csv salida.csv
    python -m proyecciones.conversion entrada.csv salida.csv --proyeccion lambert

Proyecciones disponibles:
  "recomendada"        = "epsg6372"
  "epsg6372"           Lambert oficial de INEGI sobre el elipsoide GRS80 (vía PROJ);
                       compatible con cualquier SIG
  "optima_envolvente"  óptima de Chebyshev sobre la envolvente convexa de México
                       (error de escala local aproximado hasta 0.20 % sobre la esfera)
  "optima"             óptima sobre México continental (hasta 0.092 % dentro del
                       territorio, pero peor para pares que cruzan el mar)
  "lambert"            Lambert de INEGI (EPSG:6372) sobre la esfera
  "mercator"           Mercator esférica

Las óptimas usan los modelos ya ajustados de resultados/modelos/, así que no
hace falta descargar datos ni resolver nada.
"""
import argparse
import warnings
from pathlib import Path

import numpy as np

from .clasicas import lambert, mercator

ARCHIVOS = {"optima": "optima_mexico.npz", "optima_envolvente": "optima_envolvente.npz"}
from .dirichlet import obtener_modelo


def latlon_a_xy(lat, lon, proyeccion="recomendada"):
    """lat, lon en grados (números o arreglos). Devuelve (x, y) en metros.

    Para las óptimas el origen está en (23.5° N, 102° O); para Lambert y
    EPSG:6372, en el origen de INEGI (falso este 2 500 000 m).
    """
    lat = np.asarray(lat, dtype=float)
    lon = np.asarray(lon, dtype=float)
    forma = np.broadcast_shapes(lat.shape, lon.shape)
    la = np.broadcast_to(lat, forma).ravel()
    lo = np.broadcast_to(lon, forma).ravel()
    if proyeccion == "recomendada":
        proyeccion = "epsg6372"
    if proyeccion not in ("mercator", "lambert", "epsg6372") and proyeccion not in ARCHIVOS:
        raise ValueError(f"proyección desconocida: {proyeccion!r}")

    # filas sin coordenadas (NaN) se devuelven como NaN
    x = np.full(la.shape, np.nan)
    y = np.full(la.shape, np.nan)
    ok = np.isfinite(la) & np.isfinite(lo)
    if np.any(np.isinf(la) | np.isinf(lo)):
        raise ValueError("Las coordenadas no pueden ser infinitas.")
    if np.any(ok & ((np.abs(la) >= 90) | (np.abs(lo) > 180))):
        raise ValueError("Se requiere -90 < lat < 90 y -180 <= lon <= 180.")
    if ok.any():
        if proyeccion == "mercator":
            x[ok], y[ok] = mercator(la[ok], lo[ok])
        elif proyeccion == "lambert":
            x[ok], y[ok] = lambert(la[ok], lo[ok])
        elif proyeccion == "epsg6372":
            from pyproj import Transformer
            t = Transformer.from_crs(4326, 6372, always_xy=True)
            x[ok], y[ok] = t.transform(lo[ok], la[ok], errcheck=True)
        else:
            m = obtener_modelo(proyeccion)
            lejos = ~m.contiene(la[ok], lo[ok])
            if np.any(lejos):
                warnings.warn(f"{int(lejos.sum())} punto(s) quedan fuera de la región "
                              "donde se ajustó la proyección; ahí no hay garantía de escala.")
            x[ok], y[ok] = m.proyectar(la[ok], lo[ok])
    if len(forma) == 0:
        return float(x[0]), float(y[0])
    return x.reshape(forma), y.reshape(forma)


def convertir_csv(entrada, salida, proyeccion="recomendada", col_lat="lat", col_lon="lon"):
    """Lee un CSV, agrega columnas x, y (metros) y lo guarda."""
    import pandas as pd

    if Path(entrada).resolve() == Path(salida).resolve():
        raise ValueError("La salida debe ser diferente del archivo de entrada.")
    df = pd.read_csv(entrada)
    df["x"], df["y"] = latlon_a_xy(df[col_lat].to_numpy(), df[col_lon].to_numpy(), proyeccion)
    df.to_csv(salida, index=False)
    return df


EJEMPLO = {
    "Ciudad de México": (19.4326, -99.1332),
    "Monterrey": (25.6866, -100.3161),
    "Mérida": (20.9674, -89.5926),
}


def ejemplo():
    """Las tres ciudades del ejemplo con la óptima sobre la envolvente, y su
    distancia en el plano contra haversine."""
    from .datos import haversine

    nombres = list(EJEMPLO)
    lat = np.array([EJEMPLO[n][0] for n in nombres])
    lon = np.array([EJEMPLO[n][1] for n in nombres])
    x, y = latlon_a_xy(lat, lon, "optima_envolvente")
    filas = []
    for n, xi, yi in zip(nombres, x, y):
        filas.append(f"{n:18s} x = {xi:12.1f} m   y = {yi:12.1f} m")
    for i, j in [(0, 1), (0, 2), (1, 2)]:
        d = np.hypot(x[i] - x[j], y[i] - y[j])
        dh = haversine(lat[i], lon[i], lat[j], lon[j])
        filas.append(f"{nombres[i]} - {nombres[j]}: plano {d / 1000:.3f} km, "
                     f"esfera {dh / 1000:.3f} km, error {100 * (d / dh - 1):+.3f} %")
    return "\n".join(filas)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description="Convierte lat/lon a x/y en metros.")
    ap.add_argument("entrada", nargs="?", help="CSV con columnas lat y lon")
    ap.add_argument("salida", nargs="?", help="CSV de salida")
    ap.add_argument("--proyeccion", default="recomendada",
                    choices=["recomendada", "epsg6372", "optima_envolvente", "optima",
                             "lambert", "mercator"])
    ap.add_argument("--lat", default="lat")
    ap.add_argument("--lon", default="lon")
    args = ap.parse_args()
    if args.entrada is None:
        print(ejemplo())
    else:
        entrada = Path(args.entrada)
        convertir_csv(entrada, args.salida or entrada.with_name(entrada.stem + "_xy.csv"),
                      args.proyeccion, args.lat, args.lon)
