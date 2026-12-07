# Enveda CASMI 2026 · Identificar moléculas a partir de espectros de masas

Proyecto final de **Reconocimiento de Patrones**. Competencia de Kaggle:
[Enveda CASMI 2026: Molecule ID from Mass Spectra](https://www.kaggle.com/competitions/enveda-CASMI26-molecule-id-mass-spectra).

- **Integrante:** <TU NOMBRE> · usuario de Kaggle: `AnetteCS`
- **Licencia:** MIT
- **Notebook público en Kaggle:** <LIGA AL NOTEBOOK> (las reglas de Kaggle piden que el código compartido públicamente durante la competencia también esté en Kaggle)

> ✏️ Este README es el reporte. Las secciones marcadas con *(pendiente)* se llenan conforme avanzan las libretas.

---

## 1. El problema

Un **espectrómetro de masas** pesa una molécula (masa del *precursor*), luego la rompe y pesa sus pedazos.
La lista de pedazos con su intensidad es el **espectro**, una especie de "huella" o "timbre" de la molécula.

- **Qué se predice:** para cada molécula desconocida, una lista ordenada de hasta 25 estructuras candidatas, escritas en SMILES.
- **Con qué datos:** ~2.5 millones de espectros de entrenamiento con su molécula conocida; en prueba, ~400 moléculas, cada una con uno o varios espectros.
- **Métrica:** MRR@25. Si la molécula correcta está en el lugar *k* de la lista vale 1/*k*; si no aparece en las 25, vale 0. Se promedia sobre todas las moléculas. Dos estructuras se consideran la misma si coinciden los primeros 14 caracteres de su InChIKey (después de canonicalizar tautómeros con RDKit).
- **Por qué esa métrica tiene sentido:** *(pendiente: escríbelo con tus palabras. Pista: un químico revisa la lista de arriba hacia abajo; acertar en el primer lugar le ahorra mucho más trabajo que acertar en el lugar 20, y MRR premia justo eso.)*

## 2. Los datos

*(pendiente: conclusiones de `libretas/01-exploracion.ipynb` que cambiaron lo que hicimos.)*

## 3. La validación

Validamos con la biblioteca `enveda-np-examples` (250 productos naturales medidos en el mismo instrumento y con el mismo procesamiento que el test).
Sus espectros se agrupan por molécula (InChIKey14), se quitan de la biblioteca de búsqueda, y se mide MRR@25 en dos escenarios:
la estructura sigue en otras bibliotecas ("clase 1") o se quita por completo ("clase 2/3"). *(pendiente: por qué imita al test, con tus palabras.)*

| Envío | MRR@25 validación | MRR@25 público |
|---|---|---|
| *(pendiente)* | | |

## 4. La línea base y la ruta de mejora

*(pendiente: tabla con cada experimento de `experimentos.csv`, incluidos los que no funcionaron.)*

## 5. El modelo final

*(pendiente)*

## 6. El resultado

*(pendiente: puntuación pública del envío final, lugar en la tabla el día de la entrega, número de equipos y capturas en `leaderboard/`.)*

## 7. Qué haría con más tiempo

*(pendiente)*

## 8. Equipo y uso de IA

- **Integrante:** <TU NOMBRE>, todo el proyecto.
- **Uso de IA:** *(pendiente: describe honestamente. Ejemplo: "Usé Claude (asistente de IA) para investigar la competencia, aprender la química básica, proponer la estructura del repositorio y escribir un primer borrador de `src/` y las libretas, que después leí, corrí, modifiqué y expliqué con mis palabras".)*

### Ideas y código de otras personas (citas)
- Idea de filtrar por masa del precursor y ordenar por similitud de espectros (búsqueda en biblioteca), y de combinar los espectros de cada molécula: repos públicos de [ibnmarzuk](https://github.com/ibnmarzuk/casmi26-molecule-id) y [Clyde0513](https://github.com/Clyde0513/CASMI-2026).

## 9. Cómo reproducirlo

```bash
# 1. Entorno (necesitas uv: https://docs.astral.sh/uv/)
uv sync

# 2. Datos (~3 GB; necesitas aceptar las reglas en Kaggle y tener ~/.kaggle/kaggle.json)
uv run python datos/descargar.py

# 3. Libretas, en orden
uv run jupyter lab   # corre libretas/01 ... 04
```

El envío final se genera en Kaggle con `libretas/04-envio-final.ipynb` (la competencia es de código: Kaggle corre el notebook sin internet y produce `submission.csv`).

## Estructura

```
├── README.md            # este reporte
├── pyproject.toml       # entorno con uv (versiones fijas en uv.lock)
├── datos/descargar.py   # descarga los datos con la API de Kaggle
├── libretas/            # 01 exploración · 02 validación y línea base · 03 modelos · 04 envío final
├── src/                 # funciones reutilizables (datos, espectros, métrica, línea base)
├── experimentos.csv     # bitácora: un renglón por experimento
└── leaderboard/         # capturas de la tabla y de los envíos
```
