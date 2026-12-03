# ROGII · Wellbore Geology Prediction

Proyecto final de **Reconocimiento de Patrones**. Competencia de Kaggle:
[ROGII - Wellbore Geology Prediction](https://www.kaggle.com/competitions/rogii-wellbore-geology-prediction).

- **Integrante:** <TU NOMBRE> · usuario de Kaggle: `<TU_USUARIO_KAGGLE>`
- **Licencia:** MIT

> ✏️ Este README es el reporte. Las secciones marcadas con *(pendiente)* se llenan conforme avanzan las libretas.

---

## 1. El problema

En un pozo horizontal, la broca avanza casi de lado por dentro de una capa de roca. Para no salirse de la capa,
hay que saber en cada momento **en qué posición geológica está** la broca. Esa posición se llama **TVT**
(*true vertical thickness*).

- **Qué se predice:** `TVT`, pie por pie, desde el *Prediction Start* (PS) hasta el final de cada pozo.
- **Con qué datos:** por cada pozo, su trayectoria (`MD`, `X`, `Y`, `Z`), su señal de rayos gamma (`GR`),
  el `TVT` conocido hasta PS, y un pozo vertical de referencia (*typewell*) con su `GR` y `TVT` completos.
- **Métrica:** RMSE de `TVT_real − TVT_predicho` sobre todos los puntos predichos de todos los pozos, en pies.
- **Por qué esa métrica tiene sentido:** *(pendiente: escríbelo con tus palabras. Pista: el error está en pies, igual que
  el riesgo físico de salirse de la capa; RMSE castiga más los errores grandes, que son los que sacan a la broca de la zona buena.)*

## 2. Los datos

*(pendiente: conclusiones de `libretas/01-exploracion.ipynb` que cambiaron lo que hicimos: validación por pozo, tramo largo a predecir, GR faltante, parecido con el typewell, U = TVT + Z.)*

## 3. La validación

*(pendiente: libreta 02.)* Separamos por pozo completo y en cada pozo de validación escondemos el TVT desde PS,
igual que en el test de Kaggle.

| Envío | RMSE validación | RMSE público | RMSE privado |
|---|---|---|---|
| *(pendiente)* | | | |

## 4. La línea base y la ruta de mejora

*(pendiente: tabla con cada experimento de `experimentos.csv`, incluidos los que no funcionaron.)*

## 5. El modelo final

*(pendiente: qué es, hiperparámetros, cómo se eligieron, tiempo de entrenamiento.)*

## 6. El resultado

*(pendiente: puntuación pública y privada del envío final, lugar equivalente en la tabla privada, número de equipos, capturas en `leaderboard/`.)*

## 7. Qué haría con más tiempo

*(pendiente)*

## 8. Equipo y uso de IA

- **Integrante:** <TU NOMBRE>, todo el proyecto.
- **Uso de IA:** *(pendiente: describe honestamente. Ejemplo: "Usé Claude (asistente de IA) para planear el proyecto,
  investigar la competencia, proponer la estructura del repositorio y escribir un primer borrador del código de
  `src/` y las libretas, que después leí, corrí, modifiqué y expliqué con mis palabras".)*

### Ideas y código de otras personas (citas)
- Idea de predecir `U = TVT + Z` y de alinear el GR con el typewell: writeups públicas de
  [marcmaldonadolorca](https://github.com/marcmaldonadolorca/rogii-wellbore-geology-prediction) y
  [weimean](https://github.com/weimean/rogii-wellbore-geology).

## 9. Cómo reproducirlo

```bash
# 1. Entorno (necesitas uv: https://docs.astral.sh/uv/)
uv sync

# 2. Datos (necesitas aceptar las reglas en Kaggle y tener ~/.kaggle/kaggle.json)
uv run python datos/descargar.py

# 3. Libretas, en orden
uv run jupyter lab   # y corre libretas/01 ... 04
```

El envío final se genera en Kaggle con `libretas/04-envio-final.ipynb` (la competencia es de código: Kaggle corre
el notebook sin internet y produce `submission.csv`).

## Estructura

```
├── README.md            # este reporte
├── pyproject.toml       # entorno con uv (versiones fijas en uv.lock)
├── datos/descargar.py   # descarga los datos con la API de Kaggle
├── libretas/            # 01 exploración · 02 validación y línea base · 03 modelos · 04 envío final
├── src/                 # funciones reutilizables (datos, validación, modelos)
├── experimentos.csv     # bitácora: un renglón por experimento
└── leaderboard/         # capturas de la tabla y de los envíos
```
