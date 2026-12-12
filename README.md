# Enveda CASMI 2026 · Identificar moléculas a partir de espectros de masas

Proyecto final de **Reconocimiento de Patrones**. Competencia de Kaggle:
[Enveda CASMI 2026: Molecule ID from Mass Spectra](https://www.kaggle.com/competitions/enveda-CASMI26-molecule-id-mass-spectra).

- **Integrante:** Anette Cazares Suarez · usuario de Kaggle: `AnetteCS`
- **Licencia:** MIT
- **Repositorio (público):** https://github.com/Anette-C/Proyecto-Integrador--Reconocimiento-de-Patrones. Aquí está todo el código de mis libretas.
- **Notebook en Kaggle:** Kaggle bloquea hacer pública una libreta de la competencia hasta que termina; la publico el 14 de diciembre de 2026 al cierre. Mientras, la versión que envié es `libretas/04-envio-final.ipynb`.

---

## 1. El problema

Un **espectrómetro de masas** pesa una molécula (masa del *precursor*), luego la rompe y pesa sus pedazos.
La lista de pedazos con su intensidad es el **espectro**, una especie de "huella digital" de la molécula.

- **Qué se predice:** para cada molécula desconocida, una lista ordenada de hasta 25 estructuras candidatas, escritas en SMILES (una forma de escribir una molécula como texto).
- **Con qué datos:** 2,539,608 espectros de entrenamiento de 275,810 moléculas conocidas; en prueba, ~400 moléculas, cada una con uno o varios espectros.
- **Métrica:** MRR@25. Si la molécula correcta está en el lugar *k* de la lista vale 1/*k*; si no aparece en las 25, vale 0. Se promedia sobre todas las moléculas. Dos estructuras se consideran la misma si coinciden los primeros 14 caracteres de su InChIKey (Kaggle además normaliza tautómeros con RDKit).
- **Por qué esa métrica tiene sentido:** un químico revisa la lista de candidatas de arriba hacia abajo y comprueba cada una en el laboratorio. Acertar en el primer lugar le ahorra mucho más trabajo que acertar en el lugar 20, y MRR premia justo eso: el primer lugar vale 1, el segundo 0.5, el décimo 0.1.

## 2. Los datos

Resultados de `libretas/01-exploracion.ipynb`:

- `train.parquet` pesa ~3 GB, así que solo se leen las columnas necesarias.
- El test tiene 1,213 espectros de 400 moléculas: **una molécula trae varios espectros** (distintas energías de colisión y aductos). Kaggle pide una lista por molécula, así que hay que juntar la información de todos sus espectros.
- El aducto cambia el peso medido, pero si se le resta, todos los espectros de una molécula dan la misma **masa neutra**. Esa masa sirve para buscar candidatas.
- Todo el test viene de un solo instrumento (Bruker timsTOF).
- Convertí cada espectro en un vector (quitando picos de ruido y agrupando en cajitas de 0.01) y los comparé con **similitud coseno**: espectros de la misma molécula tienen mediana 0.71 y de moléculas distintas 0.00. Los espectros en modo positivo y negativo de la misma molécula no se parecen, así que solo se deben comparar espectros del mismo modo.

**Lo que cambió el plan:** hay dos pistas para identificar una molécula, su **peso** (masa neutra) y sus **picos** (coseno). Empecé con el peso como línea base (libreta 02) y después usé los picos como mejora (libreta 03).

## 3. La validación

Resultados de `libretas/02-validacion-y-linea-base.ipynb`.

Aparté la biblioteca `enveda-np-examples` de train (250 moléculas, 1,184 espectros) como si fueran moléculas desconocidas, y usé el resto de train como biblioteca de búsqueda.
Imita al test porque son **productos naturales medidos en el mismo instrumento (timsTOF)**, y tienen varios espectros por molécula (mediana 4; el test trae de 1 a 16).
Las consultas se agrupan por molécula (`inchikey14`), igual que en el test. Para comparar con la respuesta uso el `inchikey14` directo (sin la normalización de tautómeros con RDKit que hace Kaggle, por simplicidad).

**Limitación:** el 100% de las moléculas de validación también están en otras bibliotecas de train, y además son moléculas comunes (con muchos espectros). Por eso esta validación ("fácil") es optimista.

**Validación difícil** (`libretas/03-modelos.ipynb`, sección 6): para parecerse más al test, a cada respuesta le dejé máximo 2 espectros en la biblioteca y la conté como poco común. Con la línea base da MRR@25 = 0.18, mucho más cerca del público (0.091) que la fácil (0.84). Desde el envío 3 elijo los hiperparámetros con esta validación.

| Envío | Validación fácil | Validación difícil | MRR@25 público |
|---|---|---|---|
| Envío 1: ±10 ppm + más común | 0.8369 | 0.1800 | 0.091 |
| Envío 2: 25 candidatas + coseno (w = 1.5) | 0.9052 | 0.3465* | 0.118 |
| Envío 3: 200 candidatas + coseno (w = 0.1) | 0.8373* | 0.6495* | 0.133 |
| Envío 4: 200 candidatas + regresión logística | – | 0.7180** | 0.146 |
| Envío 6: + COCONUT agresivo (T = 0.7, N = 25) | – | 0.1726*** | 0.124 |
| Envío 7: + COCONUT conservador (T = 0.3, N = 5) | – | 0.1593*** | 0.154 |
| **Envío 8: + COCONUT por parecido químico, intercalado 1:1** | – | 0.2119*** | **0.164** |

\* Medidas con máximo 10 espectros por molécula y modo. \*\* Validación cruzada agrupada por molécula (5 partes). \*\*\* Estimado 0.2 × (respuesta en train) + 0.8 × (respuesta quitada de train); ver puntos 7 y 8 de la ruta de mejora.

**No es fuga de datos:** los espectros de validación nunca se buscan en sí mismos. La diferencia con el público es que la validación solo contiene moléculas que sí están en la biblioteca. En el test, si la molécula correcta no está en train, ningún método de búsqueda la puede encontrar. Haciendo la cuenta al revés (0.65 cuando la respuesta está en la biblioteca contra 0.133 en el test), probablemente solo alrededor de 1 de cada 5 moléculas del test está en train.

## 4. La línea base y la ruta de mejora

Todos los experimentos están en `experimentos.csv`.

1. **Error de la báscula:** comparando la masa neutra medida con la masa exacta de la fórmula, el error mediano es 1.5 ppm y el 95% de las moléculas está por debajo de 3.6 ppm.
2. **Línea base, las 25 moléculas de masa más cercana:** MRR@25 = **0.3722**. La correcta está entre las 25 en el 90.4% de los casos, pero solo en primer lugar en el 20.4%: hay muchas moléculas con casi el mismo peso (isómeros) y el peso no sabe cuál poner primero.
3. **Mejora, dentro de una ventana de ±X ppm poner primero las moléculas más comunes** (las que tienen más espectros en train), y rellenar con las más cercanas. Busqué el mejor X con la validación:

| Ventana | MRR@25 | Correcta en 1er lugar | Correcta dentro de 25 |
|---|---|---|---|
| masa más cercana (sin ventana) | 0.3722 | 20.4% | 90.4% |
| ±3 ppm + más común | 0.7789 | 68.8% | 98.4% |
| ±5 ppm + más común | 0.8301 | 74.8% | 99.2% |
| **±10 ppm + más común** | **0.8369** | **75.6%** | **99.2%** |
| ±20 ppm + más común | 0.8293 | 74.4% | 99.2% |

Con ±3 ppm baja porque algunas correctas quedan fuera (la báscula llega a equivocarse ~3.6 ppm); con ±20 ppm baja porque entran demasiadas moléculas que no son.

4. **Mejora con los picos** (`libretas/03-modelos.ipynb`): para cada una de las 25 candidatas busqué sus espectros en train (máximo 20 por molécula y modo) y calculé el coseno más alto contra los espectros de la molécula desconocida, solo del mismo modo (positivo o negativo). Puntaje final = coseno + w × (1 − posición/25), donde la posición es la de la lista de la línea base. Busqué el mejor w con la validación:

| Método | MRR@25 | Correcta en 1er lugar |
|---|---|---|
| línea base (±10 ppm + más común) | 0.8369 | 75.6% |
| solo coseno (w = 0) | 0.8529 | 75.6% |
| coseno + 0.5 × orden | 0.8938 | 83.2% |
| coseno + 1.0 × orden | 0.8981 | 84.4% |
| **coseno + 1.5 × orden** | **0.9052** | **86.0%** |
| coseno + 2 × orden | 0.8995 | 85.2% |
| coseno + 5 × orden | 0.8755 | 81.2% |
| coseno + 10 × orden | 0.8503 | 77.6% |

Las dos pistas se complementan: el peso y "más común" dan un buen orden inicial y los picos corrigen entre isómeros. Con w muy grande el coseno deja de contar y se regresa a la línea base. En el leaderboard público subió de 0.091 a **0.118**.

5. **Más candidatas** (`libretas/03-modelos.ipynb`, secciones 6 y 7): en la validación difícil la correcta está en las primeras 25 solo el 69.6% de las veces, pero en las primeras 200 el 99.2%: "más común" la deja fuera. Probé revisar K candidatas (25, 50, 100, 200), calcular el coseno de todas y quedarme con las 25 mejores (un k-NN sobre la biblioteca):

| K | w | Validación fácil | Validación difícil |
|---|---|---|---|
| 25 | 1.5 | 0.8880 | 0.3465 |
| 200 | 0 | 0.8199 | **0.6525** |
| 200 | 0.1 | 0.8373 | 0.6495 |
| 200 | 0.3 | 0.8423 | 0.6407 |

Con 200 candidatas la validación difícil sube de 0.18 a 0.65. Elegí K = 200 y w = 0.1 por equilibrio entre las dos validaciones. En el leaderboard subió de 0.118 a **0.133**.

6. **Aprendizaje supervisado para ordenar** (`libretas/03-modelos.ipynb`, secciones 7 a 11): en lugar de la fórmula coseno + w × orden, convertí cada par (molécula desconocida, candidata) en una fila con características y la etiqueta y = 1 si la candidata es la correcta (250 moléculas × 200 candidatas = 50,000 filas, solo 248 con y = 1). Características: `cos_max` (mejor coseno), `cos_medio` (promedio del mejor coseno de cada espectro), `picos_comunes`, `ppm` (diferencia de peso) y `log_ppm`. **No usé** "qué tan común es" ni "cuántos espectros tiene": en la validación difícil los recorté a propósito y el modelo aprendería ese truco (fuga de datos). Todo se midió con validación cruzada agrupada por molécula (`GroupKFold`, 5 partes), para que nunca se evalúe una molécula vista al entrenar.

| Modelo | Validación difícil (MRR@25) |
|---|---|
| solo `cos_max` (sin modelo) | 0.6525 |
| regresión logística, 4 características | 0.6880 |
| **regresión logística, 5 características (+ `log_ppm`), C = 1** | **0.7180** |
| árbol de decisión, profundidad 4 / 8 | 0.5716 / 0.5068 |
| random forest (300 árboles, hojas ≥ 20) | 0.7222 |
| gradient boosting | 0.6971 |
| red neuronal (16, 8), alpha = 0.0001 / 0.001 / 0.01 | 0.7178 / 0.2534 / 0.4112 |
| ensamble (promedio de rangos) logística + random forest (+ red) | 0.7035 (0.7168) |

Lo más importante fue `log_ppm`. El coeficiente más fuerte es el de `log_ppm` (negativo: mientras más lejos está el peso, menos probable), seguido de `cos_max`. Un árbol solo sobreajusta (profundidad 8 es peor que 4); random forest lo corrige. La red neuronal es inestable con tan pocos ejemplos positivos. Logística, random forest y red quedan empatados en ~0.72 (una molécula cambia el MRR ~0.002–0.004), así que el límite está en las características, no en el modelo. **Elegí la regresión logística** porque empata, es estable y se puede interpretar. En el leaderboard subió de 0.133 a **0.146**.

7. **Candidatas fuera de train con COCONUT** (`libretas/03-modelos.ipynb`, sección 12): estudiando la libreta pública de 0.532 (ver sección 6) vi que su ventaja es buscar candidatas en listas de moléculas **sin espectro**. Probé la versión sencilla con el dataset público [casmi-coconut-candidates](https://www.kaggle.com/datasets/xjoannax88/casmi-coconut-candidates) (~495 mil productos naturales con masa exacta y `n_entries`, que uso como popularidad). El 94.4% de las respuestas de validación están en COCONUT; ordenando solo por masa y popularidad da MRR@25 = 0.12.
   Regla: si el mejor coseno de mis candidatas es menor que T (probablemente la respuesta no está en train), pongo primero N candidatas de COCONUT; si no, mi lista va primero y COCONUT rellena los últimos 5 lugares. Lo medí en dos escenarios: A = la respuesta sí está en train (validación difícil) y B = quito la respuesta de train (imita la clase 2), y como estimación del test uso 0.2 × A + 0.8 × B. Sin COCONUT esa estimación da **0.1436**, casi igual al leaderboard (0.146), lo que confirma que solo ~20% del test está en train.

| Regla | A | B | 0.2A + 0.8B | Público |
|---|---|---|---|---|
| sin COCONUT (envío 4) | 0.7180 | 0.0000 | 0.1436 | 0.146 |
| T = 0.3, N = 5 (envío 7) | 0.7173 | 0.0198 | 0.1593 | **0.154** |
| T = 0.5, N = 25 | 0.6955 | 0.0372 | 0.1688 | – |
| T = 0.7, N = 25 (envío 6) | 0.5971 | 0.0665 | 0.1726 | 0.124 |
| siempre COCONUT primero, N = 25 | 0.1325 | 0.1201 | 0.1226 | – |

   **Lo que falló:** la regla agresiva (T = 0.7) era la mejor en validación pero bajó el público a 0.124. En el test muchas moléculas que sí están en train tienen coseno bajo (espectros de otro instrumento), y COCONUT les quitaba los primeros lugares; además las moléculas de validación son más populares que las del test. La regla conservadora (T = 0.3, N = 5) quedó muy cerca de su estimado y subió a **0.154**. Lección: cuando la validación no imita bien al test, conviene la opción que menos arriesga.

8. **Búsqueda de análogos con huellas químicas** (`libretas/03-modelos.ipynb`, sección 13): cuando la respuesta no está en train, mis mejores candidatas de train suelen ser moléculas **parecidas** a ella. Entonces ordené las candidatas de COCONUT (hasta 300 por masa) por su parecido con mis 3 mejores candidatas de train: calculo la huella química de cada molécula con RDKit (Morgan, radio 2, 2048 bits) y comparo con la similitud de Tanimoto (bits en común entre bits encendidos en total). Puntaje = parecido + w × popularidad. RDKit no viene en Kaggle, así que lo instalo sin internet desde el dataset público [rdkit 2026.3.3 wheel](https://www.kaggle.com/datasets/metric/rdkit-2026-3-3-wheel).
   Por sí solo, ordenar por parecido (w = 1) sube COCONUT en el escenario B de 0.1201 a 0.1670. Pero con la regla del punto 7 casi no se nota (0.1599), porque en B el mejor coseno casi nunca baja de 0.3 (en train sí hay moléculas parecidas) y COCONUT se quedaba en los últimos lugares. La solución fue **intercalar** las listas:

| Forma de juntar las listas | A | B | 0.2A + 0.8B | Público |
|---|---|---|---|---|
| regla T = 0.3, N = 5, COCONUT por parecido | 0.7177 | 0.0205 | 0.1599 | – |
| solo COCONUT por parecido | 0.4693 | 0.1670 | 0.2275 | – |
| intercalar 3 de train : 1 de COCONUT | 0.7192 | 0.0390 | 0.1751 | – |
| intercalar 2 de train : 1 de COCONUT | 0.7186 | 0.0551 | 0.1878 | – |
| **intercalar 1 de train : 1 de COCONUT (envío 8)** | 0.7106 | 0.0872 | 0.2119 | **0.164** |

   Elegí intercalar 1:1 y no "solo COCONUT" porque casi no pierde en A, que fue lo que falló en el envío 6. En el público subió de 0.154 a **0.164**. **Lo que falló en el camino:** el primer intento tronó con el test oculto y el segundo dio 0.146 porque la celda que define las funciones de RDKit estaba al final de la libreta (Kaggle corre las celdas en orden) y el `try/except` siempre usaba solo la lista de train.

**Lo que no funcionó tan bien:** las mejoras en validación se ven mucho más chicas en el público (0.65 contra 0.133), porque buscar en la biblioteca no puede encontrar moléculas que no están en train. Además, la validación fácil me hizo creer que 25 candidatas bastaban; solo con la validación difícil vi que la correcta se quedaba fuera.

## 5. El modelo final

`libretas/04-envio-final.ipynb`, que corre en Kaggle sin internet:

1. Biblioteca con **todo** train (275,809 estructuras con masa exacta calculada de su fórmula), ordenada por masa.
2. Para cada molécula del test: masa neutra = precursor − peso del aducto, mediana de sus espectros.
3. 200 candidatas: dentro de ±10 ppm, primero las más comunes; se rellena con las más cercanas.
4. Se leen los picos de esas candidatas en train (máximo 10 espectros por molécula y modo) y se calculan sus 5 características.
5. Se ordenan con la regresión logística entrenada en la libreta 03 (sección 11). El modelo son solo la media y desviación de cada característica, 5 coeficientes y el intercepto, así que se copian a la libreta 04 y no hay que volver a entrenar. Se quedan las mejores 25.
6. Candidatas de COCONUT: hasta 300 con esa masa, ordenadas por parecido químico (Tanimoto de huellas Morgan con RDKit) a mis 3 mejores candidatas de train más su popularidad, e intercaladas 1 a 1 con mi lista. Si algo falla en una molécula, se usa solo mi lista (`try/except`).
7. Revisiones de formato y `submission.csv`.

Las funciones están también en `src/funciones.py`.

## 6. El resultado

- **Mi método (libretas 01-04):** **0.164** (MRR@25), envío 8, lugar equivalente ~6,190 (11 de diciembre de 2026; la tabla muestra mi mejor envío, el 5, así que el lugar se lee donde aparecen otros con 0.164). Envío 7 (+ COCONUT conservador): 0.154, lugar equivalente ~6,300 de ~7,250. Envío 1 (solo masa): 0.091. Envío 2 (25 candidatas + coseno): 0.118. Envío 3 (200 candidatas + coseno): 0.133. Envío 4 (+ regresión logística): 0.146, lugar 6421. Envío 6 (+ COCONUT agresivo): 0.124.
- **Envío 5, libreta pública de otros autores (no es mi método):** 0.532, **lugar 853** (11 de diciembre de 2026). Es una copia **sin cambios** de la libreta pública [How to Reach Silver: CASMI26 0.532 Reproduction](https://www.kaggle.com/code/cosmorin/how-to-reach-silver-casmi26-0-532-reproduction); los autores se citan en la sección 8. La usé para el lugar en la tabla, y la estudié para entender por qué mi método se queda en 0.146 (ver abajo).
- Mis 2 envíos finales: el envío 8 (mi método) y el envío 5 (libreta pública citada).
- Capturas en `leaderboard/`.

**Por qué la libreta pública saca 0.532 y la mía 0.164:** mi modelo saca 0.72 en la validación difícil, donde la respuesta siempre está en train, y 0.146 en el test sin COCONUT; eso sugiere que solo ~20% del test está en train. La libreta pública, además de comparar espectros contra la biblioteca (como la mía), busca candidatas en listas de moléculas **sin espectro** (COCONUT, LOTUS, PubChem) y las califica con redes neuronales que **predicen la huella química (fingerprint) a partir del espectro**, más simuladores de espectros y ensambles de muchos modelos. La diferencia viene de dónde salen las candidatas, no del modelo para ordenarlas. Por eso mis puntos 7 y 8 de la ruta de mejora (COCONUT y búsqueda de análogos) son una versión sencilla de esa idea.
- Como referencia: el primer lugar tenía 0.578 y el lugar 1,807 (top 25%) tenía 0.526.

## 7. Qué haría con más tiempo

- **Mejorar la comparación de picos:** usar todos los espectros de cada candidata (no solo 10 por modo), comparar por aducto y energía de colisión, o probar otras similitudes además del coseno.
- **Buscar candidatas fuera de train:** muchas moléculas del test no están en la biblioteca. Es el límite principal del proyecto. Con COCONUT y la búsqueda de análogos subí a 0.164; el siguiente paso sería un modelo que prediga la huella química directo del espectro (como la libreta pública), para comparar con COCONUT aunque no haya candidatas parecidas en train.
- **Mejores características para el modelo:** los modelos se estancaron en ~0.72, así que lo que falta son señales nuevas: similitud por pérdidas neutras, coincidencia de aducto y energía de colisión, o la fórmula química.
- **Más datos para entrenar el modelo:** solo hubo 248 ejemplos positivos; usar más bibliotecas de train como validación daría un modelo más estable.
- Normalizar tautómeros con RDKit en la validación, para medir igual que Kaggle (RDKit ya está instalado desde la sección 13).

## 8. Equipo y uso de IA

- **Integrante:** Anette Cazares Suarez, todo el proyecto.
- **Uso de IA:** usé Claude (asistente de IA) para entender la competencia y la química básica, proponer la estructura del repositorio y el plan, y guiarme celda por celda (incluida la idea de mezclar el coseno con el orden original, la validación difícil, qué modelos supervisados probar en la libreta 03, la regla para mezclar COCONUT, los escenarios A/B y la búsqueda de análogos con huellas químicas). El código de las secciones 12-13 de la libreta 03 y de los envíos 6-8 me lo propuso la IA; yo lo pegué, lo corrí en Kaggle, revisé los resultados y elegí qué enviar. Las libretas las escribí y corrí yo en Kaggle, con explicación de cada paso. Al principio el repositorio tenía en `src/` un esqueleto de funciones generado por la IA; como mis libretas no lo usaban, lo quité y dejé en `src/funciones.py` solo las funciones que escribí en las libretas 02 y 04.

### Ideas y código de otras personas (citas)
- **Envío 5 (0.532):** libreta pública usada sin cambios. Autor de la versión usada: cosmorin, [How to Reach Silver: CASMI26 0.532 Reproduction](https://www.kaggle.com/code/cosmorin/how-to-reach-silver-casmi26-0-532-reproduction). Según la propia libreta, es una cadena de trabajos públicos: [jnliang/casmi-e160-0524-strat-keep1-6p-h1n1](https://www.kaggle.com/code/jnliang/casmi-e160-0524-strat-keep1-6p-h1n1) (0.526) → [yunlong/casmi26-v111-v524-nb12](https://www.kaggle.com/code/yunlong/casmi26-v111-v524-nb12) (0.527) → [sanpier/casmi26-lb-0-531-neural-rank-1-swap](https://www.kaggle.com/code/sanpier/casmi26-lb-0-531-neural-rank-1-swap) (0.531, con ozertuu) → [cosmorin/casmi26-0531-iter17-r225-keep1](https://www.kaggle.com/code/cosmorin/casmi26-0531-iter17-r225-keep1) (0.532), con los datasets públicos que esa libreta adjunta. Ese código no es mío y no está en este repositorio.
- **Datos externos de mis envíos 6-8:** [casmi-coconut-candidates](https://www.kaggle.com/datasets/xjoannax88/casmi-coconut-candidates) (candidatas de COCONUT, xjoannax88) y [rdkit 2026.3.3 wheel](https://www.kaggle.com/datasets/metric/rdkit-2026-3-3-wheel) (instalador de RDKit, Kaggle Competition Metrics). La idea de buscar candidatas en COCONUT la saqué de estudiar la libreta pública del envío 5.
- Idea de filtrar por masa del precursor y ordenar por similitud de espectros (búsqueda en biblioteca), y de combinar los espectros de cada molécula: repos públicos de [ibnmarzuk](https://github.com/ibnmarzuk/casmi26-molecule-id) y [Clyde0513](https://github.com/Clyde0513/CASMI-2026).

## 9. Cómo reproducirlo

Las libretas están hechas para correr en **Kaggle**, donde los datos ya están en `/kaggle/input/`:

1. En la página de la competencia: *Code → New Notebook* (los datos de la competencia ya vienen agregados).
2. *File → Import Notebook* y elige una libreta de `libretas/`. Córrelas en orden: 01, 02, 03, 04.
   Para la 03 (secciones 12-13) y la 04, agrega también con *Add Input* los datasets públicos **casmi-coconut-candidates** (xjoannax88) y **rdkit 2026.3.3 wheel** (Kaggle Competition Metrics). Las libretas encuentran solas la carpeta de cada dataset. Las celdas deben correr en orden de arriba hacia abajo (*Run All*).
3. Para el envío, con `04-envio-final.ipynb`: pon **Internet: Off**, *Save Version → Save & Run All*, y luego *Submit* desde la sección *Output*.

Para trabajar en tu computadora (opcional):

```bash
# 1. Entorno (necesitas uv: https://docs.astral.sh/uv/)
uv sync

# 2. Datos (~3 GB; necesitas aceptar las reglas en Kaggle y tener ~/.kaggle/kaggle.json)
uv run python datos/descargar.py
```

En ese caso hay que cambiar la ruta de los datos en las libretas (`CARPETA`) a `datos/raw`.

## Estructura

```
├── README.md            # este reporte
├── pyproject.toml       # entorno con uv (versiones fijas en uv.lock)
├── datos/descargar.py   # descarga los datos con la API de Kaggle
├── libretas/            # 01 exploración · 02 validación y línea base · 03 modelos (coseno, logística, árboles, red, COCONUT, análogos) · 04 envío final
├── src/funciones.py     # mis funciones de las libretas 02 y 04
├── experimentos.csv     # bitácora: un renglón por experimento
└── leaderboard/         # capturas de la tabla y de los envíos
```
