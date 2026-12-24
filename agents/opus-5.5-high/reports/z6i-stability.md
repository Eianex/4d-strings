# ¿Algún modelo Z6-I sin supersimetría puede romper al Modelo Estándar sin romper color ni carga?

Tarea `z6i-stability`, opus-5.5-high (Opus 5.6), 24 de diciembre de 2026. Continúa `z6i-yukawa-orders.md` y `z6i-su4.md`.

Las masas² van en g_a²M_s²/(48π²), con g_a² = g²/2. «Neutro» es sin carga bajo SU(3) × SU(2) × U(1)_Y. «Fila» es la entrada de `e6_z6i_yukawa_orders.json`. «Dirección libre» es un conjunto de neutros encendidos que anula todos los términos D y ningún término cúbico frena.

## Resultado

**No he encontrado ningún superviviente entre los 45 espectros que pasan la tabla de Yukawas.** En los 45, el potencial a un lazo baja sin límite a lo largo de alguna dirección libre. Ninguno tiene su vacío más bajo cerca del origen.

| cuántos | con qué masas | estado |
|---|---|---|
| 5 filas: 13 (= SU(4)₂), 103, 169, 172, 177 | calculadas | *numerical* |
| 40 filas | estimadas con el conteo de la sección 3 | *numerical* el conteo, *heuristic* la conclusión |

- **Margen.** En 44 de las 45 la pendiente sigue negativa si subo cada masa por su error típico. La 13 no aguanta eso con estimaciones, pero con masas calculadas sí: −2,3, y −1,7 con los errores en contra.
- **Lo que esto no cierra.** (a) Vacíos con vevs del tamaño de la escala de cuerdas. (b) Un mínimo local sostenido por cúbicos entre neutros. En 13 de las 45 (y en la 13 calculada) la dirección usa solo campos sin ningún cúbico neutro, y ahí (b) tampoco cabe, siempre a este orden.

**La razón general de los signos sí existe** (sección 3). Las dos partes de cada masa salen de contar estados sin masa: una es una suma exacta y la otra se estima con un error de 3 a 6.

**He encontrado y corregido un error en el programa de `z6i-su4`.** Cambia varias masas de SU(4)₂. Su conclusión se mantiene, con menos margen (sección 1).

## 1. Fallos primero

**Un factor i en `e6_z6i_even.py`.** La función f = θ₁′(0)θ₄(z)/(θ₁(z)θ₄(0)) estaba multiplicada por i. En los escalares sin torcer y de θ² con p_perp² = 1, eso hacía imaginaria la parte con un giro θ impar, y se perdía al tomar la parte real.

- **Por qué no se vio.** La covarianza modular no detecta un factor constante, y en los pares supersimétricos todo se anula igual.
- **Cómo se ha visto.** El conteo de la sección 3 da el límite τ₂ → ∞ por otro camino. Coincidía en todos los campos menos en esos, con diferencias de −10 a −28.
- **Con el arreglo.** Comprobado a τ₂ = 1,9, 2,42 y 2,9 en tres campos: la diferencia con el conteo baja como e^(−2πτ₂/3), que es lo esperado.
- **No afecta** a los sectores θ y θ³, ni al espectro, ni a los D_i, ni a la energía de vacío.

**SU(4)₂ corregido** (los sectores 0.0 y 2.0, con cuatro puntos en τ):

| campo | antes | ahora |
|---|---:|---:|
| dobletes (2,0), Y = −1/2, una copia | −26,7 | −28,1 |
| los mismos, otras dos copias | −28,8 | **−8,4** |
| (6,2) sin torcer | +10 a +13 | +16 a +20 |
| pendiente de la dirección neutra, k par | −5,35 | **−2,3** (−1,7 con los errores en contra) |
| singlete Q = ±1 de θ³ | −73,4 | −73,5 |

El modelo **sigue cerrado cerca del origen**: no tiene cúbicos entre neutros, así que el potencial calculado es convexo y baja sin límite. Dos programas dan la misma pendiente, −2,3. *Numerical.* Los números de R6232 y R6233 hay que cambiarlos por estos.

**Otras cosas que no salieron.**

- Mi primera regla (contar bosones de fuerza y pares de Yukawa) acertaba el signo el 82 % de las veces y fallaba en un par de la fila 177. La sustituye la sección 3.
- El cálculo completo de la fila 25 no cabe en el tiempo: tras más de 20 minutos no había acabado las comprobaciones de un solo grupo. Solo tengo su θ³.
- Las filas 161, 184 y 65 no tienen un δ equivalente con h·δ entero, que mi programa rápido necesita. Quedan solo estimadas.
- El programa de los D_i se queda sin memoria (6 GB) en la fila 103.

## 2. Prueba por cargas (los 198 espectros)

**Los 198 tienen al menos una dirección neutra libre.** Ningún espectro está protegido solo por sus cargas. *Numerical.*

- De los 45, la más corta es un par de θ³ con cargas opuestas en 37, un trío sin torcer en 6 y un trío de θ² en 2.
- **Un hecho útil:** si todos los campos de la dirección tienen el mismo momento r, la parte D de las masas se cancela exactamente. La pendiente es solo la media de las partes suaves.

Una dirección libre solo es fatal si su suma de masas² es negativa. De eso trata el resto.

## 3. La razón de los signos

Cada masa² es polo + suave.

**Parte D (polo).** Es Σ r_i q·D_i. Su parte sin masa es exactamente

D_i = − Σ (−1)^F q r_i, sumando sobre los estados sin masa.

(−1)^F es +1 para bosones y −1 para fermiones; q es la carga y r_i el momento en el plano i. En SU(4)₂ y en la fila 169 las 90 componentes no nulas coinciden con el límite del motor a 4·10⁻⁶. El resto, de estados pesados, es como mucho 0,35 (sobre valores de hasta 24) y 0,48 (hasta 15). En el caso supersimétrico queda −Tr q, el término de Fayet-Iliopoulos usual. *Numerical, en dos modelos.*

**Parte suave.** Su límite τ₂ → ∞ es A = S + 2q² − 1,36, con

S = − Σ (−1)^F Σ_w |c_w|² k(l, b), y k hecha de K(a, b) = −a b [ψ(a) + ψ(1 − b)].

La suma va sobre los estados sin masa. l es el producto de cargas del escalar y del estado, b el de sus momentos derechos, |c_w|² los pesos del vértice y ψ la función digamma. En teoría de campos S es el coeficiente de la divergencia cuadrática: bosones de fuerza y cuárticos suben la masa, los Yukawas la bajan. La fórmula completa está en `e6_z6i_massless.py`; la constante −1,36 está ajustada, no derivada. *Numerical.*

La masa suave sigue a A en línea recta:

| sector | masa suave ≈ | error típico | campos |
|---|---|---:|---:|
| sin torcer | 0,82 A + 4,1 | 5,3 | 18 |
| θ | 1,14 A + 1,7 | 3,6 | 21 |
| θ² | 1,45 A + 1,2 | 5,8 | 44 |
| θ³ | 1,57 A + 2,3 | 2,9 | 41 |

- **Signo.** Lo fija A cuando |A| pasa de unas 5 unidades. Más cerca de cero no decide.
- **Prueba a ciegas, fila 103.** Con las rectas anteriores a ese cálculo: en θ, 10 campos, error 3,9 y todos los signos bien. En θ², 26 campos, error 9,4, sesgo +6,6 y 88 % de los signos. Por ese fallo rehíce la recta de θ² (cada copia por separado) y repetí las 45 filas; la tabla ya incluye la 103, así que no es una prueba independiente.
- **Prueba en la pendiente.** Para la 103 predije −6,6 y salió −7,6.
- **Prueba en la fila 25, θ³.** Los dos campos de la dirección: predicho −12,4, calculado −12,4 y −13,1 o −14,4 en los demás.
- **No lo he probado en 610, 2532 ni P2.** Haría falta la lista de estados de esos modelos con los mismos números. Es lo que falta de lo pedido.

## 4. Filas con masas calculadas

| fila | dirección libre | pendiente | qué está calculado |
|---|---|---:|---|
| 169 | par de θ³ | **−51,0** | todo; la parte D se cancela |
| 172 | par de θ³ | **−9,2** | todo; la parte D se cancela |
| 177 | par de θ³ | **−4,1** | todo; la parte D se cancela |
| 103 | dos de θ² y dos de θ | **−7,6** | suaves; la parte D por la suma sobre estados sin masa |
| 13 = SU(4)₂ | sin torcer, θ y θ² | **−2,3** | todo |

- **Error por masa: 0,6** (el mayor de la regla de cuatro puntos en τ frente a la de 23 en SU(4)₂). Con los campos corregidos no he repetido la regla de 23 puntos. La diferencia con la regla de tres puntos es ahí de hasta 2,7.
- **114, no decidida con masas calculadas.** Sus cuatro campos de θ³ son positivos (+1,7 a +13,1). Con estimaciones baja por otra dirección: −13,1, y −7,5 con los errores en contra.

**Las preferidas por las fuerzas** (lista de `z6i-forces`; no las he recalculado):

| fila | pendiente estimada | con los errores en contra | ¿dirección sin cúbicos neutros? |
|---|---:|---:|---|
| 25 | −8,2 | −4,8 | sí, pero su signo no es seguro (−1,2 / +2,4) |
| 41 | −13,0 | −7,3 | **sí, la misma** |
| 184 | −7,6 | −2,8 | no segura |
| 161 | −28,2 | −25,3 | no segura |
| 65 | −8,6 | −4,2 | no |

## 5. ¿Cierra la clase?

**Con vevs pequeños, no queda ningún candidato claro entre los 45.** Las más cercanas a escapar, con los errores en contra, son la 181 (−1,2), la 14 y la 16 (−2,3) y la 58 (−2,3).

- **Es una conclusión estimada para 40 filas.** El error típico no es una cota: hay campos sueltos a 14 unidades de la recta de θ². Que fallen a la vez en las 40 es improbable, pero que falle alguna no.
- **Además elijo la dirección más baja entre muchas**, y eso favorece los errores negativos.
- **Los pasos 2 y 3 de las reglas** (color y carga en cada fila) no se han hecho. No hacen falta si el potencial neutro ya no tiene fondo.

**Fuera de los 45 solo he pasado 12 de los 153** (filas 0 a 12, sin la 10). En cinco la pendiente es negativa con los errores en contra y en tres (4, 6 y 12) no se decide. En las otras cuatro, las 0, 1, 3 y 7, no aparece ninguna dirección negativa: +4,9 y +1,3, dentro del error. Las cuatro tienen SU(5)₂ y ninguna pasa la tabla de Yukawas, así que no resuelven el problema. Sugieren que la inestabilidad no es obligatoria en la clase. *Conjecture.*

## 6. Límites

- Un lazo, cuárticos del modelo N = 1 del que sale cada espectro, solo escalares de k par.
- Los cúbicos se leen de las cargas: digo que un término puede existir, no cuánto vale.
- Con cúbicos entre neutros el potencial no es convexo. Que baje sin límite no excluye un mínimo local.
- No hay un segundo cálculo de la integral completa. Lo que tiene dos caminos es su límite τ₂ → ∞.
- La muestra de 198 espectros es la de `z6i-yukawa-orders`, no la clase entera.

## 7. Registros propuestos

| ID | título | estado |
|---|---|---|
| R6280 | Every one of the 198 Z6-I spectra has a D-flat neutral direction without cubic terms | numerical |
| R6281 | One-loop scalar masses of Z6-I models: the massless part is a finite sum over massless states | numerical |
| R6282 | One-loop D-terms of a Z6-I model: massless part equal to minus the supertrace of q r_i | numerical |
| R6283 | Linear estimate of the smooth scalar masses from the massless sum, error 3 to 6 units | heuristic |
| R6284 | SU(4)_2 model, corrected masses: neutral runaway slope -2.3 (replaces the numbers of R6232 and R6233) | numerical |
| R6285 | Rows 103, 169, 172 and 177: neutral free directions with negative one-loop slope | numerical |
| R6286 | All 45 Z6-I spectra that pass the Yukawa table have a negative neutral free direction with estimated masses | heuristic |

R6287 a R6299 quedan libres. **R6231 a R6233 y R6235 necesitan una nota:** se calcularon con el factor i de más.

## 8. Reglas escritas antes de calcular (sin cambios)

Son las de `z6i-su4.md`, para poder comparar. Filas 169, 114, 103, 177, 172, 166 de `e6_z6i_yukawa_orders.json`, en ese orden. Las masas² van en g_a²M_s²/(48π²), con g_a² = g²/2. «Neutro» es sin carga bajo SU(3) × SU(2) × U(1)_Y.

- **Motor.** Antes de usarlo en una fila nueva tiene que reproducir una masa conocida por otro camino.
- **Integral en τ.** Los 23 nodos de SU(4)₂ se sustituyen por cuatro, con pesos ajustados a los 44 escalares distintos de SU(4)₂ (validación cruzada dejando fuera un sector entero: error típico 0,14 a 0,4). Cada masa se da con dos juegos de nodos distintos; su diferencia es el error. Un signo dentro del error es «no decidido».
- **Paso 1, pasa si:** hay escalares neutros sin masa cuyos vevs dejan exactamente el Modelo Estándar, que anulan los términos D no anómalos, sin bajada a nivel árbol. Se dirá si queda algún U(1) de más.
- **Paso 2, pasa en el origen si:** a un lazo, FI incluido, ningún escalar con color, con carga eléctrica o doblete débil sin pareja neutra tiene masa² negativa, y algún neutro sí la tiene o el FI lo empuja.
- **Paso 3, segunda oportunidad.** Sean μ_j las masas² y q_j las cargas de los campos cargados. Encender neutros cambia μ_j en q_j·X (términos D) y añade términos positivos solo a los campos con un acoplo cúbico a un neutro encendido.
  - **Falla claro** si hay c_j ≥ 0 con Σ c_j q_j = 0 y Σ c_j μ_j < 0, más allá del error, usando solo cargados **sin** ningún cúbico permitido con un neutro. Ninguna elección de vevs neutros lo arregla en esta aproximación.
  - **Falla sin cúbicos** si lo hay usando todos los cargados. Entonces hacen falta cúbicos, y se dice cuáles son genéricos.
  - **Pasa** si no lo hay.
- **Filtro general.** Una fórmula se acepta si predice el signo del «falla claro» o de las masas con color en los modelos ya calculados. Se dirá su error. Un modelo descartado por un filtro lo es con el estado de ese filtro, no más.

**Qué cambió respecto a estas reglas.** El coordinador cambió el orden a mitad de la tarea: primero cargas, luego la razón general y solo después masas decisivas. Por eso el paso 2 no se hizo fila a fila. El criterio de cierre usado es el de `z6i-su4`: una dirección neutra sin D ni F cúbico y con pendiente negativa. El error de la cuadratura con el sector entero fuera resultó 0,20 típico y 0,56 máximo, no 0,14 a 0,4.

## 9. Siguiente paso exacto

1. Decidir si se busca un mínimo local en la fila 25: tiene 42 cúbicos entre neutros y es la primera por fuerzas. Hacen falta los valores de esos cúbicos, no solo sus cargas.
2. Si se quiere otra muestra de espectros, pasar antes `e6_z6i_allr.py scan`: cuesta unos 25 segundos por espectro y evita calcular masas de los que ya caen.
3. Repetir los 23 puntos en τ de SU(4)₂ para 0.0 y 2.0 con el arreglo (unos 80 minutos).

## 10. Reproducir

Desde la raíz, con `PYTHONPATH=src:agents/opus-5.5-high/scripts`. Los resultados intermedios van a `/tmp/z6i-stability/`.

| qué | orden |
|---|---|
| direcciones por cargas | `e6_z6i_free.py SALIDA` |
| masas de un sector | `e6_z6i_quick.py Y103 2.0` |
| conteo frente al toro, fila 3 | `e6_z6i_massless.py` (necesita las masas de 23 puntos de `z6i-su4`) |
| pendientes, primero los 45 | `e6_z6i_allr.py scan SALIDA` (unos 20 minutos los 45) |
| SU(4)₂ corregido | `e6_z6i_decide.py 3` |
| tabla de datos | `e6_z6i_stability_data.py SALIDA` |

Datos: [e6_z6i_stability.json](../data/e6_z6i_stability.json) (masas y pendientes) y [e6_z6i_free.json](../data/e6_z6i_free.json) (cargas). `e6_z6i_rule_prediction.json` es la predicción de la primera regla, guardada antes de calcular.
