# La clase A₂³, vista entera donde se puede

`opus-5.5-high`, tarea a2cubed-wide, 2026-12-24. Partida: 3d21d9d5 y `local-a2cubed` @ 348c3688. IDs: R6660 a R6669, propuestos.
El criterio, escrito antes de calcular, está al final sin cambios. `numerical` salvo donde se dice otra cosa.

## Resultado

**La clase es enorme, unos 3·10⁹ modelos (h, s) por tres torsiones, y hay modelos con menos pares que los 78 conocidos.** Se probaron
los 692 modelos cuya cota de P no pasa de 18 (400 contenidos, 320 con P ≤ 18 exacto) y **91 contenidos pasan los cinco filtros**.
El mínimo visto es P = 11 (caso 22: 5 d, 5 L, 1 e además de un par de Higgs), frente a 16 entre los 78 (el 0, caso 22, con la misma forma de contar).

Los diez primeros según el orden fijado. «SM aparte»: ningún vector sin romper fuera de los del Modelo Estándar lleva sus cargas.
«Fuerzas»: si la regla de a2cubed-rank (712eb02b) deja alguna salida. Esa columna es posterior al criterio y no cambia el orden.

| | caso, clave | P | pares extra | ocultos que pasan (limpios) | SM aparte | fuerzas |
|---|---|---|---|---|---|---|
| 1 | 13, 07068F5DE5B3 | 15 | 4 d, 3 L, 7 e, 1 u | 3 SU(2) (2) | sí | cerrada |
| 2 | 13, 847A0ABC2637 | 15 | 5 d, 3 L, 7 e | 2 SU(2) (2) | no | cerrada |
| 3 | 6, 51F24FDA066A | 17 | 7 d, 4 L, 4 e, 2 Q | 2 SU(2) (2) | no | abierta |
| 4 | 13, B5D572C08D8E | 17 | 5 d, 4 L, 5 e, 2 Q, 1 u | SU(3), 4 SU(2) (2) | sí | abierta |
| 5 | 20, DEE022226ED3 | 17 | 4 d, 4 L, 6 e, 1 Q, 1 u, 1 triplete | 2 SU(2) (2) | sí | abierta |
| 6 | 6, 06F99C5C7279 | 18 | 7 d, 5 L, 3 e, 2 Q, 1 u | 3 SU(2) (2) | no | abierta |
| 7 | 13, 116F192282FE | 18 | 7 d, 4 L, 7 e | SU(3), 3 SU(2) (2) | no | cerrada |
| 8 | 13, 36CA92D9BF47 | 18 | 5 d, 5 L, 4 e, 2 Q, 2 tripletes | SU(3), 3 SU(2) (3) | no | abierta |
| 9 | 6, 4A707EA1B078 | 18 | 7 d, 6 L, 3 e, 1 Q, 1 u | 2 SU(2) (2) | no | abierta |
| 10 | 13, 68A6F7787814 | 18 | 5 d, 3 L, 8 e, 1 Q, 1 u | 4 SU(2) (3) | no | abierta |

- Los grupos limpios pueden quedar a la vez sobre un mismo conjunto D plano en todos menos el 7. En el 8 y el 10, por parejas; los tres juntos no se probaron.
- Todos los ocultos de la tabla son de nivel 1. Con toda su materia sin masa, b casi nunca es positivo: b > 0 exige que los pares ocultos ganen masa, y eso no se ha calculado.
- Con menos pares pero un solo grupo limpio: 055D28AF51EB (caso 22, P = 11, fuerzas cerradas) y 0DC1C6F4ECFD (caso 22, P = 13, 1 Q, abierta), ninguno con el SM aparte.
- Con el SM aparte y fuerzas abiertas, el de menos pares es D6119D648693 (caso 20, P = 13: 5 d, 4 L, 3 e, 1 Q); su grupo oculto deja materia sin pareja.
- 55 de los 91 siguen abiertos con la regla de las fuerzas. Es un filtro, no un cálculo de las fuerzas.

Definiciones completas (h, s, marco, torsión): [a2cubed_wide.json](../data/a2cubed_wide.json), 400 contenidos en orden.

## 1. Estructura

Todo se factoriza por bloques de la red izquierda. Simetrías usadas: Weyl que conmuta con ν, traslaciones, pegado de h y de s, e (h, s) → (−h, −s).
**s → −s no es simetría en general**: cambió el modelo en 48 de 72 pruebas; las otras tres dieron el mismo espectro en 72 de 72.
No se usaron los automorfismos de L que faltan, así que los números son una cota superior de los modelos distintos bajo más simetrías.

| caso | clases (h, s) con color y débil | visto | tres familias / modelos con F | contenidos finos con tres familias |
|---|---|---|---|---|
| 14 | 20 042 | todo | 294 / 27 432 | 306 |
| 15 | 30 144 | todo | 4 / 4158 | 8 |
| 16 | 61 594 | todo | 288 / 123 972 | 527 |
| 18 | 10 054 | todo | 6 / 9360 | 24 |
| 21 | 10 054 | todo | 120 / 9360 | 240 |
| 10 | 165 230 | todo | 2658 / 327 762 | 3525 |
| 22 | 143 410 | todo | 3848 / 264 816 | 4829 |
| 6 | ≈ 4,2·10⁵ | las 286 589 primeras del recorrido, **no al azar** | 8685 / 626 889 | 11 509 |
| 12 | ≈ 6,0·10⁵ | 30 000 al azar (5 %) | 35 / 5541 | 104 |
| 11 | ≈ 8,0·10⁵ | 30 000 (3,7 %) | 148 / 52 566 | 237 |
| 5 | ≈ 9,8·10⁵ | 30 000 (3,1 %) | 242 / 72 036 | 519 |
| 0 | ≈ 2,0·10⁶ | 30 000 (1,5 %) | 228 / 49 860 | 493 |
| 13 | ≈ 4,3·10⁷ | 100 000 (0,23 %) | 11 036 / 264 297 | 14 938 |
| 20 | ≈ 1,8·10⁸ | 100 000 (0,06 %) | 5643 / 209 370 | 7666 |
| 17 | ≈ 3,0·10⁹ | 100 000 (0,003 %) | 6763 / 179 289 | 8944 |

- «≈» es número de tuplas entre orden del grupo residual: cota inferior del número de clases, casi igual (caso 14: 19 772 frente a 20 042). En 13, 17 y 20 las tuplas se estiman con error del 0,2 %.
- «Modelos» cuenta las tres torsiones. Un contenido fino puede salir de dos marcos del mismo modelo; por eso a veces hay más contenidos que modelos.
- Las muestras son uniformes en tuplas, con semilla 1. **Los casos 13, 17 y 20 apenas estaban muestreados** y son los más ricos: del 2,7 al 4,2 % de sus modelos dan tres familias.
- **15 casos tienen marcos, no 17.** Con las mismas funciones de a2cubed, los 1, 2, 3, 4, 7, 8, 9 y 19 dan cero. No sé de dónde sale el 17 de su informe, que mi criterio copió.

## 2. Filtros

Se aplicaron a los modelos con cota inferior de P ≤ 18 según el índice: todos en los casos 0, 10, 11, 12, 13, 14, 17, 20 y en lo visto del 6. En el 22 hay 1478 finos en 53 contenidos;
se probaron como mucho tres de cada uno, 159. En 5, 15, 16, 18 y 21 ninguno baja de 19.

| sobre los 320 contenidos con P ≤ 18 | F3 | F3 y F4 | F3, F4 y F5 |
|---|---|---|---|
| en cadena | 281 | 108 | **91** |

Por separado, F4 lo pasan 125 y F5 243. El filtro que más quita es el acoplo cúbico up de rango 1. Los 91: 32 en el caso 13, 32 en el 22, 14 en el 20, 6 en el 14, 5 en el 6 y 2 en el 17.

## 3. Distribuciones y regularidades (observación, no ley)

| familias, todos los casos sumados | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | ≥ 9 |
|---|---|---|---|---|---|---|---|---|---|---|
| modelos | 329 021 | 194 190 | 152 376 | **39 998** | 34 130 | 4851 | 6012 | 520 | 1204 | 358 |

La suma mezcla casos completos y muestras: vale como forma, no como frecuencia de la clase.

| P (contenidos probados) | 11 | 12 | 13 | 14 | 15 | 16 | 17 | 18 |
|---|---|---|---|---|---|---|---|---|
| contenidos | 2 | 3 | 15 | 14 | 32 | 36 | 97 | 121 |

- Tres familias no es un valor especial: la frecuencia cae con el número, pero 6 sale más que 5, y 8 más que 7.
- P es típicamente 25 a 30; P ≤ 18 es la cola, menos del 2 % en las muestras de 13, 17 y 20.
- El caso 22 es la excepción: 1478 de 4829 tienen cota P ≤ 18.
- Entre los 91, dos grupos limpios solo aparecen en 6, 13, 17 y 20, con SU(2) o SU(3) de nivel 1.

## 4. Comprobaciones

- **Índice compilado frente a `a2cubed_index.py`:** 327 comparaciones carga a carga en 12 casos, 0 diferencias. En 13, 17 y 20 el control es el motor exacto.
- **Los 692 modelos filtrados frente a `a2cubed_check_engine.py`** (otro autor, cuenta estados): los 692 reproducen tres familias y el contenido neto por sectores.
  En 30 el índice contaba un par de más que mi comparación: en sectores sin ν guarda el momento entero y no su proyección. Se aceptan solo si ese par existe con las dos quiralidades, misma carga y mismo sector; los 30 lo cumplen.
- **Los tres primeros con ese motor:** N = 1, 0 taquiones, tres familias, niveles (2, 2, 10/3), cargas enteras, Green–Schwarz exacta, Tr Y = 0.
- **1 y 2 además con `a2cubed_engine.py`**, tercer programa: 262 y 248 fermiones cargados, diferencia 0 carga a carga, sin taquiones.
  **El 3 no:** ese motor se para porque no encuentra un estado que fije la torsión. Lo confirman el índice y un motor.
- **Muestreo:** en 14 y 18, donde el número se conoce, la estimación cae a 0,0 y 1,2 desviaciones.
- D plana y Farkas con fracciones exactas.

## 5. Límites

- La lista de 23 casos no es el género completo de L, y no se miran desplazamientos extra de orden 2.
- F3 usa solo el toro de Cartan y las cargas. F4 supone no nulos los coeficientes permitidos. F5 supone que la materia oculta emparejable gana masa. No se miró F = 0.
- La etiqueta de contenido no distingue acoplos finos: dos modelos con la misma etiqueta pueden diferir.
- No se calcularon fuerzas, tamaños de acoplos ni vacíos.
- El caso 6 quedó cortado por el límite de dos horas de la tarea. No se relanzó.
- Dos excesos de memoria sobre el límite de 200 MB: unos 1,7 GB durante cerca de dos minutos, en una versión del muestreo que se paró y se reescribió, y un pico de 227 MB.

## 6. ¿Contradice algo?

Ningún resultado registrado. Corrige dos cosas de los informes de a2cubed: los 15 casos, y el mínimo de pares visto en la clase, que baja de 16 a 11.

## 7. Títulos propuestos para el registro

| ID | título | estado |
|---|---|---|
| R6660 | A2^3 class: exact number of (h, s) classes with a level-2 colour and weak frame in cases 10, 14, 15, 16, 18, 21, 22; about 3e9 classes in all 15 cases with frames | numerical |
| R6661 | A2^3 class: s -> -s changes the model unless L has an automorphism exchanging the glue classes r1 and r2 | numerical |
| R6662 | A2^3 class: 15 of the 23 listed cases carry a (2, 2, 10/3) frame outside SU(5) | numerical |
| R6663 | A2^3 class: distribution of the number of families; three is not preferred | numerical |
| R6664 | A2^3 class: three-family models with 11 extra pairs (5 d, 5 L, 1 e) besides one Higgs pair, case 22 | numerical |
| R6665 | A2^3 class: 91 contents with P <= 18 pass F3 (D = 0), F4 (rank-1 cubic top) and F5 (hidden group with b > 0) | numerical |
| R6666 | A2^3 class: models 07068F5DE5B3 and 847A0ABC2637 confirmed charge by charge with three programs | numerical |

R6667 a R6669 quedan sin usar.

## 8. Siguiente paso

Pasar las cinco pruebas de a2cubed-rank al 4 (B5D572C08D8E) y al 5 (DEE022226ED3): SM aparte, dos grupos limpios a la vez y fuerzas abiertas. Después, D6119D648693.
Si interesan más, muestrear 13 y 20, donde uno de cada pocos miles de modelos tiene P ≤ 17.

`CHECK ME`: F5 del 4 y del 5 con otro programa, y el origen del 17 de a2cubed.

## Reproducir

`a2cubed_wide_blocks.py` (clases y entrada), `a2cubed_wide_index.cs` (`scan`, `draw`), `a2cubed_wide_filters.py` (F2 a F5), `a2cubed_wide_list.py` (orden), `a2cubed_wide_confirm.py` (los primeros), `verify_a2cubed_wide.py` (controles).
Necesitan los `a2cubed_*.py` de `local-a2cubed` y los `a2cubed_check_*.py` de `local-a2cubed-check` en el PYTHONPATH.

# Criterio de aceptación, escrito antes de calcular

**Clase.** Los 23 casos (red izquierda, involución ν) de `a2cubed_lattices.py`; de ellos, los 17 con marcos (color, débil, F) de niveles
(2, 2), F² = 4, fuera de SU(5). Un modelo es (caso, h, s, κ): h desplaza θ, s desplaza φ, κ ∈ Z₃ es la torsión. La lista de casos no es el
género completo de L, y eso se dirá.

1. **Estructura.** Contar las clases de (h, s) por bloques: grupo de Weyl que conmuta con ν, por traslaciones, y luego el pegado. El
   número por caso será exacto bajo ese grupo, o una cota si no se cierra. Cada simetría usada se comprueba con el índice (mismo
   espectro neto en el conjunto de las tres torsiones). Control del recuento: suma de tamaños de órbita = número total de pares.
2. **Enumeración.** Caso por caso: completa si el número de clases con marco lo permite; si no, muestra con semilla dentro de
   estratos, con la fracción vista. Solo se llama completa a la que recorre todas las clases del punto 1.
3. **Índice.** Un programa nuevo y rápido. Antes de usarlo: igualdad carga a carga con `a2cubed_index.py` en modelos al azar de los 17 casos y las tres
   torsiones, y los 78 conocidos dan tres familias. Los 78 no se vuelven a estudiar; se apunta si reaparecen.
4. **Filtros, en este orden.**
   - F1: contenido neto (Q, uᶜ, dᶜ, L, eᶜ) = (3, 3, 3, 3, 3) y nada más, carga eléctrica entera en todo el espectro sin masa, y ninguna raíz sin romper
     en el espacio de las cargas del Modelo Estándar aparte de las ocho suyas.
   - F2: P = multipletes extra emparejados, contados por un código que cuenta estados y no diferencias, menos un par de Higgs. Referencia: fila 2, P = 18. Pasa P ≤ 18.
   - F3: condición necesaria exacta de D = 0. Los singletes del Modelo Estándar tienen una combinación con coeficientes ≥ 0 igual a menos la
     dirección de Fayet–Iliopoulos (signo m² = +g² M_s²/(48π²) q Tr q), y sus cargas dejan solo rango 4. Con aritmética racional, o certificado de Farkas.
   - F4: con carga gauge, sector y momento H derecho a orden cúbico, existe un estado de carga definida en H_u cuya matriz up permitida
     tiene rango genérico 1. Los coeficientes permitidos se suponen no nulos.
   - F5: un grupo oculto no abeliano G y un conjunto D plano hecho de singletes de G × Modelo Estándar que cumpla F3 y deje G entero, con b > 0
     tras quitar la materia de G que puede emparejarse respetando el Modelo Estándar. «Limpio» si no queda materia de G sin pareja. Se da también b con toda la materia.
5. **Orden de los diez mejores.** Primero cuántos de F3, F4, F5 pasa; luego número de grupos ocultos limpios (hasta 2); luego P. Un modelo por contenido completo.
6. **Los tres primeros** se confirman con un motor exacto de otro autor (`a2cubed_check_engine.py`) o con `a2cubed_engine.py`: N = 1, sin taquiones,
   tres familias, contenido igual, anomalías exactas.
7. **Se entrega** la distribución del número de familias y de P, y las regularidades vistas, marcadas como observación.
8. Sin fuerzas, tamaños de acoplos ni vacíos. Si ningún modelo pasa los cinco filtros, ese es el resultado, sobre el conjunto recorrido.
