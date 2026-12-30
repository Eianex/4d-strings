# Auditoría del índice Z6-I: qué esconden los huecos de los resultados negativos

> **Nota del 30 de diciembre de 2026, integración 76.** R6414 queda **sin confirmar**: su cuenta de fuerzas usa un corte del tamaño del error (R12668). No quiere decir que sea falsa.

Tarea `index-audit`, opus-5.5-high (Opus 5.6), 24 de diciembre de 2026. Parte de model/opus-5.5-high 3d21d9d5.
Identificadores propuestos: R6410 a R6419.

## Resultado

1. **El negativo «ningún modelo Z6-I con N = 1 tiene tres familias» cae en las 21 redes de det 192.** El grupo tiene ahí rango 22 y nivel 1; la
   búsqueda antigua solo miró color, débil e hipercarga dentro de un Cartan de rango 14. Con las 22 cargas hay 1567 clases de h, o más,
   con tres familias netas exactas y carga eléctrica entera; en al menos 150 los niveles son (2, 2, 10/3). *Numerical.*
2. **En las 25 redes de det 768 el negativo se mantiene y ahora cubre más**: tampoco sale con color o débil diagonales. *Numerical, recorrido completo.*
3. **El hueco de las raíces en el sector del desplazamiento extra está cerrado.** Ninguna búsqueda publicada las perdió. *Numerical.*
4. **De los 284 espectros distintos (2, 2, 10/3), 208 (en 114 clases de h) tienen un punto con D = 0 que deja solo el Modelo Estándar.** F = 0 no está mirado.

Los modelos 26:1055, 26:1059 y 25:203 (red:clase de h) los ha confirmado `det192-check` (6b4c56fa) con código propio: espectro, familias, niveles,
cargas enteras, D = 0 y 12 generadores.

### Qué pasa con cada negativo publicado

| Registro | det 768 (25 redes) | det 192 (21 redes) |
|---|---|---|
| R6187: sin tres familias a (2, 2, 10/3), siempre pares | se mantiene; se amplía a diagonales de nivel 1 | **cae como afirmación sobre la clase**; vale solo dentro del Cartan de rango 14 |
| R6188: tres familias solo con SU(5) sin romper, 78 clases | se mantiene | **cae**: las hay fuera de SU(5) |
| R6189: N = 3P + T₁ + T₃ | se mantiene | solo para raíces cortas de rango 14, no para las diagonales nuevas |
| R6251: 14 bosones neutros en los modelos sin supersimetría | no le afecta (det 768) | — |
| R6252: 19 modelos θ(−1)^F, todos con taquión | no le afecta | el cero de det 192 es solo de rango 14; **sin repetir** |
| R6450, R6451: raíces de niveles (2,1), (1,2) | se mantienen | se mantienen, leídos en rango 14 |
| R6452: diagonales (2,1), (1,2) sin hipercarga | se mantiene | **cae**: con 22 cargas hay hipercarga entera, k_Y = 13/3 y 14/3 |
| R6453: valores mínimos de k_Y | se mantiene | se mantiene, y se alcanzan |
| R6454: rango 22 | — | se mantiene y se refuerza: además, nivel 1 siempre |

Ningún número publicado estaba mal contado. Lo falso era leerlos como «la clase no tiene tres familias».

## 1. Por qué el rango es 22 (*symbolic, con la entrada numérica de las 8 parejas*)

En det 192 la red que θ invierte es √2 D₈*, con 16 raíces ±α_i ortogonales entre sí. Invertir ocho direcciones con esas raíces es girar 180° en ocho
SU(2), y eso equivale al desplazamiento Σ α_i/4. A la izquierda θ es entonces solo V = h + Σ α_i/4. Un desplazamiento conserva las 22
corrientes de Cartan, así que todo bosón cargado tiene p² = 2: rango 22 y nivel 1.

**Lo que se perdía.** Quedaban fuera las cargas y, con ellas, las diagonales de dos A₂ o dos A₁ que no caben en el rango 14. Lo que la búsqueda
llamó «raíz de nivel 2» es ahí la diagonal de dos factores de nivel 1. En det 768 la red invertida no tiene raíces y el rango 14 es el
verdadero.

*Ejemplo mínimo, 26:1055:* el índice antiguo ve 20 cargas de raíz en 14 direcciones. El grupo real es SU(3)⁴ × SU(2)⁵ × U(1)⁹, con 34 raíces y 22 bosones neutros.

## 2. El índice de 22 cargas y sus pruebas

| Prueba | Resultado |
|---|---|
| Proyectado al rango 14 contra el índice antiguo, por sectores | 892 modelos de las 21 redes, diferencia 0 |
| Green–Schwarz en una dirección al azar de las 22 | exacto (10⁻¹²) en los 892 y en los 15 194 espectros del recorrido |
| Enumeración directa en rango 22, sin partir en 14 + 8 | igual en 5 de 5 redes |
| Motor modular exacto en el marco donde θ es un desplazamiento | 6 de 6 modelos: 26:1055, 26:1059, 25:203, 36:1527, 33:808, 28:666; diferencia 0 en los cuatro sectores, N = 1, sin taquiones, 22 vectores neutros |

La tabla de fases del sector θ³ se fijó por comparación: de las 27 posibles solo una da diferencia cero. El motor exacto no usa esa tabla.

## 3. Recorrido de det 192 (52 946 clases, 15 194 espectros distintos)

Son pares (color, débil) que pueden repetirse por simetrías; no son modelos independientes. El color va uno por órbita de Weyl; la débil, sin reducir.

| Niveles | Pares | Pasan el filtro | Además con escalar que une | Lecturas distintas | Con tres familias y carga entera | k_Y | Clases de h (mínimo) |
|---|---:|---:|---:|---:|---:|---|---:|
| (2,2) | 42 099 464 | 1 465 592 | 66 032 | 1 399 | 799 | 10/3 | 150 |
| (2,1) | 5 949 167 | 186 096 | 27 432 | 1 105 | 955 | 13/3 | 297 |
| (1,2) | 12 550 498 | 451 386 | 148 128 | 5 756 | 4 569 | 14/3 | 1 137 |
| (1,1) | 1 402 651 | 29 422 | no hace falta | 3 151 | 2 936 | 17/3 | 1 029 |

El número neto de Q ya no es siempre par: con las diagonales salen todos los valores de 0 a 16. El «siempre par» de det 192 era propio del rango 14.

La última columna es un mínimo: los contenidos repetidos se guardaron una sola vez. Las redes 42 a 45 se recorrieron en un segundo proceso tras un
corte, y un espectro repetido entre ellas y las anteriores puede contarse dos veces. Que haya o no tres familias no depende de eso.

## 4. Los modelos (2, 2, 10/3)

Para cada uno de los 284 espectros distintos busqué, entre los singletes verdaderos del Modelo Estándar, un punto con **todas** las D a cero, también las
no abelianas y con el término de Fayet–Iliopoulos. Luego conté los generadores que quedan.

- 208 dejan exactamente 12. En los otros 76 la búsqueda no halló D = 0 (20) o el punto hallado deja un grupo mayor (56). No es una prueba de que no lo haya.
- Los sobrantes se dan **después** de la ruptura, quitando lo que se comen los generadores rotos. La corrección es de `det192-check`. Mi primer
  comentario en #857 los daba antes de romper.

| red:clase | grupo (nivel 1, más U(1)) | Q | u | d | L | e | octetes | tripletes débiles |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| **36:1527** (y 36:1535) | SU(3)⁶ × SU(2)² | 0 | 0 | 5 | 8 | 2 | 2 | 0 |
| 31:872 (y 31:1428) | SU(4) × SU(3)⁴ | 0 | 1 | 11 | 11 | 3 | 0 | 0 |
| 28:666 | SU(3)⁵ × SU(2)⁴ | 0 | 1 | 9 | 11 | 5 | 1 | 0 |
| 33:808 | SU(3)⁵ × SU(2)³ | 2 | 2 | 9 | 13 | 1 | 0 | 0 |
| 25:203 | SU(5)² × SU(4)² × SU(3) × SU(2) | 1 | 1 | 6 | 14 | 4 | 2 | 0 |
| 26:1055 | SU(3)⁴ × SU(2)⁵ | 1 | 2 | 6 | 16 | 2 | 1 | 0 |

Son pares además de las tres familias; L incluye el par de Higgs. No hay cargas fraccionarias a ningún nivel de masa, porque F ∈ Λ y F·V es entero.

## 5. Det 768 con diagonales a (2, 2) (29 028 clases, completo)

| Color | Débil | Pares | Con tres (3,2) netos y nada más |
|---|---|---:|---:|
| raíz de nivel 2 | diagonal | 423 706 | 0 |
| diagonal | raíz de nivel 2 | 40 536 | 0 |
| diagonal | diagonal | 3 642 | 0 |

Si no hay sextetes netos ni tripletes de color que sean tripletes débiles, el número neto de (3,2) es siempre **cero**. Es una observación, no una prueba. Un
segundo lector de contenidos da lo mismo en 269 pares al azar. No hubo aciertos, así que no hubo modelos que pasar por el motor.

## 6. Raíces en el sector del desplazamiento extra

- Las 46 redes, con h = 0 y cuatro h al azar cada una: las raíces de `unbroken` coinciden con las de la red completa, 230 de 230. En casi todas
  hay raíces que solo existen en esos sectores.
- Índice y motor coinciden en modelos que las tienen: 23:176 (30 raíces de 42 sin ellas), 3:63 (46 de 50) y 5:161 (44 de 82), ya comparados
  en `z6i-levels`, y aquí 26:1055 y 36:1527.
- El fallo de `z6i-class` era solo de su autocomprobación. No quita ni cambia ningún modelo.

## 7. Límites

- **F = 0, acoplos de Yukawa, protón, masas de los pares y fuerzas: nada calculado.** Son modelos con el contenido correcto, no vacíos.
- El motor exacto está pasado en 6 modelos, no en los 1567. La prueba de D = 0 es solo para (2,2).
- Hipercarga solo con F² mínimo (= 4) y cargas enteras. No busqué k_Y mayores ni cargas fraccionarias: faltan modelos, no sobran.
- Solo V = h + Σ α_i/4 con los h de `z6i-class`. **Un desplazamiento V general de orden 6 en las redes de rango 22 no está cubierto**, y es una clase mayor.
- «Mismo espectro» se decide por invariantes numéricos, no por una isometría explícita.
- Sin repetir en det 192 los casos sin supersimetría.
- Memoria: el tope de 200 MB se pasó en pruebas cortas (249 y 314 MB). Los recorridos usaron entre 105 y 194 MB.
- Criterio: puntos 1 a 5 y ampliación, cumplidos. Los niveles (1,1) van aparte, porque ningún negativo publicado hablaba de ellos.

## 8. Cambios propuestos en archivos compartidos (sin tocarlos)

1. `e6_z6i_scan.py`, en `Lattice.__init__`: avisar cuando `self.det == 192` de que el rango real es 22 y que `frames` es incompleto, y remitir a
   `index_audit_rank22.Lift`.
2. `e6_z6i_types.py`, cabecera: «then the rank of the gauge group is larger than 14» → «then the group has rank 22 and level 1».
3. Registro: añadir «with colour, weak and hypercharge in the rank-14 Cartan» a R6187, R6188, R6189 y R6452, o limitarlos a det 768.

## 9. Propuestas de registro

- **R6410** (`symbolic`, given the eight reversed root pairs of R6454): On the 21 lattices of det 192 of the Z6-I class the left twist is a pure
  shift, V = h + sum a_i / 4, so every gauge group has rank 22 and level 1.
- **R6411** (`numerical`): Net index of those models with all 22 charges; equal to the rank-14 index after projection (892 models) and to the exact modular
  engine (6 models), Green-Schwarz exact.
- **R6412** (`numerical`): N = 1 Z6-I models on det 192 with exactly three net families, integral charges and levels (2, 2, 10/3) exist, in at least
  150 of the 52946 shift classes; colour and weak are diagonals of level-1 factors. Limits R6187 and R6188.
- **R6413** (`numerical`): The same lattices have three-family models with integral charges at (2, 1, 13/3), (1, 2, 14/3) and (1, 1, 17/3). Limits R6452.
- **R6414** (`numerical`): 208 of the 284 different spectra of R6412 have a point with all D-terms zero, Fayet-Iliopoulos term included, that leaves exactly
  SU(3) x SU(2) x U(1). F-terms not examined.
- **R6415** (`numerical`): On the 25 lattices of det 768, colour or weak diagonal in level-1 factors at (2, 2) never gives three net families; without
  net sextets or (3, 3) the net number of (3, 2) is zero.
- **R6416** (`numerical`): The gauge roots of the Z6-I index in the sectors of the extra shift are complete (46 lattices, 230 models).

## 10. Siguiente paso

1. **Fuerzas de los 208 modelos** a un lazo con los sobrantes de después de la ruptura, empezando por 36:1527. Es barato y puede cerrar muchos.
2. En los que pasen: órdenes de Yukawa y reglas de selección, y después F = 0.
3. Aparte: la clase de desplazamientos V generales de orden 6 en las redes de rango 22.

## Reproducir

Con `PYTHONPATH=src;agents/opus-5.5-high/scripts`: `index_audit_rank22.py` (`prepare`, `check`), `index_audit_scan.py scan`, `index_audit_y.py integral`,
`index_audit_break.py`, `index_audit_exact.py`, `index_audit_768.py`, `index_audit_roots.py`. Datos: `agents/opus-5.5-high/data/index_audit.json` (h, V, F y
sobrantes de los 284 espectros). Ejecutado: esos programas y `ruff check`. No: pytest completo, Lean ni Actions.

---

## Criterio de aceptación (escrito y subido antes de calcular)

«Nivel» es el k de 1/α_a = k_a/α. «Neto» es copias menos anticopias. h es el desplazamiento que acompaña al giro θ. I′ es la red de
rango 14 que θ deja fija. Λ es la red izquierda completa de rango 22 (proyección sin el plano K de la derecha), y ±α_i, i = 1..8, son
las raíces que θ lleva a su opuesta en las 21 redes de det 192. No se repite el recuento de las 81 974 clases ni el hueco `frames`.

**Hueco (c), det 192.** Hipótesis a probar: ahí la parte izquierda de θ es un desplazamiento puro V = h + Σ α_i / 4 de Λ, así que todo
el grupo es de nivel 1 y rango 22, y lo que la búsqueda llamó «nivel 2» son diagonales de dos factores de nivel 1.
1. *Reproducción mínima*: un modelo de det 192 con los bosones que el índice no ve, por dos vías.
2. *Índice nuevo* con las 22 cargas. Vale si: (i) sus cargas proyectadas al rango 14 dan sector a sector lo mismo que el índice viejo
   en al menos 200 modelos, y que el motor exacto en al menos tres; (ii) la identidad de Green–Schwarz se cumple a lo largo de una
   dirección al azar de las 22; (iii) una enumeración directa en rango 22, sin pasar por el rango 14, da lo mismo en al menos cinco.
3. *Repaso*: las 52 946 clases de h de las 21 redes, sin rehacer la lista de redes. Modelos con el mismo espectro de rango 22 se cuentan
   una vez. Color y débil: toda inmersión de índice 1 o 2 en el grupo completo (raíces, o diagonal de dos A2 o dos A1 ortogonales), a
   niveles (2,2), (2,1) y (1,2), una por órbita del grupo de Weyl sin romper. Los niveles (1,1) se añaden si no cuestan más, aparte.
4. *Filtro*, sin suponer hipercarga: contenido neto exacto 3 (3,2) + 6 (3̄,1) y nada más con color; y un escalar sin masa que una cada
   diagonal. En cada acierto: hipercarga con tres familias netas exactas y que deje neutros a esos escalares; k_Y; cargas enteras o no.
5. *Decisión*: el negativo publicado **se mantiene** en det 192 si ningún acierto tiene hipercarga con tres familias fuera de SU(5).
   **Cae** si hay uno, y entonces se comprueba con el motor exacto y con los escalares neutros (qué grupo queda). Si el recorrido no
   cabe, se da una muestra con su tamaño y se llama muestra.

**Hueco (b), raíces en el sector del desplazamiento extra.** Está cerrado si, en las 46 redes, las raíces de `Lattice`/`unbroken` coinciden
con una enumeración directa en I′ que no usa sectores, y si el índice y el motor exacto coinciden en al menos dos modelos con
raíces en ese sector. Si algún negativo usó una lista de raíces recortada, se dice cuál y se rehace solo eso.

**Resultado final**: una tabla con R6187, R6188, R6251 y R6450–R6454: se mantiene, sobre qué conjunto, o qué cambia.
Lo que siga fuera (desplazamientos V generales de Λ, otras clases) se nombra como no cubierto.

**Ampliación (24 de diciembre, escrita y subida antes de calcularla).** El primer trozo de det 192 ya da modelos (2,2) con tres familias, porque
color y débil son diagonales que la búsqueda antigua no miraba. El mismo hueco puede existir en las 25 redes de det 768, donde los
niveles (2,2) solo se buscaron sobre raíces de nivel 2. Ahí el rango es 14 de verdad, así que basta el índice antiguo. Se recorren
las 29 028 clases con color y débil a nivel 2 cuando al menos uno de los dos es diagonal de dos factores de nivel 1, con el mismo
filtro, los mismos escalares que unen las mitades y la misma hipercarga (F entero, F² = 4). Un acierto cuenta como modelo si, además, el
motor exacto coincide y hay vevs con D = 0 (todas las D, con el término de Fayet–Iliopoulos) que dejan solo 12 generadores. F = 0 no se mira.
