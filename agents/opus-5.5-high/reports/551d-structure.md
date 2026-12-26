# 551D40AD725A, carácter 39: qué predice la estructura, sin sorteos

**Corrección, 26 de diciembre de 2026** (`551d-rsym.md`, R7900): los dos soportes con simetría R del punto 4 (semillas 243 y 320) no son vacíos: W = 0 pero F ≠ 0.
Además, el cono D de este informe usa solo las 14 cargas U(1), sin el término D de la raíz oculta: las listas «con cono D» son cotas superiores.

Tarea `551d-structure`, `opus-5.5-high` (Fable 5.2), 25 y 26 de diciembre de 2026. IDs propuestos R7670 a R7679 (solo propuestas). Sin PR.
Los criterios se subieron antes de calcular (commit b9b65312) y están al final sin cambios. Las desviaciones están en la sección 8.

## 0. Resultado, primero lo que corrige trabajo anterior

1. **El punto de grado 7 «confirmado por dos códigos» no es un cero del W de la cuerda: lo era del W sorteado.** He calculado los diez
   coeficientes de grado 5 de este contenido (no estaban). Nueve son distintos de cero. El décimo, el de
   (0,5)(56,0)(69,0)(123,0)(131,0), sale **0,0006 ± 0,0012** (su compañero de control 2,806 ± 0,001). Con ese valor la ecuación F del
   campo apagado (0,5) tiene un solo término hasta grado 7, (69,0)(112,0), con coeficiente exacto −1: obliga a apagar (112,0) o (69,0).
   El punto guardado la equilibraba con un coeficiente sorteado 0,467 − 1,295i. *Numérico; el cero no está demostrado exacto.*
2. **Ningún subconjunto de los seis monomios fuerza la pérdida de rango de Q o de d.** La pérdida de `551d-climb` no viene de las 12
   ecuaciones de un término solas. Lo que sí hacen: el monomio A obliga a apagar uno de sus ocho campos, y cuatro de ellos son los únicos
   que dan masa al triplete W3 y al octete. Hay un arreglo que conserva todas las parejas (apagar (54,0), (57,0), (64,0), (113,0)), pero
   deja dos ecuaciones que piden el mismo cociente con coeficientes distintos (calculados: compatible con cero contra 3,52) y no tiene solución.
3. **El monomio B tiene coeficiente de cuerda cero** por la regla de sumas de niveles (cuatro campos de giro). A, C, D, E, F no son cero
   por ninguna regla que tengamos; su valor es desconocido (ocho puntos, fuera de alcance).
4. **La obstrucción es del soporte, no del corte, en este sentido:** ninguno de los 22 arreglos mínimos con cono D pasa la prueba de
   toro a grado 10 (12 la pasan a grado 8, 2 a grado 9). No es una obstrucción a todo orden del contenido: buscando soportes que
   conservan una simetría R exacta salen 138 con cono D, y 2 de ellos admiten masa para todas las parejas a algún orden, pero solo con
   términos de más de 8 vevs.
5. **Los 38 vevs no dejan ninguna simetría salvo la paridad de materia.** Nada protege por simetría exacta las masas pequeñas. Tampoco
   hay simetría aproximada: los 27 campos con |vev| > 0,01 ya generan la misma red de etiquetas (índice 1). Las jerarquías son de
   orden (número de vevs) y de tamaño de ocho vevs muy pequeños, que son elegidos.
6. **Predicción estructural nueva:** sin los siete vevs menores que 10⁻⁴ el término μ y la masa del quark down son cero con todos los
   términos de la tabla (hasta grado 10). A grado 7 los dos dependen de un solo campo, (64,0), de |vev| 8,2·10⁻⁵. Que μ salga 2,7·10⁻⁸
   y el down casi sin masa es la misma causa.

Veredicto: no hay veredicto nuevo de candidato. El contenido sigue **abierto**. Cae la frase «cero de grado 7 confirmado» como cero de
la teoría: es un cero del W sorteado. El paso siguiente está en la sección 9.

## 1. El conjunto decisivo (R7670)

`structure_551d.py decisive`, datos en `data/structure_551d_decisive.json` y `data/structure_551d_decisive_zeros.json` (este sin los
monomios que la regla de ceros anula).

- Reproducido `551d-climb`: monomios enteros encendidos 0, 2, 16, 31 a grado 7, 8, 9, 10; 12 ecuaciones de un término a grado 8, de seis
  monomios. A = (3,0)(35,1)(48,0)(61,1)(64,0)(111,0)(113,0)(123,0), entero encendido; B = (35,1)²(48,0)²(57,0)²(73,0)², entero
  encendido; C, D, E, F lineales en los campos apagados (4,2), (92,2), (23,4), (115,2), y los cuatro contienen (69,0).
- Rangos genéricos de las parejas sobre los 38 campos (cota por emparejamiento = rango con números, 3 semillas): Q 1, d impar 2, d par
  6, Higgs 4, L 2, e 2, W3 1, octete 1. Campos críticos con los términos de hasta 8 vevs: Q (56,0); e (2,0); W3 y octete (3,0), (35,1),
  (48,0), (111,0); ninguno para d.
- Tabla por subconjunto (tomado como no nulo; el resto cero), con hasta 3 campos apagados: para **todos** hay arreglos con cono D que
  conservan Q y d. «Fuerza la pérdida de Q o d»: ninguno. *Numérico.*
- Si se pide conservar todas las parejas con hasta 3 campos apagados, los subconjuntos mínimos que lo impiden son {A, B} y {A, F}
  (y {A, C, E}, {A, D, E}). Como B es cero (sección 2), queda {A, F}. A está en todos: **A es el monomio decisivo**, porque comparte
  cuatro campos con la única masa de W3 y del octete, (3,0)(35,1)(48,0)(111,0).
- Con los seis no nulos y hasta 4 apagados: 62 arreglos mínimos, 21 con cono D y rango 14, 18 conservan Q y d, **uno** conserva todo:
  K* = apagar (54,0), (57,0), (64,0), (113,0). Sin B: 78, 22, 18 y el mismo uno.
- **Prueba de toro** (argumento propio, en el docstring de `torus`: tras dividir cada ecuación por uno de sus términos, un conjunto de
  ecuaciones cuyos exponentes generan menos dimensiones que ecuaciones no tiene solución con todos los campos del soporte distintos de
  cero y coeficientes genéricos término a término; incluye las identidades de la raíz oculta). Es condición necesaria: fallar es
  obstrucción, pasar no prueba nada. Los 38: pasa a grado 7 (13 ecuaciones, 13 direcciones, 11 libres), falla a 8 (18 contra 13 sin B;
  19 contra 14 con B), a 9 (27 contra 24; 29 con B) y a 10 (37 contra 24). K* falla ya a grado 8 (13 contra 12): las ecuaciones de (0,5) y de
  (1,0) son (69,0)·[a₁(112,0) + a₂(56,0)(123,0)(131,0)] y (70,1)·[b₁(112,0) + b₂(56,0)(123,0)(131,0)]. De los 22 arreglos con cono D,
  12 pasan a grado 8, 2 a grado 9 y **ninguno a grado 10**. *Numérico más argumento escrito, no formalizado.*

## 2. Los coeficientes (R7672, R7673)

`coeffs`, `zeros`, `structure_551d_five_list.py`, `exact_higher_b565.py five`, `structure_551d_five_high.py`.

| monomio | campos de giro | atado por la raíz oculta | regla de ceros | veredicto |
|---|---|---|---|---|
| A | 2 | no | no es cero por la regla de imágenes | desconocido |
| B | 4 | no | **cero por las sumas de niveles** | cero exacto (regla) |
| C, D, E, F | 4 | sí, cada uno a un compañero | no es cero | desconocido |

- Simetría W → −W: no existe en este contenido (R7612, citado). Las reglas S, H, P no dan holgura: los seis están permitidos.
- Control de la regla sobre los 651 cuárticos exactos del contenido: **0 ceros falsos**; 21 ceros acertados; 42 ceros exactos que la
  regla no ve (la regla es cota inferior de los ceros).
- Regla aplicada a todo W de grado 5 a 9 (1045 monomios): **76 ceros** (0, 5, 6, 20, 45 por grado). Los compañeros por la raíz oculta
  de un cero son cero también (0 fallos). De los 14 monomios enteros encendidos de grado 9 es cero uno,
  (33,1)(35,1)²(48,0)(57,0)²(73,0)(91,0)(94,0). Grado 10 (2780) no barrido.
- El correlador de A (ocho puntos, dos campos de giro) y los de C a F (cuatro de giro) están fuera de alcance: la maquinaria Monte
  Carlo llega a cinco y seis puntos con 0 o 2 campos de giro.
- **Grado 5, calculados** (μ en las unidades de `exact_higher`, error 0,005 a 0,009): (1,0)(56,0)(70,1)(123,0)(131,0) 2,809;
  (2,0)(20,0)(33,1)(60,0)(80,0) 3,970; (2,0)(28,1)(48,0)(73,0)(80,0) −1,447; (3,0)(28,1)(48,0)(72,0)(80,0) 2,528;
  (20,0)(35,1)(79,0)(90,0)(112,0) 3,969; (23,1)(27,2)(54,0)(56,0)(111,0) −3,543; (23,2)(35,1)(79,0)(90,0)(101,1) 3,976;
  (23,4)(35,1)(79,0)(90,0)(101,0) −3,976 (los dos últimos atados por la raíz, como debe); (70,1)(79,0)(123,0)(124,0)(131,0) −5,611;
  y (0,5)(56,0)(69,0)(123,0)(131,0) **−0,002 ± 0,007**, con 4 × 2·10⁷ muestras **0,0006 ± 0,0012**. Es una sola integral maestra con
  peso −0,943: la integral es cero dentro del error. Ninguna regla nuestra lo explica. *Numérico; «cero exacto» sería conjetura.*
- Consecuencia 1: a₂/a₁ compatible con cero (0,0025 con el primer cálculo) y b₂/b₁ = 3,52 (cúbicos exactos a₁ = −1, b₁ = +1): las dos ecuaciones de K* no están atadas, K* no
  tiene solución.
- Consecuencia 2 (`computed`, `data/structure_551d_computed.json`): quitando ese monomio, los 38 campos fallan la prueba de toro ya a
  grado 5, 6 y 7 (una ecuación de un término, la de (0,5)). Apagando un solo campo, solo (112,0) (cono D sí, ninguna pareja perdida
  hasta 8 vevs) o (69,0) (sin cono D) la arreglan a grado 7; a grado 8 no la arregla ninguno.

## 3. Soporte truncado contra todos los órdenes (R7675, R7676)

`orders`, `rsym`; `data/structure_551d_orders.json`, `data/structure_551d_rsym.json`.

- **Hipótesis del teorema C de R7584 aquí.** Grupo sobre los 62 campos: toro de rango 13 por un SU(2) (una raíz), 46 singletes y 8
  dobletes de ese único factor: **se cumple**. Reglas diagonales: G, S y H módulo 6 son caracteres; la regla P también lo es en este
  contenido (los 560 invariantes gauge que quita hasta grado 7 los quita igual su versión de red). **H1 no se cumple del todo:** la
  condición m ≥ 0 de la regla H quita un invariante en cada grado 3, 4, 6 y 7, la regla I uno a grado 7, y la regla de ceros 76 más.
  «Coeficientes genéricos» tampoco: hay ceros calculados. El teorema no se aplica tal cual; su conclusión (todo monomio de W apagado)
  la compruebo directamente.
- Cuasi-homogeneidad (pesos con Σ w·n = 1): existe hasta grado 6, no desde grado 7 (residuo 0,44).
- Los 38 campos: no hay funcional positivo; el primer monomio de tipo W entero encendido por G, S, H, P es de grado 8 (A). La
  obstrucción de los 38 es por tanto **del soporte desde grado 8**, y con el coeficiente calculado desde grado 5.
- **Soportes con simetría R exacta** (la etiqueta de W fuera de la red de etiquetas de los campos encendidos, aritmética entera exacta;
  entonces ningún monomio de W está entero encendido a ningún orden). Cierre voraz sobre 335 órdenes fijos: 300 soportes máximos
  distintos, lista **no completa**. 138 tienen cono D y rango 14. De ellos, por la cota de emparejamiento a todo orden: **2 conservan
  todas las parejas y 5 las de quarks; ninguno las conserva con términos de hasta 8 vevs** (pierden d con los términos de la tabla).
  A los cinco que conservan los quarks les quedan de 3 a 19 ecuaciones F de campos apagados sin resolver. *Numérico, enumeración incompleta.*
- Sentido de «a todo orden»: el (b) de R7584 (todos los cortes a la vez) para los monomios enteros encendidos; las ecuaciones de los
  campos apagados no se han resuelto en ningún soporte nuevo. No se demuestra ni existencia ni ausencia de un vacío a todo orden.

## 4. Simetría residual y texturas (R7674, R7677, R7678)

`residual`, `approx`, `textures`; `data/structure_551d_residual.json`, `_approx.json`, `_textures.json`.

- **Grupo residual exacto: solo la paridad de materia.** En cada tipo de campo las clases bajo la red de los 38 vevs son las dos de la
  paridad. Control: el programa entero no rechaza ninguno de los 90 monomios de W de grado ≤ 6. Los 24 campos pares apagados admiten
  todos un término lineal (el más corto con 2 a 12 vevs). *Simbólico (enteros exactos) para G, S, H, P.*
- **Tres niveles de cero** (entradas prohibidas por paridad / permitidas pero ausentes de la tabla / en la tabla): MQ 3/0/1; Md 42/4/42;
  Me 0/4/6; ML 28/5/21; yu 12/11/25; yd 20/24/36; ye 0/58/42; yn 0/803/517; MN 0/1480/731. Ninguna entrada está prohibida por
  holomorfía. Para toda entrada de la tabla el orden mínimo por G, S, H, P coincide con el de la tabla (dos excepciones en MN); las
  ausentes aparecen con 8 a 17 vevs: son «cero hasta el orden de la tabla», no cero exacto.
- **Simetrías aproximadas: ninguna.** Con |vev| > 10⁻⁴, 10⁻³, 10⁻² quedan 31, 30, 27 campos y la red de etiquetas es la misma que con
  los 38 (índice 1, rango igual). Con |vev| > 0,1 (20 campos) se pierde un rango: una U(1), que deja sin masa Q, 4 d y 2 L.
- **Lo que protege cada masa pequeña es el orden y ocho vevs pequeños**, (60,0) 1,4·10⁻⁶, (79,0) 1,1·10⁻⁵, (59,2) 2,4·10⁻⁵, (9,0),
  (64,0), (70,1), (87,1), (113,0) de 7·10⁻⁵ a 1,1·10⁻⁴. Rangos genéricos (vevs de orden uno al azar como control, 3 semillas iguales):

| | corte 7 (consistente) | corte 8 a 10 (tendencia) | sin los vevs < 10⁻⁴, corte 10 |
|---|---|---|---|
| rango yu | 3 | 3 | 3 |
| rango yd | 3 | 3 | **2** (down sin masa) |
| rango ye | 2 (electrón sin masa) | 3 | 3 |
| μ | ≠ 0 (entra a corte 7) | ≠ 0 | **0** |
| parejas sin masa | 0 | 0 | 0 |
| N sin masa (de 60) | 2 | 0 | 0 |

  Apagando solo (64,0): a corte 7 rango yd 2, rango ye 1 y μ = 0. Ningún otro campo pequeño solo cambia nada.
- **Respuesta por partícula.** Electrón: *orden* (sin masa hasta corte 7, entra a corte 8; ninguna simetría). Muón: *orden* (rango 2
  desde corte 7; segundo valor 10⁻¹⁴ a corte 7 y 9·10⁻⁶ a corte 8). Down: *orden y el vev de (64,0)* a corte 7 (5·10⁻¹⁰), 6·10⁻⁶ a
  corte 8. Neutrinos: nada los prohíbe; la matriz de Majorana de los 60 estados impares tiene rango 32, 52, 56, 58, 58, 60 con hasta
  1 a 6 vevs; los dos últimos estados (en (27,0), (59,0), (76,0), (95,0)) toman masa con 6 vevs; yn tiene 6 entradas sin vev.
- **Texturas con módulos unidad** (coeficiente exacto donde se conoce, módulo 1 y tres fases de control en el resto; vevs del punto).
  A corte 7 reproducen las medianas publicadas, luego esas medianas eran estructura y no sorteo: yu (0,891; ~6·10⁻⁴; 1,52·10⁻⁷),
  yd (0,0101; ~3·10⁻³; ~5·10⁻¹⁰), ye (1,22·10⁻³; ~10⁻¹⁴; ~10⁻²⁶), μ 2,7·10⁻⁸. Tendencia a corte 8: yu (0,891; 10⁻³; 1,3·10⁻⁵),
  yd (0,013; 2,9·10⁻³; 5,7·10⁻⁶), ye (8,45·10⁻³; 8,84·10⁻⁶; 7,33·10⁻⁷, igual en las tres fases: lo domina un solo término).
- Entradas dominantes con coeficiente exacto: yu 0,891 sin vev (el top, peso 1,000) y 0,549·(73,0), 0,287·(90,0); yd 0,794 sin vev;
  ye (54,0); MQ (56,0); Me (2,0), (3,0), (79,0); ML (91,0), (48,0); MW3 = Moctete ∝ (3,0)(35,1)(48,0)(111,0), 2,4·10⁻³.
  Número de entradas por vevs mínimos en el JSON.

## 5. La página: predicho, elegido, desconocido

**Predicho (sin ningún número al azar)**

| qué | estado | lo haría caer |
|---|---|---|
| y_top = 0,891, cúbico exacto, el estado ligero es el del cúbico | simbólico | otro soporte que mezcle Q o u |
| B = 0; 76 de 1045 monomios de W de grado 5 a 9 son cero | simbólico (regla), control 0 falsos | un fallo de la regla de niveles |
| solo sobrevive la paridad de materia; ninguna simetría aproximada | simbólico (enteros) | reglas N o I como simetría nueva |
| W3 y octete: masa solo por (3,0)(35,1)(48,0)(111,0); Q solo por (56,0) | numérico (hasta 8 vevs) | términos de más de 8 vevs |
| A obliga a apagar uno de sus 8 campos si su coeficiente no es cero | simbólico dado el coeficiente | coeficiente de A cero |
| electrón sin masa hasta corte 7; down y μ nulos sin los vevs < 10⁻⁴ | numérico (rangos genéricos) | términos de grado > 10 |
| la ecuación de (0,5) apaga (112,0) o (69,0) hasta grado 7 | numérico (coeficiente 0,0006 ± 0,0012) | más estadística con valor ≠ 0 |
| ningún arreglo mínimo con cono D pasa la prueba de toro a grado 10 | numérico + argumento propio | arreglos de más de 4 campos |

**Elegido:** carácter 39 y paridad; el soporte de 38 campos; los módulos de los vevs del punto (entre ellos los ocho pequeños que
hacen las jerarquías); el sorteo de W de grado ≥ 5 (semilla 1) con el que se halló el punto; Kähler canónico. Cocientes como
charm/top o strange/bottom dependen de estos módulos: reproducidos por estructura dados los vevs, no predichos.

**Desconocido:** los coeficientes de A, C, D, E, F y de todo grado ≥ 6; si el coeficiente de grado 5 nulo es exacto y por qué; si
algún soporte con simetría R resuelve sus ecuaciones F; grado 10 de la regla de ceros; convergencia de la serie; Kähler.

## 6. Estado de cada afirmación

Simbólico: residual = paridad; P es carácter (560 de 560); regla de ceros sobre la tabla; control de 651 cuárticos. Numérico: todos los
rangos (cota = números, 3 semillas), tablas de arreglos, prueba de toro, coeficientes de grado 5, texturas, soportes con simetría R.
Heurístico: «la obstrucción es del soporte» más allá de grado 10. Conjetura: el coeficiente de (0,5)(56,0)(69,0)(123,0)(131,0) es cero
exacto. Literatura: nada nuevo abierto en esta tarea.

## 7. Límites

Un código y un autor. La prueba de toro es un argumento propio no formalizado y supone coeficientes genéricos término a término, que
aquí no lo son del todo. Arreglos solo de apagar, hasta 4 campos. La búsqueda de soportes con simetría R no es completa y usa G, S, H,
P (no N ni I). «A todo orden» en las tablas de entradas es «con exponentes hasta 40». Los rangos «a todo orden» son cotas de
emparejamiento. Los órdenes por encima del corte 7 son tendencia. Monte Carlo: un método, sin segunda implementación.
Ningún archivo intermedio propio pasa de 15 MB; no se borró nada.

## 8. Desviaciones de los criterios

- §3(c, d): la enumeración de subsoportes con funcional positivo quedó en los 200 primeros (ninguno con cono D) y la sustituí por la
  búsqueda de simetría R exacta (`rsym`), porque el funcional positivo es solo suficiente una vez visto que P es un carácter.
- §4(a): en vez de la forma normal de Smith, pertenencia a la red con programa entero (`residual`) y con escalonado entero exacto
  (`rsym`, `approx`).
- §4(d): la estimación tropical la sustituí por el control de módulos unidad con tres fases.
- §2(vi): calculé los coeficientes de grado 5 (no previsto) y añadí las variantes `ZEROS` y `computed`.
- Un error de proceso: al matar por PID una cadena en espera quedó su proceso hijo unos minutos junto a otro mío (dos procesos a la
  vez). Lo maté por PID y borré su salida; no entra en ningún resultado.

## 9. Títulos propuestos para el registro y paso siguiente

- R7670 `551D40AD725A char 39: no subset of the six degree-8 single-term monomials forces loss of Q or d rank; monomial A is decisive for W3 and octet` (numerical)
- R7671 `Torus test: the 38-field support passes at degree 7 and fails at 8, 9, 10; no D-flat minimal clean set passes at degree 10` (numerical, own argument)
- R7672 `Monomial B of 551D40AD725A vanishes by the level-sum zero rule; 76 of 1045 W monomials of degree 5 to 9 vanish` (symbolic)
- R7673 `Degree-5 W coefficients of 551D40AD725A: nine non-zero, one zero within 0.0006 +- 0.0012; the degree-7 point is a zero of the drawn W only` (numerical)
- R7674 `The 38 vevs of the degree-7 point leave only matter parity; no approximate symmetry above |vev| 0.01; rule P is a character here` (symbolic)
- R7675 `Hypotheses of theorem C of R7584 on 551D40AD725A: group shape holds, H1 and genericity fail` (symbolic)
- R7676 `Maximal supports with an exact R symmetry: 2 of 138 D-flat ones allow all pair masses, none below 9 vevs (incomplete list)` (numerical)
- R7677 `Textures at the degree-7 point are structural: unit-modulus controls reproduce the medians; mu and the down mass vanish without the vevs below 1e-4` (numerical)
- R7678 `Majorana matrix of the 60 odd states: generic rank 60 from 6 vevs; nothing forbids neutrino masses` (numerical)
- R7679 libre.

**Paso siguiente exacto.** Rehacer el descenso de grado 7 con W real hasta grado 5 (los diez coeficientes de
`data/structure_551d_degree5.json`, el nulo puesto a cero) y con los 76 ceros fuera, partiendo del punto guardado con (112,0) apagado:
`ZEROS=zeros5.json` y `chosen_551d_descent.py` sobre ese soporte de 37. Si hay cero de grado 7, repetir `decisive` y `approx` sobre él.
Aparte, 10⁸ muestras más del coeficiente nulo (`structure_551d_five_high.py`) y buscar la razón del cero.

## 10. Cómo se reproduce

```
export OPENBLAS_NUM_THREADS=1 PYTHONPATH=src:agents/opus-5.5-high/scripts; cd agents/opus-5.5-high/scripts
python chosen_551d_couplings.py fields FIELDS.pkl          # X.pkl: la tabla de 551d-climb (cabecera de structure_551d.py)
python structure_551d.py decisive X.pkl decisive.json ; python structure_551d.py residual X.pkl residual.json
python structure_551d.py textures X.pkl textures.json ; python structure_551d.py orders X.pkl orders.json
python structure_551d.py coeffs X.pkl FIELDS.pkl coeffs.json ; python structure_551d.py zeros X.pkl FIELDS.pkl zeros.json 9
python structure_551d_five_list.py X.pkl FIELDS.pkl five_list.json ; python exact_higher_b565.py five FIELDS.pkl five_list.json five.json 600
python structure_551d_five_high.py FIELDS.pkl five_list.json five_high.json
ZEROS=zeros.json python structure_551d.py decisive X.pkl decisive_zeros.json
python structure_551d_zeros5.py X.pkl zeros.json zeros5.json ; ZEROS=zeros5.json python structure_551d.py computed X.pkl computed.json
python structure_551d.py rsym X.pkl rsym.json 300 1000 ; python structure_551d.py approx X.pkl approx.json
```

---

## Criterios fijados antes de calcular

**Leído antes de escribirlos (abierto, no de memoria).** `reports/551d-climb.md` (rama `opus-5.5-high/551d-climb` @ 5832ea6a) y su guion
`climb_551d.py`; `reports/551d-chosen.md`; `reports/exact-higher.md`; `reports/rotation-conjecture.md` (teoremas A, B, C y sus
hipótesis); las entradas R7584, R7610, R7615, R7620, R7718, R7743 del registro; los guiones `a2cubed_51_check_rules.py` (reglas G, S, H,
P, N, I), `b565_walk.py` (tabla y física), `chosen_551d_solve.py`, `chosen_551d_descent.py`, `chosen_551d_couplings.py`,
`b565_descent_zeros.py`, `twist_phase_zeros.py` (cabecera), `e16b_couplings_zeros.py` (clase `Closure`); el tablón #857.
Hasta aquí solo se ha mirado la forma de la tabla (nombres y tamaños de los tensores). No se ha lanzado ningún cálculo de la tarea.

**Objeto.** Contenido 551D40AD725A, carácter 39, punto «seed 1 start 1 | joint descent» de `data/chosen_551d_cert_degree7_best.json.gz`
(38 de 62 campos encendidos; el cero de grado 7 confirmado por los dos códigos). Tabla: la de `551d-climb`
(`b565_walk.py table data/chosen_551d_class.json 0 T.pkl 10 8 7 6 7` con `RULE_I=exact`, más `climb_551d.py exact`), copiada de
`/tmp/551d-climb/X10k7.pkl`; se comprueba que sus cuentas de W son 16, 13, 10, 51, 107, 269, 608, 2780.

**Sorteos.** Ninguno nuevo como resultado. Solo «controles»: rangos genéricos calculados con números al azar (3 semillas, tienen que
coincidir entre sí y no pasar de la cota sin sorteo, que es el emparejamiento máximo de la matriz de entradas permitidas). Todo lo que
se llame predicción tiene que salir de: qué monomios existen, qué coeficientes son exactos, las cargas de los campos y los módulos de
los vevs del punto. Sin paseos ni descensos.

### 1. El conjunto decisivo

(a) Se vuelven a obtener las 12 ecuaciones de un solo término de grado 8 y sus 6 monomios (A, B y los cuatro lineales en un campo apagado);
tienen que coincidir con `551d-climb`. (b) «Campo crítico de un tipo de pareja» = campo encendido cuyo apagado baja el rango genérico de
la matriz de masas de ese tipo (Q, d impar, d par, L, e, octeto, W3), con términos de hasta 6 vevs (orden consistente a grado 8) y
también con todos los de la tabla (8 vevs). (c) Para cada subconjunto T de los 6 monomios («activos»: coeficiente no nulo; los demás se
suponen cero): todos los conjuntos mínimos de campos apagados (solo apagar, tamaño ≤ 4, por profundización iterativa como en
`climb_551d.obstruct`) tras los cuales no queda ecuación de un término a grado 8. Para cada uno: rangos genéricos de Q y d, y la prueba
D de cono (el vector de Fayet-Iliopoulos en el cono de las cargas de los campos que quedan, rango 14). **«T fuerza la pérdida»** si todos
sus arreglos mínimos (y todos los de tamaño ≤ 4) pierden rango en Q o en d, o no pasan el cono. **Conjunto decisivo mínimo** = el T más
pequeño que fuerza la pérdida; si hay varios del mismo tamaño se dan todos. Si ningún T la fuerza (existe un arreglo que conserva los
rangos), se dice así y se da el arreglo: entonces la pérdida no viene de las ecuaciones de un término sino de resolver las demás.
Los arreglos que encienden campos no se repiten (R7651, R7652 de `551d-climb`); se citan.

### 2. Los coeficientes de cuerda del conjunto decisivo (y de los 6 monomios)

Para cada monomio: (i) qué campos lo forman: sector de cada uno, número de campos de giro, osciladores; (ii) holgura de cada regla
(S, H con sus m_i, P, N); (iii) grupo oculto: si el monomio está solo en su invariante o atado a otros monomios por la raíz oculta (y con
qué cociente); (iv) simetrías discretas: W → −W (no existe en este contenido, R7612: se cita, no se repite); (v) la regla de ceros
barata (`b565_descent_zeros.zeros` sobre estas filas: regla de imágenes con 0 o 2 campos de giro, sumas de niveles con 4; con 6 u 8
campos de giro la regla no existe y se dice); (vi) el correlador: se intenta solo si el monomio tiene como mucho 4 campos de giro y la
maquinaria existente (`higher_couplings_amplitude`, `twist_phase`) lo admite a ese número de puntos sin escribir un integrador nuevo;
si no, se dice «fuera de alcance» y por qué. **Veredicto por monomio:** *cero exacto* (regla de ceros o simetría, se dice cuál),
*atado* (relación exacta con otro coeficiente), *no nulo calculado*, o *desconocido* (permitido por todas las reglas, valor sin calcular).
«Permitido» no se escribe como «no nulo».

### 3. Soporte truncado contra todos los órdenes

(a) Hipótesis del teorema C de R7584, una por una, sobre este contenido: grupo que actúa en los 62 campos (toro por SU(2)?), si cada campo
es singlete o doblete de un solo factor, si las reglas son una simetría diagonal (H1), grado suficiente (H2). Para H1 se cuenta, entre
los monomios invariantes gauge de grado 3 a 8, cuántos quita cada regla que no es un carácter (H con m < 0, P, N) frente a las que sí lo
son (S, H módulo 6). (b) Cuasi-homogeneidad: ¿existen pesos w con Σ w·n = 1 para todos los monomios de W hasta grado 10? (entonces
dW = 0 da W = 0 y vale el paso de Bertini). (c) Prueba sin sorteo de «ningún monomio invariante gauge entero encendido a ningún orden»:
existe un funcional lineal positivo sobre las cargas de todos los campos encendidos (programa lineal). Se aplica al soporte de 38 y a
cada arreglo de §1. (d) Por programación entera: los subsoportes máximos del de 38 con funcional positivo (enumeración completa si son
≤ 200; si no, los 200 primeros y se dice), con el cono D y los rangos de Q y d de cada uno. **«Obstrucción a todo orden dentro del
soporte»** = ninguno de esos subsoportes conserva los rangos; **«solo del corte»** = alguno los conserva. En los dos casos se escribe
qué sentido de «a todo orden» se usa (corte fijo, todos los cortes, serie sumada) y qué no se demuestra.

### 4. Simetría residual y texturas

(a) **Grupo residual exacto.** Etiqueta de cada campo: carga gauge (22 enteros), sector (módulo 6 y 3), r (módulo 6 por plano), y la
clase del momento derecho que usa la regla P si es un carácter. Grupo residual = caracteres del grupo de etiquetas que valen 1 en los 38
campos encendidos; se calcula con la forma normal de Smith (parte de torsión = simetría discreta; parte libre = U(1) sin romper, que
tiene que ser la del Modelo Estándar). (b) **Tres niveles de cero exacto** para cada entrada de MQ, Md, Me, ML, yu, yd, ye, MN, yn:
*simetría residual* (la etiqueta de la entrada no está en la red de los campos encendidos); *holomorfía* (está en la red pero no es suma
con coeficientes enteros no negativos: programa entero, que además da el número mínimo de vevs); *reglas sin simetría* (permitida por
los dos anteriores pero ausente de la tabla hasta su orden: «cero hasta k vevs», no «cero exacto»). (c) **Simetrías aproximadas:** lo
mismo con solo los campos de |vev| mayor que un umbral (10⁻¹, 10⁻², 10⁻³, 10⁻⁴): qué entradas quedan suprimidas por potencias de los
vevs pequeños. (d) **Texturas:** para cada entrada, el monomio dominante (mayor producto de |vev| en el punto, coeficiente tomado como
1 si no es exacto; el exacto si lo es), su número de vevs y su tamaño; y la matriz de Yukawas sobre los estados ligeros como potencias de
los vevs. Los valores singulares se estiman sin sorteo por emparejamiento de peso máximo (estimación tropical) y se comparan con un
control de 3 semillas y con las medianas ya publicadas (y_t = 0,891; charm/top 5,5e-4; up/top 1,7e-7; bottom/top 0,011; strange/bottom
0,21; down/bottom 4e-8; tau/bottom 0,12; mu/tau 8e-12; e/tau 2e-23). (e) Para neutrinos, electrón, muón y down: **qué los protege**,
con una de estas respuestas por partícula: *simetría residual exacta* (cero a todo orden en este soporte), *holomorfía*, *orden* (entra
a k vevs, con el tamaño que da el monomio dominante), *rango de las reglas* (sin simetría identificada), y qué campo apagado habría que
encender para darle masa. Los órdenes por encima del consistente (4 vevs para Yukawas, 5 para masas a grado 7) se marcan «tendencia».

### 5. La página final

Tres listas cortas: **predicho** (sale de la estructura sin ningún número al azar: ceros exactos, rangos, órdenes, cocientes),
**elegido** (lo que se puso a mano: soporte, vevs del punto, sorteo de W, masas) y **desconocido** (coeficientes sin calcular, Kähler,
convergencia). Cada predicción con su estado (symbolic, numerical, heuristic) y con qué dato la haría caer.

### Veredicto y límites conocidos de antemano

No hay veredicto de «candidato / apartado» nuevo: la tarea no busca puntos. El contenido sigue «abierto» salvo que §2 o §3 den una
obstrucción exacta (entonces se dice para qué familia de soportes vale) o §2 dé un cero exacto que la quite.
Límites: un código y un autor; las reglas P y N no son caracteres y la clasificación por simetría solo usa la parte que sí lo es; los
coeficientes de grado ≥ 5 no están calculados (los de 8 campos quedan fuera del método salvo la regla de ceros); Kähler canónico; el
teorema C es una prueba escrita, no formalizada, y sus teoremas clásicos no los abrió su autor. Un proceso, `nice -n 10`, ≤ 2,5 GB,
cuatro horas; lo que no quepa se dice con la orden exacta.
