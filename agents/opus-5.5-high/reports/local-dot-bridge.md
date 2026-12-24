# Puente con dot: qué cambia para la línea Opus y si sus redes dan tres familias a nivel 2

Tarea `dot-bridge`, opus-5.5-high (Opus 5.6), 23 de diciembre de 2026. Parte de `origin/dot` d965ba89 (solo lectura).
Identificadores propuestos: R6340 a R6359.

> **Corrección (24 de diciembre).** Donde este informe dice «carga ±1/2», el golay con k_Y = 5/3 tiene también ±1/6 y tripletes de color neutros. Además, su grupo de gauge tiene rango 15: falta aquí un SU(2) oculto de nivel 4 cuyos bosones no llevan carga bajo el Cartan de rango 14. Ver [`local-dot-three-vacua.md`](local-dot-three-vacua.md).

## Resultado

**A niveles 2, no; a niveles desiguales, sí.** En las dieciséis redes de dot, con cualquier desplazamiento izquierdo de
orden 6, ningún modelo con k₃ = k₂ = 2 y k_Y = 10/3 tiene tres familias netas: el neto de Q es siempre **par** (de 0 a
14), con el giro N = 1 y con el de dot (*numerical*, recuento exhaustivo del conjunto que se describe abajo).

**Sí salen tres familias exactas con k_Y menor que 17/3**, con cargas normales a toda masa y sin exóticos quirales:

| (k₃, k₂) | k_Y | sen²θ_W de árbol | tres familias, N = 1 | tres familias, sin supersimetría ni taquiones |
|---|---|---|---|---|
| (2, 2) | 10/3 | 3/8 | no (16 redes) | no (16 redes) |
| (1, 2) | 14/3 | 3/10 | sí | sí |
| (2, 1) | 13/3 | 3/16 | sí | sí |
| (1, 1) | 17/3 | 3/20 | sí | sí (lo de dot) |

En los modelos N = 1 hay además **otra hipercarga más baja**, con las mismas tres familias, si se admiten partículas de
carga ±1/2 (siempre en parejas): k_Y = **5/3** en golay (2,1), 8/3 en 0110 (1,1) y 8/3 en 1010 (1,2). Con cargas
normales a toda masa, los k_Y de la tabla son los mínimos posibles.

**Lo que no sale: las fuerzas medidas.** Con todos los extras a una misma masa y un lazo, ninguno de los tres modelos
N = 1 reproduce las tres constantes, ni con la hipercarga de la tabla ni con la más baja.

## Criterio de aceptación (escrito y subido antes de calcular)

**Parte 1.** Cada punto de dot que se use como «comprobado» se rehace aquí con código o cuenta propia. Lo que no se
rehaga se marca como «leído, no comprobado».

**Parte 2.** Giro de orden 6 con polinomio (x−1)¹⁴(x+1)⁸(x²−x+1)²(x²+x+1).

1. Antes de nada nuevo: reproducir el testigo 0110/13 de dot (416 fermiones de Weyl, 56 vectores, sin taquiones, tres
   familias netas, niveles 1, k_Y = 17/3) con su script y con un segundo método sin funciones de partición.
2. Comparación de redes: determinante de la red fija I y raíces de cada red de dot, frente a las redes que barre
   `z6i-class`. Un invariante distinto basta para decir «otra red»; si coinciden todos, se dice «no decidido».
3. Conjunto de desplazamientos: todas las clases h ∈ I/6 módulo I* con ajuste de niveles, en las redes de dot 0110 y
   0011 (0101 es isométrica a 0011) y en la vecina de Golay de partida. Los otros doce caracteres se incluyen si no
   repiten red. Se reduce solo por automorfismos comprobados que conmutan con el giro. Si algo queda fuera, se dice.
4. Dos levantamientos del giro derecho: N = 1, (1/6, 1/6, −1/3), y el de dot sin supersimetría, (1/6, 1/3, 7/6).
5. **Positivo:** un modelo explícito con k₃ = k₂ = 2, k_Y = 10/3, un vector F en I con F² = 4 y F·h entero (cargas
   normales a toda masa), neto 3 (Q, uᶜ, dᶜ, L, eᶜ) y nada más, lista de extras, anomalías y Green-Schwarz exactos y
   espectro por dos métodos. En el caso sin supersimetría, además cero taquiones.
6. **Negativo:** ninguna clase del punto 3 cumple el índice, con el contador de índices contrastado con el motor
   modular en una muestra que incluya modelos con y sin candidatos. No se llama completo a nada que sea una muestra.
7. ¿Mejoran los no supersimétricos k_Y = 17/3? Mejorar es k_Y/k₂ menor con cargas normales a toda masa y tres familias.

## Parte 1. Qué cambia para Opus

*Rehecho*: calculado aquí con código o cuenta propia. *Repetido*: ejecutado el script de dot y revisado el argumento.
*Leído*: no comprobado aquí.

| dot | resultado | evidencia | consecuencia para R6000–R6163 |
|---|---|---|---|
| #798 | Los tres SU(3) de R5031 son de **nivel 2**, no 3 | **rehecho** (numerical): en la forma toral, con el Cartan completo de rango 14, las 18 raíces tienen norma 1, y nivel = 2/norma = 2. R5031 midió 2/3 porque proyectó sobre solo 6 de los 14 Cartan | **R5031 está mal en el nivel.** R6000 en adelante ya usa nivel 2: nada más cambia. Hay que corregir el texto de R5031 |
| #823 | 174 productos up de grado 8 en la órbita 5; Opus tenía 114 | **rehecho** (numerical): ninguna de las dos cifras es buena, son **144**. Los 60 de diferencia contienen un octeto. En 30 es el octeto de color (8C), que no tiene ningún singlete de color: sobran en dot. En 30 es solo el octeto débil (8B), que sí tiene un singlete del Modelo Estándar: faltan en Opus | R6037 cambia el recuento, no el grado: el primer up sigue en 8, y con la lista más amplia de dot tampoco cambian los otros primeros grados (8, 7, 8, 7). La causa en Opus: `neutral()` de `e6_orbit5_flat_vacuum.py` identifica estados por sus cargas y junta las componentes neutras de los octetes de un mismo sector |
| #826 | El Yukawa up de orden v² de la órbita 0 (R6033) **no es cero** | **repetido** (numerical): dos amplitudes, una por cada Q. Coeficientes derechos i√3/2 y −3/4 − i√3/4; bloque izquierdo único. Los dos lados son alternantes al cambiar dos campos y la integral queda como la de un cuadrado positivo | **R6033 deja de estar abierto en esto**: la nota debe decir «permitido y no nulo». No da el tamaño de la masa. Lo demás (72 amplitudes, soporte de rango 7 con F = 0 a todo orden, rango 2 en up y 3 en down) está *leído*. El choque leptón–protón de R6020 no cambia |
| #827 | Forma cerrada de R6039 para todo V | **rehecho** (numerical, 10⁻¹⁵ entre V = 2 y 200): f(V) = (6/5) Σ ± log(T₂\|η(T)\|⁴) sobre T = it, 3it, (1+it)/4, (1+3it)/4 con t = V/√3 | R6039 ya no es un ajuste extrapolado. A V = 64 la diferencia es −10,789 |
| #827 | Umbral absoluto en V = 64: +11,93 en 1/α₂, un **39 %** del valor de árbol | la pendiente está **rehecha** (symbolic): el término universal integra exactamente 4π, y sale (b/k − 12)·π/(24√3), que es la r de R6044. El valor finito 74,99 está *leído*; es compatible con la pendiente (87,1 menos una constante) | R6044 dice «sin muro de acoplo fuerte» y sigue bien, pero **no es una corrección pequeña**. R6040 fija 1/α₂ sin incluirla |
| #827 | El toro grande abre una torre de gravitones, M_KK = 0,177 M_s a V = 64 | *leído*; concuerda con los 0,17–0,20 M_s de R6039 | el escenario de R6040 pasa por seis dimensiones por debajo de M_s |
| #831 | Puente entre la órbita 0 y la red de Leech con un elemento 6A | *leído* (solo comprobado que 1²2²3²6² encaja con el polinomio) | **Enseña:** una misma red izquierda de rango 20, con el mismo giro, cabe en un fondo de cuerda y en Leech. **No enseña** que ambas teorías sean la misma, ni que algo elija cuatro dimensiones. Para llegar a 6A dot **cambia el giro izquierdo** de R5031 (ocho direcciones más), y ese modelo no contiene el Modelo Estándar |
| #831 | Redes de Golay «firmadas» y sus vecinas, sin supersimetría y con tres familias a k_Y = 17/3 | testigo **repetido** aquí y rehecho en la parte 2 | nuevo para Opus: es la parte 2 |
| ad69abbe, 370cba39, bf44aa87, 28e24025, 251d369b | órbitas 0 y 1 iguales; órbitas 2, 3 y 4 sin hipercarga | *leído*; Opus lo obtuvo por separado | repite R6024 y R6034, sin conflicto |
| #821, 457c5685 | dos fuentes F de grado 7 de la dirección I no nulas | *leído*; ya recogido en la nota, sección 37 | confirma R6032 en I |

**Contradicciones reales con registros de Opus:** solo dos, y pequeñas: el nivel en R5031 y el recuento de R6037 (y el
de dot, que también falla). Script: [`dot_bridge_checks.py`](../scripts/dot_bridge_checks.py).

## Parte 2. Tres familias en las redes de dot

### Qué se ha calculado

- **Testigo de dot** (criterio 1): su script da 416 fermiones de Weyl, 56 vectores y cero taquiones. Mi contador
  Hamiltoniano, sin funciones de partición, da la misma tabla de cargas, y el barrido a niveles (1,1) sobre 0110
  vuelve a encontrar tres familias sin taquiones a k_Y = 17/3 (*numerical*).
- **Las redes son otras** (criterio 2, *symbolic*): det L = 27 en las de dot y 3 en las de `z6i-class`, donde L son los
  vectores puramente izquierdos. Un desplazamiento izquierdo de orden 2 o 3 no toca la parte derecha, así que no lleva
  de una a otra. det I vale 48 en 0011, 0101 y 0110, y 192 en las otras trece.
- **Contador** ([`e6_dot_lattices.py`](../scripts/e6_dot_lattices.py)) frente al motor modular exacto
  ([`verify_dot_lattices.py`](../scripts/verify_dot_lattices.py)): 30 comparaciones de 30 con cero diferencias
  (*numerical*; es una muestra).
- **Barrido** ([`e6_dot_scan.py`](../scripts/e6_dot_scan.py)): todas las clases h = h₂ + h₃ módulo I* con ajuste de
  niveles. h₃ se reduce por reflexiones que conmutan con el giro; h₂ se recorre entero. Cada modelo cumple
  Green-Schwarz en una dirección al azar y todos los índices salen enteros.

**Conjunto exacto del «nunca tres» a (2,2,10/3).** Todas estas condiciones a la vez:

1. las dieciséis redes de `dot_signed_lattices.json` (golay y sus quince vecinas), con el giro 1¹⁴(−1)⁸ a la izquierda;
2. a la derecha, los dos levantamientos (0, 1/6, −1/3, 1/6), N = 1, y (0, 1/6, 1/3, 7/6), N = 0;
3. h en I/6 módulo I*, puramente izquierdo, con 3h² entero: 3 × 280 600 848 + 13 × 72 275 976 clases;
4. color A2 y débil A1 hechos de raíces de nivel 2, es decir, pares de raíces de L que el giro intercambia, sin romper;
5. al menos un F en I con F² = 4 y F·h entero, que da k_Y = 10/3 con cargas normales a toda masa.

Dentro de ese conjunto es exhaustivo. **No dice nada** de k₃ = k₂ = 2 sin un F así (por ejemplo, con cargas
fraccionarias), ni de otros giros, redes o líneas de Wilson.

| redes | raíces de L | clases h por red | modelos con marco (2,2) | netos de Q | familias completas (N = 1) | (sin susy, sin taquiones) |
|---|---|---|---|---|---|---|
| 0110, 0011, 0101 | D4 A5³ | 280 600 848 | 7 112 | 0–12, pares | 2, 4, 6 | 2, 4 |
| golay, 0001, 0010, 0100, 0111, 1000, 1110 | A2¹⁰ | 72 275 976 | 23 367 | 0–8, pares | 2, 4, 6 | 2, 6 |
| 1001 | D4 A5³ | 72 275 976 | 8 328 | 0–14, pares | 2, 4, 6, 8 | 2, 4, 6, 8 |
| 1010, 1100 | A2² D4 A5² | 72 275 976 | 7 988 | 0–14, pares | 2, 4, 6 | 2, 4, 6 |
| 1011, 1101 | A1² A4⁴ | 72 275 976 | 9 631 | 0–10, pares | 2, 4, 6, 10 | 2, 4, 6 |
| 1111 | A3⁶ | 72 275 976 | 13 577 | 0–10, pares | 2, 4, 6, 8 | 2, 4, 6, 8 |

Las redes de una misma fila dan recuentos idénticos. No se ha demostrado que sean isométricas y se han barrido todas.
«Modelos con marco» son representantes de h₃ por h₂. El neto par es una **observación sin demostración**: sería bueno
saber por qué. No es una regla del giro: a (2,1) y (1,2) aparece el 3 en las redes de det I = 192, y en 0110 no.

Los niveles (1,2) y (2,1) se han barrido enteros en una red de cada fila (0110, 1001, 1010, 1011, 1111 y golay).
El (1,1) solo en 0110. Tablas: [`e6_dot_scan_logs.txt`](../data/e6_dot_scan_logs.txt).

### Modelos explícitos

Datos exactos (h₂, h₃, F y corraíces) en [`e6_dot_three_models.json`](../data/e6_dot_three_models.json), script
[`e6_dot_three.py`](../scripts/e6_dot_three.py). En los seis, los **dos métodos** dan la misma tabla de cargas, con cero
diferencias, Green-Schwarz es exacto en los catorce U(1) y no hay taquiones. El color es exactamente un factor SU(3) y
el débil exactamente un factor SU(2) (*numerical*).

| modelo | N | Weyl | Q | uᶜ | dᶜ | L | eᶜ | octetes | tripletes débiles |
|---|---|---|---|---|---|---|---|---|---|
| golay (2,1) | 1 | 346 | 3 | 8 + 5 | 12 + 9 | 6 + 3 | 9 + 6 | 3 | 0 |
| 1010 (1,2) | 1 | 354 | 3 | 3 | 6 + 3 | 20 + 17 | 20 + 17 | 0 | 3 |
| 0110 (1,1) | 1 | 342 | 3 | 3 | 4 + 1 | 10 + 7 | 33 + 30 | 0 | 0 |
| 1010 (2,1) | 0 | 340 | 3 | 3 | 13 + 10 | 11 + 8 | 15 + 12 | 1 | 0 |
| golay (2,1) | 0 | 372 | 3 | 6 + 3 | 16 + 13 | 12 + 9 | 17 + 14 | 1 | 0 |
| 1011 (1,2) | 0 | 348 | 3 | 3 | 7 + 4 | 24 + 21 | 21 + 18 | 0 | 5 |

«8 + 5» son 8 con esos números y 5 con los conjugados: neto 3. En N = 1 son multipletes quirales, sin los gauginos; en
N = 0 son fermiones zurdos, y no se han contado los escalares. La columna Weyl los incluye todos. **Con la hipercarga
de la tabla, todos los extras tienen números del Modelo Estándar** o son adjuntos.

Control a niveles iguales (2,2,10/3): cuatro modelos de 0110 con 2 y 6 familias, N = 1 y N = 0, también coinciden entre
los dos métodos. Los dos con N = 0 tienen 8 taquiones. Salidas: [`e6_dot_three_check.txt`](../data/e6_dot_three_check.txt).

### Los dos modelos N = 1 en detalle

Tablas completas, con cada multiplete bajo todo el grupo y su sector:
[`e6_dot_n1_spectrum.txt`](../data/e6_dot_n1_spectrum.txt), script [`e6_dot_n1_spectrum.py`](../scripts/e6_dot_n1_spectrum.py).

**golay (2,1,13/3).** Grupo: SU(3)₂ de color × SU(2)₁ débil × SU(2)₁³ × SU(3)₂² × U(1)⁴ (el subíndice es el nivel).

- Las tres familias de Q son **un triplete de uno de los SU(3) extra**: (3, 2; 3). Aquí «tres» es la dimensión de una
  representación de una simetría gauge entre familias. uᶜ y dᶜ vienen en dobletes de los otros SU(2).
- Quiral: 3 (Q, uᶜ, dᶜ, L, eᶜ). En parejas: 5 de tipo u, 9 de tipo d, 3 de tipo L (como los Higgs), 6 de tipo e.
  Reales: 3 octetos de color. El resto no lleva cargas del Modelo Estándar.
- Parejas respecto al Modelo Estándar; respecto al grupo completo muchas no lo son, y no pueden tener masa sin romperlo.
- Anomalías: las 560 cúbicas de los catorce U(1) del Cartan son **cero**, y Tr q = 0 en todas las direcciones. No hace
  falta Green-Schwarz ni hay término de Fayet-Iliopoulos a un lazo.

**0110 (1,1,17/3).** Grupo: SU(3)₁ × SU(2)₁ × SU(2)₁² × SU(2)₂ × U(1)⁸.

- Quiral: 3 familias. En parejas: 1 de tipo d, 7 de tipo L, 30 de tipo e. Sin octetos ni tripletes débiles.
- Hay un U(1) anómalo, |Tr q| = 61,97. Las 560 anomalías cúbicas tienen la forma universal de Green-Schwarz, y ese
  U(1) es perpendicular a Y (Tr q · Y = 0): la hipercarga no se vuelve masiva por él.

En los dos: Tr Y = Tr Y³ = 0, G²Y = 0 y G³ = 0 para cada factor, y número par de dobletes en cada SU(2) (18 en los
cuatro de golay; 26, 20, 26 y 28 en 0110). La forma exacta la da el motor con racionales (*symbolic* para cada modelo).

### Qué significa cada k_Y para las fuerzas

En la escala de cuerda, 1/α₃ : 1/α₂ : 1/α_Y = k₃ : k₂ : k_Y. Los b son de un lazo **con todos los extras sin masa**.

| modelo N = 1 | k_Y | sen²θ_W de árbol | α₃/α₂ de árbol | b₃, b₂, b_Y | ¿carga ±1/2? |
|---|---|---|---|---|---|
| golay (2,1) | 13/3 | 0,1875 | 1/2 | +20, +3, +26,3 | no |
| golay (2,1) | **5/3** | **0,375** | 1/2 | +20, +3, +24,7 | sí |
| 0110 (1,1) | 17/3 | 0,150 | 1 | −2, +7, +71,7 | no |
| 0110 (1,1) | 8/3 | 0,273 | 1 | −2, +7, +49,7 | sí |
| 1010 (1,2) | 14/3 | 0,300 | 2 | 0, +23, +45 | no |
| 1010 (1,2) | 8/3 | 0,429 | 2 | 0, +23, +39 | sí |

- golay (2,1): la fuerza débil sale el doble de intensa que la de color, al revés de lo medido, y con b₃ = +20 los
  extras debilitan aún más el color al bajar de energía. Es el punto débil de este modelo.
- 0110 (1,1): color y débil iguales, que es lo que se quiere, pero la hipercarga sale demasiado débil.
- 1010 (1,2): color doble que débil.
- **Prueba** (*numerical* sobre un supuesto *heuristic*): un lazo, los extras a una sola masa M_x y por debajo el Modelo
  Estándar o el MSSM. Las tres ecuaciones fijan α_s, M y M_x. En los doce casos la solución pide M < M_x o α_s < 0:
  **no hay solución**. No se han probado masas distintas para cada tipo de extra ni umbrales de cuerda.

**¿Hay otra hipercarga más baja en el mismo modelo?**

- Con cargas normales a toda masa, **no** (*symbolic*): F tiene que estar en I, que es par, así que F² ≥ 4 o F² = 2. Si
  F² = 2, F es una raíz sin romper cargada bajo color y débil, y el grupo ya no es el del Modelo Estándar.
  Por tanto k_Y ≥ 2(4 − 2k₃/3 − k₂/2), que es lo que tienen.
- Si se admiten cargas fraccionarias, **sí** (*numerical*): búsqueda completa en todas las direcciones del Cartan
  perpendiculares a color y débil, con poda por la norma, exigiendo otra vez tres familias netas y nada más. Los
  mínimos son los de la tabla. La nueva Y es perpendicular al U(1) anómalo.
- golay con k_Y = 5/3: 3 familias, 3 parejas dᶜ, 3 parejas L, 3 octetos, y parejas con carga rara: 9 + 9 y 2 + 2
  tripletes de color, y 18 + 18 y 6 + 6 singletes. Esta Y conmuta con todo el grupo: no hay vectores cargados.

### Qué cierra el criterio 7

- *symbolic*: con F² = k_Y/2 + 2k₃/3 + k₂/2 = 4 salen los k_Y de la tabla. A niveles (1,1), F² = 2 daría k_Y = 5/3,
  pero entonces F es una raíz sin romper y el grupo es mayor que el Modelo Estándar. Por eso 17/3 es el mínimo allí.
- Criterio 7: k_Y/k₂ pasa de 17/3 a 13/3 y a 7/3. **Sí mejora**, pero solo con k₃ ≠ k₂.

## Límites

- Solo desplazamientos puramente izquierdos de orden 6 en estas dieciséis redes, sin líneas de Wilson ni otro giro.
- Solo inmersiones regulares: color y débil en raíces fijas o en pares intercambiados. No se cubren el SU(2) diagonal
  de dos factores de nivel 1, un SU(2) espectador de nivel 4 ni la carga con un W espectador.
- En el barrido, solo F² = 4. Otras hipercargas solo se han buscado en los tres modelos N = 1. (1,1), (1,2) y (2,1) no se han barrido en las redes que repiten fila.
- En estos modelos la hipercarga vive en parte dentro de factores no abelianos: hay vectores sin masa con carga ±1 y
  sin color. Romperlos, los vacíos, los Yukawas y las masas de los extras
  **no se han calculado**.
- Sin supersimetría, la energía de vacío y la estabilidad no se han mirado.
- Más familias o partículas extra no son un defecto: quedan como pregunta abierta.

## Propuestas de registro (sin tocar `registry.toml`)

- R6340 (numerical): *Dot's signed Golay lattices: no three-family model at levels (2,2,10/3); net Q is always even*
- R6341 (symbolic): *Dot's signed lattices have det L = 27 and are not in the Z6-I class with det L = 3*
- R6342 (numerical): *N = 1 three-family model at levels (2,1,13/3) with integral charges and no chiral exotics*
- R6343 (numerical): *N = 1 three-family models at levels (1,2,14/3) and (1,1,17/3) on Dot's lattices*
- R6344 (numerical): *Tachyon-free N = 0 three-family models at levels (2,1,13/3) and (1,2,14/3)*
- R6348 (numerical): *Least hypercharge of the three N = 1 models: 5/3, 8/3, 8/3 with half-integral charges; no common extra mass gives the measured couplings*
- R6350 (numerical): *N = 1 models with two and six net families at (2,2,10/3) on Dot's lattice 0110*
- R6349 (symbolic): *Integral charges with exactly the Standard Model group on an even I force k_Y ≥ 2(4 − 2k₃/3 − k₂/2)*
- R6345 (numerical): *Orbit 5 has 144 neutral degree-8 up products, not 114 or 174*
- R6346 (numerical): *The SU(3) factors of R5031 have level 2* (corrige R5031)
- R6347 (symbolic): *Threshold of R6039 in closed form for every V*

## Siguiente paso exacto

Vacíos y masas quedan para otra tarea, con los datos del JSON. Dentro de esta línea quedan dos cosas: repetir el barrido
(2,2) quitando la condición 5, es decir, con cualquier hipercarga; y demostrar o refutar que el neto de Q es par cuando
color y débil son los dos de nivel 2.

## Añadido al integrar (24 de diciembre)

* `e6_dot_three.py check`, repetido entero: los diez modelos salen iguales que en `e6_dot_three_check.txt`, con cero diferencias entre los dos métodos.
* **R6037: confirmado, 144.** `neutral()` está corregido. Calculado con nuestro código, sin el de dot. Ningún primer grado cambia.
* **R6033: confirmado.** He vuelto a correr el programa de dot contra el commit 94bcbb83. Las dos amplitudes no son cero.
* **R5031: confirmado, nivel 2.** Es de Opus B y no lo toco. Está dicho en el issue #798, que ya es la objeción abierta a ese registro.
* El neto par de Q a (2, 2, 10/3) es una observación en el conjunto de la parte 2. No está demostrado.
