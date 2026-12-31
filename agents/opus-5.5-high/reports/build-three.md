> **Nota del 31 de diciembre de 2026, integración 104.** Registrado como R17067 a R17081. Un autor, sin lector. R17081 entra como heurístico: no se ha vuelto a abrir la fuente. La corrección sobre los sextos está en R10812 y en core-both.md.

**Construido:** la misma cuerda de cuatro dimensiones dos veces, con la operación de orden tres y sin ella, por un solo programa; la diferencia, estado a estado; una unión de tres con su fuerza; y la división que deshace el 3.

**Qué cambia:** el 3 no trae una clase nueva de partícula, como el 1/2 trajo los fermiones. Trae *mano*, y una fuerza SU(3) oculta de la que **las familias son un triplete**. Al elegir cuerda hay que mirar de qué SU(3) oculta cuelga cada familia: aquí hay dos, y salen 3 + 3. Ese número de tres en tres no quita la vía más rápida del protón.

**Nuevo / comprobación.** *Nuevo en esta línea:* el nivel de masa 1/3 solo existe con el 3; el reparto 3 + 3 de las familias, cada trío con su SU(3) oculta; el número es un giro del centro de las fuerzas y dividir por él, solo a la izquierda, devuelve la cuerda sin el 3; la cuenta de pesos que cierra el operador de la parte 4. *Comprobación:* los espectros sin masa, la fuerza g de las uniones, la simetría dual (de manual) y el veto a cuatro partículas, que resulta ser el de la fuerza SU(6) de siempre. No afirmo novedad en la literatura.

# build-three: qué crea la operación de orden tres (R17067 a R17086, propuestas)

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. Rama `opus-5.5-high/build-three`. Un autor, sin revisar, nivel árbol, supersimetría sin romper. Programa: [build_three.py](../scripts/build_three.py), medio minuto. Salida: [build_three.txt](../data/build_three.txt).

## Para el propietario

**Paso 1. Dos cuerdas casi iguales.** La operación completa g es un giro de orden 2 × 3. Si solo uso g³, queda la parte de orden 2: la cuerda *sin el 3*. Si uso g, tengo la cuerda *con el 3*. Todo lo demás es igual.

**Paso 2. Qué quita el 3 y qué pone.** Cuento los estados sin masa.

| | Sin el 3 | Comunes | Los pone el 3 |
|---|---:|---:|---:|
| Gravitón | 1 | 1 | 0 |
| Compañeros del gravitón, espín 3/2 | 2 | 1 | 0 |
| Bosones de fuerza | 352 | 170 | 0 |
| Materia de una mano (campos) | – | 386 | 306 |
| ¿Materia distinta de antimateria? | **no** | – | **sí** |

La gravedad pasa entera. Las fuerzas se reducen a la mitad. *El 3 no pone ninguna fuerza sin masa.* Lo que pone es materia de una sola mano: 306 campos.

**Paso 3. Un peldaño nuevo de masa.** Mido la masa al cuadrado en unidades del primer nivel normal de la cuerda.

- Sin el 3 hay niveles en 1/6 y en 1/2. *En 1/3 no hay nada.*
- Con el 3 aparecen 86 472 estados en 1/3, con espín 0, 1/2 y 1.
- Al chocar dos partículas de materia, sin el 3 la primera resonancia con masa sale en 1/2. Con el 3 puede salir en 1/6 y en 1/3: masas de 0,41 y 0,58 veces el primer nivel normal. En todas esas parejas, al menos una lleva el número del paso 5.

Es una huella propia del 3. Está a la escala de la cuerda, fuera de los aceleradores.

**Paso 4. La unión de tres.** Con una operación de orden 2, las cuerdas giradas se unen de dos en dos. Con el 3 aparece una unión de tres cuerdas giradas del mismo tipo. ¿Qué es en palabras de partículas? Tres cosas a la vez:

1. la masa de un quark down: Q, d y Higgs;
2. la masa de un electrón: L, e y Higgs;
3. una **junta de tres antiquarks**, u d d, con los tres colores distintos, como un barión.

Su fuerza es exactamente la de las fuerzas conocidas a esa escala, g. No es una fuerza nueva: vista desde otra escritura de la misma cuerda, es la unión de tres gluones.

**Paso 5. El número de tres en tres.** Cada partícula de la cuerda con el 3 lleva un resto 0, 1 o 2, y en cada choque los restos suman 0. ¿Qué carga es?

- *No* es el color, ni el número bariónico, ni B − L. Lo sé porque hay copias de Q con número 0 y copias con número 1.
- Es una resta de dos clases de fuerza: la de SU(6) menos la de una SU(3) **oculta**.
- En esta lectura SU(6) es una fuerza grande que contiene el color, la débil y Y.

**Paso 6. De dónde salen tres copias.**

1. Sin el 3, hay una fuerza E7. Dentro de ella, una familia y su espejo son trozos de la misma fuerza. No hay mano.
2. El 3 parte E7 en SU(6) × SU(3). El trozo que era fuerza se separa en (familia, triplete) y (espejo, antitriplete).
3. La proyección se queda con uno solo. Queda mano, y **quedan tres copias: los tres «colores» de la SU(3) oculta.**
4. En el otro bloque hay otra SU(3), y las clases nuevas cuelgan otras tres copias de ella. Total, 3 + 3 = 6.

Con las dos cuentas a la vez, toda partícula conocida que no tiene espejo lleva una unidad. De ahí una regla:

| Proceso | Campos | ¿Permitido como unión directa? |
|---|---:|---|
| Masa: Q d H, L e H | 3 | sí, y existen |
| Masa: Q u H | 3 | sí, pero a primer orden solo con una Q o un u que tiene espejo |
| Protón por la vía de cuatro: Q Q Q L y u u d e | 4 | **no** |
| Protón por la vía de tres: u d d con Q d L | 3 y 3 | sí, y **existen** |
| Neutrón ↔ antineutrón: u d d u d d | 6 | sí |

*No es una protección nueva:* es la regla conocida de la fuerza SU(6), y dura lo que ella. Deja abierta la vía rápida del protón. **Para esta cuerda es malo.**

**Paso 7. Deshacer el 3.** Divido la cuerda con el 3 por ese número. Vuelve la cuerda sin el 3, entera: los dos compañeros del gravitón y las 352 fuerzas. El 3 es, por tanto, una propiedad que llevan las partículas, no solo una forma de escribir.

**Paso 8. ¿Hay un operador de orden tres que lleve gravedad a materia?** No, si es una carga conservada y las cargas viven a la izquierda. El gravitón tiene dos mitades, y la izquierda lleva la flecha del espacio.

1. Un operador que conserve las reglas de la cuerda tiene presupuesto 1.
2. Llevar la flecha del espacio en la izquierda ya cuesta 1. Queda 0 para la carga del quark.
3. En la derecha, el operador de la supersimetría gasta 1/4 + 3/8 + 3/8 = 1. Encaja justo, y solo para el orden 2. Con un tercio la cuenta no cierra.

El 2 cupo porque existe un índice barato, el del espín 1/2. Para el 3 no hay otro.

| | |
|---|---|
| **Impuesto** | la cuerda E8 × E8 × E6, el giro (1, 1, 2)/6 y la lectura de quarks guardada |
| **Deducido** | todo lo de arriba, en esta cuerda |
| **Primer fallo** | k_Y = 17/3, seis familias y no tres, y u d d con Q d L |

*Confianza: pasos 2 a 6, comprobados por código; paso 7, por código y un argumento corto; paso 8, a mano.*

---

## 1. Las dos cuerdas (R17067, R17068)

*Numerical.* La cuerda es la de `core-bridge`: V = (v, v, 0) con v = exp(2πiY) en cada E8, giro derecho (1, 1, 2)/6 sobre la red E6. Uso una sola tabla: clase k (0 a 5), fase f en sextos, nivel α′M²/4 y helicidad.

- *Con el 3:* k = 0…5, f = 0.
- *Sin el 3* (dividir por 3G): k = 0, 3 y f = 0, 2, 4.
- *Parte común:* k = 0, 3 y f = 0.

| Helicidad, nivel 0 | 2 | 3/2 | 1 | 1/2 | 0 |
|---|---:|---:|---:|---:|---:|
| Sin el 3 | 1 | 2 | 352 | 1598 | 2494 |
| Con el 3 | 1 | 1 | 170 | 863 | 1386 |
| Común | 1 | 1 | 170 | 557 | 774 |
| Solo con el 3 | 0 | 0 | 0 | 306 | 612 |
| Solo sin el 3 | 0 | 1 | 182 | 1041 | 1720 |

Cuadres: 170 = 92 + 78, las fuerzas [SU(6) × SU(3) × SU(2)]² × E6. 352 = 2 × 136 + 78 + 2, con [E7 × SU(2)]² × E6 y los dos vectores que acompañan a la segunda supersimetría. 863 = 692 + 170 + 1.

| Nivel masivo | Espines, sin el 3 | Espines, con el 3 |
|---|---|---|
| 1/6 | 1296 de 1/2, 2592 de 0 | 1440 de 1/2, 2880 de 0 |
| **1/3** | **ninguno** | **1152 de 1; 21 618 de 1/2; 39 780 de 0** |
| 1/2 | 16 de 2; 112 de 3/2; 18 256 de 1; … | 32 de 3/2; 19 072 de 1; … |

- Todo el contenido masivo se agrupa en espines completos, y en cada nivel hay tantos bosones como fermiones. Es un control del programa.
- El nivel 1/6 ya existía sin el 3, en la clase 3. **Corrige el matiz de «los sextos los trae el paso 3»:** lo que solo trae el 3 es 1/3, más una parte nueva de 1/6 (clases 1 y 5).
- El espín 2 en el nivel 1/2 desaparece al proyectar. Se va con la segunda supersimetría.

**Quién es quién.** Color, débil y Y de los 306 campos nuevos: en la lectura del apartado 4 hay ahí 3 Q, 3 u y 3 e, más 12 d y 12 L, sus espejos (9 y 9) y neutros. La lista por representaciones está en R10765 y en la salida.

## 2. Resonancias (R17069)

*Numerical para los niveles; el argumento es simbólico.* Dos campos de materia con cargas izquierdas p₁, p₂ y derechas x₁, x₂ tienen su primer polo en el mayor de 1 + p₁·p₂ y x₁·x₂. Para materia con antimateria cambian los signos: 1 − p₁·p₂ y 1 − x₁·x₂.

| Primer nivel | 0 | 1/6 | 1/3 | 1/2 | 2/3 | 5/6 |
|---|---:|---:|---:|---:|---:|---:|
| Sin el 3, materia + materia | 12 992 | 0 | 0 | 100 352 | 0 | 0 |
| Con el 3, materia + materia | 8640 | 5184 | 21 330 | 21 312 | 8640 | 0 |
| Con el 3, materia + antimateria | 3720 | 0 | 4320 | 22 464 | 38 610 | 15 552 |

Son parejas de componentes. Entre dos campos de número 0 no hay ningún tercio ni sexto. El residuo de esos polos no está calculado, solo su posición. Un gluon o un gravitón solo da niveles enteros (R10812).

## 3. Las uniones de tres (R17070, R17071)

*Numerical.* Los 2880 términos, por clases y por número módulo 3:

| Clases | Números | Términos | ¿Existe sin el 3? |
|---|---|---:|---|
| 0, 0, 0 | 0, 0, 0 | 720 | sí |
| 0, 3, 3 | 0, 0, 0 | 720 | sí |
| 3, 4, 5 | 0, 1, 2 | 720 | **no** |
| 4, 4, 4 | 1, 1, 1 | 720 | **no** |

La unión 4, 4, 4 es (15b,1,1; 1,3b,1) × (6,1,2; 1,3b,1)², y lo mismo con los bloques cambiados. Lleva el tensor antisimétrico del SU(3) de un bloque. En la lectura guardada contiene L L e, Q d H y u d d.

**Su fuerza.** *Symbolic, a mano, con comprobación numérica del límite.* Tomo la amplitud de cuatro fermiones ψ₁ ψ₂ ψ₁* ψ₂*, con 1 y 2 de un mismo término. Solo hay exponenciales:

1. Exponentes izquierdos en los canales 12, 11* y 12*: −1, −2, 1. Son los productos de cargas.
2. Exponentes derechos: −1, −1, 0. Suman el fantasma (−1/4), el espín (−1/2 o 0) y el interior.
3. La integral da, con s + t + u = 0 en unidades de 4/α′,

   A = Γ(−s) Γ(−1−t) Γ(1−u) / [Γ(1+s) Γ(1+t) Γ(u−1)].

4. A baja energía A = u/(st) = −1/s − 1/t. El primer polo es el tercer campo de la unión. El segundo, los bosones de fuerza, con T₁·T₂ = −1/2.
5. Los dos residuos son iguales, luego |Y| = g.

Vale igual para las cuatro clases de unión: que las cuerdas estén giradas no cambia la fuerza. Es R11300 a R11312 (`core-source`) por otra vía: cada unión es de tres gluones de alguna de las cuatro madres. **Ninguna unión es «de tres giradas» en todas las escrituras.**

## 4. El número dual (R17072 a R17077)

**Dónde está.** *Symbolic.* Sea r una raíz de E8 con r·v = 1/6, y w = 2r. Para todo estado, de cualquier masa, w·p = k/3 módulo 1, porque w·E8 es entero y w·v = 1/3. Luego el número se lee en las cargas izquierdas de un solo bloque, el primero o el segundo.

**Qué es.** w vale un entero sobre todas las raíces que quedan. Es un elemento del *centro* de las fuerzas finales:

> k ≡ (clase de SU(6)) − (clase de SU(3)), módulo 3, en el bloque 1; y la misma resta en el bloque 2.

*Comprobado en los 692 campos.* Es una parte de una fuerza continua, y por eso es exacto. También se puede leer con una carga ortogonal a color, débil e Y (hay un vector de norma 2), como pedía R14100.

**El segundo número.** Es (color del bloque 1) + (SU(6) del bloque 2), módulo 3. Es el de las madres C y D de `core-source`; el primero es el de A y B. Las madres C y D tienen todos sus campos con el segundo número igual a 0.

**Dónde viven nuestras fuerzas.** *Numerical, en la lectura guardada.* Color y débil están dentro del SU(6) del bloque 2. Y tiene ahí norma² 5/6, más una raíz de la E6 oculta (norma² 2) que ninguna partícula sin masa siente. De ahí k_Y = 5/3 + 4 = 17/3. Es, por tanto, una lectura SU(5) dentro de SU(6).

**Las familias.** *Numerical, en esa lectura.* Entre paréntesis, (SU(6), SU(3), SU(2)) de cada bloque:

| Copias | Q, u, e | Clase | Números |
|---|---|---|---|
| 3, sin espejo | (1,1,1; 15b,**3**,1) | 0 | (0, 1) |
| 3, sin espejo | (1,**3b**,1; 15b,1,1) | 4 | (1, 0) |
| 2, con sus 2 espejos | (1,1,2; 20,1,1) | 3 | (0, 0) |

Los d y L vienen de (6,3,2), 12 copias, y de (6,1,2) con 3b, otras 12. Copias netas por (primer número, segundo número):

| | (0, 1) | (1, 0) | (0, 2) | (2, 0) |
|---|---:|---:|---:|---:|
| Q, u, e | 3 | 3 | 0 | 0 |
| d, L | 6 | 6 | −3 | −3 |

Un −3 con número 2 es lo mismo que 3 espejos con número 1. Son tres familias más tres parejas d + d* y tres L + H en cada columna. Es el contenido conocido 15b + 6 + 6 de SU(6), tres veces.

Dicho con el primer número: **tres familias quedan al proyectar y tres nacen en las clases nuevas.** Las tres copias son un triplete de una SU(3) oculta, distinta para cada trío. Sin el 3, (15b, 3) y (15, 3b) son bosones de la misma E7: 133 = (35,1) + (1,8) + (15b,3) + (15,3b). Esa descomposición es de manual.

**El veto.** En los campos conocidos, la suma de los dos números es la clase de SU(6) módulo 3 (comprobado), y en los netos vale 1. Un producto de n campos netos exige n múltiplo de 3 en el superpotencial. Es *invariancia SU(6)*, conocida, no una regla añadida por el 3.

- **Prohibidos** Q Q Q L y u u d e (n = 4). También L H L H si el Higgs ligero de los up es de los netos. Si es uno de los de número 2, está permitido.
- **Permitidos** u d d, Q d L y L L e. Los tres están entre los 2880, con fuerza g. También u d d u d d.
- Q u H: el número lo deja, pero los términos que existen llevan una copia (0, 0) y un Higgs de número 2.

No cubre el intercambio de bosones pesados, donde los números se restan. Hay 342 neutros con algún número distinto de 0: un valor de uno de ellos borra la regla.

**Deshacer el 3.** *Symbolic y numerical.* Divido la cuerda con el 3 por exp(2πi w·p). Es una operación solo izquierda, sin tocar ninguna fuerza.

1. Quedan los estados con k = 0, 3: la parte común.
2. Se añaden los desplazados por (w | 0), de norma 8. Tiene fase 1/3 con G y 0 con 3G. Está en la cuerda sin el 3 y no en la otra. Su triple está en las dos.
3. La parte común tiene índice 3 en la cuerda sin el 3. Luego se recupera entera, a todos los niveles.

Un detalle que no esperaba: *una operación solo de cargas izquierdas devuelve la segunda supersimetría, que es cosa de la derecha*. Pasa porque las dos mitades están pegadas por ese número.

## 5. ¿Nuevo o conocido?

| Línea | Estado |
|---|---|
| Espectros de los dos orbifolds; simetría dual y su división | de manual |
| Simetrías discretas de estas cuerdas con origen en una fuerza continua | conocido: [Beye, Kobayashi y Kuwakino](https://arxiv.org/abs/1406.4660), *solo el resumen abierto*. También [Kobayashi y otros](https://arxiv.org/abs/hep-ph/0611020), resumen |
| Unión = tres gluones de una madre | de esta línea, R11300 a R11312 |
| Familias 15b + 6 + 6 de SU(6) y su veto a Q Q Q L | conocido |
| Reparto 3 + 3 con una SU(3) oculta para cada trío, en esta cuerda | no lo he visto; **no he hecho una búsqueda completa** |

Como nada de esto es una entidad comparable a los fermiones del paso 2, he usado el último tercio en la parte 4 del encargo.

## 6. Un operador de orden tres que no sea un giro del interior (R17078 a R17081)

**Qué se pide.** Una carga conservada O que lleve una vibración del espacio a materia. Un matiz sobre la comparación: la supercorriente del paso 2 une ψ^μ con ∂X^μ, *conservando la flecha*. Quien cambia bosón en fermión es otro operador, el campo de espín, y lleva gravitón a gravitino, no a materia.

**6.1 Obstáculo a la izquierda (R17078).** *Symbolic, a mano.*

1. O conmuta con todas las condiciones de Virasoro si es la carga de una corriente de peso 1.
2. La mitad izquierda del gravitón es α₋₁^μ. La de un quark tiene carga p ≠ 0 y ninguna flecha.
3. Una corriente izquierda que las una lleva la flecha μ (peso al menos 1) y la carga p (peso p²/2 > 0). Total mayor que 1.
4. Una corriente derecha no toca la mitad izquierda. ∎

Vale para cualquier orden, 2, 3 o el que sea. Por eso **ningún quark es compañero del gravitón** en una cuerda con las cargas a la izquierda. Lo primero que se rompe si se insiste (la corriente ∂X^μ e^{ip·X}, de peso 2) son las condiciones de Virasoro.

**6.2 Presupuesto a la derecha (R17079).** *Symbolic, fracciones exactas.* Peso 1 = fantasma + flecha + interior. El fantasma e^{qφ} da −q²/2 − q, como mucho 1/2.

| Flecha | Interior | El fantasma debe dar | ¿Hay q? |
|---|---|---:|---|
| ψ^μ, 1/2 | nada, 0 | 1/2 | sí, q = −1: es el momento, no cambia nada |
| ψ^μ, 1/2 | ψ de un plano girado, 1/2 | 0 | sí, q = 0: una rotación del espacio con el interior |
| **S, 1/4** | **flujo de 1/2, 3/8** | **3/8** | **sí, q = −1/2: la supersimetría** |
| S, 1/4 | flujo de 1/3, 1/6 | 7/12 | no: pasa de 1/2 |
| ψ^μ, 1/2 | flujo de 1/3, 1/6 | 1/3 | no: q irracional |
| cualquiera | flujo de 1/6, 1/24 | 17/24 u 11/24 | no |

La segunda fila admite un orden tres: la permutación cíclica del plano del espacio con dos planos internos. Es lo que más se acerca a lo pedido. **Se rompe en la supercorriente:** para respetar G = ψ·∂X tendría que mover también X, y el espacio es infinito y los planos no. En picture −1 no hay representante físico.

**6.3 Sin carga conservada (R17080).** ¿Y si el 3 cambia cómo vibra la propia flecha, como el signo cambió ψ^μ? *Symbolic.* Las matrices reales que conmutan con las rotaciones de n direcciones son, para n ≥ 3, solo los números. De orden finito quedan +1 y −1. Con n = 2 hay fases, pero la relatividad completa en D = 4 pide n = 4. **El signo es la última operación que una flecha del espacio admite.** Para un tercio hacen falta varias copias de la flecha, y con ellas varios tiempos.

**6.4 Tres pasos de 1/2 (R17081).** Tres supercargas distintas sí llevan el gravitón a un estado de espín 1/2: 2 − 3/2. Pero eso es N = 3, y ahí la materia viene en multipletes con las dos manos y la carga de las fuerzas. Se pierde el quark distinto de su antiquark. *Conocido.*

**Qué queda abierto.** Corrientes que no son locales (espín 4/3 de Argyres y Tye, ya en `core-order3`), que conservan la flecha; y cuerdas con cargas también a la derecha. 6.1 no cubre las simetrías que solo aparecen fuera de la serie.

## 7. Límites

- Una sola cuerda y una lectura. Las frases sobre familias no son generales.
- Los niveles están contados hasta α′M²/4 = 1/2, con helicidades; por representaciones, solo los sin masa.
- La lista de quarks es la de `core-source`. No hay segundo programa para ella. Los 692 campos, 720 × 4 términos y 234, 242, 242, 234 coinciden con lo guardado.
- El veto a cuatro campos no dice nada de los términos con neutros encendidos.
- No he buscado anomalías de la parte común: no es una cuerda por sí sola.
- De la lista de 32 frases, la cuerda *sin el 3* incumple «materia distinta de antimateria», a propósito: es el control.
- Ejecutado: `build_three.py all` y `ruff`. Ni pytest ni Lean.

## 8. Registro propuesto

| ID | Título | Estado |
|---|---|---|
| R17067 | Same E8 x E8 x E6 string divided by g and by g^3 only: the order-3 part removes one gravitino and 182 gauge bosons, adds no massless boson of spin 1 or 2, and adds 306 chiral fields | numerical |
| R17068 | Levels alpha' M^2/4 = 1/3 are empty without the order-3 part and hold 86472 states of spin 0, 1/2, 1 with it; level 1/6 exists in both | numerical |
| R17069 | Two massless matter fields can meet a resonance at levels 1/6 and 1/3 only with the order-3 part and only if a field carries its dual number; without it the first massive one is at 1/2 | numerical |
| R17070 | Of the 2880 cubic terms 1440 need the order-3 part: 720 with numbers (0,1,2) and 720 with (1,1,1), the latter with the colour epsilon; in the stored reading they hold Q d H, L L e and u d d | numerical |
| R17071 | The four-fermion amplitude of any cubic term is u/(s t) at low energy, so its strength is g, twisted or not | symbolic |
| R17072 | The dual number k mod 3 equals w.p with w twice a root of one E8 block: a left charge, exact at every mass | symbolic |
| R17073 | It is the centre element (SU(6) class) - (SU(3) class) of one block; in the stored reading SU(6) holds colour, weak and Y and SU(3) is hidden; it is not B, L, B - L nor colour, since copies of Q differ in it | numerical |
| R17074 | Dividing by it, a purely left rotation that fixes every force, gives back the N = 2 string without the order-3 part | symbolic |
| R17075 | In the stored reading the six net families are two hidden triplets: three copies in class 0 from (15b,3) of one block, left by the projection of E7, and three in class 4 from the SU(3) of the other block | numerical |
| R17076 | In this reading the sum of both numbers on known fields is the SU(6) class mod 3, so superpotential terms of net known fields need multiples of three fields: Q Q Q L and u u d e are forbidden, u d d, Q d L and (u d d)^2 allowed; it is SU(6) invariance | numerical; the consequence is symbolic |
| R17077 | u d d and Q d L are present at strength g in this reading, so the number does not protect the proton | numerical |
| R17078 | With charges on the left side, no conserved charge from a weight-one current takes the graviton to a charged particle, of any order | symbolic |
| R17079 | On the right side the weight budget 1 = ghost + index + spectral flow closes for flow 1/2 with the spinor index and for no flow of 1/3 or 1/6 | symbolic |
| R17080 | A real vector of three or more directions admits only +1 and -1 as finite-order operations commuting with rotations, so an order-3 moding of spacetime vibrations breaks Lorentz invariance | symbolic |
| R17081 | Three supercharges join graviton and spin 1/2 but force N = 3 and matter of both hands | literature, not reopened |

R17082 a R17086 quedan libres.

## 9. Siguiente paso exacto

Comprobar en **M30** si sus tres familias también cuelgan de SU(3) ocultas. Es un cálculo sobre su lista guardada, sin búsqueda: representación oculta y número de cada Q, u, d. `core-heavy` ya sabe que la Q pesada sale de un SU(9) y las ligeras de un E6 cortado en SU(3)³. Si las tres copias no son un triplete oculto, la frase «familias = colores de una SU(3) oculta» queda como propiedad de la cuerda de exp(2πiY). Si lo son, da un criterio para elegir: *una sola SU(3) oculta con materia, y romperla para separar masas*.

## 10. Estado para el mapa

- Cuerda E8 × E8 × E6 con exp(2πiY) en los dos E8: **en reserva**, laboratorio. Seis familias, k_Y = 17/3, protón sin proteger.
- Operador de orden tres de gravedad a materia, como carga conservada y con cargas a la izquierda: **descartado** (6.1), un autor.
