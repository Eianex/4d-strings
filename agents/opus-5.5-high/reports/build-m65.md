**Qué se ha construido:** la lista completa de partes ocultas que admite M65 sin tocar lo visible. Es corta: de 95 parejas de desplazamientos solo cierran 3, que dan 9 cuerdas. *Ninguna tiene a la vez tres familias y dos fuerzas ocultas limpias.*
**Qué elección cambia:** M65 **no** pasa a cuerda de trabajo. Cambiar el desplazamiento oculto no la arregla. Tampoco la arregla su fuerza SU(3) sola: pide una intensidad que sus propias fuerzas no permiten.
**Qué es nuevo y qué es comprobación:** nuevos en este repositorio, la lista cerrada, que las parejas de fuerzas *distintas* solo salen con otro número de familias, y el choque entre la escala que pide el top y la que da M65. Conocidas, la carrera de dos fuerzas y la fórmula del gravitino.
**Elegido y calculado:** elegidos, los puntos B y C de la pasada anterior y sus variaciones. Calculados, el cierre, las familias, la materia oculta, la intensidad que piden las fuerzas y el tope del gravitino. *No* calculados, los coeficientes.

# build-m65: ¿cabe una segunda fuerza oculta en M65?

M65 es el nombre nuevo del «contenido 23» de [build-sisters](build-sisters.md): la cuerda de dos copias con un top por regla y las tres fuerzas casi juntas.

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R17477 a R17488, solo propuestas. Un autor, un programa, sin lector. Programa: [build_m65.py](../scripts/build_m65.py). Salida: [build_m65.txt](../data/build_m65.txt).

## 1. Lo primero: el choque de escalas

**Paso 1. Lo que pide el top.** El coordinador da supercompañeras de unos 10⁸ GeV o más.

**Paso 2. Lo que da una fuerza oculta.** Su tamaño C es 3 para SU(3) y 4 para SU(4). Con x = 1/α de nuestras fuerzas en la cuerda, el gravitino más pesado posible es

  M³ × exp(−π x / C) ÷ M_P².

M es la escala de la cuerda. En M65 nuestras fuerzas suman dos copias y la oculta es una sola, y por eso aparece π y no 2π. *Es un orden de magnitud.*

| Fuerza oculta | Tope con x = 18 | Tope con x = 21 | Tope con x = 23 | x máximo para 10⁸ GeV |
|---|---:|---:|---:|---:|
| SU(3) | 3 × 10⁸ | 9 × 10⁶ | 10⁶ | **18,9** |
| SU(4) | 3 × 10¹⁰ | 2 × 10⁹ | 4 × 10⁸ | 24,6 |

**Paso 3. Lo que piden nuestras fuerzas.** Con supercompañeras de 10⁸ GeV, moví los tamaños de los puntos B y C uno a uno, dentro de D = 0. Son 24 casos.

| | B | C |
|---|---:|---:|
| x que piden las fuerzas | 21,4 a 23,8 | 21,6 a 24,5 |
| Tope del gravitino (GeV) | 4 × 10⁵ a 6 × 10⁶ | 2 × 10⁵ a 5 × 10⁶ |
| Gravitino con las masas ocultas halladas (GeV) | 100 a 5000 | 0,2 a 40 |
| Fuerzas dentro de ± 1,2 | 7 de 11 | 2 de 13 |
| Bottom retrasado lo bastante | 0 de 11 | 0 de 13 |

**Respuesta: con SU(3) no son compatibles.** El tope se queda entre 15 y 500 veces por debajo. Con las masas halladas, mucho más. Bajar la petición a 10⁷ GeV roza el tope, pero las masas halladas siguen dando 10⁴ GeV como mucho.

**¿Es el primer fallo?** Es *independiente* del dilatón y llega igual de pronto. Depende de los puntos mirados, así que no es un teorema.

**Con SU(4) la escala sí cabe.** Pero en el punto A la paridad del protón deja cuatro unidades de materia oculta sin masa, justo el número de la fuerza. En ese caso no sale el empujón sencillo sobre el dilatón. *Sigue sin resolver.*

## 2. Qué desplazamientos ocultos caben

**Paso 1. Qué es fijo.** Lo visible de M65 ocupa dos bloques: el primer E₈, con el candado, y el E₆, con la segunda copia. El segundo E₈ es solo oculto. Es la única pieza que se puede cambiar.

**Paso 2. Cuántas opciones hay.** Dos desplazamientos de orden tres en un E₈, contando una vez los que son el mismo por simetría: **95 parejas**. La lista es finita y completa para operaciones de orden tres.

**Paso 3. Qué pide el cierre.** Son tres cuentas, una por cada producto: primero con primero, segundo con segundo y primero con segundo. Lo visible ya fija su parte, y lo oculto tiene que completar.

- La primera la cumplen 29 de 95.
- Las tres a la vez, **3**.

**Paso 4. La elección que queda.** Cada una admite tres fases. Total, 9 cuerdas.

| Pareja | Fuerza oculta | Familias netas, según la fase |
|---|---|---|
| 1 | SO(14) | 0, 0, 0 |
| 2 | **SU(6)** | **3** (M65), 12, **3** (contenido 24) |
| 3 | **SO(8) × SU(3)** | **6, 6, 6** |

La otra cuerda de tres familias es el contenido 24, que ya no tenía vacío hallado.

## 3. Lo más cerca que se llega

**La pareja 3 tiene justo lo que buscaba:** dos fuerzas distintas, SO(8) de tamaño 6 y SU(3) de tamaño 3, sin nada nuestro atado.

- SO(8) lleva materia 18 y SU(3) lleva 9.
- Por unidad de tamaño, 18/6 = 3 y 9/3 = 3. *Empatan, y el filtro de `build-race` admite el empate.*

**Pero tiene seis familias netas en las tres fases.** El número neto no cambia al encender campos. Serían tres familias más, quirales, sin masa propia posible. Los neutrinos ligeros medidos son tres, y un cuarto quark pesado de ese tipo ya no encaja con cómo se produce el Higgs. *Aquí sí manda el experimento.* Queda anotada como abierta por si otra operación divide las familias por dos.

## 4. ¿Y si se afloja lo visible?

Repetí la cuenta en la lista entera de cuerdas con dos copias: 72 594, con todos los candados y todas las formas de la segunda copia. Miro las que pueden fundir las dos copias y tienen el mismo número neto de cada partícula.

| Segunda copia en | Tres familias, fuerzas del bloque oculto | Cuerdas |
|---|---|---:|
| E₆ | SU(4) × SU(4) | 108 |
| E₆ | SU(6) | 36 |
| segundo E₈ | SU(3) × SU(3) | 360 |
| segundo E₈ | SU(3) | 36 |

**Con tres familias, las dos fuerzas son siempre iguales, o hay una sola.** Dos iguales no hacen carrera: sus empujones tienen el mismo exponente.

Con la segunda copia en E₆, las parejas *distintas* existen, pero con otras familias:

- SO(10) × SU(2), con 2 o 4;
- SU(3) × SU(6), con 4 o 6;
- SO(8) × SU(3) y E₆ × SU(3), con 6.

**¿Razón o agotamiento? Agotamiento.** La lista es completa, pero no tengo un argumento corto de por qué tres familias prohíbe dos fuerzas distintas.

## 5. ¿Y partir la SU(6) que ya tiene M65?

La SU(6) lleva 6 copias de materia de dos índices (15) y 12 de un índice (6). Todas son neutras para nosotros.

| Se conserva | Tamaños C | Materia sin pareja | Resultado |
|---|---|---:|---|
| SU(3) × SU(3) | 3 y 3 | 18 y 18 | no se hacen fuertes |
| SU(4) × SU(2) | 4 y 2 | 12 y 12 | no |
| SU(3) × SU(2) | 3 y 2 | 12 y 9 | no |
| SU(2) × SU(2) | 2 y 2 | 0 | iguales y pequeñas: gravitino de cientos de GeV como mucho |
| **Sp(4) × SU(2)** | 3 y 2 | **0** | limpia, pero *ver abajo* |
| **Sp(6)**, una sola | 4 | **0** | limpia, pero *ver abajo* |

Sp(6) y Sp(4) son fuerzas que se conservan cuando se encienden solo campos de tipo 15. Parecían la salida: Sp(6) sola llegaría a 2 × 10⁹ GeV.

**Por qué no valen.** Los 15 llevan cargas de otros U(1). Para compensarlas con D = 0 hay que encender también los 6, y un 6 rompe Sp(6). Si no se encienden, sobran al menos **seis U(1) sin masa**, seis fotones de más. Con la paridad del protón sobran siete, en las 1 664 paridades miradas. *Eso no depende de los tamaños.*

Sp(4) × SU(2) pide lo mismo, así que cae con ella. Además falla el filtro de la carrera: la mayor lleva 5 por unidad de tamaño y la menor, 7.

## 6. La carrera

No hay ninguna cuerda en la que correrla. *No he buscado vacío ni punto de equilibrio nuevos*: los pasos 3 y 4 del encargo pedían una candidata, y no la hay. De la pregunta del paso 4 queda contestada la parte de la escala, en el apartado 1.

## 7. Ficha de M65

| | Estado |
|---|---|
| **Por regla** | un solo top a primer orden; k_Y/k₂ = 5/3; cargas enteras; tres familias netas |
| **Por elección** | el desplazamiento oculto, la fase, la paridad, los campos encendidos y sus tamaños, qué trozo de SU(6) queda |
| **Se cumple, elegido** | D = 0; ningún término F de 3 a 7 campos; vía rápida del protón cerrada |
| **Casi** | las tres fuerzas: ± 0,5 en el mejor punto guardado, ± 0,3 en la mejor variación |
| **Falla: dilatón** | una sola fuerza oculta, sin otra posible en su clase |
| **Falla: escala** | con SU(3), gravitino de 6 × 10⁶ GeV como tope frente a 10⁸ |
| **Falla: bottom** | igual de fuerte que el top en los 24 casos mirados |
| **Abierto** | Higgs sin proteger; vía lenta del protón; el caso SU(4) con cuatro unidades de materia |

## 8. Veredicto

- **M65 queda como candidata en reserva**, no como cuerda de trabajo. Es el mejor ejemplo de la regla del top con dos copias.
- **La vía «cambiar el desplazamiento oculto» está cerrada**, por agotamiento, para operaciones de orden tres.
- **Lección para la clase:** tres familias, dos copias y una carrera de dos fuerzas no caben juntas en estas 72 594 cuerdas.

## 9. Límites

- Un autor y un programa. Los grupos y las familias son cuentas exactas; las masas usan 3,5 por valor y coeficientes desconocidos.
- El gravitino es Λ³ / M_P², un orden de magnitud. Un factor 10 no salvaría los puntos hallados. Sí rozaría el tope en los mejores casos.
- Tomo las supercompañeras del tamaño del gravitino. Las de las fuerzas pueden ser más ligeras.
- La variación de tamaños sube o baja uno cada vez. No cubre todas las combinaciones.
- En el apartado 5 solo he mirado los trozos de la tabla.
- La petición de 10⁸ GeV la uso como me la han dado.
- No he entrado en las masas de los leptones.
- *Nuevo* es nuevo en este repositorio; no he buscado bibliografía.

**Ejecutado:** `list`, `all` (sobre la lista de `build_onetop.py two`, rehecha), `inside`, `symplectic`, `scale` y `joint`. `ruff` limpio. Ni pytest ni Lean.

## 10. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R17477 | With the visible part of M65 fixed, 95 pairs of order-three hidden shifts exist up to symmetry, 3 close, and with the three phases they give 9 strings | numerical, complete list |
| R17478 | Of those 9 only two have three net families, M65 and content 24, both with hidden SU(6); SO(8) x SU(3) always gives six and SO(14) none | numerical, complete list |
| R17479 | The SO(8) x SU(3) sister of M65 passes the matter filter of the race with a tie, 18/6 = 9/3, with nothing of ours tied, but has six net families in all three phases | symbolic counting |
| R17480 | In the 72594 strings with two copies, three net families with both joins come only with the hidden blocks SU(4) x SU(4), SU(6), SU(3) x SU(3) or SU(3): never two unequal forces | numerical, complete list of its class; no short reason |
| R17481 | Splitting the hidden SU(6) of M65 into SU(3) x SU(3), SU(4) x SU(2) or SU(3) x SU(2) leaves matter without partner that stops both forces from becoming strong | symbolic counting |
| R17482 | Keeping Sp(6) or Sp(4) x SU(2) in M65 leaves all hidden matter paired but at least six extra massless U(1)s, seven with the proton parity | numerical, linear programs |
| R17483 | With two visible copies and one hidden one a gravitino of 1e8 GeV asks 1/alpha below 18.9 for hidden SU(3) and 24.6 for SU(4) | heuristic, order of magnitude |
| R17484 | In 24 sets of sizes of two points of M65 with superpartners at 1e8 GeV the forces ask 1/alpha 21.4 to 24.5, so the hidden SU(3) gives at most 6e6 GeV, and 0.2 to 5000 GeV with the masses found | numerical, one loop, heuristic scale |
| R17485 | In none of those 24 sets is the first-order bottom suppressed enough | numerical counts, heuristic sizes |
| R17486 | The hidden SU(4) of M65 can reach 1e8 GeV by scale, but its parity leaves light matter of index 4 and no simple condensate | heuristic, open |
| R17487 | M65 stays in reserve and is not the working string | judgement |
| R17488 | Changing the order-three hidden shift cannot give M65 a second clean hidden force | numerical, exhaustion |

R17489 a R17496 quedan libres.

**Mapa:** M65, «candado con dos copias, oculta limpia», *en reserva*; falla en el dilatón y en la escala. «Otro desplazamiento oculto para M65», *cerrada por agotamiento*. Hermana SO(8) × SU(3) con seis familias, *abierta*. La regla del top, *viva*.

## 11. Siguiente paso

Uno: **añadir a M65 una tercera operación de orden tres que solo toque el segundo E₈ y traslade un plano.** Puede partir la SU(6) y, a la vez, tratar distinto a los tres planos, algo que un desplazamiento solo no hace. Primero, a mano: si esa traslación respeta la regla del top y las tres familias, y cuántas opciones hay. La misma cuenta diría si divide por dos las seis familias de la hermana SO(8) × SU(3). *Es una idea por comprobar.*
