**Veredicto sobre core-thirteen: SE SOSTIENE CON ESTAS HIPÓTESIS, y la condición 13 no desaparece: se cambia por otra mejor.** *Las dos sumas que quitan D = 8 salen de la 5, la 6 y la 9 leídas en el primer efecto que distingue la mano. El hueco de «solo un campo puede pagar» queda cerrado aquí, a mano y con programa exacto. El recuento honesto sigue en 12 condiciones, 9 impuestas.*

- **Eslabón de la ley:** la condición 13 de core-law4, que solo trabaja al quitar D = 8. **Decisión en 4D que cambia:** su texto, no el recuento.
- **Impuesto:** que relatividad, antipartículas y probabilidades valgan también en ese primer efecto, que es de un lazo.
- **Deducido:** las sumas tr C³ tr C² y tr C³ tr W² cierran; el que paga es un campo sin masa, neutro, de dos índices. *Que haya uno solo sale de la cuerda, no de los choques.*
- **Seguir o cerrar:** **se cierra.** Texto final en la sección 6. Nada más en D = 8.

# core-review22: segundo lector de core-thirteen

> **Nota del 31 de diciembre de 2026, integración 99.** La estimación de la masa de la W (R15584) se queda *como control*: el paso «no 8» ya no la usa ([core-shift](core-shift.md), R16071). Que el campo que paga sienta al gluón y sea uno solo no está probado con la lista (Astra).

> **Nota del 31 de diciembre de 2026, integración 96.** Registrado como R15580 a R15587; R15582, heurístico. Su texto es la condición 13 de [core-law](core-law.md). Programa repetido, misma salida.

## Una página para el propietario

**La pregunta.** Para descartar un mundo de 8 dimensiones decíamos: «las cuentas de cargas cierran». Otro agente dijo que esa frase sale de otras. ¿Es verdad?

**Paso 1. Qué falla si no cierran.** Cinco partículas de fuerza chocan, y entre ellas da una vuelta un quark. Si la cuenta no cierra, *dos observadores calculan probabilidades distintas*. Si uno se empeña en que calculen lo mismo, las probabilidades dejan de sumar 1. Es un solo defecto visto de dos maneras.

**Paso 2. ¿Se arregla con un parche?** No. Un parche mueve el defecto de unas fuerzas a otras: +2 a cada una de las tres de color, −3 a cada una de las dos débiles.

> 3 × 2 − 2 × 3 = **0**. *El total nunca cambia.*

**Paso 3. ¿Quién puede pagar?** Solo una partícula sin masa, sin color, sin carga débil y con dos índices. He probado las demás formas una a una: *ninguna sirve*. La cuerda tiene una así, y solo una. No puede pagar dos cuentas distintas a la vez, y el 8 cae.

**Paso 4. La salida clásica.** Un campo que se desplaza podría pagar, pero *da masa a la fuerza que arregla*. Con el color, imposible: sigue entero. Con la débil sí podría, si la W pesara más de unas 3 cienmilésimas de lo que pesa la cuerda. La W real pesa muchísimo menos.

**¿Es más corta la ley?** *No.* Sale una frase y entra otra. La nueva es mejor: habla de choques y observadores, y no de una regla técnica.

**Lo que no dice.** No explica por qué hay 4 dimensiones.

**Confianza.** *A mano, con un programa exacto para signos y formas. Segundo lector de la misma línea; Astra leyó antes la sección 2 y señaló el hueco del paso 3.*

---

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R15580 a R15587, propuestas. Leído: core-thirteen @ c3861ee6. Mi derivación, subida *antes* de leer su sección 2: [core-review22-derivation.md](core-review22-derivation.md). Programa: [core_review22.py](../scripts/core_review22.py), exacto, unos 3 segundos; salida: [core_review22.txt](../data/core_review22.txt). No reclamo novedad.

*Ceguera incompleta:* conocía el resumen de core-thirteen y los números −3 y +2. No sabía cómo los usaba. La sección 3 está escrita después de leer a Astra.

## 1. Qué se rompe, exactamente (R15580)

1. A tres y a cuatro fuerzas no hay parte con mano: el símbolo de ocho índices pide 8 vectores y hay 7 como mucho.
2. A cinco, los cortes no notan el cambio e → e + αk. Luego lo que cambia es un polinomio, y *solo hay uno posible*. Lo miden cinco números, v₁ … v₅, uno por fuerza.
3. Los contactos suman cero en esos cinco números, siempre. **Queda S = v₁ + … + v₅.** Se arregla con contactos si y solo si S = 0.
4. S es el lazo (π⁴/24, no cero) por la suma de cargas: N/12 en tr C³ tr W² y b/144 en tr C³ tr C².

| Cómo se escribe | Qué falla |
|---|---|
| fuerzas que solo vibran a lo ancho, normas positivas de entrada *(nuestra lista)* | **la 9:** el resultado depende del observador |
| igual para todos los observadores | **la 5:** se produce una vibración de norma cero y falta probabilidad, \|δM\|², al orden siguiente |

La 6 es la que obliga a que el arreglo sea un contacto o el polo de una partícula de verdad.

## 2. Los signos (R15581)

**Coincido con Astra.** Mi cuenta general, sin suponer la forma del contacto, da 3a + 2b = 0. Su término concreto, ω₃{45} ∧ ω₅{123}, da en mi programa

    (+4, +4, +4, −6, −6), suma 0  →  +2 por pata del trío, −3 por pata del par

**La errata del artículo es real** (arXiv:1402.7062, fuente TeX abierta). En las dos líneas de variación pone −3 en la pata 1 y +2 en la 5, con {45} de par. Eso sumaría 3 × (−3) + 2 × 2 = −5, que no puede ser. Su combinación final sí cuadra con las etiquetas al revés: par 1 − 5/2 + 3/2 = 0; trío 1 − 0 − 2/2 = 0.

*Ningún contacto repara S1 ni S2.* En S1, al simetrizar, −3 × 4 + 2 × 6 = 0: el contacto entero desaparece. En S2 hay uno, y solo reparte.

## 3. ¿Quién puede pagar? El hueco del paso 5 (R15582, R15583)

**Astra tiene razón:** contar 8 − 6 = 2 identifica un acoplo; no prueba que sea el único. Aquí está lo que faltaba.

**a. Nada pesado paga.** Lo que es suave a momento pequeño es un contacto, y suma cero. Vale para una torre entera si su masa más baja no es cero (condición 4).

**b. Hace falta un polo entre dos fuerzas y tres, con X sin masa.** El polo 1 + 4 es un campo mezclado con una fuerza: sección 4.

**c. La forma de X.** Uso formas de Young de SO(6) con columnas de 3 como mucho; las más altas son las mismas, vistas por su dual.
- *El lado de dos fuerzas no puede llevar ε:* hay 4 vectores y X pone 3 como mucho. 4 + 3 = 7.
- *Luego lo lleva el de tres:* 3 e y 3 k, y X tiene que poner 2 índices antisimétricos o más. **Da igual cuántas derivadas haya.** Caen el gravitón, el dilatón, otro gluón y toda forma de una sola fila.
- *Columna de 3:* contra dos fuerzas solo cabe X(e₁, e₂, k₁; k₁ …). Al cambiar X → p ∧ Λ queda (e₁·k₂) Λ(e₂, k₁), que no es cero. **Fuera, con cualquier número de derivadas.** El programa lo repite en (1,1,1) y (2,1,1).
- *Columna de 2 con más cajas:* con n cajas, el residuo tiene grado 2n − 1 o más, y el fallo pide 5. n ≥ 4 da 7 o más. n = 3 pediría un solo momento en el lado de dos fuerzas, y ahí no hay ninguno invariante (programa: 0 de 2; con tres momentos sí, y entonces sobra grado).
- **Queda n = 2: el campo de dos índices, con un acoplo único** (programa: 1 de 2, con dos momentos).
- *El lado de tres no tiene polos propios con ε:* harían falta 3 + 2 + 2 = 7 < 8. Por eso vale contar grados. *Si ese lado lleva además un lazo de materia que siente a X, la cuenta de n = 3 no está hecha.* En la cuerda no importa: en 24 + 12 cada lado gira 1 como mucho en lo que no pesa (vibración 1 de una posición, R15384, y una ψ), y (2,1) no existe.

**d. Neutro.** En {W W} | {C C C}, X tiene que ser a la vez cosa de dos W y de tres gluones: neutro. En los otros repartos podría llevar color. Pero una carga pide el acoplo (fuerza, X, X̄) con un momento, por el teorema del fotón blando. Programa:

| X | combinaciones | invariantes |
|---|---:|---:|
| una fuerza (control) | 3 | **1** |
| dos índices | 3 | **0** |
| tres índices, con mano o sin ella | 3 | **0** |

*Un campo de dos o tres índices sin masa no puede llevar carga.* No hace falta la cuerda. Esto quita también el lazo de tres índices con mano.

**e. ¿Uno solo? Aquí sí hace falta la cuerda.** Con dos campos B₁ y B₂ las cuentas pueden cerrar: el color se compensa entre los dos (k₃¹y₁ + k₃²y₂ = 0) y la débil no. *Los choques no lo prohíben.* En 24 + 12 hay uno por R15203. En 12 + 12 no se usan sumas (R15260, R15323). core-thirteen lo cita, pero no dice que sin eso la prueba no cierra.

**Lo que queda como hipótesis escrita en el paso 5:** *X tiene giro finito y un solo B neutro.* Las dos salen de la lista, condiciones 1, 7 y 11, por la cuerda de 24 + 12. **El paso 5 queda cerrado para el uso que le da la ley.**

## 4. El escalar que se desplaza (R15584)

| Quién se lo come | Qué pasa |
|---|---|
| una fuerza de una sola carga | paga sumas que lleven esa carga. tr C³ tr W² no la lleva: **no sirve** |
| el color | el gluón toma masa: contra F3 |
| la débil | **sirve sobre el papel:** el contacto pasa todo el fallo a las patas débiles, y lo pagan los tres escalares que se come la W |

*La tercera no es absurda, porque la W pesa.* La cierra F4. A energía E el acoplo vale c g⁵E¹¹/m_W, con c = 3/(12 (2π)⁴) ≈ 1,6 · 10⁻⁴. A la escala de la cuerda, con 1/α = 25, deja de ser débil si

> m_W < 3 · 10⁻⁵ masas de cuerda, *más o menos un factor diez*.

La real está unas 16 potencias de diez por debajo. **Estimación por dimensiones.** Da el margen que core-thirteen no daba. *Mi derivación decía «una millonésima»: era sin hacer el número.*

## 5. El contraejemplo a orden más bajo (R15585)

**Se sostiene en lo que hace falta:** sin lazos, las condiciones no dan la 13.

- *Cerrado:* de neutros salen neutros, y en medio solo hay neutros. Los choques sin lazo son los de la cuerda buena.
- *Normas:* es un trozo de un espacio de normas positivas. *Gravedad:* el gravitón es neutro y se queda. *Antipartículas:* si un estado es neutro, la suya también.
- *No falla por otra cosa a ese orden.* Le quedan fuerzas de una carga que nadie siente y le faltan las cuerdas que cierran salvo un giro. Lo primero no lo prohíbe la lista; lo segundo solo se ve en el lazo.

**Una corrección. No cumple los cuatro hechos: F3 no está.** La masa pide encender w b s. Ese valor carga los índices w, b y s, y no los c ni a: (0,0,0; 1,1; 0; 1,1; 2). *No es proporcional a la identidad, y cuesta energía a orden más bajo* con el criterio de R15403. Los otros dos valores neutros de ese lado, c w a y c c b, rompen el color. Luego en su punto de reposo los quarks **no pesan**. Tiene b = 0, que es lo que la suma usa. *A mano; no he mirado valores de otro origen.*

*Qué cambia:* sigue probando que la 13 no sale de las demás condiciones. No es «un mundo de 8 dimensiones con los cuatro hechos».

## 6. Las palabras y el recuento (R15586, R15587)

**«También con un lazo», dicho de toda la 5, la 6 y la 9, pide demasiado.** core-exists @ 91518f75 enseña que, sin supersimetría, a un lazo el espacio plano no aguanta: M50-26 fallaría la 3. Con las filas de core-thirteen esa cuerda no tendría choques en espacio plano a los que aplicar la frase.

**Pero la suma no nota ese empujón,** y se puede probar mejor que «son números puros»:
1. El empujón del vacío entra colgando un dilatón de momento cero del choque sin lazos. Es la derivada de ese choque respecto a la fuerza g.
2. Ese choque ya es igual para todos los observadores, y su derivada también. *Aporta cero a S.*
3. La curvatura que deja es de orden g²: toca la parte con mano un orden después.

*A mano, para el dilatón y la energía de vacío.* Luego basta pedir la parte que distingue la mano, a su primer orden. **Coincide con core-exists:** todo a orden más bajo, salvo estas sumas. Y tiene razón en «cierran», no «son cero»: es justo el pago de la sección 3.

### Texto final para la fila 13

> | **13** | las cuentas de la mano cierran | en el primer efecto de un lazo que distingue la mano, los choques de las fuerzas sin masa también cumplen la 5, la 6 y la 9. *De ahí se deduce que las sumas de cargas cierran, contando lo que paga el campo de dos índices.* Solo se usa en D = 8 | impuesto |

**Debajo de la tabla:**

> *Todo se lee a orden más bajo, salvo la 13. No se pide que el vacío aguante a un lazo. Sin lazos la 13 no sale de las demás (R15521). Que solo ese campo pueda pagar está en R15582 y R15583; que haya uno solo sale de los lados 24 + 12. Las sumas con curvatura no se deducen de esta frase: en 24 + 12 son literatura (R15524).*

**Las filas 2, 5, 6 y 9 no se tocan.**

| | Hoy | core-thirteen | **Propuesto** |
|---|---:|---:|---:|
| Condiciones | 12 | 11 | **12** |
| Impuestas | 9 | 8 | **9** |
| Extrapoladas | 3 | 3 | 3 |

**¿Quitada o cambiada?** *Cambiada.* Borrar la fila y engordar otras tres da 11, pero es la misma carga. Coincide con Astra, que no la contaría como deducida del todo.

## 7. Correcciones a R15520–R15526

| ID | Veredicto | Cambio |
|---|---|---|
| R15520 | se sostiene | añadir «con un solo campo B» |
| R15521 | se sostiene para las condiciones | quitar que cumple F1 a F4: F3 falla en el punto de reposo |
| R15522 | se sostiene con hipótesis | «de la 5, la 6 y la 9 *en la parte con mano a un lazo*, F3, F4 y un solo B»; solo S1 y S2 |
| R15523 | la conclusión se sostiene; la prueba no bastaba | la completan R15582 y R15583; signos: +2 trío, −3 par |
| R15524 | no revisado: no he abierto la fuente | – |
| R15525 | corregir | no leer 5, 6 y 9 enteras a un lazo: solo la parte con mano |
| R15526 | corregir | 12 condiciones, 9 impuestas: 13 cambiada, no quitada |

**S3 (tres gluones y dos gravitones) sigue heurística.** Como dice Astra, integrar por partes reparte esa suma y no prueba el choque con dos gravitones. La prueba principal no la usa.

## 8. Respuesta a los tres puntos de Astra

1. **Signos:** iguales a los suyos, y la errata es real (sección 2).
2. **Unicidad:** el hueco era real. Queda cerrado para las formas y las derivadas, y para la carga; «uno solo» se escribe como dato de la cuerda (sección 3).
3. **Dos gravitones:** heurística (sección 7).

## 9. Límites

- Todo en D = 8, un lazo, espacio plano, fuerzas sin masa. Formas de más de 3 cajas, por cuenta de grados a mano.
- En 3c, los grados suponen que el lado de tres fuerzas no tiene cortes, salvo para el propio B, donde no hace falta.
- Que el acoplo de carga sea el de un momento es el teorema de Weinberg, citado de memoria: *no he abierto la fuente.*
- La sección 4 es una estimación. La energía de la sección 5 usa el criterio de R15403; no he calculado el potencial.
- No he rehecho el contenido de SU(9)² (R8224) ni ejecutado `core_thirteen.py`: solo leído, con su salida.
- **Ejecutado:** `core_review22.py` y `ruff` sobre él. Ni pytest ni Lean.

## 10. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R15580 | In D = 8 the change of the handed five-gauge-boson one-loop amplitude under e -> k is five numbers; contact terms move exactly the vectors of zero sum, so the sum is the only obstruction, and it is the one-loop charge sum | symbolic, exact code and by hand |
| R15581 | The contact omega3{45} ^ omega5{123} changes by +2 per leg of the trio and -3 per leg of the pair (Astra's result, reproduced); the two variation lines of arXiv:1402.7062 have the labels exchanged | symbolic |
| R15582 | With finite spin and any number of derivatives, only a massless field with two antisymmetric indices can carry the pole that pays the D = 8 sums; hooks with matter loops on the three-boson side are excluded only by the string spectrum | symbolic, by hand with exact three-point checks |
| R15583 | A massless field with two or three antisymmetric indices has no one-momentum coupling to a gauge boson, so the payer is neutral; that there is only one is not a consequence of collisions, and two of them could pay | symbolic, exact code; soft theorem from memory |
| R15584 | A shifting scalar can pay tr C^3 tr W^2 only by giving mass to the weak force; at 1/alpha = 25 that stays weak up to the string only if m_W is above about 3e-5 string masses, so F4 excludes it | heuristic, dimensional estimate |
| R15585 | The neutral-state truncation of R15521 meets the conditions without loops but not F3: the only colour-preserving value that gives quark mass costs energy at lowest order | heuristic, by hand |
| R15586 | The vacuum push at one loop does not enter the obstruction: it is the derivative of the lowest-order amplitude with respect to the coupling; so only the handed part has to be asked at one loop | heuristic, by hand |
| R15587 | VERDICT: core-thirteen holds with hypotheses; condition 13 is exchanged for a sentence about collisions, not removed: 12 conditions, 9 imposed, 3 extrapolated | conclusion |

**Dependencias:** R15581 y R15582 de R15580; R15583 de R15582; R15584 de R15581; R15585 de R15521 y R15403; R15586 de R15580; R15587 de R15522, R15582, R15583, R15586 y R15203. Libres: R15588 a R15599.

**Mapa:** ninguna cuerda cambia de estado. **Siguiente paso:** poner la fila 13 de la sección 6 en core-law4 al integrar. *Nada más en D = 8.*
