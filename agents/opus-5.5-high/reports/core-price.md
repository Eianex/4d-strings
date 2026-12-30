- **Eslabón de la ley:** paso 3, 24 × 1/6 = 4. ¿Qué propiedad física *es* el tercer paso? **Decisión en 4D que cambia:** el precio 1/6 pasa a llamarse «la cuerda es supersimétrica, o le falta serlo por un solo signo». Es elegir una clase de cuerdas.
- **Impuesto:** cuerda cerrada débil, D = 4, lado con espín del paso 2, un solo vacío. Solo cuatro cuerdas de prueba: B, R9591, M50 y la quíntica.
- **Deducido:** carga común con valores enteros ⇔ el operador de medio espín de ese lado vuelve igual, o con el signo cambiado, al dar una vuelta alrededor de cualquier partícula.
- **Seguir o cerrar: se cierra.** La propiedad existe, pero ningún hecho observado la exige y la materia no la necesita (cuerda B).

# core-price: qué propiedad es el tercer paso

## Una página para el propietario

**La pregunta.** Un quark paga 1/6 si la cuerda tiene por dentro una *carga común* que vale un número entero en las fuerzas y en el Higgs. ¿Qué significa eso físicamente?

**Paso 1. La cuerda que lo pone en duda existe.** La cuerda B tiene materia de una sola mano y no tiene esa carga. La he rehecho con otro programa: es consistente a un lazo, da 12 familias y no tiene taquión si es grande. *Así que la materia, sola, no obliga a pagar 1/6.*

**Paso 2. La propiedad.** El lado con espín tiene un operador de medio espín: convierte un bosón en un fermión. Demos una vuelta con él alrededor de una partícula y miremos cómo vuelve.

| Cómo vuelve | Cuerda | ¿Carga común? | ¿Entera? | Precio de la materia |
|---|---|---|---|---|
| igual | quíntica | sí | **sí** | **1/6** |
| con el signo cambiado | M50 | sí | **sí** | **1/6** |
| con un cuarto de vuelta de fase | R9591 | sí | no | mezcla: 1/2, 1/6 y 1/8 |
| convertido en otro distinto | B | **no** | – | no hay un precio común |

*Regla: si vuelve igual o con el signo cambiado, la carga es entera y la materia paga 1/6. Y al revés.*

**Paso 3. Qué quiere decir.** «Vuelve igual» es supersimetría: cada partícula tiene su compañera. «Vuelve con un signo» es una cuerda a la que solo le falta eso. Se quita la mitad de estados que da el signo malo, se añaden las compañeras de la otra mitad, y sale una cuerda supersimétrica.

    precio 1/6 = supersimetría, quitando como mucho un signo

**¿Se puede medir?** No de forma decisiva.

- Sin el signo habría compañeras de la misma masa. No se ven.
- Con el signo, las compañeras no están en ningún nivel, y no queda ninguna igualdad de masas que comprobar.
- La energía del vacío no sale cero ni pequeña: en M50 vale +0,116 en unidades de cuerda.
- Ver compañeras ligeras tampoco lo probaría: en trozos pequeños, B también parece supersimétrica.

**Los tres pasos, dichos con honradez.**

1. Vibrar: 24 direcciones. Lo fuerza la consistencia, con hipótesis.
2. Media unidad de espín: 8 direcciones. Lo pide que existan electrones.
3. Tres planos que giran: 2 direcciones, D = 4. Lo piden los quarks de una mano. **El precio 1/6 es un añadido que nadie fuerza.**

**Confianza.** *Demostrado a mano, con una pieza de la literatura; comprobado con código. Un autor de esta línea, sin revisión externa.*

---

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R14740 a R14749, solo propuestas. Orden más bajo en la fuerza de la cuerda. Programa: [core_price.py](../scripts/core_price.py), 21 segundos. Salida: [core_price.txt](../data/core_price.txt). Sin pretensión de novedad: el ingrediente (flujo espectral) es conocido.

| Impuesto | Observado | Deducido | Contraejemplo |
|---|---|---|---|
| cuerda heterótica débil, D = 4, vacío único | quarks de una mano; ninguna compañera vista | propiedad P ⇔ carga común entera ⇒ 1/6 | «mano ⇒ 1/6»: B. «Sin taquión ⇔ carga entera»: M50 con líneas y R9591 |

**Palabras.** *J*: la carga común, corriente derecha de peso 1 que completa la supersimetría de superficie a N = 2; con contenido 9 su nivel es 3. *q*: su valor. *s*: el espín exterior, de nivel 1. *Bosón* y *fermión*: en el espacio. *S (hipótesis)*: J existe y q es entero en todos los bosones.

## 1. Segunda lectura de la cuerda B (R14740): se mantiene

El programa antiguo no se ha leído; sí su tabla de definición y su salida guardada.

**1.1 Cierra sobre espinores.** Los levantamientos son γ₁γ₂γ₃γ₄, γ₃γ₄γ₅γ₆, γ₂γ₄ y γ₄γ₆. A mano:

- Cuadrados: g₁² es la vuelta e₁ + e₅ y (γ₂γ₄)² = −1. g₂² = e₃ + e₅ y (γ₄γ₆)² = −1. Los de θ₁ y θ₂ son 1, sin vuelta.
- g₁ y g₂ anticonmutan como espinores; como movimientos difieren en e₄.
- g₁ y θ₂ anticonmutan, y difieren en e₅. g₂ y θ₁ anticonmutan, y difieren en e₃ + e₄.
- Las demás parejas conmutan, con vueltas de signo +.

Todo cuadra con «signo − al dar la vuelta en 4 y en 5», y solo con eso hace falta. *Código:* 256 productos, 0 choques.

**1.2 Es invariante modular a un lazo.** La función es la suma sobre parejas de movimientos (a, b) que conmutan:

    Z = (1/1024) Σ caja(a,b) × E₈(v,w) × E₈(0,0) × conj[ Der(v,w) ]

1. Dos elementos de Spin(6) que conmutan están en un mismo toro. Así cada pareja se escribe con dos desplazamientos v y w.
2. Izquierda y derecha llevan *los mismos* v, w. Bajo τ → τ+1 cada lado gana la fase exp(±iπ v·v), y la condición es V·V − v·v = 0 y V·W − v·w = 0. Se cumple por ser V = v.
3. Cambiar v en un vector del retículo tampoco deja fase, por lo mismo.
4. Las seis cajas son integrales sobre caminos en un toro real: no llevan fase. ∎

*Código, dos puntos τ y seis radios distintos:* error 2·10⁻¹⁵ a 6·10⁻¹⁵ bajo τ → −1/τ y τ → τ+1. Ninguna pareja cierra como movimiento y falla como espinor.

**1.3 Doce familias netas.** Índice calculado con las mismas parejas y una etiqueta de SO(10): **12**. A mano: las 12 operaciones fuera de Z₂ × Z₂ tienen medio paso en una dirección quieta, luego actúan sin puntos fijos; 96 ÷ 4 = 24 y 24 ÷ 2 = 12. Los signos de espinor de los puntos fijos se relacionan por giros que conservan la orientación, y todos suman con el mismo signo.

**1.4 Sin carga común.** No queda ninguna 1-forma ni 2-forma. Los cuatro espinores de una mano son irreducibles (norma 1). Un campo solo derecho exige peso izquierdo 0; los sectores girados o con vuelta impar empiezan a la izquierda en 1/4 o 1/2. Con radios genéricos no hay otros. ∎

**1.5 Taquiones: la cota mejora.**

| Direcciones giradas | comienzo izquierdo, derecho | menor (vueltas)² | radio² que basta |
|---|---|---|---|
| 0, vuelta impar | −1/2, −1/2 | 1 | 2 α′ |
| 2 | −3/4, −1/4 | 1/4 | 8 α′ |
| 4 | −1/2, 0 | – | – |

Basta radio² ≥ **8** α′ en cada dirección (R14682 decía 16, que también vale). *Con radio₄² < 2 α′ sí hay taquión:* un 10 de SO(10) que da una vuelta en la dirección 4, combinación simétrica de las dos orientaciones. Así que B **no** es estable a todo tamaño.

## 2. El hueco que vio Astra, reparado (R14741)

La sección 5.3 de core-noplanes usaba exp(3iH) «porque es local con todo». Con q semientero ese campo cambia de signo alrededor de un fermión, y no toca el espín exterior. *La objeción es correcta: como estaba, no era una prueba.* Sigo su propuesta.

**Paso A. En los fermiones q es semientero (deducido).**

1. El producto de dos fermiones es un bosón, y también el de uno por el conjugado de otro. Con vacío único esos productos no son cero. Luego 2q es entero y las diferencias también: o todos los fermiones tienen q entero, o todos semientero.
2. Si todos lo tuvieran entero, la traza completa tendría periodo (1, 0) en los ángulos de (q, s). La transformación S lo convierte en un flujo con dq = 3 y dh = q + 3/2, sin tocar la izquierda.
3. El gravitón (q = 0) iría a un estado con h_L − h_R semientero. Eso contradice τ → τ+1. ∎

**Paso B. El flujo.**

1. Ya q − s y q + s son enteros en *todo* el espectro. La traza refinada tiene periodos (1, −1) y (1, +1).
2. J es de nivel 3 y s de nivel 1. S y esos periodos dan (dq, ds) = (3, ∓1), con dh = q ∓ s + 2.
3. La igualdad vale para todo τ y para todos los ángulos de las fuerzas izquierdas. Luego iguala multiplicidades, peso izquierdo y cargas izquierdas incluidos. Bosones y fermiones no se cancelan entre sí, porque s los distingue. La proyección ya está dentro de la traza.
4. (−3/2, +1/2) → (3/2, −1/2) con dh = −3/2 − 1/2 + 2 = 0. Y (−3/2, −1/2) → (3/2, +1/2) con dh = 0.
5. Sumando: los estados con |q| = 3/2 tienen mano neta cero, en cada representación izquierda. Quedan los de |q| = 1/2, que pagan 1/8 + 1/24 = 1/6. ∎

No se supone que «todo campo local esté». *Hipótesis:* vacío único, función de un lazo invariante y corrientes J y s conservadas. *Comprobado en M50:* periodos con error 10⁻¹⁵, los dos flujos con 3·10⁻¹¹; el periodo (1, 0) falla, como debe.

## 3. La propiedad P (R14742 a R14744)

**P.** *El lado con espín tiene un operador de medio espín Q (peso 3/8 interior + 1/8 exterior) que, llevado alrededor de cualquier estado de la cuerda, vuelve multiplicado por +1 o por −1.*

Forma equivalente: **la cuerda es supersimétrica, o es el cociente de una supersimétrica por una operación κ de orden 2 que cambia el signo de su supercarga.**

**S ⇒ P.**

1. Con J de nivel 3 se define Q = S_α exp(i√3 H/2), de peso 1/8 + 9/24 = 1/2. En términos de q es medio flujo: (dq, ds) = (3/2, 1/2).
2. Su vuelta alrededor de un estado da κ = −exp(iπ(q + s)). Por el paso A, q + s es entero en todos: κ = ±1.
3. Si κ = +1 siempre, el periodo es (1/2, 1/2) y el medio flujo lleva la cuerda a sí misma: es supersimétrica.
4. Si no, sea H₊ la mitad con κ = +1. Contiene al gravitón. Su medio flujo sube el peso en (q + s + 1)/2, que es entero en H₊. Luego H₊ ⊕ flujo(H₊) es invariante modular y tiene un gravitino: del gravitón (0, −1) sale (3/2, −1/2) con dh = 0. ∎

**P ⇒ S.**

1. En el producto Q Q† el signo se cancela. Lo que aparece en él es local con todo.
2. Ese producto contiene una corriente J de nivel 3, y Q lleva q = 3/2. *Es el argumento de Banks, Dixon, Friedan y Martinec; solo mira el lado derecho.*
3. J completa G a N = 2: el modo G₀ anula a Q (peso 9/24), así que G Q tiene solo la singularidad z^(−1/2), y G se parte en q = +1 y q = −1.
4. En la forma cociente, κ cambia Q y Q†, y deja J quieta: J sigue en la cuerda.
5. La vuelta de Q alrededor de un bosón vale ± exp(iπq). Si es ±1, q es entero. ∎

*Comprobado en M50:* la mitad H₊ tiene bosones − fermiones = 1508232935,058 en el punto elegido, y la mitad añadida −1508232935,058. Suma cero con 13 cifras.

**Atención a la lectura floja.** «Ese lado tiene *algún* operador de medio espín, aunque el otro lado lo quite» **no sirve**. Campos así hay localmente en B, porque ψ es libre. Hace falta que vuelva a sí mismo.

| Q vuelve… | J | q entero | Ejemplo |
|---|---|---|---|
| igual | sí | sí | quíntica |
| con un signo | sí | sí | M50 |
| con otra fase | sí | no | R9591: fases 1/4 y 3/4 en las ocho opciones de Q |
| mezclado con otros | no | – | B: γ₂γ₄ y γ₄γ₆ anticonmutan |

**¿Es solo cambiar de palabras?** En parte sí: P es la cara «espín» de la misma carga. Lo que añade es la lectura (supersimetría salvo un signo) y la construcción explícita de la cuerda madre.

## 4. Las otras dos candidatas caen (R14745, R14746)

**(ii) Sin taquión a todo tamaño interior.** Falla en las dos direcciones.

- *S no obliga a (ii):* M50 no tiene taquión a ningún tamaño del toro, pero sí con campos sin girar encendidos (R11471). Sus hijas con líneas lo tienen con el toro pequeño, y las líneas no tocan J.
- *(ii) no obliga a S:* R9591 no tiene taquión en su punto y su giro solo derecho no deja tamaño neutro libre. *Es un contraejemplo flojo: la condición se cumple porque no hay nada que variar.*
- La quíntica (sí, sí) y B (no, no) no distinguen.

**(iii) Toda la materia de una mano paga lo mismo.**

- *S obliga a (iii):* sí, sección 2.
- *(iii) no obliga a S si el precio se lee sector a sector:* en B cada fermión escribe 1/8 + 1/24 con los planos de su sector, y no hay carga común.
- Leído con una sola carga, (iii) ya da por hecho que J existe. Entonces R9591 no lo contradice. Sus Q son 4 sin girar, de las que una paga 1/2 y tres 1/6, menos 1 girada, que paga 1/8. Son tres precios.
- *Abierto:* si «J existe y el precio es único» obliga a q entero. Los cuatro casos no lo deciden, y no he buscado más.

| | B | R9591 | M50 | quíntica |
|---|---|---|---|---|
| S: carga común entera | no | no | sí | sí |
| **P** | **no** | **no** | **sí** | **sí** |
| (ii) sin taquión a todo tamaño | no | sí, sin nada que variar | sí en el toro, no con líneas | sí |
| (iii) un solo precio | por sectores sí; común, no existe | no | sí | sí |

## 5. ¿Es observable? (R14747)

**No, con lo que podemos medir.** El paso 3 en la forma «24 × 1/6» es elegir una clase de cuerdas, no una ley de nuestro mundo.

- *κ = +1 siempre:* compañeras exactas en cada nivel. No se observan. Si el vacío rompe la supersimetría, P describe la cuerda antes de romperse y no el espectro que vemos.
- *κ con signo:* la compañera de cada estado de H₊ es justo la que falta. No queda igualdad de masas.
- *Energía del vacío:* solo contribuyen los tres términos con κ; nada los hace cero ni pequeños (M50: +0,116 M_s⁴, R11109).
- *Taquión ligero:* sección 4, no decide.
- *Masas a primer orden:* con S, fermión + fermión + Higgs suma −1/2 − 1/2 + 1 = 0, y el Higgs paga 1/6. En R9591 las Q no tienen ese término. Un top pesado encaja con S, pero no la prueba: no excluye B.
- *Heurístico:* cerca de cada punto fijo, B es igual a una cuerda supersimétrica salvo efectos que mueren con el tamaño. *Un experimento a distancias menores que el radio de B vería P cumplida, aunque la cuerda entera no la cumple.*

## 6. Los tres pasos, en una tabla (R14748)

| Paso | Qué añade | Contenido y coste | Direcciones | Quién lo fuerza |
|---|---|---|---|---|
| 1 | la vibración | 24, coste 1 | 24 → D = 26 | la consistencia, con hipótesis (core-timelike2) |
| 2 | media unidad de espín en un lado | 12, coste 1/2 | 8 → D = 10 | la dirección del tiempo exige que ese espín venga con supersimetría de superficie; que haya espín lo pide un dato: existen electrones |
| 3a | materia de una mano | 3 de espacio + 9 por dentro; coste 3/24 + 9/24 = 1/2 | 2 → D = 4 | un dato: el quark izquierdo siente la fuerza débil y el antiquark izquierdo no. Liga dos hechos, no explica el 4 |
| 3b | P: Q vuelve igual o con un signo | 1/8 + 1/24 = 1/6 | ninguna más | **nadie.** La supersimetría lo da, y no se observa |

*24 × 1/6 = 4 vale en las cuerdas con 3b.* El D = 4 viene de 3a y no usa 3b. Con 3b, el 24 del coste es la carga común (1/24 por quark), no el recuento de direcciones del paso 1: **que los números encajen no convierte 3b en causa del 4.**

## 7. Correcciones a core-noplanes

- **R14682:** confirmada. Cambiar «at least 16» por «at least 8», y añadir «con radio₄² < 2 α′ tiene taquión».
- **R14684:** el enunciado queda; *la prueba 5.3 se sustituye por la sección 2.* Añadir hipótesis: vacío único e invariancia modular de la traza refinada.
- **R14683:** añadir que J *entera* equivale a supersimetría salvo un signo.
- **R14686:** se mantiene, con P al lado. «Sin supersimetría en el espacio» es cierto, pero toda cuerda así es media cuerda supersimétrica.
- **R14680, R14685, R14687:** sin cambios. **R14681 (cuerda A):** no revisada. El veredicto no la necesita, porque B se mantiene.

## 8. Límites

- Orden más bajo y un lazo. De B no se conocen ni la energía ni la fuerza que fija sus radios. No es candidata.
- P ⇒ S usa literatura leída solo en resumen; el razonamiento escrito aquí es mío.
- S ⇒ P: probada la invariancia modular y el espectro de la cuerda madre. Que sus interacciones cierren es el cociente Z₂ habitual, no recalculado.
- Quíntica: sin cálculo nuevo; es supersimétrica y por eso κ = +1.
- R9591, M50 con campos encendidos y sus hijas: datos guardados, no repetidos.
- Corrido: `core_price.py` y `ruff` sobre él. Ni pytest ni Lean.

## 9. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R14740 | String B of R14682 stands: its 256 products close on spinors, the sum over commuting pairs is modular invariant because left and right carry the same shifts, the index gives 12 net 16 of SO(10), no right current survives, and it has no tachyon for radius squared at least 8 alpha' (it has one if the radius of direction 4 squared is below 2 alpha') | symbolic; numerical, 1e-14 |
| R14741 | Repaired proof of R14684: one vacuum and modular invariance make the common charge half-whole on fermions, the refined trace then has periods (1,-1) and (1,1), and the flow (3,-+1) pairs the two hands of every state with charge 3/2 at equal left labels | symbolic; flow checked on M50, 3e-11; idea of the repair by Astra |
| R14742 | A level-3 common charge with whole values on bosons exists if and only if the spin side has a half-spin operator that comes back as plus or minus itself around every state | symbolic; one direction uses literature |
| R14743 | Equivalent form: the string is spacetime supersymmetric, or is the order-two quotient of a supersymmetric one by an operation that flips its supercharge; the parent is the kept half plus its half flow | symbolic; checked on M50 to 13 digits |
| R14744 | The loose form 'the spin side has some half-spin operator' does not decide: in B it exists locally and mixes with others, in R9591 it returns with a quarter phase | symbolic |
| R14745 | Absence of tachyons at every inner size is neither implied by the whole common charge (M50 with fields on) nor implies it (R9591, which has no neutral size to vary) | symbolic, on stored data |
| R14746 | 'All handed matter pays the same' follows from the whole charge; the converse fails sector by sector (B) and is open when one common charge is assumed | symbolic; converse open |
| R14747 | No measurable consequence of the property was found: no equal masses, no small vacuum energy, no exclusion of B by a heavy top | heuristic |
| R14748 | VERDICT: step 3 is handed matter (three turned planes, D = 4, an observed fact) plus a separate choice, supersymmetry up to one sign, that gives the price 1/6 and that nothing observed forces | verdict |

R14749 a R14759 quedan libres. **Dependencias:** R14740 de R14682; R14741 de R14685; R14742 de R14741; R14743 y R14744 de R14742; R14745 de R11471 y R9591; R14746 de R14740 y R14741; R14747 y R14748 de R14740 a R14746 y R11820.

**Fuentes (resúmenes abiertos):** Banks, Dixon, Friedan y Martinec, [Nucl. Phys. B 299 (1988) 613](https://inspirehep.net/literature/249342). Groot Nibbelink y otros, [1710.09237](https://arxiv.org/abs/1710.09237).

**Mapa:** ninguna cuerda cambia de estado. B: *descartada* como mundo, confirmada como contraejemplo. Vía «24 × 1/6 = 4 como ley universal»: *descartada*; queda como propiedad de las cuerdas supersimétricas salvo un signo.

## 10. Siguiente paso

Cerrar el 1/6. No buscar más razones para él. Para la ley, trabajar con 3a: lo único que lleva a D = 4 es un dato (quark y antiquark izquierdos distintos). Pregunta concreta para otro lector: atacar el paso A de la sección 2 (¿pueden ser cero los productos de dos fermiones?).
