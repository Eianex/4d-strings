**Decisión en 4D que cambia: los tres pasos se pueden contar en una sola lengua, «cada onda con giro pone un precio a lo que lee». Pero el tercero queda escrito como *optativo*, y el 1/6 no se usa para elegir el 4. En parte repite core-price: la conclusión es la misma. Lo nuevo es el camino, más corto y con menos hipótesis, y una regla que da el 1/6.**

- **Eslabón de la ley:** las energías 1, 1/2 y 1/6 de los tres pasos. ¿Un mecanismo o varios?
- **Impuesto:** lo del paso 1 (P1 a P5 de core-partner y P5′ de core-review18), y la hipótesis H: *hay una onda sin masa de giro 3/2 que tira de toda cuerda*.
- **Deducido, con H:** la carga común, su nivel 3, sus valores enteros y el precio 1/6 de la materia.
- **Seguir o cerrar: se cierra.** Dos precios forzados y uno optativo. Nada observado pide H.

# core-threepulls: ¿salen 1, 1/2 y 1/6 de lo mismo?

> **Nota del 31 de diciembre de 2026, integración 94.** Registrado como R15300 a R15308. Programa repetido, misma salida. Un autor, sin revisar. *La onda de giro 3/2 no se ha visto nunca,* y los pasos 2 a 5 de 1.2 no los comprueba el programa. P5′, que aquí figura como impuesto, se deduce con hipótesis (R15241).

## Una página para el propietario

**La pregunta.** La gravedad, al tirar de todas las cuerdas, fija los costes 1 y 1/2. ¿Sale el 1/6 del mismo modo, con otra onda?

**Respuesta corta.** *El modo de razonar es el mismo; la onda es otra, y nuestro mundo no la enseña.* Son dos precios forzados y uno optativo.

**Paso 1. Coste 1.** La onda de gravedad gira 2, una unidad por lado. En un lado que solo vibra, girar una unidad cuesta una vibración: **1**.

**Paso 2. Coste 1/2.** En un lado con espín, la gravedad lee ese giro en cada punto. Entonces una unidad de giro cuesta 1 ÷ 2 = **1/2**. Es todo lo que una partícula sin masa puede gastar en ese lado.

**Paso 3. Coste 1/6.** Supongo que hay una onda más, de giro **3/2** = 1 + 1/2. También tira de todas las cuerdas. Su tirón cambia el giro en media unidad, así que *junta las partículas por parejas*. El precio lo da el **giro medio** de la pareja en ese lado:

> precio = 1/8 + 2/3 × (giro medio)²

| Pareja | Giros | Giro medio | Precio |
|---|---|---:|---|
| materia | 0 y 1/2 | 1/4 | 1/8 + 2/3 × 1/16 = 1/8 + 1/24 = **1/6** |
| fuerza | 1/2 y 1 | 3/4 | 1/8 + 2/3 × 9/16 = 1/8 + 3/8 = **1/2** |
| la siguiente | 1 y 3/2 | 5/4 | 1/8 + 25/24 = 7/6: no cabe en 1/2 |

*No hay más parejas.* El 1/6 es el precio de la más ligera.

**¿En qué se parece y en qué no?** La gravedad fija *cuánto* se puede gastar en cada lado: 1 o 1/2. La onda de giro 3/2 no cambia ese tope. Solo dice cómo se reparte: 1/2 = 1/6 + 1/3. *El tercer número no es de la misma clase que los dos primeros.*

**¿Elige el 4? No.** El mismo cálculo da un precio en cada mundo:

| D | 8 | 6 | 4 |
|---|---:|---:|---:|
| Precio de la materia | 1/2 | 1/4 | **1/6** |

Es 1 ÷ (10 − D). *El 1/6 es el de D = 4 en una lista; no señala el 4.* Y en D = 5 la lista falla: sale 1/4, no 1/5.

**¿Y 1/72 y 1/144?** No salen. Son una forma de escribir 1/48 en un modelo concreto.

**¿Y si esa onda no existe?** Quedan los pasos 1 y 2. En una cuerda como M50, a la que le falta solo un signo, no hay onda ni tirón. Queda una regla de cuentas: los quarks siguen pagando 1/6, pero hay otras partículas que no pagan nada.

**La frase, corregida.** *«Toda onda sin masa con giro pone precio a lo que lee. El de la gravedad lo paga todo el mundo. El de la onda de giro 3/2, solo si existe.»*

**Confianza:** *los números, comprobados por código exacto, también en tres interiores que no son planos girados. El paso del tirón al precio, a mano, un autor, sin revisar. Los ingredientes son conocidos.*

---

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R15300 a R15308, solo propuestas. Programa: [core_threepulls.py](../scripts/core_threepulls.py), menos de un segundo; salida: [core_threepulls.txt](../data/core_threepulls.txt). Leído sin fusionar: core-review18 (35dbbd70) y core-newidea (6b082622).

**Notación.** Lado izquierdo: contenido 24, coste 1. Lado derecho: contenido 12, coste 1/2. s = giro propio derecho, corriente de nivel 1. P = momento transversal de la cuerda pesada en la dirección en que gira la onda. S = campo que aparece abajo. *n* = planos internos, D = 10 − 2n.

## 1. Del tirón al precio (R15300 a R15302)

### 1.1 Hipótesis

| | Frase | Tipo |
|---|---|---|
| P1 a P5, P5′ | las de core-partner y core-review18, con normas positivas | IMPUESTO; P5, observado en 4D y extrapolado |
| **H** | hay una onda sin masa de giro 3/2 con tirón no nulo a momento pequeño | **IMPUESTO; no observado** |
| H′ | su tirón es (ε·p) × (carga Q), y {Q, Q†} = momento, en *toda* cuerda | deducido de H en la literatura (Grisaru y Pendleton, resumen); lo extrapolo a cuerdas pesadas |

*H′ no es otra premisa suelta:* el resumen de esa fuente dice que ondas así exigen compañeras de giro 2, y supersimetría en todo aquello a lo que se acoplan. **Por tanto H es supersimetría en el espacio, dicha como una onda.** No se gana una causa.

### 1.2 Pasos, en D = 4

1. **La mitad derecha.** Giro 3/2 = 1 + 1/2. Un lado de 24 no tiene giro propio: sus giros son enteros. *El 1/2 está en un lado de 12.* Con dos lados de 24 no hay onda así.
2. **La onda corta.** Momento transversal 0 y longitud ε, como en core-partner 1.2. La izquierda gasta todo en una vibración. La unión pesa 3(1 − coste) en cada lado, es decir (0, 3/2): *no lleva nada a la izquierda y es solo derecha.* Todo lo que sale al juntarla con la onda es, a la derecha, un campo solo derecho.
3. **Orden cero.** El tirón es P × Q. Contando potencias de la longitud, lo da ∂X (izquierda) por un campo derecho 𝒢 de peso 3/2. Su modo cero es Q.
4. **Lo que acompaña a P dentro de Q.** 𝒢 = ∂X · S + (resto sin ∂X). Luego S pesa 3/2 − 1 = **1/2**, y es local y solo derecho. Su giro es ±1/2. De {Q, Q†} = momento sale {S₀, S₀†} = 1 en toda cuerda.
5. **S es libre.** Un campo local de peso 1/2, con normas positivas, es un fermión libre (Goddard y Schwimmer). *Así K = S†S es una corriente de nivel 1.*
6. **La carga común aparece.** El giro s tiene nivel 1 y S lleva s = 1/2. Quito a K lo que tiene de giro: K − s/2. Su norma es 1 − 1/4 = 3/4, y S lleva de ella 3/4. En la escala en que S lleva 3/2, *J = 2K − s tiene nivel 4 × 3/4 = **3***. El peso de S queda completo: 1/8 de giro + 3/8 de J = 1/2.
7. **Los valores enteros.** El tirón actúa sobre *toda* cuerda, así que S₀ existe en toda cuerda: S vuelve igual. Entonces K vale ±1/2, ±3/2, …, y

       s + q = 2K = impar

   Bosones, s entero: **q entero**. Fermiones, s semientero: q semientero.
8. **El precio.** Un estado sin masa gasta 1/2, y s²/2 + q²/6 es una parte. Caben solo: (0, ±1), con 1/6; ±(1/2, 1/2), con 1/6; ±(1/2, −3/2), con 1/2; (±1, 0), con 1/2.
9. **La mano.** S₀ lleva (1/2, −3/2) a (1, 0) con la misma mitad izquierda: es la compañera de una fuerza. Las fuerzas llevan la representación adjunta, que es igual a su conjugada: no dan mano neta. **Toda la materia de una mano paga 1/6.** ∎

**La regla del giro medio.** S₀ cambia s y no cambia s − K/2, que es el giro medio s̄ de la pareja. Su nivel es 1 − 1/4 = 3/4. Luego precio = K²/2 + s̄²/(2 × 3/4) = 1/8 + (2/3) s̄².

### 1.3 Qué es nuevo frente a core-price

| | core-price | Aquí |
|---|---|---|
| Punto de partida | operador de medio espín que vuelve con ± | una onda que tira |
| Dos supersimetrías de superficie | salen después | no se usan |
| Diez fermiones, Jacobi, retículo E₆ | sí | no |
| Función de un lazo | para el precio | no |
| J, nivel 3, valores enteros | salen | salen, en dos líneas |
| Caso con signo (M50) | **cubierto** | no: sin onda no hay tirón |
| Conclusión | nada observado lo pide | **la misma** |

*Es una prueba más corta de la mitad supersimétrica.* El ingrediente, multiplicar S por S† para sacar J, es el de la literatura (Banks, Dixon, Friedan y Martinec). No digo que sea nuevo.

### 1.4 Varias ondas (R15303)

Con 𝒩 ondas independientes *en ese lado* hay 𝒩 fermiones S, y al giro le queda nivel 1 − 𝒩/4. Precio = 𝒩/8 + s̄²/[2(1 − 𝒩/4)].

| 𝒩 | Materia | Fuerza | ¿Materia de una mano? |
|---:|---|---|---|
| 0 | solo el giro: 0 o 1/8 | 1/2 | permitida |
| **1** | **1/6** | 1/2 | permitida |
| 2 | 1/4 | 1/2 | no: S₁S₂ lleva s = −1/2 a +1/2 con la misma izquierda |
| 3 | no hay: todo paga 1/2 | 1/2 | no |
| 4 | no hay | 1/2 | no |
| 5 | nivel −1/4: imposible | | |

*Con H, el quark de una mano obliga a exactamente una onda, y entonces paga 1/6.* Sin H, no obliga a nada.

### 1.5 Dónde atacarlo

1. Paso 2: que la unión no lleve nada a la izquierda. Es así con lados 24 + 12. *Con 12 + 12 no lo demuestro.*
2. Paso 4: leer S en el coeficiente de P supone que las potencias de P se separan, como en core-review18.
3. H′ en cuerdas pesadas. Jain y Rudra dan el tirón para masa y giro cualesquiera, pero *partiendo de* una teoría con supersimetría.
4. Paso 9: usa que las partículas de giro 1 que interaccionan forman un grupo.

## 2. El mismo mecanismo en otras dimensiones (R15304, R15305)

Cada onda da campos S. *Cada S compleja cuesta 1/8.* Después se añade lo que quede de giro.

| D | S complejas, con el mínimo de ondas | Coste de las S | Giro que queda | Materia | Fuerza |
|---:|---:|---:|---|---|---|
| 8 | 4 | 4/8 = 1/2 | ninguno | 1/2: *la misma partícula que la fuerza* | 1/2 |
| 6 | 2 | 2/8 = 1/4 | 0 o 1/4 | 1/4 + 0 = **1/4** | 1/2 |
| 5 | 2 | 1/4 | 0 o 1/4 | 1/4 + 0 = **1/4** | 1/2 |
| 4 | 1 | 1/8 | 1/24 o 3/8 | 1/8 + 1/24 = **1/6** | 1/2 |

- **D = 8, 6 y 4: sale 1/(10 − D).** Con planos libres ya estaba (R14440). Aquí no hacen falta planos.
- **D = 5 rompe la fórmula.** El giro propio tiene nivel 2 como SU(2); S gasta 1; el doblete del resto cuesta 1/4 y el singlete 0. *Es natural:* un círculo no cambia el precio de D = 6. La cuerda es K3 × S¹.
- **El 1/6 no selecciona el 4.** Y 24 × precio = D vale en D = 4 *y* en D = 6 (R14444).

**Controles, estados de espín 1/2 sin girar el plano exterior.** Se cuentan cargas de los estados de Ramond en interiores con interacciones, los de tipo Gepner:

| Interior | D | Cargas (cuántas) | Espín + carga |
|---|---:|---|---|
| toro, cúbica | 8 | ±1/2 (1 y 1) | 1/2 |
| K3, cuártica | 6 | 0 (19); ±1 (1 y 1) | **1/4**; 1/2 |
| quíntica | 4 | ±1/2 (101 y 101); ±3/2 (1 y 1) | **1/6**; 1/2 |

*Solo sectores sin girar:* no es la lista completa de cada cuerda. Basta para el precio.

## 3. Las energías 1/72 y 1/144 (R15306)

**Son contabilidad de una realización.** El tirón de giro 3/2 da {Q, Q†} = energía − contenido/24, con el mismo contenido 12 y el mismo coste 1/2. No toca la energía por dirección: sigue en 1/24 + 1/48 = 1/16. Lo que da es 1/6 = 1/8 + 1/24, partido entre giro y carga, no entre direcciones. Y vale igual en la quíntica, donde no hay planos girados. La igualdad 1/72 + 1/144 = 1/48 aparece solo en un plano de la operación (1, 1, 2)/6. Coincide con R14447 y con core-price.

*Sobre core-zero-parts:* ese informe trata de las tres partes de la energía cero, no de 1/72 y 1/144. La cita del encargo es solo por analogía.

## 4. Sin esa onda (R15307)

- **Forzado:** topes 1 y 1/2. En el lado de 12, espín 1/2 cuesta 1/8 y giro 1 cuesta 1/2. La materia gasta su 1/2 como quiera. *Cuerda B: sin carga común.*
- **M50, «media onda».** S vuelve con un signo.
  1. El estado (vibración izquierda) × S no está en la lista. *No hay onda, ni fuerza a distancia, ni tirón.*
  2. Lo que vuelve igual es S†S, es decir K y J. Pero J pesa 1 a la derecha y solo hay 1/2: **no da una partícula sin masa**. Tampoco tira.
  3. Queda una regla de cuentas: q es una carga entera en los bosones. Donde S vuelve igual, s + q es impar y rige la tabla de 1.2. Donde cambia de signo, s + q es par.

| Donde S cambia de signo | Precio |
|---|---|
| escalar, q = 0 | **0** |
| fermión, ±(1/2, −1/2) | 1/6 |
| fermión, ±(1/2, 3/2) | 1/2 |

*Media onda no tira a medias: no tira.* Los fermiones de materia pagan 1/6 en las dos mitades; los escalares, solo en una. Encaja con R10904.

## 5. ¿Un mecanismo? (R15308)

| Onda | Lee | Campo local que deja | ¿Obligada? | Número |
|---|---|---|---|---|
| giro 2, orden 0 | momento | energía | sí, hay gravedad | con el orden 1: contenido = 24 × coste |
| giro 2, orden 1 | giro | corriente s, nivel 2 − 2 × coste | sí | **1 y 1/2**, topes |
| giro 3/2, orden 0 | media supercarga | S, peso 1/2 | **no** | **1/6**, parte del 1/2 |
| giro 1 | *su* carga, distinta en cada cuerda | corriente de nivel κ | hay luz | carga²/(2κ): *sin número universal* |

1. **Igual:** tirón universal + unión en un punto → campo local → nivel fijo → precio = carga² ÷ (2 × nivel).
2. **Distinto:** la de giro 2 fija el tope; la de 3/2 lo reparte. Además usa el nivel 1 del giro, que sale del paso 2: *el tercer precio se apoya en el segundo*.
3. **Veredicto: dos más uno optativo.** La fila de giro 1 es una lectura conocida, no deducida aquí.

## 6. Impuesto, observado, deducido

- **Impuesto:** P1 a P4, P5′, normas positivas, H.
- **Observado:** gravedad; quarks de una mano. *Ninguna onda de giro 3/2.*
- **Deducido con H:** S libre, J de nivel 3, q entero, precio 1/6, una sola onda si hay quarks de una mano.
- **No sale:** D = 4, H, 1/72, 1/144, el primo 3 como orden de nada. *El 3 del nivel es 4 × 3/4.*

## 7. Fuentes abiertas

| Fuente | Leído | Uso |
|---|---|---|
| Grisaru y Pendleton, [Phys. Lett. B 67 (1977) 323](https://inspirehep.net/literature/118771) | resumen | ondas de giro 3/2 a baja energía exigen giro 2 y supersimetría |
| Jain y Rudra, [1811.01804](https://arxiv.org/abs/1811.01804) | resumen | tirón dominante en cualquier supergravedad, masa y giro |
| Avery y Schwab, [1512.02657](https://arxiv.org/abs/1512.02657) | resumen | el límite suave equivale a una simetría, en D = 4 |
| Goddard y Schwimmer, [Phys. Lett. B 214 (1988) 209](https://inspirehep.net/literature/263290) | resumen | los campos de peso 1/2 son fermiones libres y se separan |

Banks y otros: citado a través de core-price. *De ninguna he leído el texto completo.*

## 8. Límites

1. Un autor, orden más bajo, tres cuerdas. Hereda los huecos de core-partner.
2. El programa comprueba niveles, precios, las tres dimensiones y los tres interiores. *No comprueba los pasos 2 a 5 de 1.2.* D = 5, a mano.
3. Lados 24 + 12.
4. Una onda de giro 3/2 *con* masa pequeña no se ha estudiado.
5. Ejecutado: `core_threepulls.py` y `ruff` sobre él. Ni pytest ni Lean.

## 9. Registro propuesto

- **R15300** (heuristic): If a massless spin 3/2 wave pulls on every string at order zero, its short limit on the side of content 12 gives a local right field S of weight 1/2 and spin 1/2, a free fermion; two sides of content 24 admit no such wave
- **R15301** (symbolic, given R15300 and own spin of level 1): The part of S*S orthogonal to the own spin is a common charge of level 3 when S has charge 3/2, and spin + charge is odd on every state; no second surface supersymmetry, loop or free plane is assumed
- **R15302** (symbolic, given R15301): In D = 4 the price of a massless pair is 1/8 + (2/3)(mean right spin)^2: 1/6 for matter (0, 1/2) and 1/2 for force (1/2, 1), and no other pair fits
- **R15303** (symbolic, given R15300): With N such waves on that side the own spin keeps level 1 - N/4, so N <= 4; matter pays 1/6 for N = 1, 1/4 for N = 2 and does not exist apart from the forces for N = 3, 4; one-handed matter allows only N = 0 or 1
- **R15304** (symbolic; checked by code in D = 8, 6, 4 and on Gepner cubic, quartic and quintic Ramond charges, unturned sectors): With the least number of waves matter pays 1/2, 1/4, 1/6 in D = 8, 6, 4, so 1/6 is the D = 4 member of a list and does not select D = 4
- **R15305** (symbolic, by hand): WARNING: the formula 1/(10 - D) fails in D = 5, where the same mechanism gives 1/4 (K3 x S1)
- **R15306** (symbolic): The spin 3/2 pull leaves content, cost and energy per direction unchanged; 1/72 and 1/144 are bookkeeping of the turn (1,1,2)/6
- **R15307** (symbolic, given R15301): When S returns with a sign there is no wave and no pull; only the additive charge is left, with matter fermions at 1/6 in both halves and scalars of price 0 in the half where S flips
- **R15308** (heuristic): VERDICT: one kind of argument, two forced prices plus one optional: spin 2 fixes the budget 1 or 1/2 of a side, spin 3/2 if present divides the 1/2 into 1/6 + 1/3; nothing observed asks for it

Dependencias: R15300 de R15082 y R15187; R15301 de R15300 y R15184; R15302 y R15303 de R15301; R15304 de R14440 y R15300; R15305 de R15300; R15306 de R15301 y R14447; R15307 de R15301, R14743 y R10904; R15308 de R15302, R15306 y R14748. Libres: R15309 a R15319.

**Enmiendas propuestas:** ninguna obligatoria. En R14440 puede añadirse «D par; en D = 5 es 1/4, ver R15305».

## 10. Siguiente paso

Ninguno en el 1/6. Si core-partner entra en la ley, se puede usar la frase corregida de la primera página, con la palabra *optativo*. Si un lector hostil mira algo, que sea el paso 2 de 1.2.

**Mapa:** ninguna cuerda cambia de estado. Vía «1, 1/2 y 1/6 de un mecanismo»: *cerrada*, dos más uno optativo.
