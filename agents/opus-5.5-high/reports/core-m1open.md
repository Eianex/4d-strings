**Decisión en 4D que cambia: M1 sí se abre a seis dimensiones cuando su trío crece solo. Pasa de «probable» a demostrado, a nivel árbol. Nos quedamos sin la única cuerda viva que parecía quedarse en cuatro dimensiones por sí misma. En su punto guardado de 35 valores no hemos encontrado nada que lo frene, pero ahí no está demostrado.**

**Lo primero que falla: la esperanza de que el giro de la izquierda protegiera a M1. Ese giro no toca el plano que crece.**

# core-m1open: ¿se abre M1 a seis dimensiones?

> **Nota del 30 de diciembre de 2026, integración 78.** Registrado como R12920 a R12929; un autor. Responde a R12611.

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R12920 a R12929, solo propuestas. Rama `opus-5.5-high/core-m1open`. Un autor, sin revisar, nivel árbol y supersimetría exacta. Cierra la pregunta R12611 de `core-open`. Programa: [core_m1open.py](../scripts/core_m1open.py), cuatro órdenes, menos de 30 segundos en total; salida en [core_m1open.txt](../data/core_m1open.txt).

## 1. Una página para el propietario

**La pregunta.** M1 tiene tres campos, el 186, el 187 y el 189, cuyas cargas suman cero. Encenderlos juntos parece dar tamaño a dos direcciones nuevas. La demostración que teníamos pedía que el lado izquierdo de la cuerda no girase. M1 gira los dos lados. ¿Vale también para ella?

**La respuesta: sí. Por pasos.**

1. **M1 es otra cuerda más simple, dividida por un intercambio.** Llamo P a la simple. En P el lado izquierdo no gira, así que la demostración vale entera: P se abre a seis dimensiones.
2. **Falta saber si el intercambio estorba.** Mueve 4 de las 22 direcciones izquierdas. Los tres campos del trío viven en las otras 18. *El intercambio no los toca.*
3. **¿Podría cambiarles el signo?** No. Dos campos del trío, multiplicados, dan el inverso del tercero. Si los tres cambian por el mismo factor s, entonces s × s = s. Con s = −1 saldría 1 = −1. Solo queda s = 1.
4. **Entonces el tamaño de P es también un tamaño de M1.** Se puede hacer crecer P y dividir después: el intercambio sigue ahí en cada paso.
5. **El final es una cuerda sana de seis dimensiones.** En seis dimensiones la gravedad solo es consistente si materia − fuerzas = 244. En M1 abierta:

        160 + 128 − 44 = 244

   El 128 viene de los sectores del intercambio, que nadie había contado. *Era la prueba que podía fallar.*

**Lo que sale al crecer.**

| | Dónde vive | ¿Tiene escalera? |
|---|---|---|
| Gravedad, los 8 gluones, la fuerza débil, la hipercarga | todo el plano | sí |
| 1 Q, 1 u, 1 L, 2 e | todo el plano | sí |
| 2 Q, 2 u, 3 d, 2 L, 1 e | las tres puntas | no |
| 44 campos | forman 22 parejas pesadas | – |

*La forma.* Un plano doblado en tres vueltas iguales: una bolsa triangular con tres puntas. *La escalera.* Las masas² del plano van como 1, 3, 4, 7, 9… y todas bajan a cero al crecer.

**Las familias no se reparten enteras.** En M56 había una familia en el segmento y una en cada extremo. Aquí no: los tres d están todos en las puntas, y dos de los tres e en el plano.

**En el punto guardado de 35 valores.** El trío está encendido. Otros 5 valores se vuelven pesados y se recolocan. Los 27 restantes siguen ligeros y equilibran las cargas a cualquier tamaño del trío. En los productos de hasta ocho campos **ninguna condición se queda con un solo término**, que es lo que frenaría el crecimiento. *No es una prueba de que crezca sin fin.*

**Qué añade a la ley 26 → 10 → 4.** La cuenta no cambia: 2 + 24 ÷ [(1 + 2) × (1 + 3)] = 4. Se confirma que cuenta las direcciones quietas y no impide que otras crezcan. Girar el lado izquierdo tampoco lo impide si el plano que crece queda fuera del giro. «Dos grandes, seis no» sigue sin causa.

| Enunciado | Tipo | Confianza |
|---|---|---|
| M1, sus giros, supersimetría exacta, cuerda débil | **IMPUESTO** | – |
| Encender el trío y nada más | **IMPUESTO** | – |
| Color y fuerza débil enteros; quarks de una mano | **OBSERVADO** | – |
| Solo cuatro dimensiones grandes | **OBSERVADO** | – |
| Encender el trío es dar tamaño a un plano, también con el intercambio | **DEDUCIDO** | *demostrado a mano y comprobado con la red exacta* |
| Puede crecer sin fin y llega a D = 6 | **DEDUCIDO** | *demostrado a nivel árbol; 244 comprobado por programa* |
| Quién vive en el plano y quién en las puntas | **DEDUCIDO** | *enteros exactos* |
| En el punto de 35 valores también se abre | **PROBABLE** | *argumento físico y números de `core-hold`* |
| Dos grandes y seis no | **IMPUESTO** | – |

## 2. La demostración (R12920, R12921)

*A mano. Qué usa `core-open` de la izquierda y qué cambia.*

`core-open` usa una sola cosa: que toda la cuerda sea una red de vectores (p; x), izquierda y derecha. Con un giro izquierdo que no es una traslación eso falla para M1. **Pero no falla para P**, y M1 = P ÷ σ, con σ el intercambio (R9003).

1. **En P** valen R12601 a R12604. El trío es J · ∂Y: J es una corriente izquierda e Y una coordenada derecha libre. Es un tamaño exacto de P.
2. **Los campos del trío son ondas puras.** Un campo sin masa cuya carga mide 2 ya gasta toda su energía izquierda. En M1 los tres miden 2 exactos después del intercambio, así que no tienen parte alguna en las 4 direcciones que σ mueve. *Es la respuesta directa a R12611: las tres mitades izquierdas son corrientes.*
3. **Conmutan como hace falta.** Los productos son 2 y −1: una hexagonal de raíces, SU(3) de nivel 1. La combinación de los tres campos con tamaños iguales conmuta con su conjugada.
4. **El signo.** σ lleva cada corriente Jᵢ a s · Jᵢ. El factor es común, porque los tres campos comparten la mitad derecha y los tres sobreviven. Como [J₁, J₂] ∝ J₃ conjugada, s² = s conjugada; con s = ±1, s = 1. Entonces ∂Y tiene también signo +.
5. **Exacto a todo orden.** El trío no está en un sector del intercambio. A nivel árbol, los productos de campos así valen en M1 lo mismo que en P. Si el tamaño es libre en P, lo es en M1, y F no lo frena a ningún orden.
6. **Sin fin.** Los vectores nulos (pᵢ; rᵢ) quedan fijos bajo σ **con signo +**. *Este punto importa:* con signo −, σ haría de medio paso a lo largo del plano y el final sería otra cuerda, con rango 20 en vez de 16.

**La regla general.** *Una cuerda que gira la izquierda se abre por una clase de campos si, quitado el giro izquierdo, la cuerda madre se abre y la clase queda fuera del giro.* Si el giro moviera las corrientes, el nivel cambiaría y habría que volver a contar.

## 3. Las comprobaciones exactas en M1 (R12922, R12923)

- **Signos de σ.** 168 campos guardados más la regla que obedece todo intercambio fijan los signos sin ninguna libertad sobrante.
- **Trío:** cada campo es su propia imagen, signo +. (p₁; 0) no está en P, (p₁ − p₂; 0) sí, 3 · (p₁; 0) también: P es otra cuerda P′ dividida por un turno de orden 3. σ conserva P′.
- **Vectores nulos:** 12 planos posibles, los 12 fijos bajo σ, signos (+, +, +).
- **El otro trío, 140 + 142 + 143, cumple lo mismo.** Tiene dos de sus tres campos encendidos en el punto guardado.

**El final con el intercambio dentro.** Construyo el sector de σ con la red fija y sus momentos desplazados.

| | Fuerzas | Materia sin sector de σ | Sector de σ | Materia − fuerzas |
|---|---:|---:|---:|---:|
| Control: M1 en D = 4, campos del sector | – | – | **104** (guardados: **104**) | – |
| Trío 186 + 187 + 189, D = 6 | 44 | 160 | 128 | **244** |
| Trío 140 + 142 + 143, D = 6 | 64 | 180 | 128 | **244** |

El rango es 16 = 20 − 4. *`origin-12` solo tenía el 244 de P, sin intercambio.*

## 4. Quién vive dónde (R12924 a R12926)

La carga de un campo a lo largo del trío dice dónde vive: entera, en el plano; en tercios, en las puntas.

| Carga | Campos | Qué les pasa |
|---|---:|---|
| cero | 28 | sin masa, en el plano |
| tercios | 197 | sin masa, en las puntas |
| entera, no cero | 44 | 22 parejas pesadas (8 por el 186, 5 por el 187, 9 por el 189) |
| el trío | 3 | un tamaño complejo y dos campos comidos |

- **No sobra ni falta ninguna pareja**, y 4 de las 22 están en sectores del intercambio, donde la demostración vieja no llegaba. La suma de las demás cargas de los 44 es cero.
- Ninguno de los 16 portadores de M1 siente el trío: color, fuerza débil e hipercarga enteros.

**La torre.** Llamo «crecer G veces» a dividir por G la longitud del vector nulo.

- Peldaños enteros: masa² = (4/α′) ÷ G² × (1, 3, 4, 7…). Cada uno lleva 8 × (4 + 38 + 54) = **768 estados**. Ahí están el gravitón y las copias de gluones y W.
- Peldaños desplazados un tercio: masa² = (4/α′) ÷ G² × (1/3, 4/3, 7/3…). Cada uno lleva 8 × (3 + 117) = **960 estados**. *Son los más ligeros de la torre.*
- Tras dividir por el tercio de vuelta quedan 2, 2, 2, 4… combinaciones por nivel.
- Suma: 38 + 3 + 3 = 44 fuerzas y 54 + 117 + 117 = 288 campos de materia. *Cuadra con la tabla de arriba.*
- Tres campos de M1 comparten la mitad derecha del trío y no llevan carga a lo largo de él. Son las 6 fuerzas que el tercio de vuelta oculta: 38 = 32 + 2 × 3.

**Copias menos espejos.**

| | Q | u | d | L | e |
|---|---:|---:|---:|---:|---:|
| Plano | 1 | 1 | 0 | 1 | 2 |
| Puntas | 3 − 1 | 2 | 7 − 4 | 7 − 5 | 3 − 2 |
| Pesados | 0 | 0 | 4 − 4 | 1 − 1 | 0 |

Suma: tres familias. *No he decidido en cuál de las tres puntas está cada campo.*

## 5. El punto guardado de 35 valores (R12927, R12928)

**Los 35, al crecer el trío:** 3 son el trío, 5 están en el plano, 22 en las puntas y **5 se hacen pesados** (campos 44.0, 111.1, 115.1, 121.0 y 124.0; el trío se llama 88.0, 89.0, 91.0).

- **D = 0:** hay solución con los 27 ligeros encendidos, término anómalo incluido. Las cargas no frenan.
- **F, 19 condiciones:**
  - *Cinco* contienen un producto trío × valor pesado: las de 56.0, 113.0, 115.2, 121.1 y 123.0. Una por cada valor pesado. Cada una fija el suyo, que baja al crecer el trío. No ponen condición al tamaño.
  - *Doce* tienen al menos siete productos distintos de los demás valores. Con el trío como fondo ninguna queda con uno solo. En la de 87.0 todos llevan un valor pesado, así que se debilita al crecer.
  - *Dos* (59.1 y 116.0) no tienen ningún término hasta ocho campos en W. Empiezan con diez, y cada una tiene 14 productos guardados.
- **Términos solos hasta ocho campos: ninguno**, con las reglas de selección y de ceros con que se hizo la lista guardada. Un repaso anterior vio que una de esas reglas quita algún término verdadero. Eso añade términos y no deja ninguno solo.
- **Números que ya había** (`core-hold`): X₁₈₆, X₁₈₇, X₁₈₉ pasan de (0,007; 4,0; 0,07) a (1,5; 9,0; 4,2) con D = F = 0. Más allá mandan coeficientes sorteados. No lo he repetido.

**Veredicto por partes.** *El trío solo:* se abre. *A 35 valores:* **no demostrado**, y nada encontrado que lo sujete. Es la misma situación que el par de M56. Que no haya términos solos es necesario, no suficiente: los coeficientes cambian con el tamaño y no los conocemos.

## 6. Correcciones

- **R12611:** contestada, sí. **R12485 y la nota de `core-hold`:** «M1 se abre a D = 6» vuelve de probable a deducido, para el trío solo y a nivel árbol.
- **R9004:** el final de M1 en D = 6 está completo, con sectores de σ. Ya no es un argumento físico para el trío solo.
- **A `core-open`, R12607 y R12608 (aviso, no comprobado):** allí se contaron solo los peldaños enteros. En M1 los desplazados llevan más de la mitad de la materia. M56 tiene campos de carga 1 a lo largo del par, que son la señal de peldaños desplazados un medio. Su lista de D = 5 puede estar incompleta. No cambia que se abra.

## 7. Límites

- Mismo modelo que el autor de R8501 y de R12601. No abrí referencias: el 244 y la construcción del sector de un intercambio son resultados conocidos.
- **El trío solo no paga el término anómalo** de M1, que aparece a un lazo. El punto simétrico con el trío es una dirección a nivel árbol, no un vacío. Los puntos que lo pagan son los del §5.
- Uso el sector de σ solo para contar campos sin masa. El control en D = 4 acierta el número, no lo he comparado carga a carga.
- Nada dice si la dirección *quiere* crecer. No se mira la rotura de la supersimetría.
- **Ejecutado:** las cuatro órdenes de `core_m1open.py`, `core_hold.py m1`, `mixed` y `point1`, `origin12_chain.py`, y `ruff` sobre el archivo nuevo. Ni pytest ni Lean.

## 8. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R12920 | If a string is P divided by an exchange and P has an unturned left side, a class of P fixed by the exchange that is a torus modulus of P is an exact tree-level modulus of the quotient: answers R12611 | symbolic, by hand |
| R12921 | The exchange acts with sign + on a surviving trio of level 1: two of its currents make the conjugate of the third, so s^2 = s | symbolic, by hand |
| R12922 | M1, trios (186, 187, 189) and (140, 142, 143): left halves are pure waves of length squared 2 outside the 4 directions that the exchange moves; the null vectors of the plane are fixed with sign +, so no half step appears | numerical, exact lattice |
| R12923 | M1 opened by either trio is a D = 6 string of rank 16 with its exchange sector: 160 + 128 - 44 = 244 and 180 + 128 - 64 = 244; the same routine gives the 104 stored exchange-sector fields of M1 in D = 4 | numerical, exact |
| R12924 | With the trio 186 + 187 + 189 on, 44 fields of M1 form 22 mass pairs with none left over, 4 of them in exchange sectors; 225 fields stay massless | numerical, exact; other fields off |
| R12925 | Tower of M1: 768 states per whole step and 960 per step shifted by a third, which holds the lightest ones | numerical, exact |
| R12926 | Families of M1 do not split whole: plane Q, u, L, 2 e; corners 2 Q, 2 u, 3 d, 2 L, e | numerical, exact |
| R12927 | At the 35-value point five values become heavy, one for each of five F conditions, and the other 27 with the trio solve D = 0 | numerical, by charges and stored terms |
| R12928 | No F condition of that point is left with a single product to eight fields of W: nothing found holds the trio; growth without limit there is not shown | numerical + open |
| R12929 | Verdict: M1 opens to D = 6 with its trio alone; none of M1, M51, M56, M60 stays at D = 4 by itself | verdict, tree level |

R12930 a R12939 quedan libres.

**Mapa.** M1: **abierta**, sin cambio de estado; nota: su trío solo la abre a D = 6, demostrado a nivel árbol; en el punto de 35 valores, probable.

## 9. Siguiente paso

Nada más sobre si M1 se abre. *Para «seis pequeñas» hace falta una causa, no otra cuerda.* Al integrar, un repaso corto de los peldaños a un medio de M56 (R12607), con la orden `end` de este programa como modelo.
