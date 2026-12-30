**Decisión en 4D que cambia: la mano del quark puede pasar de dato a resultado, pero solo en parte. El 4 se puede pedir sin mirar la mano, con «hay átomos ligeros y una fuerza que en la cuerda es débil». La frase congelada no se toca: esto es una página a su lado.**

# core-light: ¿puede la materia ligera sustituir a la mano?

> **Nota del 30 de diciembre de 2026, integración 83.** **CORRECCIÓN:** los átomos ligeros no eligen el 4 (R13460, refutado): con 2 y 3 dimensiones también puede haber cuerpos ligeros. El 0,31 de D = 2 es 0,16 con una carga sin masa (R13527). Lo sustituye el protón (R13549). Se mantiene que en 5 o más no hay átomos ligeros.

> **Nota del 30 de diciembre de 2026, integración 82.** Registrado como R13460 a R13470; un autor. Repetido entero, misma salida. La frase de la ley no cambia.

## Una página para el propietario

**La idea.** Pregunto cuánto tira una fuerza como la eléctrica cuando me alejo. Comparo su tirón con lo que cuesta encerrar una partícula en ese tamaño. En la escala de la cuerda ese cociente es pequeño: lo llamo *a*, unos 1/25.

**Por pasos.** Cada dimensión de más reparte el tirón una vez más.

| dimensiones | a distancia de 10 cuerdas | a 100 cuerdas | qué pasa |
|---:|---:|---:|---|
| 2 | a × 100 | a × 10 000 | todo se ata muy cerca: pesado |
| 3 | a × 10 | a × 100 | todo se ata cerca: pesado |
| **4** | **a** | **a** | **átomos tan grandes y ligeros como sean sus piezas** |
| 5 | a ÷ 10 | a ÷ 100 | nada se ata |
| 6 | a ÷ 100 | a ÷ 10 000 | nada se ata |

*Sigue tú:* en 7 se divide por 1000 a la primera. Solo en 4 el tirón no se gasta ni crece.

**La cadena corta.**

1. En la cuerda la fuerza es débil, aunque no ridículamente débil. *(Puesto.)*
2. Hay átomos mucho más ligeros que la cuerda. *(Observado.)*
3. *Débil* quita 5, 6, 7… *Ligero* quita 3 y 2. Queda **4**. *(Deducido.)*
4. En 4, una partícula cargada ligera necesita que algo le prohíba una masa enorme. Lo que lo hace sin ajustar nada es la **mano**: su zurda y su antizurda no son espejo. *(Deducido solo si descarto otras tres salidas.)*

**¿Sale la mano como resultado?** En parte. Sale «el quark no es el espejo de su antiquark». *No* sale que la fuerza que los distingue sea la débil, ni que ningún antiquark la sienta. Tampoco sale el color.

**¿Explica el 4?** No del todo. Es una **selección**: el dato «hay átomos ligeros» elige el 4 entre los demás. Mejora la frase de la mano en dos cosas. Se ve *por qué* fallan los otros números. Y el dato es algo que pediríamos a cualquier mundo con cuerpos grandes. Pero nada obliga a que haya átomos.

**Lo primero que falla.** La mano no explica lo ligero ella sola. Dice que la masa espera a que se rompa una fuerza. Falta saber por qué esa fuerza se rompe a una energía tan baja. Eso sigue sin causa.

**Un aviso.** La cuerda hace poco aquí: pone la distancia más corta y la palabra «débil». El camino 26 → 10 → 4 no se usa. Son *dos caminos distintos que llegan al mismo 4*: uno por la mano, otro por los átomos.

---

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R13460 a R13470, solo propuestas. Rama `opus-5.5-high/core-light`. Un autor, sin revisar. Programa: [core_light.py](../scripts/core_light.py), segundos, 18 comprobaciones; salida en [core_light.txt](../data/core_light.txt). No construye cuerdas. Casi todo es física conocida puesta en orden; no reclamo novedad, tampoco de la cota de la sección 2.

## 1. Impuesto, observado, deducido, contraejemplo

| Enunciado | Tipo |
|---|---|
| Espacio plano, uniforme, sin bordes; una fuerza de largo alcance como la eléctrica, que se reparte por todo el espacio | IMPUESTO (el fotón se observa) |
| En la escala de la cuerda, a es menor que 1 y mucho mayor que (masa del átomo ÷ masa de la cuerda) | IMPUESTO; *en nuestro mundo, 1/50 a 1/25 encaja con lo medido* |
| Más cerca que una cuerda el tirón deja de crecer | IMPUESTO; *argumento físico* |
| Hay átomos de pocas piezas mucho más ligeros que la cuerda | OBSERVADO |
| D = 5 o más, fuera | **DEDUCIDO**, *simbólico*, para objetos de pocas piezas |
| D = 3 y 2, fuera | **DEDUCIDO**; cota en 3, número en 2 |
| Mano en 4D | **DEDUCIDO** solo sin las salidas de la sección 3 |
| La fuerza que distingue es la débil; ningún antiquark la siente; el color | OBSERVADO |
| Círculo de tamaño casi especial, D = 9 | **CONTRAEJEMPLO** a «ligero, luego mano» |
| 12 piezas de R12982 en D = 4 | **CONTRAEJEMPLO** a «ligero, luego la frase congelada» |

## 2. Por qué solo 4 (*simbólico; el uso en una cuerda, argumento físico*)

Unidades: la longitud de la cuerda vale 1. F es la fuerza. El cociente es a(r) = r² × F(r) = a ÷ r^(D−4), por la ley de Gauss.

**D = 5 o más: nada se ata.**

1. La energía de atracción es V = a ÷ [(D−3) r^(D−3)], cortada en r = 1.
2. Encerrar una partícula en r cuesta: p² es al menos (D−3)² ÷ (4 r²). Es la desigualdad de Hardy, conocida.
3. La raíz conserva el orden. Entonces la energía cinética relativista, √(p² + m²) − m, es al menos √((D−3)²/(4r²) + m²) − m.
4. Con A = a ÷ (D−3), eso gana a V en *todo* r si **A² + 2 m A ≤ (D−3)² ÷ 4**. No hay estado atado.

- Para piezas ligeras queda: a ≤ (D−3)² ÷ 2, es decir 2; 4,5; 8; 12,5… desde D = 5.
- Con a = 1/25 no se atan ni piezas tan pesadas como la cuerda. Un núcleo ligero de carga Z no retiene un electrón si Z ≤ 50 en D = 5, ni si Z ≤ 112 en D = 6.
- Con N piezas iguales que se atraen todas entre sí, basta repartir la energía por parejas. No se atan mientras N ≤ 1 + (D−3)² ÷ a: 101 piezas en D = 5, 226 en D = 6.
- El umbral calculado con un programa (1,04; 5,0; 9,3; 14,3; 20,0; 26,4 para D = 5 a 10, piezas lentas) respeta la cota (1; 2,25; 4; 6,25; 9; 12,25).
- *Vale para el color y para la gravedad entre dos piezas:* si son débiles en la cuerda, lejos lo son más. Quarks ligeros no formarían protones.

**D = 3: atados, pero pesados.** V = a × ln r crece siempre. Encerrar cuesta al menos 2 × 0,2285 ÷ r por pareja (desigualdad de Kato en el plano). El mínimo da masa ≥ a (1 + ln(0,457 ÷ a)): **0,14 de la cuerda** si a = 1/25 y 0,08 si a = 1/50.

**D = 2: igual.** V = a × r. Escala √a: 0,31 y 0,22 de la cuerda (*numérico*).

**D = 4.** A largas distancias a no cambia. Siempre hay átomo, de tamaño 1 ÷ (a m), y m puede ser tan pequeña como se quiera.

**Y el protón.** En 4D el color crece muy despacio al alejarse: con 1/α = 48 a 10¹⁸ GeV, un lazo da 0,2 GeV. Una fuerza débil deja así una masa *exponencialmente* menor que la cuerda. En D = 3 solo la baja en un factor a; en 5 o más no la crea nunca. α se mide: no es una predicción.

**Qué cambia frente a lo conocido.** [Ehrenfest, 1917](https://dwc.knaw.nl/DL/publications/PU00012213.pdf) mostró que no hay órbitas estables con cuatro o más direcciones de espacio. [Tangherlini, 1963](https://link.springer.com/article/10.1007/BF02784569) (abierto solo el resumen) lo llevó a la relatividad general y pidió estados atados como principio. [Tegmark](https://arxiv.org/abs/gr-qc/9702052) lo lee como selección por observadores. Ellos dicen que el electrón *cae al centro*. Con una distancia más corta eso no basta: podría quedar un átomo del tamaño de la cuerda. *La palabra «débil» cierra ese hueco: no cae, se escapa.*

- [Caruso, Martins y Oguri](https://arxiv.org/abs/1205.3740) anuncian átomos en más dimensiones. Su propio texto dice que ninguno tiene energía negativa: no contradice la cota.
- Para D = 3 Tegmark usa que no hay gravedad y que todo es demasiado simple. [Scargill](https://arxiv.org/abs/1906.05336) (resumen) lo discute con una gravedad escalar. La cota de arriba no usa ninguna de las dos cosas.

## 3. De «ligero» a «mano»: las otras salidas

Sin una prohibición, una pareja zurda R y R̄ tiene masa del orden de la cuerda. Quién la puede prohibir:

| Salida | ¿Cabe en una cuerda cerrada débil? | ¿Qué pide? |
|---|---|---|
| **Mano** bajo una fuerza | sí; el número neto no cambia al mover tamaños | que esa fuerza se rompa abajo |
| Simetría global exacta | no ([Banks y Seiberg, 1011.5120](https://arxiv.org/abs/1011.5120), resumen: conjetura general, argumento propio en cuerdas) | – |
| **Regla discreta** (o global aproximada) | **sí**: en M1 el Higgs es ligero así | valores pequeños, elegidos |
| **Supersimetría** sin término de masa | **sí**: muchas parejas espejo no pesan a primer orden en el punto simétrico | que se rompa abajo |
| **Ajuste** o tamaño elegido | **sí** | un número escogido |

**Contraejemplo exacto.** Una cuerda heterótica con 9 dimensiones grandes y un círculo casi del tamaño especial. Los portadores de SU(2) y sus compañeros de espín 1/2 tienen carga y masa tan pequeña como se quiera (*literatura estándar, a mano; no he abierto una fuente*). No hay mano, porque 9 es impar. La supersimetría lo protege y el tamaño se elige.

**Entonces:** «ligero → mano» no es un teorema. Es: *ligero, sin regla discreta, sin supersimetría baja y sin ajuste → mano*. Una regla discreta que separe R de R̄ es casi una mano, pero sin portador.

**Qué da exactamente la mano en 4D.**

1. La antipartícula cambia de mano. Un número neto distinto de cero quiere decir que quark zurdo y antiquark zurdo no son espejo.
2. El fotón no los distingue. Hace falta otra fuerza, y rota (R12981).
3. No sale la frase congelada: en las 12 piezas de R12982 el quark y el antiquark sienten la fuerza nueva *con igual intensidad*.
4. Vale para cada pieza ligera del átomo por separado. Que el núcleo esté hecho de quarks se observa. Hacen falta u y d ligeros: con quarks pesados el protón pesa como ellos.

## 4. La mano por dimensiones

«Mano» quiere decir aquí «masa prohibida». La de la ley pide más: que a *igual mano* el antiquark sea distinto.

| D | ¿Masa prohibida por la mano? | Antipartícula | ¿Materia ligera con color? | ¿Mano de la ley? | ¿Átomos ligeros? |
|---:|---|---|---|---|---|
| 2 | sí | misma mano | sumas posibles; no mirado más | no | no: pesados |
| 3, 5, 7, 9 | no hay mano; un espejo puede prohibirla | – | sí, con supersimetría o espejo | no | 3: pesados; resto: no se atan |
| **4** | sí | contraria | sí, 12 piezas | **sí** | **sí** |
| 6 | sí | misma | sí, hay cuerdas (R11080, R8383) | no | no se atan |
| 8 | sí | contraria | sí en sumas, 24 piezas (R12989); sin cuerda conocida | solo a medias: quark y antiquark distintos, pero no como pide la frase (R12991) | no se atan |
| 10 | sí | misma | sí, hay cuerda (R8382) | no | no se atan |

- **La mano no elige dimensión.** En todas las pares protege la masa. Por eso «ligero → mano → 4» no funciona; funciona «átomo ligero → 4 → mano».
- He rehecho la suma de 24 piezas con otro código: sale (t + X² + 12 Q² − p₁) t X ÷ 24, igual que en R12989.
- En dimensión impar la masa de un fermión solo cambia de signo en un espejo; una simetría de espejo la prohíbe (*a mano, conocido*).
- En D = 8 un solo octete zurdo tampoco puede tener masa, por el espín, aunque sea igual a su antipartícula (*a mano, conocido*).

## 5. Correcciones al encargo

1. **«Ligero hace falta para que un átomo sea mayor que un agujero negro» es falso.** Con piezas de 10¹⁸ GeV y a = 1/25, el átomo es unas 900 veces mayor que su horizonte. Para lo que hace falta es para los *cuerpos grandes*: el mayor cuerpo frío tiene unos (a ÷ gravedad)^(3/2) átomos. Con el protón, 10⁵⁴, como Júpiter. Con piezas de 10¹⁸ GeV, unos **15** (*estimación de orden de magnitud*).
2. No hace falta la gravedad para quitar 3 y 2, ni las órbitas para quitar 5 o más.
3. «Confinar la carga» no quita D = 3: un átomo neutro existe allí; lo que falla es que sea ligero.
4. «Si tiene las dos manos, nada prohíbe la masa» es demasiado fuerte: ver la sección 3.

## 6. ¿Explicación, selección o unión de datos?

- Que con *fuerza débil y átomos ligeros* D sea 4: **deducción**, con las hipótesis de la sección 1.
- Que nuestro mundo tenga 4: **selección**. Si además se dice «porque sin átomos ligeros no habría quien mire», es selección por observadores; aquí no uso esa parte.
- La mano: **resultado condicionado** a que no haya regla discreta, supersimetría baja ni ajuste.
- Lógicamente la frase de la mano y esta tienen la misma forma: un dato que solo cabe en 4. La diferencia es que aquí la causa se ve y el dato es más básico.
- *Las dos se comprueban entre sí:* átomos → 4 no usa la mano; mano → 4 no usa los átomos.

## 7. Límites

- La cota trata la atracción como instantánea y sin las fuerzas magnéticas del espín. A esta distancia son del mismo orden: cambian a por un factor de unas pocas unidades. Sobra un factor 50 en D = 5.
- **Muchas piezas no están excluidas:** desde un centenar, o con núcleos de Z > 50, la cota calla. Tampoco excluye objetos hechos por la gravedad de muchísimas piezas ni objetos pesados de otro tipo.
- Con a cerca de 2 o más (D = 5) puede haber algo atado del tamaño de la cuerda. Si a se ajusta justo al umbral, podría ser mayor.
- En D = 3 y 2, una fuerza ridículamente débil, a ≲ masa ÷ masa de la cuerda, sí deja átomos ligeros. Eso lo quito a mano.
- Si las direcciones internas son grandes, a se toma en su tamaño, y D es la que se ve más lejos.
- Un mundo con las fuerzas pegadas a una pared de menos dimensiones no es uniforme: queda fuera por hipótesis.
- **Ejecutado:** `core_light.py` entero (18 de 18) y `ruff`. Ni pytest ni Lean.

## 8. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R13460 | Verdict: with a charge force weak at the string length, atoms of few pieces much lighter than the string exist only in D = 4; this selects 4 by an observed fact that does not use handedness, it does not explain why there are atoms | verdict, uses R13461, R13462, R13463 |
| R13461 | The strength of a charge force compared with quantum pressure at distance r is a (l/r)^(D-4): it fades above four dimensions, grows below, and has no scale of its own only in D = 4 | literature (Gauss law), elementary |
| R13462 | For D >= 5 no bound state exists if A^2 + 2 m A <= (D-3)^2/4 with A = a/(D-3), in string units; N equal pieces do not bind for N up to about 1 + (D-3)^2/a | symbolic, instantaneous force cut at the string length, no spin forces |
| R13463 | In D = 3 a neutral pair weighs at least a (1 + ln(0.457/a)) string masses, and in D = 2 about 1.10 sqrt(2a): 0.14 and 0.31 for a = 1/25 | symbolic in D = 3, numerical in D = 2; same limits |
| R13464 | Light charged matter does not imply handedness: a discrete rule, low supersymmetry or a chosen size also keep it light; a heterotic circle near its special radius is a D = 9 example with no hand | counterexample, standard physics, no source opened |
| R13465 | In D = 4, without those three ways out, each light charged constituent is handed under a broken force, so 'the quark is not the mirror of its antiquark' becomes an output | conditional deduction, uses R12981 |
| R13466 | The frozen sentence is not an output: in the 12-piece world of R12982 quarks and left antiquarks feel the new force equally; the weak force, its absence on antiquarks and colour stay observed | counterexample, uses R12982 |
| R13467 | A hand protects light matter in every even D, so it does not select D; only D = 4 and 8 also make left matter and left antimatter differ | known physics, uses R8382, R8383, R11080, R12989 |
| R13468 | Handedness does not explain lightness alone: it moves the mass to the scale where a force breaks, whose smallness has no cause here | first failure |
| R13469 | Atoms of string-mass pieces are not black holes (about 900 times larger at a = 1/25); lightness is needed for bodies of many atoms: about 15 against 1e54 | order-of-magnitude estimate; corrects the brief |
| R13470 | Second route to 4, independent of R13000: the hand sentence uses the string sum and no atoms, the atom sentence uses no hand and only 'weak' and a shortest length from the string | reading of R13000 and R13460 |

R13471 a R13479 quedan libres.

**Mapa.** Ley, paso 3: *vivo*, sin cambios. Al lado: «átomos ligeros → 4», *vivo*, un autor. Ninguna cuerda cambia de estado.

## 9. Siguiente paso

Una sola cosa: que otro modelo ataque R13462 con espín y muchas piezas. Pregunta concreta: *con a = 1/25 en D = 5, ¿se ata un montón neutro de N piezas ligeras para algún N?* Si nunca se ata, la frase pierde «de pocas piezas». No hacen falta cuerdas ni barridos.
