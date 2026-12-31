- **Eslabón de la ley:** la línea 3a, «solo queda el 4», en su mitad del protón. **Decisión en 4D que cambia:** «mano + protón → 4» *no* pasa a ser la frase principal. Se queda como segunda manera de contarlo, con su etiqueta.
- **Impuesto:** espacio plano; color débil en la cuerda; y una frase que faltaba decir: *por encima de 4, ese color no retiene a los quarks lejos*.
- **Deducido:** con esa frase, D ≤ 4. Con la mano, 4. *Sin ella, no sale.*
- **Seguir o cerrar:** se cierra. Reabrir solo si alguien demuestra la frase que falta.

# core-weight: ¿puede «mano + protón → 4» ser la frase principal?

> **Nota del 31 de diciembre de 2026, integración 98.** «Mano + protón» (R14986) deja de ser el control del paso «no 8». Lo sustituye el camino corto de [core-far](core-far.md) (R15807), que no supone nada de cómo encierra el color.

> **Nota del 31 de diciembre de 2026, integración 92.** Registrado como R14980 a R14986. Programa repetido, misma salida. R14981 entra como heurístico, la etiqueta más débil de las dos que propone.

## Una página para el propietario

**No. Es un buen argumento, no una demostración.** Las cuentas de core-nobind están bien; lo que no estaba dicho es que daban por hecho el paso principal.

1. **La mano deja 4, 8, 12…** Esto es exacto.
2. **El protón retiene a sus quarks.** Nadie ha visto un quark suelto.
3. **Por encima de 4, un color débil no los retiene.** *Aquí está el hueco.* Si es verdad, solo queda el 4.

**¿Por qué es un hueco?** core-nobind pedía que la fuerza se apague lejos. Eso *es* decir que los quarks se pueden separar. Astra lo enseña con un ejemplo: añade un tirón diminuto que no se apaga nunca. En la cuerda ni se nota, pero lejos gana, y ata a los quarks en 5, en 8 o en las dimensiones que quieras. Lo he rehecho y tiene razón.

**¿Y es verdad la frase?** Creemos que sí. Hay dos apoyos: el color se reparte más en cada dimensión, y los ordenadores lo ven.

| dimensiones | el color, cada vez que me alejo diez veces | qué dicen las simulaciones con color débil |
|---:|---|---|
| **4** | **crece un poquito** | **retiene a los quarks** |
| 5 | se divide por 10 | no los retiene (medido con nuestro color) |
| 6 | se divide por 100 | cambio brusco a otra fase (con dos colores) |
| 7 | se divide por 1000 | lo mismo |
| 8 | se divide por 10 000 | lo mismo |

*Sigue tú:* en 9, se divide por 100 000; ahí no he abierto ninguna simulación. Las simulaciones son pequeñas y sin quarks ligeros: apoyan, no demuestran.

**¿Hace falta decir «pesa cien veces más»?** No, y es mejor evitarlo: el número cambia según cómo se midan los quarks. Basta esto: *si el color no los retuviera, el protón se desharía, o soltaría quarks con un golpe pequeño. No pasa ninguna de las dos cosas.*

**La frase (38 palabras).** *La mano del quark pide 4, 8, 12… dimensiones. Por encima de 4, un color débil en la cuerda no retiene a los quarks (lo indican simulaciones; no está demostrado). El protón sí los retiene. Queda el 4.*

**Dónde ponerla.** Detrás de la frase de core-law, como «otra manera de verlo». La principal sigue siendo la larga: está deducida con hipótesis y es la que une 26, 10 y 4. Ninguna de las dos explica el 4: lo ligan a hechos medidos aquí.

---

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R14980 a R14986, solo propuestas. Segunda lectura de la misma línea y modelo, no revisión externa. Mi derivación está en [core-weight-derivation](core-weight-derivation.md): la escribí *después* de leer core-nobind y *antes* de leer el añadido de Astra. Programa: [core_weight.py](../scripts/core_weight.py), un segundo, 21 comprobaciones; salida: [core_weight.txt](../data/core_weight.txt).

## 1. El peso (R14980)

| Paso | Veredicto |
|---|---|
| Suelo, √(1 − ε²) Σm, N piezas, D ≥ 4 | **sale**, si U ≥ −κ Σ min(1, r^(3−D)) y ε = (N − 1)κ/2c < 1 |
| Sin masas | sale: suelo 0. No da más |
| Techo, Σm | **solo con una hipótesis más: U → 0.** El suelo de U no la da |
| Constantes con g² = 4π | las mismas: 0,194 en D = 5; 0,068 en 6; 0,020 en 8 |
| T1b, ningún cuerpo a ninguna energía | **sale con hipótesis:** hace falta r U′ ≤ (D − 3)κ min(1, r^(3−D)) *a toda distancia* |

- **Redacción.** El teorema acota la *energía más baja*, no «el cuerpo más ligero»: puede no haber cuerpo.
- **T1b necesita la pendiente entera.** Con solo «r U′ ≤ constante» cabe σ log(1 + r), que confina (Astra). Con σ r tampoco se cumple.

**¿Es g² = 4π lo peor «débil»? No (R14981).** Falla por dos lados.

1. *La unidad.* En la cuerda heterótica, 1/α = V/g_s² (V en celdas) da g² = 2(2π)^(D−3) g_s²/V en unidades de √α′. Vale 4π g_s²/V *solo* si «longitud de la cuerda» es 2π√α′. Con g_s²/V = 1, ε < 1 pide que la fuerza se corte a más de 1,2 √α′ en D = 5, 2,4 en D = 8 y 3,0 en D = 10. Con 1/25: 0,05, 1,1 y 1,7. El corte real es de ese orden y no está calculado.
2. *La fase.* En la red, 4π cae en el lado que **sí confina**:

| | g² del cambio, paso de red = 1 | ε = 1 en el modelo (tres colores) |
|---|---|---:|
| D = 5, tres colores | 1,3 a 1,4 | 65 |
| D = 5, dos colores | 2,4 a 2,5 | 65 |
| D = 6, dos colores | 2,8 a 3,1 | 186 |
| D = 7, dos colores | 3,1 a 3,7 | 383 |
| D = 8, dos colores | 3,8 a 4,7 | 632 |

Entre el cambio y ε = 1, el modelo diría «débil, se separan» y la red dice «confina». **ε < 1 no es la palabra «débil» que hace falta.** Hace falta g² por debajo del cambio. *El paso de red y la cuerda no son el mismo corte: los números comparan órdenes, no dan un límite.*

## 2. La lógica: ¿deducido o impuesto? (R14982)

**Impuesto.** Acepto los tres puntos de Astra.

1. **Control exacto.** H = Σ|pᵢ| + σ Σ |xᵢ − xⱼ|. Con x = y/√σ sale H = √σ H₁. Peso ∝ √σ, tamaño ∝ 1/√σ, en toda D. Cumple el suelo con κ = 0 y es tan débil en la cuerda como se quiera. Cota mía para dos piezas: peso ≤ 2√(dσ). Con σ = 10⁻⁶ en D = 8, menos de 0,006 cuerdas. *Refuta la inferencia, no el resultado:* nadie dice que el color de D = 8 haga eso.
2. **Una meseta no basta.** Con quarks ligeros, la cuerda de color se rompe en hadrones, no en quarks sueltos. El techo pide otra cosa: estados físicos, sin color y con el mismo número de quarks que el protón, de energía ≤ suma de los pesos *vestidos* + algo que se anula al separarlos.
3. **Estimación.** Eso es lo que sigue siendo este camino.

**La hipótesis que falta, en llano:** *por encima de cuatro dimensiones, un color débil en la cuerda ni confina lejos ni da peso propio a los quarks.* La segunda mitad también cuenta: si un quark suelto pesara 300 MeV, el protón no estaría por encima.

**Qué la apoya (R14983).**

| Apoyo | Qué da | Qué no da |
|---|---|---|
| Recuento de dimensiones | a distancia R la fuerza efectiva es g²/R^(D−4). Coherente a todos los órdenes | no ve una tensión como exp(−1/g²) |
| Red, D = 5, tres colores ([Beard y otros](https://arxiv.org/abs/hep-lat/9709120), sección 5) | cambio de primer orden en 6/g² = 4,35(15). Con 4,6 y 9,0, en red 16⁵, el potencial es e²/R², sin masa del gluon | sin quarks; tamaños de 4 a 8 pasos. Una tensión mucho menor que 10⁻³ no se vería (*lectura mía de su figura*) |
| Red, D = 6, 7, 8, dos colores ([Irges y otros](https://arxiv.org/abs/1503.06431)) | cambio de primer orden fuerte; lo llaman de confinado a Coulomb | red de lado 4; solo miran la plaqueta. **No miden el potencial.** Dos colores |
| Campo medio (los mismos) | (D − 1)β = 6,70 para toda D > 4 | aproximación |

**¿Podría una D ≥ 5 débil en la cuerda confinar lejos?**

- *Por el cambio de fase, no:* es un salto a g² de orden 1. Quien está por debajo queda en el otro lado.
- *Del lado que confina:* un salto fuerte no deja crecer el tamaño sin límite, así que los cuerpos serían del tamaño del corte. *Argumento físico, visto con pocas acciones de red.* Sugiere que incluso sin «débil» costaría hacer un protón enorme.
- *Por un efecto exponencial:* no está excluido por ningún teorema que yo conozca. En contra: los nudos grandes cuestan R^(D−4)/g², cada vez más; en D = 4 cuestan todos igual. *Argumento físico.*

## 3. Sección 4B de core-nobind (R14984)

**Salen los pasos 3 a 7.** Rehechos uno a uno:

- *Paso 3:* ∫₁^∞ s^(−d−2)(s − 1)^d ds = 1/(d + 1).
- *Paso 4:* solape 2q, si las bolas son abiertas.
- *Paso 5:* el corte φ = 1 − r²/ρ² da e = 4A·d·vol, comprobado de D = 5 a 10. El coseno da 1,08 veces más. *Conviene escribir qué corte se usa.* El resto suma 2e/Tⱼ: como mucho 2q piezas por vecino.
- *Paso 6:* Tᵢ ≤ δᵢ + Sⱼ ≤ 5δᵢ. *Paso 7:* álgebra.

**No sale tal cual el uso de C para cuerpos grandes.** «Ninguna pieza tiene un vecino a menos de R» no describe un cuerpo cuántico: su onda siempre tiene algo de probabilidad de cerca. Con K > c, C solo vale para ondas recortadas a esa región. La tabla de «15 000, 120, 26, 13, 8» debe llevar esa etiqueta.

**¿Importan las constantes malas para tres quarks?** No. Tres quarks usan T1 y T2, sin exclusión. Solo importan para el mar de quarks. Nada de la sección 4 toca el hueco del punto 2: también supone U → 0.

## 4. El hecho observado (R14985)

| | Valor | Fuente |
|---|---|---|
| Protón | 938,27 MeV | [PDG 2024](https://ccwww.kek.jp/pdg/2024/tables/rpp2024-sum-baryons.pdf) |
| u, d | 2,16 ± 0,07 y 4,70 ± 0,07 MeV, MS a 2 GeV | [PDG 2024](https://ccwww.kek.jp/pdg/2024/tables/rpp2024-sum-quarks.pdf) |
| u + u + d | 9,02 MeV: **1,0 %**, razón 104 | cuenta |
| Quarks libres | «no evidence for free propagating quarks» | [PDG 2024](https://ccwww.kek.jp/pdg/2024/listings/rpp2024-list-free-quark-searches.pdf) |
| Términos de masa u, d, s | 9 % | [Yang y otros](https://arxiv.org/abs/1808.08677), resumen |

- **«Cien veces» depende de la escala** a la que se dan las masas. A escalas más altas, las masas bajan y la razón sube. No son pesos de quarks sueltos.
- **Para personas:** «casi todo el peso del protón es energía del color y del movimiento de los quarks». *No solo del color.*

**Un hecho mejor, sin definiciones.** Supón D ≥ 5 y que los quarks se pueden separar. Hay dos casos:

1. Sueltos pesan juntos *menos* que el protón: el protón puede deshacerse en ellos.
2. Sueltos pesan juntos *lo mismo o más*: entonces manda el suelo de la sección 1. Faltaría como mucho ε²/2, un 2 % con ε = 0,19. Cada quark suelto pesaría cerca de un tercio de protón y saldría con un golpe pequeño.

No se ve ninguna de las dos cosas. *Aquí sí trabaja la desigualdad de core-nobind: cierra el caso 2.* El caso 1 dice «puede»; que lo haga pronto sale de T1b y T1c, dentro del modelo.

## 5. Frase y premisas (R14986)

**Frase:** la de la primera página.

**Premisas, lista más corta.**

1. *Impuesta:* espacio plano y uniforme; lo pequeño va aparte.
2. *Impuesta:* el color es débil en la cuerda, es decir, por debajo del cambio de fase.
3. **Impuesta, con apoyo:** por encima de 4, ese color ni confina ni da peso a los quarks.
4. *Observada:* la fuerza débil siente al quark zurdo y a ningún antiquark zurdo.
5. *Observada:* el protón retiene a sus quarks.

| Se puede decir | No se puede decir |
|---|---|
| «lo indican el recuento y las simulaciones» | «demostrado», tampoco «en un modelo sencillo» |
| «un color débil, por encima de 4, no retiene» | «ningún mundo de 8 puede tener protones» |
| «liga el 4 a dos hechos» | «explica el 4» |

**Por qué «demostrado en un modelo sencillo» también sobra.** El modelo demuestra que, *si* la fuerza se apaga, los quarks se separan. Eso no es el paso difícil.

**Veredicto: no está lista como frase principal; lista como segunda frase, con estas palabras.** Dos razones: el paso central no está demostrado, y casi no usa la cuerda, así que no une 26, 10 y 4.

## 6. Correcciones propuestas

- **R14922:** añadir «si U → 0 a distancia grande»; «lowest energy» en vez de «lightest body».
- **R14921:** añadir la cota de la pendiente a toda distancia.
- **R14924:** la parte de cuerpos grandes, «para ondas recortadas a esa región».
- **R14927:** «theorem in a potential model *that assumes no confinement*»; el estado del camino es **heurístico**.
- **R14860, R14865:** *no* cambiar «estimate» por «theorem». Siguen como estimación.
- **core-nobind, página del propietario:** «Por encima de 4 el color no crece» y «la respuesta: no» necesitan «si lejos no aparece otra fuerza».
- **PRIORITY, parte 219:** «THE PROTON HALF IS A THEOREM IN A POTENTIAL MODEL» → «es una estimación; el teorema supone que no hay confinamiento».

## 7. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R14980 | Second derivation of R14922 and R14921: the floor sqrt(1 - eps^2) times the masses holds; the upper limit needs the forces to vanish far away, and the exclusion above threshold needs the slope bound at every distance | by hand, theorem in the model with hypotheses |
| R14981 | g^2 = 4 pi is not the worst weak case: it is 4 pi g_s^2/V only in units 2 pi sqrt(alpha'), and on the lattice it lies on the confining side in D = 5 to 8, where eps < 1 still holds | by hand + literature |
| R14982 | Absence of confinement above D = 4 is imposed, not deduced, in R14920-27: sigma r with tiny sigma obeys the floor and confines in every D (Astra's control, redone) | by hand |
| R14983 | Support for 'a colour weak at the string does not confine above D = 4': power counting, SU(3) Coulomb potential on the lattice in D = 5, first-order transition for SU(2) in D = 6, 7, 8 | literature + heuristic |
| R14984 | R14924 holds step by step with the cut 1 - r^2; its use for large bodies holds only for wave functions restricted to separated pieces | by hand, one constant checked by program |
| R14985 | Observed fact without quark mass definitions: if quarks could be separated above D = 4, the proton could decay into them or would release quarks of about a third of its mass at a cost of at most about 2 per cent; neither is seen | heuristic + literature |
| R14986 | VERDICT: 'hand + proton leaves 4' is an estimate with one supported hypothesis; second sentence for people, not the main one; core-law keeps that place | heuristic |

R14987 a R14999 quedan libres. **Dependencias:** R14980 de R14920 a R14922; R14984 de R14924; R14986 de R14865, R14982 y R14983.

**Mapa.** «Mano + protón → 4»: *abierto, segunda manera de contarlo*. Ninguna cuerda cambia de estado.

## 8. Límites

- Leí core-nobind antes de derivar: segunda cuenta, no a ciegas.
- La red: he leído el texto de los dos artículos en las partes citadas, no sus datos. Para tres colores no he abierto nada por encima de D = 5, y nada con quarks ligeros.
- hep-lat/0409137, la fuente de Astra: leído solo resumen y comienzo. Enseña la rotura en D = 4 con dos quarks pesados.
- Para D = 12, 16… solo hay recuento y campo medio. Con el tope 10 de core-law no hacen falta.
- La fórmula de g² con g_s usa la convención de R12540-51.

**Ejecutado:** `core_weight.py` y `ruff` sobre él. Ni pytest ni Lean.

## 9. Siguiente paso

Ninguno en este camino: se cierra como estimación. Si algún día se reabre, la prueba útil es una: el potencial entre quarks de tres colores en red, D = 6 u 8, en el lado débil.
