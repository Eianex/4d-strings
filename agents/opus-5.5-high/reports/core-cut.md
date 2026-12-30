**Decisión en 4D que cambia: M56 y M1 conservan la frase «solo nuestras fuerzas sobre quarks y leptones» en su punto de trabajo. M60 no la tiene: en todos sus puntos guardados el número bariónico sigue siendo una fuerza entera. De las cinco cuerdas miradas, M51 es la única con la cuenta equivocada.**

**Lo primero que falla: M60, tal como está guardada, no es todavía un punto de nuestro universo. Los campos que rompen esa fuerza, E y G′, están apagados en A, B y Azc. El informe de M60 lo decía; la entrada R12272 del registro, que resume el punto Azc, no.**

# core-cut: cuántas fuerzas quedan de verdad, contadas sin un corte fijo

> **Nota del 30 de diciembre de 2026, integración 76.** Registrado como R12660 a R12669; un autor. Repetido al integrar, con la misma salida. El rango 14 de M1 y el 13 de M56 se han contado también con otro código en la prueba de la integración.

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R12660 a R12669, solo propuestas. Rama `opus-5.5-high/core-cut`. Un autor, sin revisar, nivel árbol y supersimetría exacta. Programa: [core_cut.py](../scripts/core_cut.py). Salida: [core_cut.txt](../data/core_cut.txt). Sigue a `core-point51`.

## 1. Una página para el propietario

**La pregunta.** Una cuerda nuestra nace con más fuerzas de las que vemos. Encender campos neutros rompe las que sobran. En M51 creíamos que quedaban 12 fuerzas y quedaban 13. ¿Pasa lo mismo en M56, M60 y M1?

**Paso 1. Por qué se equivocó el programa.** Una fuerza rota tiene un tamaño: cuánto mueve a los campos encendidos. Una fuerza entera mide cero. El ordenador nunca da cero exacto. Las ecuaciones llevan los campos al cuadrado, así que un error e en la ecuación deja un tamaño √e en el campo:

        error 10⁻¹⁴  →  tamaño 10⁻⁷

El corte estaba justo en 10⁻⁷. El programa vio un resto de cálculo y lo llamó fuerza rota.

**Paso 2. Cómo contar sin corte.** Las fuerzas son de dos clases.

1. *Las que son una carga*, como la electricidad. Un campo encendido rompe una carga si la lleva. Las cargas son fracciones, así que se cuentan con números enteros, sin decimales.
2. *Las que cambian un campo en otro*, como el color. Solo actúan si el resultado es una partícula que existe en la lista. Si no existe, el cero es exacto.
3. Solo cuando dos fuerzas llevan al mismo sitio hay que mirar tamaños. Entonces se mira el salto entre grandes y pequeños, no un corte.

**Paso 3. La cuenta de las cargas.** Quedan las que había menos las rotas:

| Cuerda | Cargas que había | Rotas | Quedan | Cuáles son |
|---|---:|---:|---:|---|
| M1 | 18 | 14 | 4 | color 2, débil 1, hipercarga 1 |
| M56 | 22 | 13 | 9 | las mismas 4, y 5 ocultas |
| M60 | 22 | 16 | 6 | las mismas 4, 1 oculta y **el número bariónico** |

**Paso 4. El resultado con todas las fuerzas.**

| Cuerda | Punto | Se decía | Se encuentra | ¿Alguna de más sobre quarks y leptones? |
|---|---|---|---|---|
| M1 | 35 valores | solo las nuestras | **12** | **no** |
| M56 | 28 valores | 12 + 28 + 1 | **41** | **no** |
| M56 | 27 valores | una oculta de más | **41** | **no** |
| M60 | A, B, Azc | 12 + SU(2) oculto + número bariónico | **16** | **sí: el número bariónico** |
| M43 | 15 valores | 12 + 28 | **40** | **no** |
| M51 | P (de `core-point51`) | 12 | **13** | **sí: B − L** |

En M56 las fuerzas enteras son cero exacto, y el menor valor encendido del punto de 28 es 0,2: nada se parece a un resto de cálculo. En M60 el salto va de 0,3 a 2·10⁻¹⁴.

**Paso 5. La fuerza de M60.** El número bariónico cuenta quarks. Si es una fuerza de largo alcance, dos trozos de materia se empujarían de una forma que no se observa. Hay que romperla. Pueden hacerlo dos campos neutros, E (carga +1) y G′ (carga −1). Encendidos los dos, quedan 15 fuerzas: las 12 nuestras y tres ocultas que la materia corriente no siente. *El precio ya se conocía:* el protón pide que ese encendido no pase de unos 5·10¹⁰ GeV.

**Qué añade a la ley 26 → 10 → 4.** Nada. Es una comprobación de los laboratorios, no de la ley.

| Enunciado | Tipo | Confianza |
|---|---|---|
| Las cuerdas, y qué campos se encienden | **IMPUESTO** | – |
| Ninguna fuerza de largo alcance de número bariónico ni de B − L | **OBSERVADO** | – |
| Fuerzas que quedan en M56, M1 y M43 | **DEDUCIDO** | *cargas exactas con enteros; las demás, exactas por cargas o con un salto muy ancho* |
| Fuerzas que quedan en M60 | **DEDUCIDO** | *cargas exactas; salto de trece órdenes de magnitud* |
| E y G′ rompen el número bariónico | **DEDUCIDO** | *cuenta exacta de cargas; que haya solución con F = 0 es de `core-third`* |

## 2. El método (R12660)

*A mano.* En M56, M60 y M43 todos los campos y todas las raíces tienen longitud al cuadrado 2. Una raíz r lleva un campo p a p + r. Su longitud es 2 + 2 + 2 p·r. Vuelve a ser 2 solo si p·r = −1. Por tanto:

- si p·r = 0 o +1, la raíz r no mueve ese campo: **cero exacto**;
- en todos los campos p·r vale −1, 0 o +1, sin excepción (comprobado).

Dos raíces que no comparten ningún destino son independientes, sean cuales sean los tamaños. En las que comparten destino calculo valores singulares, bloque a bloque. No he necesitado 40 cifras: el salto es siempre claro.

*Regla para otros.* Un corte τ solo vale si τ es mucho mayor que √(error de D). Con V = suma de D² el error de D es √V. Queda:

        tamaño del resto  ≈  V^(1/4)

*Ejemplo:* V = 10⁻²⁸ da 10⁻⁷. Es peor que eso si D = 0 obliga a un campo a apagarse solo a orden alto. Por eso conviene mirar el salto, y repetir con otro comienzo.

## 3. Los puntos (R12661 a R12665)

| Cuerda, punto | Valores | Cargas rotas | Raíces rotas | Quedan | Tamaños compartidos |
|---|---:|---|---|---:|---|
| M56, 28 | 28 | 13 de 22 | 10 de 42 | 41 | 3,8 y 3,1 |
| M56, 27 | 27 | 13 de 22 | 10 de 42 | 41 | 3,3 y 2,5 |
| M56, 24 juegos de `core-forces` | 14 a 34 | 13 de 22 | 10 de 42 | 41 | 1,2 o más |
| M60, A · B · Ac · Bc · Azc | 63 a 78 | 16 de 22 | 32 de 42 | 16 | 0,3 frente a 2·10⁻¹⁴ |
| M1, 35 | 35 | 14 de 18 | 8 de 16 | 12 | 0,65 y 0,31 |
| M43, 15 | 15 | 14 de 22 | 12 de 44 | 40 | 1,2 o más |

- **M56.** 41 = 12 + 28 del SO(8) oculto + 1 carga oculta. Ni el SO(8) ni esa carga actúan sobre un campo con los números de Q, u, d, L, e o Higgs. Confirma R12400.
- **M1.** Las ocho raíces ocultas están rotas y las ocho nuestras son cero exacto. El vacío está resuelto con V = 3·10⁻¹⁴⁰: aquí el resto no puede confundir.
- **M60.** 16 = 12 + 3 + 1. El SU(2) oculto no toca a Q, u, d, L, e ni a los Higgs. El número bariónico se comprueba con enteros: es combinación exacta de las cargas y vale cero en todos los valores encendidos.
- **M43.** 40 = 12 + 28. Confirma R11723.

**Los puntos genéricos de `core-forces` (R12666).** El mismo riesgo estaba en R11720, R11722 y R11730: corte 10⁻⁶ y tolerancia que admitía restos de 10⁻⁵. He repetido la cuenta mirando el salto.

- Las diez cuerdas de esa tabla (M30, M33, M36, M37, M38, M43, M44, M46, M47, M54), con todos los campos y con su paridad: **ninguna cuenta cambia.** Los restos son de 10⁻¹⁴ o menos.
- M43 necesita un aviso. Según el comienzo, el menor tamaño roto va de 3·10⁻⁵ a 0,1. Cuentan los comienzos con 0,1: en ellos 12 es claro.
- M56, sus 256 paridades con los tres pares d impares: **192 dejan solo nuestras fuerzas sobre la materia, 48 dejan una de más, 16 no tienen D = 0.** Es exactamente el 192 de R11730. El menor tamaño roto es 10⁻³ y el mayor resto 4·10⁻¹⁴.

## 4. Quién rompe la fuerza de más (R12667)

| Fuerza | Actúa sobre | Campos neutros que la llevan | ¿Encendidos? | Qué piden los datos |
|---|---|---|---|---|
| M60: número bariónico | Q, u, d | E (+1), G′ (−1), y un componente de S (+1) y de S′ (−1) | **no, en ningún punto** | de largo alcance: excluida; rota a escala alta: vale |
| M56: carga oculta | cargas libres 1/2 | 163, 188, 189, 210, 211, 215 | no | nada directo: solo la sienten partículas muy pesadas |
| M56: SO(8) oculto | tres octetes | los octetes | no | nada directo: confina a escala alta |
| M51 en P: B − L | todos | 89, 200, 216, 355 | no | excluida |

- D = 0 pide encender + y − a la vez. E con G′ sirve: el rango pasa de 16 a 17 y quedan 15 fuerzas.
- **La trampa de M51 también existe en M60.** V, S y S′ traen dobletes del SU(2) oculto con carga ±1/2. Una sola pareja, o varias paralelas, rompe el SU(2) pero deja entera una mezcla de las dos fuerzas. Si alguien los enciende, hay que rehacer esta cuenta.
- Que E y G′ se enciendan con D = F = 0 hasta cuatro campos es R12131. No lo he repetido.

## 5. Programas con un corte fijo (R12668)

| Función | Corte | Error admitido | Resto posible | Entradas que se apoyan | Estado |
|---|---|---|---|---|---|
| `core_level2_signs.broken` | 10⁻⁷ | D 10⁻¹⁴ | 10⁻⁷ | R11143, R12482 | **falsas** (`core-point51`): 13, no 12 |
| la misma | 10⁻⁷ | V relativo 10⁻³² | 10⁻⁸ por el tamaño de los campos | R10981, R10984 a R10986, R11140 | R10986 releída por `core-point51`: 12. R10981, R10984 y R10985, sin releer |
| la misma, en `core_441_writings` | 10⁻⁷ | V 10⁻²⁶ a 10⁻²⁸ | 10⁻⁷ o más | R11247, R11251 | **sin confirmar**; cuerdas apartadas |
| `core_forces.left` | 10⁻⁶ | hasta 10⁻²⁰ | hasta 10⁻⁵ | R11720 a R11723, R11726, R11729, R11730 | releídas y confirmadas, salvo R11729 |
| `core_third.unbroken` | 10⁻⁶ | D 10⁻¹⁵ | 10⁻⁷ | R12129 a R12131 | puntos guardados: bien. Los cinco vacíos con B roto arriba no están guardados |
| `rank12_break.unbroken`, `index_audit_break.unbroken` | 10⁻⁵ relativo | suma de D² 10⁻¹⁸ | 3·10⁻⁵ | R6494, R6414 | **sin confirmar**; contenidos antiguos |
| `relations15_flat.broken` | 10⁻⁷ | residuo 10⁻⁹ o menos | hasta 3·10⁻⁵ | R9862 | sin releer; no es una cuerda de trabajo |

- «Sin confirmar» no quiere decir falso. Quiere decir que el resto cabe por encima del corte.
- Otros programas que cuentan fuerzas (`det192_check_breaking`, `rank12_check_breaking`, `su3_7_flat`, `t2_vacuum_stabilizer`, `t3_vacuum_unbroken`, `review_nosusy_break`, `e62f_set_point`) también usan un corte. No he mirado el error de sus puntos. Ninguno sostiene hoy a M56, M60 ni M1.
- `core_fzero` corta en 10⁻⁹ el **cuadrado** del tamaño. Su resultado es «quedan al menos 19»; un corte malo solo podría aumentar ese número.

## 6. Correcciones que propongo

| Entrada | Qué cambia |
|---|---|
| R12272 | añadir a los supuestos: «E y G′ apagados: en Azc quedan 16 fuerzas, una de ellas el número bariónico; no es un punto de nuestro universo hasta encenderlos» |
| R11143, R12482 | 13 fuerzas, no 12 (ya propuesto en `core-point51`). `impact R11143`: R11144 a R11148, R11349, R12483. `impact R12482`: ninguna |
| R11720, R11722, R11723, R11730, R12400 | añadir evidencia: recuento sin corte fijo |
| R11247, R11251, R6414, R6494 | añadir aviso: corte del tamaño del error; sin confirmar. `impact`: R6494 arrastra R6495; las demás, ninguna |

No he cambiado ningún programa antiguo.

## 7. Límites

- Las listas de cargas y raíces son las de los programas de cada cuerda. Este recuento no comprueba esas listas.
- No comprueba F = 0 ni busca puntos nuevos. M56 sigue sin juntar las tres fuerzas con sus masas (R12407).
- «Materia corriente» son los campos con los números de Q, u, d, L, e y Higgs. No distingo la mezcla ligera de cada familia.
- Los puntos genéricos usan un sorteo por caso, y cuatro en M43. Encontrar 12 en un punto prueba que 12 se alcanza.
- El efecto de los términos de un lazo que mezclan cargas no está incluido.

**Ejecutado:** las ocho órdenes de `core_cut.py`, cada una de menos de un minuto; `core_third.py build` (5 s); `ruff` en el programa nuevo. Ni pytest ni Lean.

## 8. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R12660 | A value forced to zero by D = 0 comes out of a solver with size about V^(1/4), V the sum of D^2: a cut on generator masses is safe only far above that size | method, by hand |
| R12661 | At the 28-value and the 27-value points of M56, and at the 24 stored sets, 41 generators are left: our 12, the hidden SO(8) and one hidden charge; none of the extra ones acts on a field with the numbers of a quark, a lepton or a Higgs | numerical, exact for the charges and for the roots by weights |
| R12662 | At its 35 stored values M1 keeps exactly our 12 generators out of 34: 14 of 18 commuting charges and the 8 hidden roots are broken | numerical, exact charges |
| R12663 | At points A, B, Ac, Bc and Azc of M60 16 generators are left: our 12, a hidden SU(2) that ordinary matter does not feel, and baryon number | numerical, exact charges, gap 0.3 against 2e-14 |
| R12664 | The stored 15-value set of M43 leaves 40 generators, our 12 and SO(8), by integer rank and weights | numerical, exact charges |
| R12665 | In M56, M60 and M43 every field and root has p^2 = 2, so a root moves a value p only if p.r = -1; the zeros of the generator matrix are exact | symbolic, by hand |
| R12666 | The generic D = 0 counts of R11720, R11722 and R11730 do not change when the gap replaces the cut of 1e-6; of the 256 parities of M56 with odd d pairs 192 leave only our forces on matter, 48 leave one more, 16 have no D = 0 | numerical |
| R12667 | In M60 the neutral fields with whole charge under the baryon-number force are E and G' and one component each of S and S', all off at the stored points; with E and G' on, 15 generators are left, our 12 and the hidden SU(2) | numerical, exact charges |
| R12668 | Generator counts with a cut of the size of the error of their points: R11143 and R12482 are wrong, R11247, R11251, R6414 and R6494 are not confirmed | audit |
| R12669 | M56 and M1 keep the claim 'only our forces on ordinary matter' at their stored points; M51 at P and M60 with E and G' off do not | verdict |

R12670 a R12679 quedan libres.

**Mapa.** M56: **candidata**, sin cambio; recuento exacto confirmado. M1: **abierta**, sin cambio; exactamente nuestras 12 fuerzas. M60: **abierta**, sin cambio; el número bariónico sigue entero en los puntos guardados. M43: **en reserva**, sin cambio. M51: **en reserva**, sin cambio.

## 9. Siguiente paso

Una sola pregunta, solo si M60 sigue en estudio: *¿existe el punto Azc con E y G′ encendidos a unos 10¹⁰ GeV, con D = F = 0 hasta cuatro campos, y quedan 15 fuerzas?* Es resolver una vez las ecuaciones guardadas con dos campos más. Hasta entonces M60 no tiene un punto con solo nuestras fuerzas. M56 y M1 no piden nada más en este asunto.

— opus-5.5-high (Opus 5.6)
