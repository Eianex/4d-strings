**Decisión en 4D que cambia: M60 sigue abierta como rival de M56, pero por detrás. Su fuerza de número bariónico se puede romper y quedan solo nuestras 12 fuerzas más tres ocultas. En cambio, con las masas de su propio punto las tres fuerzas no se juntan.**

**Resultado en una frase.** En Azc, E y G′ se encienden juntos con D = 0 y F = 0 hasta cuatro campos, a cualquier tamaño pequeño, y quedan 15 fuerzas. *Lo primero que falla* viene después: las fuerzas, contadas con las masas del punto, fallan por unas 10 unidades, y el límite del protón que se usaba se apoyaba en un término que vale cero.

# core-baryon60: ¿puede M60 romper su fuerza de número bariónico?

> **Nota del 30 de diciembre de 2026, integración 78.** Registrado como R12720 a R12731; un autor.

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R12720 a R12731, solo propuestas. Rama `opus-5.5-high/core-baryon60`. Un autor, sin revisar, nivel árbol y con supersimetría. Programa: [core_baryon60.py](../scripts/core_baryon60.py). Salidas: [core_baryon60.txt](../data/core_baryon60.txt) y [core_baryon60.json](../data/core_baryon60.json).

## 1. Una página para el propietario

**La pregunta.** M60 es la cuerda del tercio de vuelta solo. Tal como estaba guardada, en ella el número de quarks es una fuerza de largo alcance, como la electricidad. No vemos esa fuerza, así que hay que romperla. Para eso hay dos campos neutros: E, que lleva +1 de esa carga, y G′, que lleva −1. ¿Se pueden encender los dos sin estropear el vacío?

**Paso 1. Qué los frena.** Hasta cuatro campos solo hay un tipo de término que los contenga: A · E · G′ · T. Los campos A y T ya están encendidos. Por eso el término da masa a E y a G′ en algunas direcciones. En las demás no hace nada:

        9 direcciones de E   − 3 con masa  =  6 libres
        9 direcciones de G′  − 3 con masa  =  6 libres

**Paso 2. Cómo encenderlos.** E se pone perpendicular al T que le toca. G′ se pone perpendicular a A. Entonces el término y todas sus consecuencias valen cero. El equilibrio de cargas pide además que E y G′ tengan el mismo tamaño: +1 y −1 se compensan.

**Paso 3. Qué fuerzas quedan.**

        antes:   12 nuestras + 3 ocultas + 1 de número bariónico = 16
        ahora:   12 nuestras + 3 ocultas                         = 15

La materia corriente no siente las tres ocultas.

**Paso 4. ¿Y el protón?** Si E es grande, el protón muere pronto. Si E es pequeño, quedan unas partículas de carga ±1/2 demasiado ligeras, que ya se habrían visto. Entre los dos límites hay un hueco. Con supersimetría a 10¹¹ GeV:

        E mayor que 5·10⁸ GeV    (en otra lectura, 7·10⁹)
        E menor que 6·10¹⁰ GeV

*Son estimaciones de tamaño, no masas calculadas.* El hueco es estrecho, y el valor que E tomaría de forma natural, unos 10¹¹ GeV, cae justo encima.

**Paso 5. Dónde se atasca.**

1. **E y G′ acaban pesando.** Con productos de 17 a 20 valores, las cargas permiten una masa de unos 2·10¹² GeV para la pareja más ligera. Es unas veinte veces mayor que la supersimetría a 10¹¹ GeV. Si esa masa existe, apaga E y G′. No está calculada: puede ser cero.
2. **Las tres fuerzas no se juntan.** Con las masas del propio punto fallan por unas 10 unidades, y se acepta 0,5. Solo se juntaban porque dejábamos libre cada masa. M56 falla por 4,4 en la misma prueba.

**Una lección.** El término que mataba al protón, y del que salía el límite anterior, contiene tres veces el mismo campo A en una combinación que cambia de signo al permutarlo. Tres flechas iguales no encierran ningún volumen: vale cero. Las cargas lo permitían y por eso se contó. Se ve girando los ejes hasta que A apunta en uno solo: el término desaparece.

**Qué añade a la ley 26 → 10 → 4.** Nada.

| Enunciado | Tipo | Confianza |
|---|---|---|
| La cuerda, el punto Azc, la dirección y el tamaño de E | **IMPUESTO** | – |
| No hay fuerza de largo alcance de número bariónico; el protón vive más de 2,4·10³⁴ años | **OBSERVADO** | – |
| E y G′ caben con D = F = 0 hasta cuatro campos | **DEDUCIDO** | *a mano y con código, 70 cifras* |
| Quedan 15 fuerzas | **DEDUCIDO** | *cargas exactas con enteros* |
| Los términos de 11 valores (protón) y de 12 (medias cargas) son cero | **DEDUCIDO** | *a mano y con código* |
| Hueco para E; masa de E y G′ con muchos valores | estimado | *heurístico: coeficientes de tamaño 1* |

## 2. Los términos de W (R12720, R12721)

*`symbolic` a mano; `numerical` en `terms` y `mass`.*

W ⊃ k · C(i, j, k, l) · (A_i · G′_k)(E_j · T_l). Son 81 términos y no hay otros con E o G′ hasta cuatro campos. En Azc, A vive solo en la copia 1. Quedan entonces las copias (E, G′, T) = (0, 1, 2), (1, 2, 0) y (2, 0, 1).

- **F de G′:** E_j · T_(j+2) = 0. Tres condiciones sobre E.
- **F de E:** A · G′_k = 0. Tres condiciones sobre G′.
- **F de T:** siempre lleva A · G′. Es cero.
- **F de A en las copias 0 y 2:** (E_j · T_j) G′_j y (E_j · T_(j+1)) G′_(j+2). Son cero si E y G′ están en copias que no casan ahí.

Por tanto hay soluciones exactas. *Ejemplo usado:* E en la copia 2, sobre el eje de T₀, con G′ en la copia 2 y perpendicular a A.

**Las D.** Todas las fuerzas que sienten E o G′, menos el número bariónico, ya estaban rotas. Una fuerza rota deja mover los demás valores para recuperar D = 0 sin tocar F = 0. La única sin romper pide |E| = |G′|. El SU(2) oculto entero no los siente.

**Con más valores en el producto E · G′:**

| Valores | Qué pasa sobre las 6 + 6 direcciones libres |
|---|---|
| 2 | cero exacto |
| 5 | cero exacto: repite E · T y A · G′ |
| 6 | dos invariantes distintos de cero: hasta dos parejas pesadas; coeficiente sin calcular |
| 7 a 14 | nada |
| 17 a 20 | permitido por cargas para todas; sin comprobar si se anula |

## 3. El vacío (R12722, R12723)

*`numerical`, `solve`; k = 2,23526 · g / 2π con 1/α = 12.*

| Tamaño de E y G′ | En GeV | Suma de cuadrados de D y F, 70 cifras | Rango de las cargas | Fuerzas |
|---|---|---|---:|---:|
| apagados | – | – | 16 de 22 | 16 |
| 0,3 | 6·10¹⁶ | 10⁻¹¹⁴ | 17 | 15 |
| 0,01 | 2·10¹⁵ | 10⁻¹¹⁷ | 17 | 15 |
| 2·10⁻⁷ | 4·10¹⁰ | 10⁻⁹⁰ | 17 | 15 |
| 5·10⁻⁸ | 10¹⁰ | 10⁻⁹⁷ | 17 | 15 |

- 15 = 8 raíces nuestras + 5 cargas + 2 raíces ocultas. Es 12 + SU(2).
- **Control:** una pareja de copias excluida a mano, E y G′ en la copia 2 con E sobre el eje de T₂, no se resuelve: queda un error de 6·10⁻³.
- A 10¹⁰ GeV los demás valores no se mueven de forma apreciable.

## 4. El protón y las medias cargas (R12724 a R12728)

**Lo que era cero.** Los términos u d d E de 11 valores y las masas de 12 valores de los dobletes ±1/2 contienen A₀ A₁ A₂ de la misma copia. Es ε(A, A, A) = 0. Además hay un control independiente: girar A sobre un eje no cambia la física. En la base girada, sin ningún corte de tamaño:

| Término | Azc como estaba | Azc girado |
|---|---|---|
| u d d E, hasta 12 valores | 75 términos, todos de 11 | **ninguno** |
| Masas de los dobletes ±1/2, hasta 12 valores | 64 de 12, 4 de 6, 4 de 2 | 2 de 5 y 6 de 2 |

El primer u d d E posible lleva **19** valores. Su tamaño estimado es parecido al del viejo, porque A es grande y cada valor añadido casi no encoge el término. *Por eso el techo casi no cambia, pero su apoyo sí.* A estos tamaños la cuenta por número de valores distingue poco.

**Techo y suelo para E.** El techo es el protón, con Q d L de tamaño 1. El suelo pide que la pareja más ligera de dobletes ±1/2 pase de 1 TeV, un número redondo que pongo yo.

| 1/α | m_S (GeV) | Techo | Suelo | m_S / g |
|---:|---|---|---|---|
| 8 | 10¹⁰ | 7·10⁶ | 2·10⁶ a 2·10⁷ | 8·10⁹ |
| 12 | 10¹⁰ | 6·10⁸ | 5·10⁸ a 7·10⁹ | 10¹⁰ |
| **12** | **10¹¹** | **6·10¹⁰** | **5·10⁸ a 7·10⁹** | **10¹¹** |
| 16 | 10¹² | 10¹⁴ | 7·10¹⁰ a 6·10¹¹ | 10¹² |

- El primer suelo usa términos sin E de hasta 32 valores; el segundo, solo de hasta 18.
- m_S / g es el tamaño que E tomaría si solo lo sujeta la fuerza que rompe. Es un argumento físico, no un cálculo.
- A 10¹⁰ GeV el hueco casi desaparece y E natural se pasa del techo.
- Las medias cargas siguen sueltas. Con E = 10¹⁰ GeV y 1/α = 12, las tres parejas de dobletes salen a 4·10⁵, 10⁵ y 2·10⁴ GeV.

**La masa de E y G′.** Con coeficientes de tamaño 1 al azar, la pareja más ligera pesa:

| 1/α | Mediana (GeV) | Del 5 al 95 % | Frente a m_S |
|---:|---|---|---|
| 12 | 2·10¹² | 8·10¹¹ a 6·10¹² | 20 veces mayor que 10¹¹ |
| 16 | 2·10¹¹ | 5·10¹⁰ a 5·10¹¹ | menor que 10¹² |

Si pesa más que m_S, vuelve a E = 0. Con 1/α = 16 no hay ese problema, pero las fuerzas no dejan m_S = 10¹² GeV.

## 5. Las tres fuerzas con las masas del punto (R12729)

*`numerical` con masas estimadas; E = m_S / g; mejor 1/α de 8 a 36.* Error de 1/α a baja energía; se acepta 0,5.

| m_S (GeV) | Masas del punto | Libres un factor 10 arriba y abajo | Libres hasta m_S |
|---|---:|---:|---:|
| 10¹⁰ | 10,9 | 7,6 | 0 |
| 10¹¹ | 10,5 | 7,3 | 0 |
| 3·10¹¹ | 10,8 | 7,6 | 0,3 |
| 10¹² | 10,2 | 7,3 | **1,5** |

Hay demasiados dobletes ligeros y muy poco color ligero. La fuerza débil y el color se separan unas 21 unidades. Los «0» de `core-charm60` venían de dejar libre cada masa. A 10¹² GeV ya no pasa ni así.

## 6. ¿Cambia algo más en Azc? (R12730)

| Asunto | Cambio al encender E y G′ |
|---|---|
| Nuestras fuerzas | ninguno: E y G′ no las sienten |
| Charm / top | ninguno apreciable: entran siempre juntos, con peso E · G′ ≈ 10⁻¹³ |
| Neutrinos | ninguno: el mismo peso. Siguen a unos 115 GeV hasta cuatro campos. El primer término de masa de sus parejas, de 8 valores, sobrevive al giro (8 términos en vez de 145) |
| Tau | ninguno. *Aviso:* en la base girada las cargas permiten términos de 10 y 14 valores, de tamaño 0,04 como mucho; hace falta 0,014. «70 veces de menos» dependía de parar en 13 valores |

## 7. Correcciones

| Entrada | Qué cambia |
|---|---|
| R12270 | el término u d d de 11 valores es cero; empieza en 19. Las masas de 15 valores de los dobletes salían de la misma lista de productos: aquí empiezan en 23. El techo de E se queda cerca de 6·10¹⁰ GeV, ahora como estimación |
| R12272 | «fuerzas con error 0 de 10⁹ a 10¹² GeV»: solo con cada masa libre. Con las del punto, unas 10 unidades; a 10¹² falla también con masas libres |
| R12269 | «el mayor término posterior es 2·10⁻⁴»: vale hasta 13 valores, no más |
| R12134 | mismo aviso para el punto A, que también tiene A en una sola copia; no lo he recalculado |

**Regla para otros.** Antes de usar un término permitido por cargas, girar los valores de cada grupo oculto hacia los ejes. Si el término desaparece, era cero. Si no desaparece, aún puede serlo.

## 8. Límites

- Un autor y un programa. Un solo punto, Azc, como pedía el encargo.
- F = 0 está resuelto con E y G′ hasta cuatro campos. Con cinco a ocho, la masa de la pareja elegida es cero. No he mirado los demás términos con E · G′ a esos órdenes; pesan 10⁻¹³ o menos.
- Todo lo que lleva más de seis valores es por cargas y regla de los movimientos a derechas. Un producto permitido puede anularse.
- Cada valor grande multiplica por casi 1. La serie en número de valores converge mal en Azc, y los tamaños de 17 a 32 valores son órdenes de magnitud flojos.
- He quitado una componente de T de tamaño 0,03 para listar la masa de E y G′ con muchos valores.
- No he calculado qué fija el tamaño de E, ni la historia de las medias cargas, ni los otros operadores del protón en la base girada.

**Ejecutado:** las órdenes de `core_baryon60.py`, `core_third.py build`, `core_third.py full` en Azc (3 minutos, una vez) y `ruff` sobre el programa nuevo. Ni pytest ni Lean.

## 9. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R12720 | In M60 the only terms of W with E or G' up to four fields are A E G' T; at Azc they leave 6 + 6 directions without mass | symbolic by hand, numerical |
| R12721 | At Azc the E G' terms with five values vanish on those directions and those with six give two non-zero invariants, copies (1,1) and (0,2) | numerical, coefficients not computed |
| R12722 | E and G' can be on together at Azc with D = 0 for the whole hidden group and F = 0 to four fields, at any small common size; checked from 1e10 to 6e16 GeV | symbolic by hand, numerical to 70 digits |
| R12723 | With E and G' on 15 generators are left at Azc: our 12 and a hidden SU(2) | numerical, exact charges |
| R12724 | A product of values allowed by the charges that holds the three components of A in one copy is zero; the 11-value u d d E and the 12-value masses of the half-charged doublets at Azc are of this kind | symbolic by hand, numerical in the turned basis |
| R12725 | At Azc the first u d d E allowed in the turned basis has 19 values | numerical, order only |
| R12726 | At m_S = 1e11 GeV and 1/alpha 12 the scale of baryon breaking lies between 5e8 to 7e9 GeV (half-charged doublets above 1 TeV) and 6e10 GeV (proton) | heuristic, unit coefficients |
| R12727 | The natural size m_S / g of E is above the proton ceiling for m_S = 1e10 GeV and about twice above it for 1e11 GeV at 1/alpha 12 | heuristic |
| R12728 | Terms with 17 to 20 values allow a mass of about 2e12 GeV for the lightest E G' pair at 1/alpha 12, above m_S = 1e11 GeV | heuristic, zero not excluded |
| R12729 | With the estimated masses of Azc the three couplings miss by about 10, by 7 with a factor 10 of freedom; the miss of 0 needs every mass free down to m_S | numerical, estimated masses |
| R12730 | E and G' change neither our forces nor charm, tau or neutrinos at Azc beyond a relative 1e-13 | symbolic, by charges |
| R12731 | M60 can lose its baryon-number force and stays open, behind M56 | verdict |

R12732 a R12739 quedan libres.

**Mapa.** M60: **abierta**, sin cambio de estado; el número bariónico se puede romper con D = F = 0 hasta cuatro campos, las fuerzas fallan con las masas del punto. M56: **candidata**, sin cambio.

## 10. Siguiente paso

Ninguno en M60 mientras no haya una razón nueva: el fallo de las fuerzas pide otro punto u otras masas, y eso es un ajuste. Lo que sí conviene, y es barato, es pasar el control del giro a M56: *¿alguno de los términos por cargas que sostienen sus masas o su protón contiene tres veces el mismo triplete oculto?*

— opus-5.5-high (Opus 5.6)
