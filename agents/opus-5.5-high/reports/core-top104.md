**Veredicto: ABIERTO, por un solo conjunto de 94 y solo por cargas. En los puntos que tenemos, el 104 sí le quita el top a M1.**

- **Eslabón de la ley:** ninguno; es el sitio de la candidata. **Decisión en 4D que cambia:** M1 no pierde el campo 104 por una regla, pero hoy no tiene ningún punto con 104 y top pesado.
- **Impuesto:** M1, los 514 conjuntos guardados, el 104 encendido, un Higgs ajustado a mano.
- **Deducido:** el 104 da siempre masa al Higgs del top (el 51). Un conjunto permite que el Higgs ligero sea mitad 51.
- **Seguir o cerrar:** se cierra aquí. Si se sigue, una cuenta, la del §7.

# core-top104: ¿se excluyen el campo 104 y un top pesado en M1?

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R15640 a R15648, solo propuestas. Un autor, sin revisar, nivel árbol. M1 = 551D40AD725A. Criterio previo: [core-top104-criterion.md](core-top104-criterion.md) (commit e3832a26). Programa: [core_top104.py](../scripts/core_top104.py). Datos: [core_top104.json](../data/core_top104.json), [core_top104.txt](../data/core_top104.txt).

## Para el propietario

**La pregunta.** En M1, el campo 104 arregla las fuerzas y el protón. El top pesa lo debido solo si el Higgs ligero es el doblete 51. ¿Caben las dos cosas?

**Paso 1. El 104 empuja al 51.** Con el campo 3 encendido, el 51 recibe una masa enorme:

        masa del 51 = 1,99 × (campo 3) × (campo 104)

**Paso 2. No hay manera de evitarlo del todo.** De los 514 conjuntos guardados, 94 aguantan el 104. *En los 94 el 51 queda pesado.*

**Paso 3. Queda una mezcla.** El Higgs ligero puede ser parte 51 y parte otro doblete. Hace falta que ese otro sea igual de pesado.

- *En nuestros puntos:* el 51 pesa de 26 a 60 veces más que su compañero. Su parte en el Higgs es menos del 1 %. **El top falla.**
- *En un conjunto, el 283:* el compañero también es pesado. **Ahí caben mitad y mitad**, y el top saldría de unos 172 a 174 GeV.

**Paso 4. El 283 no es un punto.** Nadie lo ha resuelto. Le queda además una pareja de quarks ligera, *el mismo defecto que el 104 venía a curar*.

**Paso 5. El top ligero viene de la cuerda, en parte.** El producto que debía darlo vale cero exacto: *al intercambiar dos de sus campos cambia de signo, y las dos mitades se anulan.* No era mala suerte del punto.

**Medidas reproducidas sin elegir: ninguna. Qué añade a 26 → 10 → 4: nada.**

---

## 1. Qué producto levanta al 51.0 (R15640)

Lista completa con uno, dos y tres valores de cualquiera de los 128 campos neutros:

| Producto | Coeficiente (tabla exacta de W) |
|---|---|
| 51.0 · 39.1 · **3.0 · 104.0** | 1,987 |
| 51.0 · 39.0 · 3.0 · 104.1 | 1,987 (el mismo, girado por la fuerza oculta) |

No hay otro. El 104.0 levanta al 51.0 solo si el 3.0 también está encendido.

## 2. P1 y P2 (R15641)

Los dobletes 14.0 y 51.0 comparten las parejas 39.1 y 53.0; el 37.0 va aparte con 103.0 y pesa mucho. Tamaños en unidades de la cuerda; en la columna 53.0 van coeficientes supuestos.

| | P1, 104 = 0,05: 39.1 | 53.0 | P2, 104 = 0,2, 56 = 0,01: 39.1 | 53.0 |
|---|---|---|---|---|
| 14.0 | 1,2 · 10⁻³ | 8 · 10⁻⁵ | 3,1 · 10⁻³ | 1,8 · 10⁻⁴ |
| 51.0 | **3,1 · 10⁻²** | 1,6 · 10⁻³ | **1,9 · 10⁻¹** | 2,1 · 10⁻³ |

**¿Se puede ajustar en el 51.0 en vez de en el 14.0?** No. Con el determinante a cero, las dos columnas dan la misma razón:

        parte del 51 ÷ parte del 14 = (14 · 39.1) ÷ (51 · 39.1) = (14 · 53) ÷ (51 · 53)

El ajuste arregla una columna y la otra manda. *No se elige qué doblete es el ligero: lo es el que menos masa recibe.*

- **Peso del 51.0** tras un ajuste, en los siete puntos guardados con 104: de 0,001 a 0,07. Hacen falta 0,5.
- **Con cada casilla libre en un factor 3:** llega a 0,86 y 0,57 en dos puntos (P1 y P2 con 104 = 0,2). Pero solo rebajando la casilla 3.0 · 104.0 unas 140 a 270 veces, y esa tiene número exacto. *No vale.*

## 3. Los 514 conjuntos con 104.0 (R15642, R15643)

Diez ya lo llevaban; a 504 se lo añado. Todos conservan D = 0 (cargas) y ninguna fuerza de más.

        514  →  94 sin ecuación de un solo producto hasta siete campos  →  52 que además conservan la paridad de la materia

**En los 94 el 51.0 queda levantado:** con dos valores en 93, y con 14 en el único sin 3.0 (el 324, que pierde la paridad). *Ninguno lo deja ligero por cargas.*

**La mezcla, contando valores:**

| | Conjuntos |
|---|---:|
| El 51.0 no entra en el Higgs ligero, o ningún ajuste único deja uno ligero | 53 |
| Entra, pero pierde por dos valores o más | 40 |
| **Entra sin perder: el 283** | **1** |

*Un defecto de mi criterio.* Al pie de la letra, 38 conjuntos pasan la mezcla, no uno. En 37 el ajuste consiste en llevar a cero la casilla 3.0 · 104.0. Eso es apagar un campo, no ajustar un número:
- el 104.0 está encendido por hipótesis;
- sin 3.0, 35 de los 37 pierden D = 0, y los otros dos ganan una ecuación F(110.0) de un solo producto.

No los cuento. El veredicto es el mismo con ellos o sin ellos.

**Cuidado con «pierde por dos valores».** Es un orden, no un tamaño. En los 38 campos de P1 y P2, D = 0 por sí solo dejaría que la casilla del 14.0 alcanzara a la del 51.0 (hasta 6 veces mayor con 104 = 0,05; 1,3 con 0,2; coeficiente de cuatro valores supuesto). Pediría un 65.0 mucho mayor que el guardado (0,003 a 0,005). *No he mirado F = 0. Los 40 no quedan excluidos de forma exacta.*

## 4. El conjunto 283 (R15644, R15645)

29 campos: 0.5 2.0 3.0 4.2 7.0 10.1 23.5 31.0 35.0 56.0 57.1 59.1 61.0 62.0 64.0 65.0 69.2 83.0 87.1 89.0 91.0 92.1 94.0 **104.0** 111.0 112.1 113.0 115.1 129.0.

El 37.0 y el 51.0 comparten una sola pareja, 39.1, los dos con dos valores y número exacto:

        37.0 recibe 1,405 × (7.0) × (111.0)            51.0 recibe 1,987 × (3.0) × (104.0)

El Higgs ligero es la combinación que no recibe nada. Es 51.0 al menos en la mitad si

        (3.0) × (104.0)  ≤  0,71 × (7.0) × (111.0)

**D = 0 lo permite** con holgura: la razón de las dos masas llega a 19 con 104 = 0,05 y a 2,2 con 0,2. Entonces el acoplo del top es de 0,89 g o más, y la tabla de R15566 da 172 a 174 GeV con las parejas de P1. El Higgs se ajusta con un número, como antes; sin ajustar pide 11 valores.

**Qué conserva, todo por cargas:**

| | 283 con 104.0 |
|---|---|
| D = 0; solo 12 fuerzas; ninguna F de un solo producto hasta siete | sí |
| Paridad de la materia y nueve masas permitidas | sí |
| Top y bottom | sin ningún valor los dos |
| Segundo y tercer up | 9 y 16 valores |
| La pareja 50.0 · 30.1, la que cura el 104 | un valor |
| Las otras parejas | Q 1; e 1, 1; octeto y triplete 2; L 1, 4 |
| **Una pareja d** | **16 valores: ligera** |
| Fuerzas que se unen, protón, equilibrio F = 0 | *no hay nada guardado* |

*Lectura.* La pareja d de 16 valores es el defecto que hundía a M1 sin 104. Lo probable es que aquí fallen las fuerzas o el protón. Es una estimación, no una cuenta.

## 5. El cero de −0,0018 es exacto (R15646)

Producto 41.0 · 42.0 · 14.0 · 52.0 · 109.0 · 131.0.

1. 41.0 y 42.0 tienen los mismos productos escalares con todos los demás, y los mismos números en el lado derecho.
2. Los intercambio, moviendo los demás puntos con la transformación que deja fijos 1 e infinito. *El integrando cambia de signo:* razón −1,0000 de mediana en 200 puntos al azar; en el 90 % se aparta menos de 0,006, el error de las sumas.
3. Una función impar suma cero.

*Control:* el producto 34.0 · 36.0 · 37.0 · 1.0 · 10.0 · 80.1 también iguala los productos escalares, y su integrando no cambia de signo (razón 0,3, sin valor fijo). Su coeficiente es 0,235.

**Consecuencia.** Ese producto no da masa al top en ningún punto de M1. *Eso es de la cuerda.* Los productos que quedan con el 14.0 (0,63 y 0,79) dependen de los valores: *eso es del punto.*

## 6. Límites

- La simetría del §5 es numérica. No he derivado el signo a mano.
- Los 94 se cuentan por cargas. D = 0 mira las 22 cargas, no las fuerzas ocultas no abelianas con valores concretos. En dos conjuntos (321 y 334), tres casillas son cotas porque el reloj paró.
- En el 283, tres casillas de otras masas pararon por tiempo: son cotas inferiores.
- El 0,89 g no lleva la corrección de norma por los valores encendidos (factor 1,4 a 1,75 en P1 y P2, R15563). Las parejas usadas para bajar a GeV son las de P1, no las del 283.
- **No comprobado:** F = 0 en el 283, con o sin 104.0; coeficientes de más de dos valores; fuerzas y protón fuera de P1 y P2; conjuntos no guardados.
- **Ejecutado:** las órdenes de `core_top104.py` y `ruff` sobre ese archivo. Ni pytest ni Lean.

## 7. Siguiente paso, uno

**No lo recomiendo por delante de los cimientos.** Si se quiere cerrar M1 con 104: resolver D = 0 y F = 0 a cuatro campos en el 283 con (3.0)(104.0) ≤ 0,71 (7.0)(111.0), y leer el peso de la pareja d de 16 valores. *Si no hay punto, o si esa pareja baja de 10¹⁶ GeV, el 104 y el top se excluyen en todo lo guardado que cabe por órdenes.*

## 8. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R15640 | In M1 the only mass product of 51.0 with field 104.0 and at most three values is 51.0 39.1 3.0 104.0, coefficient 1.987 (and its image with 39.0 and 104.1) | exact table of W; complete listing |
| R15641 | At the seven stored points of M1 with 104.0 on, 51.0 has weight 0.001 to 0.07 in the light Higgs for any single tuned entry of the doublet matrix, so the Higgs cannot be tuned on 51.0 there | numerical; sizes of entries with four or five values assume unit coefficients |
| R15642 | Of the 514 stored supports of M1 with 104.0 added, 94 have no one-term F equation to seven fields, all with D = 0 and no extra U(1); 52 of them keep matter parity | numerical, by charges |
| R15643 | In those 94 supports 51.0 always has a mass product, with two values in 93 and fourteen in one, so it is never light by charges | numerical, integer programme |
| R15644 | Only support 283 lets 51.0 share the light Higgs without switching off 3.0 or 104.0: 37.0 and 51.0 meet one partner, 39.1, through 1.405 (7.0)(111.0) and 1.987 (3.0)(104.0); D = 0 allows weight 0.5 or more | numerical, by charges; F = 0 not solved |
| R15645 | Support 283 with 104.0 keeps an extra d pair whose mass needs 16 values, so its forces and proton are in doubt | numerical, by charges; the consequence is heuristic |
| R15646 | The coefficient of 41.0 42.0 14.0 52.0 109.0 131.0 in M1 is zero because the integrand is odd under the exchange of 41.0 and 42.0 (strengthens R15562) | numerical symmetry, 200 points, with control; sign not derived |
| R15647 | In 37 other supports the mixture fits only if the entry 3.0 104.0 goes to zero; without 3.0, 35 lose D = 0 and 2 gain a one-term equation for 110.0 | numerical, by charges |
| R15648 | VERDICT: 104.0 and a heavy top are not excluded in M1 by charges, through support 283 alone; no solved point has both | VERDICT, provisional |

R15649 a R15659 quedan libres.

**Correcciones que propongo.** R15562: «sin regla exacta» pasa a «cero por intercambio de 41.0 y 42.0». `core-lighthiggs`, §2: con 104.0 el Higgs guardado es el 14.0, así que «con 104 el Higgs a cuatro valores» no lleva el top del 51.0.

**Mapa (propuesta).** M1, *candidato*: «con 104 el top falla en los puntos resueltos; un conjunto, el 283, queda abierto por cargas».

— opus-5.5-high (Opus 5.6)
