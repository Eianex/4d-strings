> **Nota del 31 de diciembre de 2026, integración 104.** Precisión de build-mix (R17122, R17124): «el bottom es cero hasta cuatro campos» vale para d406 y d407. En S1a hay otro quark down, por d233, con acoplo de 0,0093 como mucho y un solo valor. Los dos acoplos que quedaron sin calcular, con los campos 96 y 93, son cero. *Aviso:* `m30_quartic.lam` puede dar un falso 1,150 π o 2,301 π cuando el coeficiente es cero; `build_steps.lam` lo corrige.

**Decisión del 4D que esta nota cambia:** M30 sigue siendo la base, pero por una razón más corta. Da un quark top y un tau pesados con acoplos calculados. El bottom **no** es pesado a la vez en los tres vacíos guardados. El próximo vacío debe cumplir una condición concreta sobre dos valores neutros (apartado 5).

# M30-COUPLINGS: cuánto valen los acoplos de la familia pesada de M30

> **Nota (integración 54, 29 de diciembre de 2026).** Registrado como R10320 a R10324. Repetidos los cuatro programas: 448 de 448 campos, 640 de 640 términos, y los mismos rangos y signos. **Precisión de [m30-direction.md](m30-direction.md):** la lista de campos que apagar del apartado 5 es suficiente, no necesaria; bastan ocho parejas prohibidas. El siguiente paso del apartado 13 ya está mirado allí: hay direcciones con F = 0 término a término hasta seis campos, y ninguna es un vacío.

`opus-5.5-high` (Opus 5.6), 29 de diciembre de 2026. IDs R10320 a R10339. Rama `opus-5.5-high/m30-couplings`. Una sola persona autora, sin revisar. M30 = giro (1/6, 1/6, 1/3), desplazamiento (0, 23, 37, 3, 15).

## 1. Resultado

**Primero, lo que falla.**

- La frase «un up, un down y un leptón pesados para cualquier dirección del Higgs» (R10021, sixth-susy.md) **necesita corrección**. Vale para una dirección genérica. De los 8 dobletes H_u permitidos solo 2 dan masa al top. De los 8 H_d, 2 dan masa al bottom y **otros 2 distintos** al tau.
- En los tres vacíos guardados (S1a, S1b, S1c), los dos dobletes del bottom reciben masa propia con dos valores neutros. He calculado ese coeficiente y no es cero. El Higgs ligero ya no los contiene, y la masa del bottom es **cero hasta términos de cuatro campos**. La primera contribución permitida pide unos cinco valores neutros.
- El cociente bottom/tau **no queda predicho**.

**Lo que se confirma.** Con programa propio, el espectro de M30 coincide campo a campo con el guardado: 448 de 448. Los términos de tres campos también: 640 de 640. Con la paridad guardada, los rangos son (1, 1, 1).

**Lo nuevo.** Los acoplos se pueden calcular, no solo decir si existen:

> Todo acoplo de tres campos permitido vale exactamente g, la constante de las fuerzas en la escala de la cuerda, salvo el signo.

De ahí sale una cota sin ajustes: y_top, y_bottom, y_tau ≤ g. Como bottom y tau usan dobletes distintos del mismo Higgs, además y_bottom² + y_tau² ≤ g².

| Enunciado | Tipo | Estado |
|---|---|---|
| La cuerda (giro, red, desplazamiento) y la hipercarga guardada | IMPUESTO | – |
| La paridad de materia (una entre varias) | IMPUESTO | – |
| Los campos encendidos de S1a, S1b, S1c | IMPUESTO | – |
| Espectro y términos de tres campos | DEDUCIDO | *numerical*, dos programas |
| Cada acoplo de tres campos vale g | DEDUCIDO | *symbolic* (argumento del apartado 3), signos *numerical* |
| Un solo up y un solo leptón pesados en toda la cuerda, sin usar la paridad | DEDUCIDO | *numerical* |
| Un solo down pesado | DEDUCIDO **con** la paridad; sin ella el rango puede ser 2 | *numerical* |
| Bottom sin masa hasta cuatro campos en S1a, S1b, S1c | DEDUCIDO | *numerical*, coeficientes exactos |
| Coeficientes de los dos términos que enlazan bottom y tau: iguales | DEDUCIDO | *numerical*, 10⁻⁶ |

**Contraejemplo buscado:** un vacío con el bottom en el Higgs ligero. No aparece en los tres guardados. No está excluido (apartado 5).

## 2. La comprobación independiente

Escribí el motor antes de abrir los programas de sixth-susy (commit 5894eafe). Importa solo la definición de la cuerda: coordenadas de la red, palabras de pegado y vector V. La hipercarga la leí de los datos guardados.

- La regla de los tres campos es la completa: suman cero los 22 números izquierdos y los 6 derechos, y el momento H suma (1, 1, 1). No repite el error de M26.
- **Límite de la independencia:** los dos programas usan el mismo truco, cambiar el giro por el desplazamiento ρ/6. Por eso lo comprobé aparte. Construí el giro como permutación con signos de las 72 raíces de E6. Las trazas de sus seis potencias sobre los 78 estados coinciden con las del desplazamiento.

Los términos con masa a primer orden, con mi numeración:

| Masa | Término | Sectores |
|---|---|---|
| up | Q287 (u316 H246 + u317 H245) | T2 T2 T2 |
| down | Q290 (d406 H155 − d407 H154) | T2 T3 T1 |
| down, solo sin paridad | Q6 y Q25 con d406, d407 | U3 T3 T3 |
| leptón | e352 (L347 H324 − L346 H325) | T2 T2 T2 |

Q287 y Q290 son las dos componentes, up y down, del mismo doblete. Se confirma que top y bottom comparten Q.

## 3. Por qué cada acoplo vale g

Tras cambiar el giro por un desplazamiento, cada partícula es una onda pura con un momento. No quedan campos de torsión difíciles. La amplitud de tres ondas puras normalizadas es un signo por una constante común. Esa constante se fija con los campos sin torcer: allí el acoplo es el de la teoría de gauge, W = √2 g f Φ₁Φ₂Φ₃, y con raíces de longitud √2 se tiene f = 1/√2. El producto da g.

En W = g Σ ± A B C no queda ningún tipo de sector sin calcular: valen igual U U U, T1 T2 T3, T2 T2 T2 y T3 T3 U3. Los signos cumplen 2 556 identidades gauge sin ningún fallo.

Los de cuatro campos también salen, como sumas de integrales cerradas (funciones Gamma). Cuatro pruebas:

- 81 términos al azar dan el mismo valor en los 24 órdenes posibles de los campos, con diferencia 5·10⁻¹⁵;
- 40 identidades gauge se cumplen;
- los tamaños invariantes no cambian al rotar las copias (tres elecciones);
- 4 términos más tenían intercambio de una partícula sin masa. Esos no los calculo; ninguno entra en las masas de esta nota.

La normalización global del término de cuatro campos la tomo de `higher_couplings_amplitude.py`. Los ceros y rangos no dependen de ella.

## 4. Los tamaños: top, bottom y tau

Llamo h_u y h_d a las direcciones unitarias de los Higgs ligeros. Si los demás campos de la tabla son ligeros:

- y_top = g · |u′·h_u|, solo cuentan las componentes 245 y 246;
- y_bottom ≤ g · |h_d en (154, 155)|;
- y_tau = g · |h_d en (324, 325)|.

**Ningún cociente es independiente de la dirección.** Esa es la respuesta a la pregunta 3 del encargo. Lo que no depende es la cota.

Mayor valor posible de y/g sobre los estados que siguen ligeros tras los términos de tres y cuatro campos, en tres puntos con D = 0 de cada vacío:

| Vacío | top | bottom | tau |
|---|---|---|---|
| S1a | 1 | **0** | 0,94 a 0,99 |
| S1b | 1 | **0** | 0,89 a 0,93 |
| S1c | 1 | **0** | 0,95 a 0,96 |

El valor real puede ser menor: quedan tres parejas de Higgs ligeras y cuál sobrevive lo deciden términos de cinco o más valores, no calculados. Para el top, el orden de esos términos favorece justo a 245 y 246.

**Frente a las masas medidas,** llevadas a 3·10¹⁷ GeV a un lazo. Rango declarado: supercompañeras en 3 TeV o 10¹⁰ GeV, tan β entre 2 y 50, con cero o cinco parejas 5 + 5̄ a 10¹³ GeV.

| Cantidad | Rango medido | Lectura en M30 |
|---|---|---|
| y_top / g₃ | 0,52 a 0,90 | cabe bajo la cota; pide |u′·h_u| en ese rango |
| y_tau / g₃ | 0,02 a 0,85 | con tau de tamaño g hace falta tan β de 30 a 50, o un Higgs casi sin 324 ni 325 |
| y_bottom / y_tau | **0,64 a 0,77** | los tres vacíos dan cero a este orden |

**Observable reservado (bottom/tau).** Mi apuesta previa era «dobletes distintos, sin predicción», y se cumple. Los vacíos guardados quedan lejos de la medida, salvo que valores neutros de tamaño cercano a uno levanten el término de cinco.

## 5. Qué tendría que pasar para tener bottom y tau pesados

Busqué entre todos los campos neutros pares (70), con uno o dos valores. **Un solo H_u, el 129, se acopla a la vez a los dobletes del bottom y a los del tau.** Sus términos son

    λ · v302 · v372 · H155     y     λ · v302 · v136 · H(324, 325)

con la misma λ en módulo: 12,5123 en los dos casos, para tres elecciones de copias. Al pedir que el Higgs ligero sea perpendicular a esa combinación, λ y v302 se cancelan:

> y_bottom / y_tau ≤ |v136| / |v372|, con igualdad si la otra combinación del tau es pesada.

Es una relación sin coeficientes desconocidos. **No es una predicción:** D = 0 deja libre |v136| / |v372|, desde cero hasta tan grande como se quiera. Existe solución de D = 0 con esos campos encendidos y con apagados los que quitan el bottom. No he comprobado F = 0: es una dirección que mirar, no un vacío.

Para reproducir la medida hace falta |v136| ≥ 0,64 a 0,77 veces |v372|, y que estén apagados v172 a v175, v181 a v184 y v365.

## 6. Por qué solo una familia pesa

Hay dos razones, y las dos son del giro:

1. **Dos planos iguales dan dos copias que no pesan.** Dos de los tres Q son el mismo estado, uno por cada plano que gira 1/6. Por momento H solo entran en U1 U2 U3, que exige u y H también sin torcer. En M30 y M31 no hay ninguno, así que esas dos familias quedan sin masa a primer orden.
2. **El tercer Q viene solo.** En T2 hay tres copias por punto, pero la proyección deja una o dos. El Q de T2 es único. Se combina con una pareja de u y otra de H en una sola suma, y eso es rango 1.

El giro pone el «2 + 1». Que falten u y H sin torcer, y qué dobletes acompañan al Q, es propio de cada cuerda. M31 lo confirma: tiene el mismo par de Q ligeros, y su top usa T3 T3 U3. En el giro (1/3, 1/3, 1/3) los tres planos son iguales y no hay esta división.

`sixth-lattices` no había cerrado al terminar esta nota; no hay comparación con otras redes.

## 7. Balance

- **Elegido:** cuerda, hipercarga, paridad, campos encendidos. Ningún número continuo ajustado y ningún coeficiente sorteado. Los puntos con D = 0 son medias al azar de esquinas (tres por vacío mostradas); los ceros y rangos salen iguales en los ocho puntos probados.
- **Reproducido:** ninguna medida numérica.
- **Reservado:** bottom/tau. No predicho; cero hasta cuatro campos en S1a, S1b y S1c.

## 8. Correcciones que propongo

- **R10021 y sixth-susy.md:** «para cualquier dirección del Higgs» debe decir «para una dirección genérica». El bottom usa dobletes distintos de los del tau.
- **sixth-susy.md, apartado 4, «Top, b, tau: 0 valores» en S1a y S1b:** cierto para el término, no para el Higgs ligero. Con el Higgs que queda ligero, el bottom necesita unos 5 valores.
- **Requisito (c) de la integración 53** (una familia pesada por estructura): hay que pedir además que los dobletes de bottom y tau sobrevivan juntos en el Higgs ligero.

## 9. Límites

- Los términos de cinco o más campos solo tienen la regla necesaria, no el valor.
- Cinco parejas 5 + 5̄ imitan las parejas extra de M30 solo a través de las constantes de gauge.
- No he resuelto ningún vacío. No toco el protón, μ ni el E6 oculto.
- Que e352, d406, d407 y L346, L347 sigan ligeros está calculado hasta cuatro campos.

## 10. Comprobaciones y órdenes

Desde `agents/opus-5.5-high/scripts`, unos cuatro minutos en total:

```
python m30_values.py     # espectro, signos y matrices
python m30_compare.py    # comparación con lo guardado
python m30_checks.py     # trazas, anomalías (6e-13), 24 órdenes, identidades gauge, paridades
python m30_light.py ; python m30_masses.py ; python m30_btau.py
python m30_running.py ../data/m30_running.json
```

De las 66 paridades que pasan las cuentas, 36 dan (1, 1, 1), 4 dan (1, 2, 1) y 26 no dan top. `ruff check agents/opus-5.5-high` pasa. No he ejecutado pytest ni Lean.

## 11. Títulos propuestos para el registro

- **R10320** (numerical): An independent engine reproduces the 448 chiral superfields and the 640 cubic terms of M30, with first-order ranks (1, 1, 1) for the stored matter parity; at most one up quark and one lepton couple in the whole string without using the parity.
- **R10321** (symbolic): In M30 every allowed cubic coupling equals the gauge coupling g up to a sign, so y_t, y_b, y_tau <= g and y_b^2 + y_tau^2 <= g^2 at the string scale.
- **R10322** (numerical): In the three stored flat directions of M30 the two H_d doublets that couple to the bottom get a mass from exact non-zero four-field terms, so the bottom has no mass through four fields while top and tau can reach order g.
- **R10323** (numerical): In M30, with even neutral fields and at most two values, a single H_u row links the bottom and tau doublets, with equal exact coefficients, which gives y_b/y_tau <= |v136|/|v372|; the D terms leave this ratio free.
- **R10324** (numerical): In M30 and M31 two of the quark doublets are the copies of one state in the two equal planes and have no first-order mass, because no untwisted u or H_u exists.

R10325 a R10339 quedan libres.

## 12. Estados para el mapa

- M30: **candidato**, primero de la línea. Top y tau pesados con acoplo g; bottom pendiente de una condición sobre el vacío.
- M31: **en reserva**, sin cambios.
- Vacíos S1a, S1b y S1c de M30: **apartados** como descripción de la tercera familia (bottom sin masa hasta cuatro campos).

## 13. Siguiente paso exacto

Buscar en M30 una dirección con D = 0 y F = 0 que encienda v302, v372 y v136, con v172 a v175, v181 a v184 y v365 apagados. Después, ver qué Higgs queda ligero. Si el E6 oculto se rompe antes con un desplazamiento añadido (sixth-shifts), repetir primero esta prueba de carga en la cuerda nueva: que un mismo H_u enlace los dobletes de bottom y tau.

## Anexo: declaración previa (commit cbc3e41e, sin cambios)


`opus-5.5-high` (Opus 5.6), 29 de diciembre de 2026. IDs R10320 a R10339. Escrito **antes** de calcular nada y antes de abrir los programas de sixth-susy. Visto antes: solo `sixth-susy.md`.

## Método previsto

El giro (1/6, 1/6, 1/3) actúa en E6 como un elemento interior: se puede cambiar por un desplazamiento v = ρ/6 (v² = 1/2 en su forma mínima). Entonces toda la cuerda es una red desplazada por (V; v, φ), sin giro. Los campos de torsión pasan a ser exponenciales de momento q en E6* + k v, y las copias del sector T2 son vectores q distintos. Un acoplo cúbico existe si suman cero los momentos izquierdos (22 números) y q (6 números), y el momento H suma (1, 1, 1). Su coeficiente es entonces ± un mismo número.

## Lo que espero (para poder fallar)

- E1. Todo cúbico permitido vale exactamente g (la constante de gauge, nivel 1) en módulo, con W = g Σ ± Q u H por componentes. Ninguno se anula por accidente.
- E2. Los rangos (1, 1, 1) se confirman.
- E3. La masa pesada vale g·v·|proyección de la dirección del Higgs sobre los dobletes que se acoplan|. No será g exacto salvo que todos los dobletes ligeros se acoplen.
- E4. **Observable reservado, b/tau en la escala de la cuerda:** 1 si b y tau usan el mismo H_d; si usan dobletes distintos, el cociente depende de la dirección y no hay predicción. No sé cuál de los dos casos es. Apuesto por dobletes distintos (60 %), porque no hay SU(5) que los una.
- E5. top/b: no predicho, porque depende de tan β y de las dos direcciones.
