**Decisión en 4D que cambia: el juego de valores 5 de M56, con los Higgs 60 y 18, deja de ser el punto de trabajo. Deja al charm sin masa y da al strange la misma masa que al muon en la escala de la cuerda. Lo medido pide un charm con masa y un muon unas 4,3 veces más pesado que el strange. La cuerda M56 sigue en pie: lo que cae es este punto.**

# core-ratio56: tres cocientes de masas sin ningún número libre

> **Nota del 30 de diciembre de 2026, integración 74.** «Strange = muon» es de los productos más cortos de M56, no de la cuerda: hace falta tener apagados los valores de los sectores 1 y 3, y ningún juego que deje solo nuestras fuerzas puede tenerlos apagados (R12083, `core-point56`). El cero del charm tiene ya una razón (R12080).

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. CORE-69. IDs R12060 a R12068, solo propuestas. Rama `opus-5.5-high/core-ratio56`. Un autor, sin revisar, nivel árbol y con supersimetría. Programa: [core_ratio56.py](../scripts/core_ratio56.py). Salida: [core_ratio56.txt](../data/core_ratio56.txt).

## 1. En una página

**La pregunta.** Una partícula recibe masa al tocar el Higgs. En este punto de M56 toca además unos campos neutros que tienen un valor fijo en el vacío. La tercera familia toca uno, el 268. La segunda toca tres: 268, 2 y 26. Los tres valores son los mismos para charm, strange y muon. Así que, al comparar las tres columnas, los valores se cancelan:

    (charm / top) : (strange / bottom) : (muon / tau) = c₁ : c₂ : c₃

Los tres números c los fija la cuerda. No hay nada que ajustar.

**La cuenta, por pasos.**

1. **¿Hay una simetría que iguale dos columnas?** Sí. Un giro escondido cambia quark por leptón: el leptón hace de cuarto color. No es una fuerza de nuestra cuerda, porque el giro que la define lo rompe. Pero ni los Higgs ni los tres valores lo notan. Por eso **c₂ = c₃**.
2. **¿Cuánto valen?** El término con un valor vale 1,58057. El de tres valores vale 3,9486. Ambos salen en forma cerrada.
3. **¿Y el charm?** **c₁ = 0, exacto.** Hay contribuciones, pero se cancelan de dos en dos. El siguiente término permitido lleva 16 valores en vez de 3.

**La comparación.** Valores medidos y llevados a energía alta (arXiv:2510.01312, tablas 1 y 5):

| Cociente | Cuerda | Medido, con supersimetría, 2 × 10¹⁶ GeV | Medido, sin ella, 10¹⁶ GeV |
|---|---|---|---|
| charm / top | 0 | 0,0028 | 0,0033 |
| strange / bottom | r | 0,018 | 0,021 |
| muon / tau | el mismo r | 0,059 | 0,059 |
| muon / strange | **1** | **4,3** | **4,4** |
| tau / bottom | **1** | 1,3 | 1,6 |

**La banda que concedo es un factor 2.** Las partículas supersimétricas pesadas pueden corregir la masa del strange hasta un 50 % en el caso más favorable que cita esa referencia. Hace falta 4,3. Falla por un factor 2 más allá de la banda. El charm sin masa no lo arregla ninguna banda.

**Lo primero que falla** es el charm. Lo segundo, strange igual a muon.

**Qué queda.** La igualdad entre quark y leptón se rompe si entra un campo que sí note el giro escondido. He encontrado el primero: el producto 267 · 295 · 308 da masa al muon y no al strange. Está en el apartado 6.

## 2. Qué se impone y qué sale

| Impuesto | Observado | Deducido | Primer fallo |
|---|---|---|---|
| M56, supersimetría, nivel árbol, D = 4 por la cuerda elegida | tres familias | – | – |
| los 15 valores del juego 5; Higgs 60 y 18 | charm con masa | charm sin masa hasta 16 valores | **primer fallo** |
| lo mismo | muon / strange ≈ 4,3 | muon / strange = 1 | **segundo fallo** |
| lo mismo | tau / bottom de 1,3 a 1,6 | tau / bottom = 1 | cabe con un umbral de −18 a −30 % |
| X₂ = 0,8, elegido a mano | muon / tau = 0,059 | entonces la tercera familia tiene y entre 0,29 y 0,37 | el top pide algo más de 0,5 |

**Cuenta de números.** Elegidos a mano: los 15 campos encendidos, los dos Higgs y, si se quiere el muon, X₂. Reproducidos: muon / tau, con ese número. Tres cocientes sin números libres probados: uno cabe (tau / bottom) y dos fallan.

## 3. La simetría (R12060, `numerical`; el argumento, `symbolic`)

- La diferencia de cargas entre el quark Q269 y el leptón L275 es un vector de la red de longitud² = 2. Un vector así sería una fuerza que cambia quark en leptón. En M56 no lo es: no está entre sus portadores.
- El reflejo en ese vector lleva Q269 a L275, Q223 a L233, d243 a e244 y d240 a e234.
- El Higgs 18 y los valores 268, 2 y 26 tienen carga cero bajo él. No cambian.
- Todos los productos entre cargas izquierdas quedan iguales. En el lado derecho, los productos de estos seis campos también coinciden. Las dos integrales son la misma.
- De paso, bottom y tau salen iguales por la misma razón. En core-charm56 era un resultado sin explicación.

La igualdad es del coeficiente de W. La normalización de cada campo depende también de los valores, en general distinto para quark y leptón. No la he calculado. Su tamaño natural es (g/2π)² X, entre un 1 y un 10 % por valor.

## 4. Los coeficientes (R12061 y R12062)

**Control** (`numerical`). El mismo programa da 1,5810 ± 0,0008 para top, bottom y tau. El valor cerrado es 1,58057, es decir λ = 9,93100 dividido por 2π.

**Strange y muon** (`symbolic` para la forma cerrada, `numerical` como comprobación). Con los dos fermiones en Q y d, solo queda una pieza, de peso 1/√54. Los pasos:

1. Los tres campos del sector de orden 3 (Q, d, 268) ocupan tres puntos fijos: 0, 1 e infinito.
2. Los otros tres (H18, 2, 26) se integran cada uno sobre el plano. Cada uno trae el factor |z(1 − z)|^(−4/3).
3. H18 no toca a los otros dos. Su integral es A₀ = π (Γ(1/3)/Γ(2/3))³ = 24,326, la misma del término con un valor.
4. Entre el 2 y el 26 queda además y(1 − x)/(x − y). Al promediar con x e y intercambiados, da −1/2.

Resultado:

    c(strange) = c(muon) = A₀³ / [2 · √54 · (2π)³] = 3,9486
    c(tres valores) / c(un valor) = (A₀/2π)² / 6 = 2,498

La integración directa da 3,929 ± 0,022, 3,954 ± 0,018 y 3,939 ± 0,058 en tres repartos distintos.

**Charm** (`numerical`, cancelación algebraica). El Higgs 60 está en el mismo plano que los campos 2 y 26. Los tres operadores que exige la cuenta caen entonces en ese plano.

- Hay dos triángulos de raíces que pueden cerrar la suma. Dan la misma integral con signo contrario. La suma es cero.
- Es cero en las 60 maneras de repartir los operadores. También lo es para las cuatro copias y en tres marcos distintos.
- El signo relativo no es una elección. Si se cambia, los tres planos dejan de conmutar y no hay cuerda.
- No he encontrado una simetría que lo explique en una línea.
- El juego 10 tiene un término igual para el charm, con 3 · 28 · 267, y también se anula.

## 5. Mezclas e intercambios (R12063, `numerical` para los órdenes)

| Campo ligero | ¿Se mezcla con uno pesado? |
|---|---|
| Q270 y Q269, u140, e244 | no: no hay parejas pesadas de esos tipos |
| d243 | no: ninguna masa con 9, 10 o 39 está permitida |
| L275 | con ocho valores |
| segunda con tercera familia | con siete y con diez valores, en las tres columnas |

- La segunda familia ligera es, pues, la que se supuso. El cociente sigue sin números libres.
- Para partículas sin masa no hay que restar intercambios. En un término de W todas las patas tienen la misma quiralidad, y un intercambio necesita una de la contraria. Las integrales convergen sin polos, lo que concuerda.
- Todas las entradas de la segunda familia llevan 3, 16 y 29 valores. El paso es siempre el mismo producto de 13 campos. Por eso el charm no recupera masa: a unos 0,3 por valor, 13 más dan cerca de 10⁻⁷ (`heuristic`).

## 6. Qué puede salvar M56, sin buscar (R12064 y R12065)

**Quark y leptón** (`numerical`). El giro escondido solo lo notan 16 de los 50 neutros permitidos, además del Higgs 292. En el juego 5 hay cinco: 105, 106, 111, 297 y 308. Ninguno entra en estas masas.

Con el Higgs 18, el primer término distinto es 267 · 295 · 308:

| Término con tres valores | Strange | Muon |
|---|---|---|
| 268 · 2 · 26 | 3,95 | 3,95 |
| 267 · 295 · 308 | 0,00 ± 0,12 | 7,91 ± 0,02 |

- 7,91 es, dentro del error, el doble de 3,95. Con los dos encendidos, muon / strange = |1 + 2x|, donde x es el cociente de los dos productos, con su fase. Para 4,3 basta x ≈ 1,7. Es un número elegido.
- **Obstáculo conocido.** Ningún juego guardado enciende el 295. La ecuación F del 25 contiene 295 · 308 sola. Se puede cancelar con uno de cuatro productos: 121 · 166 · 260, 121 · 167 · 261, 122 · 166 · 258 o 122 · 167 · 259. No he resuelto ese vacío.

**Charm.** Con el Higgs 60 y estos valores no hay salida. El Higgs 183 sí da un término directo a Q270 · u140. Bastaría que el Higgs ligero llevara un 0,1 % de amplitud del 183. Es otro número elegido, y nada lo fija. La otra vía es el Higgs mezclado 182 y 102 de core-charm56, que tiene su propio fallo con el bottom.

**Mezclar el Higgs 17 con el 18 no arregla el strange.** Da masas nuevas a la primera familia, pero la segunda sigue con strange igual a muon (`heuristic`, contado a mano).

## 7. Top, bottom y tau iguales (R12066, `heuristic`, un lazo)

Con los tres acoplos iguales, el bottom y el tau solo son ligeros porque su Higgs tiene un valor pequeño. El cociente de los dos valores, tan β, debe estar entre 40 y 50. Es alto, pero posible. Lo que pide:

- **Top.** Hace falta y ≈ 0,5 a 0,6 en la escala de la cuerda. Si X₂ se fija con el muon, este punto da como mucho 0,37. El top sale entonces entre un 15 y un 20 % ligero.
- **Bottom / tau.** Hay que bajar el bottom con un efecto de umbral del 18 al 30 %. Con tan β cerca de 50, esa referencia admite hasta un 50 %.
- **Límite serio.** Ese umbral lo dan sobre todo los gluinos. En core-hidden56 las partículas escalares están mucho más arriba que los gluinos, y el efecto se apaga. En ese caso tampoco se corrige el strange.

No he incluido las parejas extra ni los umbrales de la cuerda.

## 8. Tamaño del muon (R12067)

D = 0 en el juego 5 deja dos números libres, t = X₂ y s = X₂₉₇. Entonces X₂₆ = 3 + t y X₂₆₈ = 4 + 2t + s. Sale

    muon / tau = strange / bottom = 0,0331 · √(t (3 + t))

El muon pide t ≈ 0,82. El strange queda entonces 3 veces demasiado pesado frente al bottom. Si se ajusta el strange, el muon queda 3 veces ligero.

## 9. Qué aporta a la ley 26 → 10 → 4

Poco sobre el origen del 4. Dentro del tercer paso deja una regla: el cero del charm viene del plano girado un tercio, no de las cargas. Tres campos del sector de orden 3 con tres campos de ese plano no dan masa. Es una regla de esta clase de cuerdas, comprobada en dos términos.

## 10. Correcciones

- **core-charm56, paso 6 y R11968:** «la segunda familia lleva 268 · 2 · 26 en las tres columnas» es cierto por cargas. Para el charm el coeficiente es cero.
- **core-charm56, tabla de Higgs 60 en otros juegos:** el charm con tres valores del juego 10 también es cero.
- Contar valores por las cargas y las reglas de imagen no basta. En los up, de los 46 términos permitidos con tres valores, la mayoría se anula o se cancela en algún reparto. No los he clasificado todos.

## 11. Límites

- Un autor, sin revisar. Nivel árbol, supersimetría exacta. La normalización de los campos en presencia de los valores no está calculada.
- El doble exacto (7,90) es una lectura del número, no una demostración.
- Las masas medidas suponen el modelo supersimétrico mínimo sin umbrales, o el Modelo Estándar solo. M56 tiene más partículas.
- El charm podría recibir una masa pequeña de la ruptura de la supersimetría. No la estimo.
- F = 0 a todo orden en el juego 5 seguía abierta, y no la he tocado.

## 12. Comprobaciones hechas

Los cinco comandos del programa, una vez cada uno en su forma final: `symmetry`, `exact`, `frames`, `exit`, `sizes`. `ruff` pasa en el fichero nuevo. No hay pytest ni Lean. Referencia abierta: arXiv:2510.01312 (Antusch, Hinze, Saad), tablas 1, 3 y 5 y apartados 3 y 4.1.

## 13. IDs propuestos

| ID | Título (registro) | Estado |
|---|---|---|
| R12060 | In M56 a broken root with the lepton as fourth colour maps Q, d to L, e and leaves H_d 18 and the values 268, 2, 26 fixed: bottom = tau and strange = muon in W | numerical |
| R12061 | Six-field coefficient of strange and muon in M56: A0^3 / (2 sqrt 54 (2 pi)^3) = 3.9486, with A0 = pi (Gamma(1/3)/Gamma(2/3))^3 | symbolic |
| R12062 | The charm term Q270 u140 H60 268 2 26 of M56 is allowed by the charges and vanishes exactly | numerical |
| R12063 | At stored set 5 the light second family does not mix below seven values, and the next charm term has 16 | numerical |
| R12064 | First term that separates muon from strange with H_d 18: 267 295 308, zero for the quark and 7.91 +- 0.02 for the lepton | numerical |
| R12065 | F of field 25 forbids 295 and 308 together unless one of four cubic products cancels it; no stored set has 295 on | numerical |
| R12066 | Equal top, bottom and tau at the string scale ask tan beta 40 to 50, y of 0.5 to 0.6 and a bottom threshold of -18 to -30 percent | heuristic |
| R12067 | At set 5 muon / tau = strange / bottom = 0.0331 sqrt(X2 (3 + X2)), with X268 = 4 + 2 X2 + X297 | numerical |
| R12068 | Stored set 5 of M56 with the Higgs pair 60, 18 is set aside: charm massless and muon / strange = 1 against 4.3 | numerical |

## 14. Siguiente paso exacto

1. Buscar en M56 un vacío con D = F = 0 que encienda 267, 295, 308, 268, 2 y 26 y uno de los cuatro productos que cancelan la F del 25. Una sola pregunta al programa entero, con las paridades buenas. Si no lo hay, strange = muon queda como fallo de M56 para los Higgs 17 y 18.
2. Aplicar antes de nada este filtro a cualquier punto nuevo: calcular si el término del charm es cero, no solo si está permitido.
3. Dar una razón en una línea para el cero de tres campos de orden 3 con tres del plano 3.

Estado para el mapa: M56, **vivo** *(al integrar: candidata, no tiene un vacío resuelto)*; su juego 5 con Higgs 60 y 18, **apartado** (charm sin masa, strange = muon).
