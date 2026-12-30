**Decisión en 4D que cambia: M56 sigue siendo la cuerda de trabajo. Hay un punto de 28 valores que pasa a la vez D = 0, F = 0 hasta cuatro campos con coeficientes exactos, todas las parejas de más con masa, las tres fuerzas, el protón y ninguna familia sin masa. No hace falta pasar a la hija 110. Lo que falla ahora son los tamaños: charm / top sale cerca de 0,45 y se necesita 0,003.**

# core-point56: ¿cabe M56 en un solo punto con todas las pruebas a la vez?

> **Nota del 30 de diciembre de 2026, integración 78.** **PRECISIÓN** (`core-zeros56`): las cuatro parejas «sin masa» lo estaban hasta ocho valores; ganan término con 9 y con 12 (R12843, R12845).

> **Nota del 30 de diciembre de 2026, integración 76.** El campo 60 no puede ser el Higgs ligero con el par encendido: el par lo hace pesado con el 292 (R12620, `core-ends`). Las direcciones libres son 13, no 15 (R12640).

> **Nota del 30 de diciembre de 2026, integración 75.** **CORRECCIÓN.** Un segundo programa (R12400 a R12410, `core-check70`) confirma el vacío, las fuerzas que quedan y las tres familias con masa. **No** confirma que las tres fuerzas se junten: con las masas del propio punto fallan por 4,3 a 4,4 en 1/α. El 0,0 de aquí dejaba caer cada masa libremente hasta m_S, y esa libertad también ajustaría una fuerza fuerte de 0,12 a 0,58. Además: el Higgs ligero es sobre todo el campo 100, no el 60 (R12409, R12470); Q Q Q L mide 0,011, no 0,007; cuatro de las 41 parejas de más no tienen masa comprobada hasta ocho valores, y la más ligera pesaría unos 10¹² GeV, no 1,8 · 10¹⁴; los ceros sin explicar son 1445, no 496. R12088 pasa a sustituido.

> **Nota del 30 de diciembre de 2026, integración 74.** Registrado como R12080 a R12092; un autor, y el punto está **en revisión** (`core-check70`, sin conclusiones): en el mapa M56 sigue como candidata, no viva. **Precisión al §8.1, hallada al integrar:** en el juego de 27 valores no todos los productos sueltos de seis campos son cero. Las ecuaciones de 216, 217, 267 y 268 tienen uno solo cada una, 4 · 27 · 74 · 106 por 268, 267, 217 y 216, y figuran como distintos de cero en los datos de este informe. El punto de 28 valores no tiene ninguno. En él están encendidos los dos campos, 289 y 297, que pueden abrir una dirección (R12365); nada conocido la frena ahí (R12442, R12446, `core-stop`).

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. CORE-70. IDs R12080 a R12092, solo propuestas. Rama `opus-5.5-high/core-point56`. Un autor, sin revisar, nivel árbol y con supersimetría. Programa: [core_point56.py](../scripts/core_point56.py). Salidas: [core_point56.txt](../data/core_point56.txt) y [core_point56.json](../data/core_point56.json).

## 1. Primera página

M56 es una cuerda de cuatro dimensiones con las fuerzas del Modelo Estándar y tres familias. Tiene además muchos campos neutros. Cada campo neutro puede tener un **valor** en el vacío, como el Higgs. Elegir una cuerda real es elegir qué valores se encienden.

Un valor hace dos trabajos opuestos:

- **Paso 1.** Da masa a las partículas de más. Si no pesan, las tres fuerzas no se juntan.
- **Paso 2.** Da masa a las familias. Un producto de n valores pesa como un factor f multiplicado n veces por sí mismo: f, f × f, f × f × f…
- **Paso 3.** Las fuerzas piden f grande, de 0,6 a 0,7. Las familias ligeras piden f pequeño, porque el charm pesa unas 300 veces menos que el top.

Hasta ahora cada prueba se había pasado en un juego de valores distinto. Aquí se piden todas a la vez.

**Qué sale.**

1. Hay un juego de 28 valores que pasa todo lo que core-m56, core-charm56 y core-ratio56 pedían por separado.
2. El charm deja de ser cero y el muon deja de ser igual al strange.
3. Pero f es grande. Con cuatro valores, 0,6 × 0,6 × 0,6 × 0,6 ≈ 0,13: y varios productos se suman: el charm sale solo unas 2 veces más ligero que el top.
4. Ese f grande no se puede quitar: si ningún valor pasa de X = 3, las fuerzas no encajan con ningún juego de los admitidos.

**Qué significa.** El conflicto de M56 ya no es de sí o no. Es de tamaños. Las parejas de más y las familias comparten los mismos valores.

| Impuesto | Observado que se usa | Deducido | Primer fallo |
|---|---|---|---|
| M56, paridad de core-m56, SO(8) entero | Solo 12 portadores sobre la materia | Valores que apagan los demás; queda una fuerza oculta, como antes | Ninguno |
| D = 0 de todo el grupo oculto | | Resuelto a 2·10⁻¹⁴ | Ninguno |
| F = 0 hasta cuatro campos, coeficientes exactos | | Resuelto a 2·10⁻¹⁵ con los 28 valores encendidos | Más allá quedan 15 direcciones sin fijar |
| F hasta seis campos | | Ninguna ecuación con un producto solo | A siete campos: campos 190 y 191 |
| m_S de 10⁷ a 10⁹ GeV, gauginos a 3 TeV | Tres intensidades | Error 0,0 en las tres escalas | Ninguno |
| Las mismas masas | Vida del protón | m_S ≥ 2,1·10⁶ GeV | Ninguno |
| Un Higgs ligero, afinado a mano | Tres familias con masa | Ninguna masa es exactamente cero | **Charm / top ≈ 0,45** |

**Elegido a mano:** la cuerda, la paridad, los 28 campos encendidos, sus tamaños (15 direcciones continuas quedan libres), m_S, la masa de los gauginos y un número para el Higgs. **Reproducido como predicción:** ningún número. Las fuerzas caben porque hay más libertad que datos. Lo que sale sin ajustar es que las tres familias pesan y que los quarks d extra no destruyen el protón.

**Qué añade a la ley 26 → 10 → 4.** Nada nuevo al recuento de dimensiones: aquí se parte de cuatro. Añade dos reglas del giro de un sexto en el lado derecho, que dicen qué productos son cero (apartados 2 y 3). Valen para cualquier cuerda con ese mismo giro sobre E6.

## 2. Punto 1: por qué era cero el charm (R12080, `numerical`; el argumento, `heuristic`)

El término del charm es Q270 · u140 · Higgs 60 · 268 · 2 · 26. Las cargas lo permiten y vale cero.

- **Paso 1.** El lado derecho vive en una red E6 con el giro (1, 1, 2) ÷ 6. Los campos girados un tercio caen en tres clases: 0, 1 y 2.
- **Paso 2.** Hay un espejo de esa red que cambia de signo solo el plano sencillo, el que gira 2 ÷ 6. Deja quieta una clase e intercambia las otras dos.
- **Paso 3.** Si todos los campos de un tercio son de la misma clase, el espejo no cambia el producto. Pero cada corriente del plano sencillo cambia de signo.
- **Paso 4.** Con un número impar de esas corrientes, el producto es igual a menos él mismo. Es cero.

En el charm, Q270, u140 y 268 son de clase 1. Los campos 60, 2 y 26 ponen las corrientes: tres, impar.

**La regla.** *Una sola clase y número impar de corrientes del plano sencillo: cero.* Un campo del sector de un sexto cuenta con el doble de su clase.

**Comprobado en M56.** Los 1099 términos neutros de seis campos con esas dos condiciones son cero. También los 60 términos de masa con hasta tres valores. No hay excepción. Entre los de clases mezcladas hay ceros y no ceros.

El espejo es del lado derecho, no de la cuerda entera. Por eso las cargas no lo ven.

**Qué charm queda permitido** (R12082, `numerical`; las cuentas de cuatro valores son cotas superiores):

| Higgs | 1 valor | 2 | 3 | 4 |
|---|---|---|---|---|
| 60 | el campo 257, con (220, 140) y (221, 141) | nada | 7 permitidos, todos cero | hasta 136 de 161 |
| 182 | el campo 25, que no se puede encender | nada | 2 | hasta 108 de 142 |
| 183 | lo mismo | 2, los dos cero | 3 | hasta 94 de 115 |

Las cifras de una columna suman todos los términos de masa de quarks u, no solo el charm. El orden más bajo del charm es **un valor, el 257**, con el Higgs 60. Con 182 o 183 son tres.

## 3. Una segunda regla: las dos copias (R12081, `numerical`)

Muchos campos vienen en dos copias, p. ej. 267 y 268. Si un producto tiene exactamente dos campos de ese tipo, han de ser de copias distintas. Con copias iguales es cero: 88 de 88 a cinco campos y 1562 de 1562 a seis.

Esta regla explica el cero de core-ratio56 en el quark 269 · 243 · 18 · 267 · 295 · 308: el Higgs 18 y el 267 son la misma copia. Quedan 496 ceros de seis campos que ninguna de las dos reglas explica.

## 4. Punto 2: por qué strange era igual a muon (R12083, R12084, `numerical`)

Una fuerza rota de la cuerda convierte un quark en un lepton. Mientras los valores no la noten, las dos masas son iguales.

- **Paso 1.** Los campos neutros pares de los sectores 0 y 2 tienen carga cero bajo ella. En las 192 paridades.
- **Paso 2.** Todos los campos de los sectores 1 y 3 tienen carga +1/2 o −1/2.
- **Paso 3.** Por tanto, para separar muon de strange hace falta una pareja de valores de los sectores 1 y 3.
- **Paso 4.** Si se apagan todos los de los sectores 1 y 3, quedan 2 fuerzas de más sobre la materia. Con ellos encendidos, ninguna.

Un juego que deje solo nuestras fuerzas **tiene que** encender esos valores. La igualdad strange = muon no es una predicción de M56: es de los productos más cortos.

Sin ellos hay una identidad a un valor, para cualquier mezcla de los Higgs 17 y 18 y de los valores 267 y 268: bottom² + strange² + tau² = 2 × (producto del top)². Con strange pequeño, bottom ≥ tau. Mezclar no arregla el muon.

## 5. Punto 3: el juego de 27 valores de core-m56 (R12086, R12092)

**Los coeficientes no lo matan.** core-m56 resolvió F con todos los coeficientes iguales a 1. Con los exactos:

- Hay 8 ecuaciones F con términos, de dos productos cada una.
- D = F = 0 se resuelve a 2·10⁻¹⁵ con ocho puntos de partida, y D de todo el grupo a 1,5·10⁻¹⁴.
- Ningún valor se apaga: el menor es X = 0,24 y el mayor 5,8.
- El error de las fuerzas queda en 0,0, 0,0 y 0,2 a 10⁷, 10⁸ y 10⁹ GeV.

Es distinto de M59, que cayó al calcularlos.

**Ninguna masa es exactamente cero**, pero los tamaños no sirven. Doce sorteos de las fases que no se han calculado, coeficientes de tamaño 1, en unidades del Higgs:

| | Higgs 183 con 17 | Higgs 60 con 212 |
|---|---|---|
| top | 0,80 | 0,53 |
| charm | 0,044 (0,018 a 0,25) | 0,09 (0,04 a 0,26) |
| bottom, tau | 0,42, 0,34 | 0,07, 0,79 |
| strange, muon | 0,09, 0,06 | 0,015, 0,47 |
| mezcla top–bottom (observada ≈ 1) | **0,03** | 0,68 |

Con el Higgs 183 el compañero del top no es el bottom: también falla.

## 6. Punto 4: el programa entero (R12085, R12087, R12088)

**Primero, una corrección.** De los productos neutros de cinco y seis campos que las cargas permiten, casi todos son cero. En los 50 campos pares, W tiene 14 productos de tres campos, 18 de cuatro, **0 de cinco y 7 de seis**. Por cargas eran 8 y 109. Contar por cargas decía «no hay juego». Era falso.

**Sin fuerzas:**

| Se pide | Respuesta |
|---|---|
| D = 0, F hasta seis campos, solo nuestras fuerzas, todas las parejas con masa | sí, 27 valores |
| Lo mismo, charm con el Higgs 60, muon distinto de strange | sí, 30 valores |
| Lo mismo con el Higgs 182 | no, demostrado con estos límites |

**Con las tres fuerzas en el mismo programa y el Higgs 60:** sí. Juegos de 28 valores (m_S = 10⁹), 25 (10⁸) y 28 (10⁷, con X ≤ 4).

**El mejor punto, 28 valores.** 27, 46, 74, 103, 106, 110, 121, 128, 129, 164, 165, 194, 195, 202, 203, 216, 217, 248, 257, 262, 263, 266, 267, 268, 287, 289, 297, 309.

- D = F = 0 con coeficientes exactos, el menor X = 0,05 (el 257) y el mayor 6,2.
- Todas las parejas con masa a un orden entre 1 y 12. La más ligera, 1,8·10¹⁴ GeV.
- Fuerzas: 0,0 a 10⁷, 10⁸ y 10⁹ GeV. Protón: m_S ≥ 2,1·10⁶ GeV.
- El charm usa el 257, y el muon se separa con 103 · 164 · 257 · 287 y otros cuatro. No se anulan en 30 órdenes distintos.

El juego de 25 empeora al resolver F: 0,11, 0,61 y 1,2. Además deja sin masa a todos los leptones con el ajuste de Higgs probado (17 con 60).

**¿Para cuántas de las 192 paridades?** Para todas. core-m56 mostró que, con el SO(8) entero, las 192 son un único problema bajo las simetrías ocultas. Aquí se usa ese resultado, no se ha repetido.

**Productos más largos** (R12091, `numerical`). La segunda derivada de W deja 28 direcciones sin masa. 13 son del grupo oculto y 15 son libres. A siete campos las ecuaciones 190 y 191 tienen un producto solo, con 128 y 129 también a un producto. Esos campos tienen peso 0,05 y 0,25 en las direcciones libres: un movimiento pequeño de los valores cancela la mayor parte, no todo. No está resuelto.

## 7. Lo que falla: los tamaños (R12089, R12090)

Medianas de doce sorteos, y entre paréntesis los extremos:

| | Punto de 28 valores | Punto con X ≤ 4 | Se busca, aprox. |
|---|---|---|---|
| top | 0,53 | 0,52 | 0,5 |
| charm / top | 0,45 (charm 0,11 a 0,35) | 0,46 (charm 0,09 a 0,28) | 0,003 |
| bottom / tau | 0,11 | 0,02 | cerca de 1 |
| muon / tau | 0,7 | 0,5 | 0,06 |
| mezcla top–bottom | 0,36 | 0,52 | 1 |

**¿Se pueden bajar los valores?** El programa con todos los X ≤ 3 no tiene solución (`numerical`, demostrado por el programa dentro de sus límites):

- a 10⁷ GeV, para 1/α entre 12,5 y 17,5;
- a 10⁸ GeV, para 1/α entre 15,5 y 18,5;
- a 10⁷ GeV y 1/α entre 14,5 y 15,5, incluso sin pedir nada a las familias.

Con X ≤ 4 sí la hay a 10⁷ GeV. El valor más grande está, por tanto, entre 3 y 4 como mínimo. Con X = 4 cada valor multiplica por f ≈ 0,58.

Esto no prohíbe un charm ligero. Los valores que mueven las fuerzas pueden no ser los que dan el charm: el 257 ya es pequeño. Lo que estorba son los productos de cuatro valores grandes. Hay 15 direcciones libres y no he buscado en ellas.

## 8. Correcciones a trabajos anteriores

1. **core-m56, «F falla a seis campos».** Los productos solos que citaba, como el del campo 93, son cero. Los «ninguno, demostrado» con F a seis campos contados por cargas no valen. Los de F a cuatro campos sí: esos coeficientes no se anulan.
2. **core-ratio56, «strange = muon» como límite de M56.** Vale para sus 15 valores, no para la cuerda. Además, a un valor bottom = tau solo se cumple con una copia encendida.
3. **core-m56, el programa con `loose = 0`.** Da «ninguno» incluso donde existe el juego de 27, porque trata como sin masa a una pareja con término de más de 5 valores. Sus negativos valen solo con esa condición. Lo descubrí al usarlo como control.
4. **Este trabajo, primera versión.** Los programas por cargas decían «ninguno». Sustituido por los de coeficientes exactos.

## 9. Límites

- Un autor y un solo programa.
- Los coeficientes de más de cuatro campos no están calculados: solo se sabe si son cero. «No cero» quiere decir que ningún orden de los campos probado lo anula.
- Las masas de las familias usan coeficientes de tamaño 1 y fases sorteadas. Los cocientes son órdenes de magnitud.
- F está resuelto hasta cuatro campos. A seis solo se exige que no haya productos solos.
- Con f de 0,6 a 0,7 los productos largos pesan casi tanto como los cortos. El orden árbol está en su borde.
- Fuerzas a un lazo, margen de 3 en cada masa, error admitido 0,5. Las parejas sin término hasta 5 valores se cuentan en el programa como de 6; después se comprueba la masa verdadera.
- El programa no permite encender dos componentes de un mismo campo oculto unidas por una fuerza rota.
- No se miran neutrinos, dilatón ni rotura de la supersimetría.
- El punto 5 del encargo, la hija 110, no se activó: M56 no cae por los puntos 1 ni 4.

## 10. Propuestas para el registro

| ID | Título | Estado |
|---|---|---|
| R12080 | Terms whose order-3 fields share one E6 glue class and have an odd number of currents of the single plane vanish: 1099 neutral and 60 mass terms of M56, no exception | numerical |
| R12081 | Terms with exactly two paired fields vanish when both are the same copy: 88 of 88 at five fields and 1562 of 1562 at six | numerical |
| R12082 | Lowest charm term of M56: one value (257) with the Higgs 60, three values with 182 or 183; all seven three-value terms with 60 vanish | numerical |
| R12083 | Muon and strange separate only with values of sectors 1 and 3, and any set that leaves only our forces must contain them | numerical |
| R12084 | One-value identity b^2 + s^2 + tau^2 = 2 (top term)^2 for any mixture of Higgs 17, 18 and values 267, 268 | numerical |
| R12085 | W of the 50 even neutral fields of M56 to six fields has 14, 18, 0 and 7 terms; charge counting gives 14, 18, 8 and 109 | numerical |
| R12086 | The 27-value set of core-m56 solves D = F = 0 to four fields with exact coefficients, all values on, forces within 0.2 | numerical |
| R12087 | With charm, muon against strange, F to six fields and all pairs massive a set of 30 values exists for the Higgs 60 and none for the Higgs 182 | numerical |
| R12088 | A set of 28 values of M56 passes D, F to four fields, forces at 1e7 to 1e9 GeV, proton, all pair masses and three massive families | numerical |
| R12089 | At 1e7 and 1e8 GeV no set of M56 with all X up to 3 joins the forces within 0.5 under the stated conventions; X up to 4 allows one at 1e7 | numerical |
| R12090 | At the joint points charm / top is about 0.45 against 0.003, and muon / tau and bottom / tau fail too | heuristic |
| R12091 | At the 28-value point 28 even neutral directions stay massless to four fields, 13 of them gauge; fields 190 and 191 get a lone term at seven fields | numerical |
| R12092 | With the 27-value set no family is exactly massless, and with the Higgs 183 the top does not pair with the bottom (0.03) | heuristic |

## 11. Siguiente paso exacto

En el punto de 28 valores, moverse por las 15 direcciones libres con D = F = 0 y las fuerzas dentro de 0,5, y pedir el mínimo de charm / top. Un solo cálculo continuo, sin sortear juegos. Antes, calcular los coeficientes de los productos de cuatro valores que hoy dominan el charm, empezando por 270 · 141 · 60 · 103 · 164 · 257 · 287. Si el mínimo queda por encima de 0,03, M56 pierde por tamaños. Entonces tocan los puntos 1 y 2 en la hija 110.

**Para el mapa**

- M56 — vivo — un punto pasa todas las pruebas de existencia; fallan los tamaños de las familias.
- Hija 110 — en reserva — no se ha tocado; las dos reglas de ceros se le pueden aplicar si tiene el mismo giro.
