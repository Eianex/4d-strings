**Decisión en 4D que cambia: M59 no sustituye a M56 y pasa a reserva. El charm no era su primer problema: su masa existe, con un solo valor. Lo que falla es el vacío. Con la paridad que protege el protón, ninguna elección de valores cumple a la vez D = 0 y F = 0 a cuatro campos.**

# core-charm59: ¿tiene M59 una segunda familia?

> **Nota del 30 de diciembre de 2026, integración 89.** M59 no tiene protección completa del protón: con paridad bariónica exacta pesan 14 de sus 16 dobletes de carga 1/2 (R14368).

> **Nota del 30 de diciembre de 2026, integración 71.** Registrado como R12140 a R12151. En el mapa M56 es **candidata**, no viva. El juego de 27 valores de M56 resuelve F a cuatro campos con coeficientes 1 (R11804 a R11807); la comparación con M59, que usa los calculados, no es pareja.

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. CORE-73. IDs R12140 a R12151, solo propuestas. Rama `opus-5.5-high/core-charm59`. Un autor, sin revisar, a nivel árbol y con supersimetría. Programa: [core_charm59.py](../scripts/core_charm59.py). Salida: [core_charm59.txt](../data/core_charm59.txt).

## 1. En una página

**De dónde venimos.** M59 es la cuerda D6⁴ (16, 28, 40, 17), con una sola operación 2 × 3. Tiene tres familias, el protón a salvo por la paridad bariónica y solo nuestras 12 fuerzas. Se había quedado como primera candidata detrás de M56. Su pega conocida era el charm, que parecía necesitar 11 valores multiplicados.

**Paso 1. El charm sí tiene masa.** Una partícula pesa porque toca al Higgs, y a veces también a campos neutros con un valor fijo en el vacío. La cuenta de los 11 valores usaba un solo Higgs, el 291. Hay otro compatible con la misma paridad, el 286. Con él, el charm necesita **un** valor, el del campo 142. El coeficiente es 1,99, calculado, no contado.

**Paso 2. Pero el up viene con él.** El mismo valor da la misma masa a dos quarks:

|  | u₁ | u₂ | u₃ |
|---|---|---|---|
| Q₁ | 0 | 0 | a |
| Q₂ | x | 0 | y |
| Q₃ | 0 | x | z |

- a es la parte del Higgs 291; x sale del valor 142; y, z salen de los valores 44 y 79.
- Si domina a, el top es a y quedan dos masas iguales a x: **up = charm**. La razón es que u₁ y u₂ son la misma partícula vista en los dos planos girados 1/6, que son iguales.
- Si domina el Higgs 286, el top es √(y² + z²), el charm es x y el up es muy ligero. Entonces charm / top = √(X₁₄₂ / (X₄₄ + X₇₉)). Se puede ajustar a lo medido, eligiendo X₁₄₂ pequeño. Es un número elegido.

**Paso 3. ¿Puede el vacío estar quieto?** Las cargas tienen que equilibrarse (D = 0) y las interacciones también (F = 0). Mirando solo cargas, todo cabe: 24 valores bastan. **Con las fuerzas ocultas completas, no cabe.** La razón se puede seguir a mano:

1. D = 0 obliga a encender el campo 128.
2. Hay una fuerza oculta del mismo tipo que la del color, un SU(3). Bajo ella, varios campos son flechas de tres componentes. Llamo ψ a una y B₁, B₂ a una pareja.
3. Las ecuaciones F de otros doce campos dicen 128 · (ψ × B) = 0. Con el 128 encendido, **ψ y B tienen que ser paralelos** o alguno ser cero.
4. D = 0 pide lo contrario. Si son paralelos, o si falta uno, queda una carga que todos los campos disponibles tienen positiva o nula, mientras el equilibrio pide −1.

Lo que pide D lo prohíbe F. Es el choque más pequeño que he encontrado.

**Qué añade a la ley 26 → 10 → 4.** Nada sobre el origen del 4. Deja una lección para el tercer paso en su versión B: los dos planos iguales, que dan las copias de dos en dos, tienden a hacer iguales el up y el charm. Eso va contra lo medido salvo que otro valor los separe.

| Enunciado | Tipo |
|---|---|
| M59, supersimetría, nivel árbol, 4D por la cuerda elegida, paridad bariónica | IMPUESTO |
| charm / top ≈ 0,003; up mucho más ligero que charm; protón estable | OBSERVADO |
| charm con un valor y coeficiente 1,99; up = charm si el top viene del Higgs 291 | DEDUCIDO |
| D = 0 y F = 0 a cuatro campos son incompatibles con las ocho elecciones de campos pares que pasan todo lo anterior | DEDUCIDO |
| el leptón no es un cuarto color, así que strange = muon no está forzado | DEDUCIDO |
| **Primer fallo** | **no hay vacío a cuatro campos** |

## 2. El charm (R12140 a R12143)

- **Corrección a core-filter70 (R11906).** «Dos de las tres masas piden al menos 11 valores» es cierto solo para el Higgs 291. Los Higgs permitidos son el 291 y uno de los dos componentes del doblete 286, 287, según la paridad. Las dos opciones son la misma cuerda vista tras girar un SU(2) oculto. Uso la del 286.
- **Coeficientes** (`numerical`, con el motor exacto de M56). Los cuatro términos Q₂u₁, Q₃u₂ con el 142, Q₂u₃ con el 44 y Q₃u₃ con el 79 valen todos |λ| / 2π = 1,9914. El término Q₁u₃ · H291 no lleva valores.
- **up = charm** (`numerical`). En tres puntos con D = 0 y F = 0 a tres campos, X₁₄₂ = 2,0 y X₄₄ + X₇₉ < 0,01. Con la mezcla que da charm / top = 0,003 sale up / charm = 1,000.
- **Correcciones a esa igualdad.** El primer término que distingue los dos quarks lleva dos valores más: 142 · 282 · 302 y 142 · 283 · 301. Para separar up y charm en un factor 500 tendría que ser unas 20 veces mayor que el término principal. No es creíble en una serie que converge (`heuristic`).
- **La salida existe a tres campos.** Se puede fijar X₁₄₂ en 1, 0,3, 0,1 y 0,01 y seguir teniendo D = 0 y F = 0 a tres campos, con X₄₄ + X₇₉ entre 1 y 2. El precio es X₁₂₈ de 8 a 9, un valor grande.
- **Con el 142 apagado**, el charm lleva cinco valores, y todos sus términos contienen el producto ψ · (B₁ × B₂), o el mismo con ψ′ (apartado 4). Cuando F = 0 a cuatro campos lo anula, ese charm se anula también.
- No hay quarks u pesados de más, ni Q de más. No queda, pues, ningún up ligero mezclado que probar.

## 3. El programa de cargas (R12144)

Pide D = 0, ninguna F con un término solo hasta cuatro campos, el Higgs 286 ligero hasta cuatro valores, el 291 pesado, las dos parejas de quarks d con masa y un término para el charm.

| Tamaño máximo de un valor | Charm con el 142 | Charm con cinco valores, 142 apagado |
|---|---|---|
| X ≤ 6 | posible, 24 valores | imposible |
| X ≤ 8 | posible, 24 valores | posible, 26 valores |

- «Posible» es solo una condición necesaria. Las cargas no ven el SU(3) oculto completo.
- El límite X ≤ 6 era un corte de los programas anteriores. Aquí cambiaba la respuesta, así que lo subí.
- Las parejas de fracciones con color no las metí en el programa: piden como mínimo 10, 11, 13 y 14 valores, y listar esos términos es muy caro. Las calculé aparte (apartado 5). El programa ya falla sin ellas.

## 4. Por qué no hay vacío (R12145 a R12148)

**Los campos.** ψ = (66, 67, 68) y ψ′ = (101, 102, 103). B₁ = (295, 297, 299) y B₂ = (296, 298, 300) forman pareja bajo un SU(2) oculto. φ = (4, 5, 6) es un triplete contrario.

**Las ecuaciones.**

- F de 155 y 156: 128 · 302 = 0 y 128 · 301 = 0. Como X₁₂₈ ≥ 5 por D = 0, los campos 301 y 302 se apagan.
- F de 157 a 162: 128 · (ψ × B₁) = 128 · (ψ × B₂) = 0. F de 165 a 170: lo mismo con ψ′. Los 24 coeficientes valen 1,9914; ninguno es cero.

**Los tres casos.** Un giro de las fuerzas ocultas no cambia D = 0. Lo uso para dejar cada triplete en la forma más simple.

| Caso | Tras girar | Qué impide D = 0 |
|---|---|---|
| 1. ψ o ψ′ no es cero, y B tampoco | B, ψ y ψ′ con un solo componente (295, 66, 101). F de 283 da 6 · 295 = 0. Un giro más deja φ en el 4 | una carga con todos los disponibles ≥ 0; las negativas son 5, 6, 67, 68, 102, 103, 299 a 302, todos apagados |
| 2. B = 0 | φ en el 4 | otra; las negativas son 6 y 297 a 302, apagados |
| 3. ψ = ψ′ = 0 | φ en el 4 | otra; las negativas son 6, 67, 68, 102, 103, apagados |

En los tres, D = 0 pide que el total de esa carga sea −1. La suma de números positivos no llega nunca. El programa encuentra cada carga y comprueba los signos. El resultado es el mismo en los ocho juegos de campos pares.

**Comprobación independiente del argumento** (`numerical`). Resolver D = 0 y F = 0 desde puntos al azar:

- a tres campos: solución con error 10⁻²⁹, y ψ × B entre 1,5 y 2,2;
- a cuatro campos: doce arranques acaban en el mismo error, 1,766. No hay solución;
- control: sin ninguna paridad, con los 143 neutros, a cuatro campos sí la hay (error 10⁻²⁹).

El fallo viene, pues, de la paridad que protege al protón, no de la cuerda sola.

**Todas las protecciones de orden 2 y 3 de M59.** Cuento juegos distintos de campos neutros pares:

| Protección | Simetrías | Juegos | Fallan solo con cargas (D = 0 o una fuerza de más) | Falla D del grupo entero | Falla F a tres campos | Falla F a cuatro | Pasan |
|---|---|---|---|---|---|---|---|
| Paridad bariónica | 192 | 96 | 56 | 8 | 24 | 8 | 0 |
| Paridad leptónica | 32 | 16 | 16 | – | – | – | 0 |
| Paridad de materia | 320 | 160 | 160 | – | – | – | 0 |
| Trialidad bariónica y leptónica | 336 | 168 | 168 | – | – | – | 0 |

**Corrección a core-filter70 (R11905).** El punto de 65 valores «sin ninguna F con un término solo hasta cinco campos» cumple esa condición, que es necesaria. No es un vacío a cuatro campos: las doce ecuaciones anteriores no se cancelan en él.

## 5. Fuerzas y fracciones con color (R12149, R12150)

Con el punto guardado de 65 valores, barriendo 1/α de 3 a 26. Ese punto solo cumple F = 0 a tres campos.

| m_S (GeV) | Error con 1/α = 12 | Mejor error | en 1/α |
|---|---|---|---|
| 10⁷ | 1,29 | 0 | 11 |
| 10⁸ | 0,37 | 0 | 11,5 |
| 10⁹ | 0,88 | 0,74 | 12,5 |
| 10¹⁰ | 3,81 | 1,85 | 14 |

- **El borde no era la causa del buen error.** El mejor valor está junto a 12, a los dos lados. Los pesos de las parejas están calculados con 1/α = 20. Con 12 los errores bajan a 0, 0, 0,39 y 1,49. Estos números no coinciden del todo con los de core-filter70 para ese punto (0,76 a 10⁸ GeV): aquí busco términos hasta 24 valores y afino el barrido.
- **Las fracciones con color** piden 15 valores en ese punto. Con todos los campos encendidos, los mínimos son 10, 11, 13 y 14 valores. Dan estas masas, con coeficiente 1:

| X de todos | 10 valores | 11 | 13 | 14 |
|---|---|---|---|---|
| 1 | 2·10¹¹ GeV | 6·10¹⁰ | 3·10⁹ | 7·10⁸ |
| 2 | 8·10¹² | 3·10¹² | 3·10¹¹ | 9·10¹⁰ |

Son ligeras frente a la escala de la cuerda, pero muy pesadas para un acelerador. La más ligera sería estable. No he estudiado su abundancia.

## 6. ¿Es el leptón un cuarto color? (R12151)

No. Aplicando solo el cuadrado de la operación, la parte de orden 3, quedan seis SU(2), tres SU(4) y un SU(3). El color es ese SU(3), solo. En M56 estaba dentro de un SU(4) con el leptón.

- Ninguna fuerza de esa cuerda intermedia lleva un quark Q a un leptón. La igualdad strange = muon de M56 no tiene aquí ese origen.
- k_Y sigue siendo 5/3.

**Primeros órdenes de lo demás** (`numerical` lo que lleva un valor; el resto, contado por cargas):

- *Quarks d:* las tres masas pueden salir con un valor. Unas entradas llevan el 128, con coeficiente 1,99, y otras los campos 215 a 225, con 1,58. Hay cuatro Higgs posibles, y la jerarquía depende de su mezcla.
- *Leptones:* solo e₃ recibe masa a bajo orden, con dos valores, 28 · 128. Los otros dos piden cinco o más, según core-filter70.
- No he ido más allá, porque no hay vacío donde medirlo.

## 7. Números elegidos y reproducidos

Elegidos: la cuerda, la paridad, qué campos se encienden y, para el charm, la mezcla del Higgs o X₁₄₂. Reproducidos: ninguno, porque no hay vacío. charm / top se podría ajustar con un número elegido.

## 8. Límites

- F = 0 está mirado con W a cuatro campos. Términos más largos podrían cancelar ψ × B, por ejemplo 6 · 83 · 131 · 133 · 142, permitido en la F del 165. Haría falta un ψ × B de orden 1, y esos términos llevan tres valores más. Solo podrían con valores tan grandes que la serie deja de estar bajo control (`heuristic`).
- Paridades de orden 2 y 3, iguales para las tres familias. Una protección de orden 4 o más no está mirada.
- El programa de cargas trata un valor menor que X = 0,001 como apagado. La búsqueda numérica no usa ese corte.
- Una fase libre por invariante, puesta a +1. El argumento de los tres casos no depende de ellas.
- La normalización de los campos en el vacío no está calculada. Cambiaría up = charm en un 10 % por valor, no en un factor 500.
- Supersimetría exacta. Un vacío con supersimetría rota a escala alta no está excluido.

## 9. Comprobaciones hechas

Los ocho comandos del programa, una vez en su forma final. Ruff limpio. Sin pytest, sin Lean y sin segundo programa. No cito bibliografía externa.

## 10. IDs propuestos

| ID | Título (registro) | Estado |
|---|---|---|
| R12140 | M59 has a charm mass with one value: Q u H286 142 has coefficient 1.9914; it corrects R11906, which holds for H291 alone | numerical |
| R12141 | In M59 the same value gives two equal up-type masses: up = charm whenever the top mass comes from H291 | numerical |
| R12142 | With H286 dominant, charm / top = sqrt(X142 / (X44 + X79)): one chosen number; D = cubic F = 0 allows X142 down to 0.01 | numerical |
| R12143 | With field 142 off the charm term has five values and contains the hidden SU(3) product psi (B1 x B2) | numerical |
| R12144 | By charges only, D = 0, no lone F term to four fields, one light H_u, heavy extra d pairs and a charm term fit with 24 values; the bound X <= 6 used before changes the answer when 142 is off | numerical |
| R12145 | In M59 with good baryon parity D = 0 of the whole group needs psi x B not zero for two hidden SU(3) triplets, once F of fields 155, 156 and 283 holds | numerical |
| R12146 | F of fields 157-162 and 165-170 sets psi x B = 0 since field 128 is always on; so D = 0 and F = 0 to four fields have no common solution in the eight sets | numerical |
| R12147 | Numerical search: one residual, 1.766, from 12 starts with four-field W; residual 1e-29 with three-field W and with four-field W without any parity | numerical |
| R12148 | The stored 65-value point of M59 (R11905) is not a vacuum to four fields | numerical |
| R12149 | At the stored point the forces meet best at 1/alpha from 11 to 12.5 for m_S from 1e7 to 1e9 GeV; the edge of the earlier sweep is not the reason | numerical |
| R12150 | The four coloured fractional pairs of M59 need at least 10, 11, 13 and 14 values: about 1e9 to 1e13 GeV for X from 1 to 2 | heuristic |
| R12151 | The order-3 part of M59 keeps colour as a separate SU(3): no lepton as fourth colour, so strange = muon is not forced | numerical |

R12152 a R12159: libres.

## 11. Siguiente paso exacto

1. Seguir con M56.
2. Pasar esta misma prueba, D y F a cuatro campos con las fuerzas ocultas completas, a cualquier punto nuevo antes de contar masas. Las cargas solas no bastan.
3. Si se vuelve a M59, la única pregunta útil es si una protección del protón distinta de la paridad bariónica deja encendidos los campos que faltan. Sin paridad hay vacío a cuatro campos.

**Mapa.** M59: **en reserva**, sin vacío supersimétrico a cuatro campos con la paridad que protege el protón. M56: **vivo**, sin cambios.
