# Segundo nivel: la Z₄ᴿ en los contenidos donde W → −W existe pero no por construcción

`opus-5.5-high`, tarea z4r-rest, 2026-12-25. IDs propuestos R7490-R7495 (R7496-R7499 libres). Rama base: `local-z4r-scan` @ e35145ba.
El criterio se subió antes de calcular (b4a945cc) y está al final, sin cambios.

## Resultado

**Ningún contenido tiene una Z₄ᴿ limpia; ninguno queda apartado por eso.** Con la regla de veredictos del propietario (reescrita a las 16:25, leída
después de terminar el barrido) los contenidos se ordenan por «elegido contra reproducido»: ver la sección siguiente a la tabla. Las 60 filas eran 48 contenidos distintos (las dos listas de `wide-2` comparten 12 claves). Uno es el control
(E62FC0CF2572); de los otros 47:

- **En 18 la simetría no puede conservarla ningún vacío con el grupo del Modelo Estándar.** Todas las simetrías con W → −W que tiene la red mueven el
  marco (a, b, w y la hipercarga Y). El álgebra que un vacío deja sin romper es estable bajo la simetría que conserva; si esa álgebra es exactamente
  SU(3) × SU(2) × U(1)_Y, la simetría tendría que actuar sobre ella por un automorfismo interior, porque un espectro quiral no admite Y → −Y ni conjugar
  el color. Es una afirmación matemática sobre estos 18 marcos, no una preferencia. La simetría sigue relacionando coeficientes de W (así la usó
  `e62f-set`), pero no puede ser una Z₄ᴿ del vacío.
- **En los otros 29 la simetría conserva el marco, la acción sobre los campos sale y pasa su prueba, y ninguno tiene una Z₄ᴿ limpia.** Ninguna γ de
  orden 4 prohíbe a la vez μ, la dimensión 4, QQQL y uude con rango up 3 por fase. En 18 de los 29 ninguna γ pasa el filtro (en 12 ningún reparto de fases empareja siquiera Q, u, d y e).
- **El mejor por operadores es 34D17760649D** (primera lista de `wide-2`): 192 γ prohíben μ, la dimensión 4 y QQQL y dejan solo uude (y el operador de Weinberg),
  con rango up 3 por fase; pero con ellas quedan pares extra sin masa. Detalle abajo.
- Después: 78:36 (216 γ), 440EEF657688 (384) y 78:68 (12), que dejan QQQL y uude.

«Sin Z₄ᴿ limpia» ordena los contenidos, no los descarta: dice qué deja permitido su mejor simetría. Tampoco excluye una simetría limpia de otro tipo
(orden 8, o que no sea un automorfismo de la red). No se ha resuelto ningún vacío numérico porque no hubo candidato. **La parte 2 (contenido 10 a
8 vevs) no se ha hecho**: ver «Lo que no está hecho».

## Tabla

Columnas: clases de simetría que conservan el marco («1++−» = media vuelta del plano 3; «1−−−» = de los tres planos; «(ninguna)» = todas lo mueven);
campos / campos que la simetría intercambia / singletes neutros entre ellos; acoplos cúbicos exactos comprobados (violados: 0 en todos);
γ de orden 4 que pasan el filtro de `z4r-scan` (pares masivos por fase, un solo H_u protegido, rangos down y de leptones 3 por fase); cuántas además
prohíben la dimensión 4 con rango up 3 («dim 5»); cuántas son limpias; qué deja permitido la mejor (μ está prohibido en todas las contadas;
L H_u L H_u no se lista); para el primer conjunto de la mejor clase, con todos los singletes neutros de fase 0 que admiten D = 0:
vevs / ecuaciones F con algún término, pares sin masa, rangos up, down y leptones. Última columna: veredicto y «elegido / reproducido» (una cosa
elegida, la γ; cuántas de las cuatro prohibiciones μ, dimensión 4, QQQL, uude salen).

| contenido | lista | caso | simetrías que conservan el marco | campos / intercambiados / singletes | cúbicos | γ que pasan | dim 5, rango 3 | limpias | la mejor deja permitido | vevs / F; masas; rangos | veredicto; elegido / reproducido |
|---|---|---:|---|---|---:|---:|---:|---:|---|---|---|
| 78:1 | 78 | 13 | 1++-, 1--- | 316 / 114 / 70 | 206 | 0 | 0 | 0 | – (ningún reparto de fases empareja Q, u, d, e) | – | sin Z₄ᴿ limpia; 1 / 0 |
| 78:4 | 78 | 13 | 1+-+, 1-++ (ninguna) | – | – | 0 | 0 | 0 | – | – | no conservable por un vacío del Modelo Estándar |
| 78:5 | 78 | 14 | 1++-, 1--- | 248 / 50 / 32 | 464 | 0 | 0 | 0 | – (ningún reparto de fases empareja Q, u, d, e) | – | sin Z₄ᴿ limpia; 1 / 0 |
| 78:9 | 78 | 14 | 1++-, 1--- | 244 / 64 / 26 | 393 | 0 | 0 | 0 | – (ninguna deja un solo H_u con rangos 3, 3) | – | sin Z₄ᴿ limpia; 1 / 0 |
| 78:12 | 78 | 22 | 1++-, 1--- | 244 / 90 / 44 | 266 | 16 | 0 | 0 | dimensión 4 (udd, QLd, LLe), QQQL, uude; rango up 2 por fase | 21 / 26; sin D = 0 de Cartan | sin Z₄ᴿ limpia; 1 / 1 |
| 78:13 | 78 | 10 | 1+-+, 1-++ (ninguna) | – | – | 0 | 0 | 0 | – | – | no conservable por un vacío del Modelo Estándar |
| 78:25 | 78 | 14 | 1++-, 1--- | 244 / 68 / 34 | 389 | 0 | 0 | 0 | – (ninguna deja un solo H_u con rangos 3, 3) | – | sin Z₄ᴿ limpia; 1 / 0 |
| 78:33 | 78 | 22 | 1++-, 1--- | 238 / 64 / 30 | 334 | 38 | 0 | 0 | QQQL, uude; rango up 2 por fase | 22 / 18; todos con masa; 2, 3, 8; queda más que Y | sin Z₄ᴿ limpia; 1 / 2 |
| 78:36 | 78 | 13 | 1++-, 1--- | 290 / 116 / 60 | 286 | 8768 | 216 | 0 | QQQL, uude | 63 / 61; todos con masa; 4, 3, 7; queda más que Y | sin Z₄ᴿ limpia; 1 / 2 |
| 78:38 | 78 | 14 | 1++-, 1--- | 262 / 84 / 28 | 483 | 1 | 0 | 0 | dimensión 4 (udd, QLd, LLe), QQQL, uude; rango up 2 por fase | 45 / 44; todos con masa; 3, 3, 8 | sin Z₄ᴿ limpia; 1 / 1 |
| 78:46 | 78 | 13 | 1++-, 1--- | 304 / 136 / 66 | 315 | 1992 | 0 | 0 | dimensión 4 (udd, QLd), QQQL, uude | 30 / 36; todos con masa; 4, 4, 6 | sin Z₄ᴿ limpia; 1 / 1 |
| 78:57 | 78 | 13 | 1++-, 1--- | 296 / 80 / 48 | 195 | 0 | 0 | 0 | – (ningún reparto de fases empareja Q, u, d, e) | – | sin Z₄ᴿ limpia; 1 / 0 |
| 78:59 | 78 | 13 | 1++-, 1--- | 328 / 106 / 60 | 304 | 1188 | 0 | 0 | QQQL, uude; rango up 2 por fase | 37 / 43; sin D = 0 de Cartan | sin Z₄ᴿ limpia; 1 / 2 |
| 78:60 | 78 | 13 | 1++-, 1--- | 354 / 112 / 62 | 362 | 0 | 0 | 0 | – (ningún reparto de fases empareja Q, u, d, e) | – | sin Z₄ᴿ limpia; 1 / 0 |
| 78:61 | 78 | 14 | 1++-, 1--- | 284 / 82 / 38 | 457 | 2 | 0 | 0 | dimensión 4 (udd, QLd, LLe), QQQL, uude | 29 / 25; todos con masa; 3, 3, 8 | sin Z₄ᴿ limpia; 1 / 1 |
| 78:65 | 78 | 13 | 1++-, 1--- | 346 / 130 / 58 | 305 | 7529 | 0 | 0 | QQQL, uude; rango up 2 por fase | 39 / 37; sin D = 0 de Cartan | sin Z₄ᴿ limpia; 1 / 2 |
| 78:67 | 78 | 11 | 1++-, 1--- | 318 / 96 / 44 | 387 | 0 | 0 | 0 | – (ningún reparto de fases empareja Q, u, d, e) | – | sin Z₄ᴿ limpia; 1 / 0 |
| 78:68 | 78 | 13 | 1++-, 1--- | 310 / 94 / 56 | 235 | 1436 | 12 | 0 | QQQL, uude | 42 / 42; todos con masa; 3, 3, 9 | sin Z₄ᴿ limpia; 1 / 2 |
| 78:71 | 78 | 14 | 1++-, 1--- | 244 / 64 / 26 | 393 | 0 | 0 | 0 | – (ninguna deja un solo H_u con rangos 3, 3) | – | sin Z₄ᴿ limpia; 1 / 0 |
| 78:73 | 78 | 14 | 1++-, 1--- | 262 / 84 / 28 | 487 | 0 | 0 | 0 | – (ninguna deja un solo H_u con rangos 3, 3) | – | sin Z₄ᴿ limpia; 1 / 0 |
| 055D28AF51EB | 91 | 22 | 1+-+, 1-++ (ninguna) | – | – | 0 | 0 | 0 | – | – | no conservable por un vacío del Modelo Estándar |
| 05F57CD3F3CC | 91 | 22 | 1+-+, 1-++ | 226 / 76 / 40 | 292 | 0 | 0 | 0 | – (ninguna deja un solo H_u con rangos 3, 3) | – | sin Z₄ᴿ limpia; 1 / 0 |
| 06BE47E2E969 | 91 | 22 | 1+-+, 1-++ | 226 / 76 / 40 | 292 | 0 | 0 | 0 | – (ninguna deja un solo H_u con rangos 3, 3) | – | sin Z₄ᴿ limpia; 1 / 0 |
| 181AC387A340 | 91 | 22 | 1+-+, 1-++ (ninguna) | – | – | 0 | 0 | 0 | – | – | no conservable por un vacío del Modelo Estándar |
| 208B85BDF2AB | 91 | 22 | 1+-+, 1-++ (ninguna) | – | – | 0 | 0 | 0 | – | – | no conservable por un vacío del Modelo Estándar |
| 20DCB85575CD | 91 | 22 | 1+-+, 1-++ (ninguna) | – | – | 0 | 0 | 0 | – | – | no conservable por un vacío del Modelo Estándar |
| 6ABF5A0269D8 | 91 | 13 | 1++-, 1--- | 276 / 108 / 70 | 250 | 0 | 0 | 0 | – (ningún reparto de fases empareja Q, u, d, e) | – | sin Z₄ᴿ limpia; 1 / 0 |
| 81E8F566CDFC | 91 | 13 | 1+-+, 1-++ (ninguna) | – | – | 0 | 0 | 0 | – | – | no conservable por un vacío del Modelo Estándar |
| B8CDD4279DA2 | 91 | 13 | 1++-, 1--- | 294 / 114 / 74 | 249 | 0 | 0 | 0 | – (ningún reparto de fases empareja Q, u, d, e) | – | sin Z₄ᴿ limpia; 1 / 0 |
| 0E4A9E438578 | wide-2 | 13 | 1+-+, 1-++ (ninguna) | – | – | 0 | 0 | 0 | – | – | no conservable por un vacío del Modelo Estándar |
| 2A7FED02C057 | wide-2 | 13 | 1+-+, 1-++ (ninguna) | – | – | 0 | 0 | 0 | – | – | no conservable por un vacío del Modelo Estándar |
| 2E482585A07C | wide-2 | 13 | 1+-+, 1-++ (ninguna) | – | – | 0 | 0 | 0 | – | – | no conservable por un vacío del Modelo Estándar |
| 2F95BE78E13E | wide-2 | 13 | 1+-+, 1-++ (ninguna) | – | – | 0 | 0 | 0 | – | – | no conservable por un vacío del Modelo Estándar |
| 34D17760649D | wide-2 | 13 | 1++-, 1--- | 318 / 104 / 66 | 187 | 10544 | 672 | 0 | uude | 79 / 64; sin masa: 2 x (0, 0, 0, -6), 4 x (0, 0, 1, -3), 4 x (0, 1, 0, -2), 1 x (0, 1, 0, 4); 2, 4, 5; queda más que Y | sin Z₄ᴿ limpia; 1 / 3 |
| 3F54F075AE7B | wide-2 | 13 | 1+-+, 1-++ (ninguna) | – | – | 0 | 0 | 0 | – | – | no conservable por un vacío del Modelo Estándar |
| 42B8DFA1DB0A | wide-2 | 13 | 1+-+, 1-++ (ninguna) | – | – | 0 | 0 | 0 | – | – | no conservable por un vacío del Modelo Estándar |
| 440EEF657688 | wide-2 | 13 | 1++-, 1--- | 234 / 68 / 36 | 195 | 14518 | 384 | 0 | QQQL, uude | 18 / 26; sin D = 0 de Cartan | sin Z₄ᴿ limpia; 1 / 2 |
| 45F527E1F454 | wide-2 | 13 | 1++-, 1--- | 272 / 86 / 50 | 210 | 0 | 0 | 0 | – (ningún reparto de fases empareja Q, u, d, e) | – | sin Z₄ᴿ limpia; 1 / 0 |
| 5408EEF5DD3F | wide-2 | 13 | 1++-, 1--- | 342 / 96 / 60 | 82 | 0 | 0 | 0 | – (ningún reparto de fases empareja Q, u, d, e) | – | sin Z₄ᴿ limpia; 1 / 0 |
| 5455953A758A | wide-2 | 13 | 1++-, 1--- | 302 / 66 / 32 | 357 | 0 | 0 | 0 | – (ningún reparto de fases empareja Q, u, d, e) | – | sin Z₄ᴿ limpia; 1 / 0 |
| 77AC66683805 | wide-2 | 13 | 1+-+, 1-++ (ninguna) | – | – | 0 | 0 | 0 | – | – | no conservable por un vacío del Modelo Estándar |
| 8B472DC2E2D0 | wide-2 | 13 | 1+-+, 1-++ (ninguna) | – | – | 0 | 0 | 0 | – | – | no conservable por un vacío del Modelo Estándar |
| B3D039000BBB | wide-2 | 13 | 1+-+, 1-++ (ninguna) | – | – | 0 | 0 | 0 | – | – | no conservable por un vacío del Modelo Estándar |
| BD376B8C326D | wide-2 | 13 | 1+-+, 1-++ (ninguna) | – | – | 0 | 0 | 0 | – | – | no conservable por un vacío del Modelo Estándar |
| CD8125E30E51 | wide-2 | 13 | 1++-, 1--- | 282 / 48 / 38 | 276 | 0 | 0 | 0 | – (ningún reparto de fases empareja Q, u, d, e) | – | sin Z₄ᴿ limpia; 1 / 0 |
| E62FC0CF2572 | wide-2 | 13 | 1+-+, 1-++ (ninguna) | – | – | – | – | – | – | – | saltado (control) |
| E905E3E2F977 | wide-2 | 13 | 1+-+, 1-++ (ninguna) | – | – | 0 | 0 | 0 | – | – | no conservable por un vacío del Modelo Estándar |
| F7127FEAD9A5 | wide-2 | 13 | 1++-, 1--- | 280 / 86 / 66 | 250 | 0 | 0 | 0 | – (ningún reparto de fases empareja Q, u, d, e) | – | sin Z₄ᴿ limpia; 1 / 0 |

- Las masas y rangos de la penúltima columna usan una regla **optimista** donde hay campos intercambiados: una entrada cuenta si las fases suman 2 y
  alguna elección de miembros de las parejas pasa las etiquetas exactas con los vevs. Un «sin masa» con esta regla es firme para ese conjunto; un
  «todos con masa» no lo es.
- «78:71» y «78:73» son las dos definiciones de los 78 sin número de contenido (índices 71 y 73 de `a2cubed_definitions.json`).
- 34D17760649D y 77AC66683805 salieron de `data/wide2.json` al corregir el filtro del top cúbico (9fd5f127). Eso es un criterio de orden, no una
  exclusión; su definición está en `data/z4r_rest_definitions.json`.
- El contenido 65 está en la lista general de prohibidos de WAVE-10 (vacíos, otra sesión). Aquí solo se cuentan sus simetrías; si no procede, se quita la fila.

## Lectura con la regla de veredictos (añadido tras el aviso del coordinador)

Solo el experimento y la consistencia matemática apartan. Las masas de pares extra que un conjunto no da y un μ ajustado son columnas permitidas
(«elegido a mano», contado), no filtros. Con eso, nada de esta tabla es una exclusión, y el orden es:

| contenido | simetría | elegido | reproducido (de μ, dimensión 4, QQQL, uude) | lo que queda por probar con el protón |
|---|---|---|---|---|
| 34D17760649D | 192 γ que dejan solo uude | la γ + las masas de 2 a 4 tipos de pares extra que la γ no puede dar | 3 | uude (dimensión 5) |
| 34D17760649D, 78:36, 440EEF657688, 78:68 | γ que dejan QQQL y uude, rango up 3 | la γ (en 34D17760649D, 70 conjuntos dan todas las masas con la regla optimista; en 78:36 y 78:68 el primero mirado también) | 2 | QQQL y uude |
| 78:33, 78:59, 78:65 | γ que dejan QQQL y uude, rango up 2 por fase | la γ + un Yukawa up que la γ no da | 2 | QQQL y uude |
| 78:12, 78:38, 78:46, 78:61 | γ que dejan dimensión 4 | la γ | 1 (μ) | dimensión 4: udd con QLd o LLe |
| los otros 18 con marco | ninguna γ pasa el filtro de pares o de H_u | sin esta simetría: μ y pares elegidos a mano | 0 | todo |
| los 18 sin marco | la simetría no puede conservarse (matemático) | igual | 0 | todo |

- **El protón sí es una prueba real** y aquí no está hecha: «permitido por fase» no dice que el operador esté ni con qué coeficiente. Para QQQL y uude
  haría falta el coeficiente y la escala; para la dimensión 4, si udd aparece junto con QLd o LLe. Ningún contenido queda apartado por el protón en este informe.
- «Elegido» cuenta decisiones, no números ajustados: el número de masas elegidas depende del vacío concreto, que no se ha resuelto.
- El filtro de entrada del barrido (todos los pares masivos por fase, un solo H_u protegido) es él mismo una preferencia: una γ que no lo pasa puede
  servir si esas masas y μ se eligen a mano. Esas γ no están contadas ni clasificadas por operadores; es lo que falta para ordenar las 18 + 18 filas
  de abajo con el mismo criterio.

## 34D17760649D, el mejor por operadores

- De las 10 544 γ que pasan el filtro, 672 son «dim 5» con rango up 3 por fase: **192 dejan solo uude** (72 conjuntos distintos de vevs) y 480
  dejan QQQL y uude (174 conjuntos). En las 192, Q y L tienen fase 0 y H_u + H_d = 0; una de las tres d tiene fase distinta de las otras, y por eso
  uude pasa.
- **Con cualquiera de las 192 conservada quedan pares extra sin masa a todo orden.** Mirados los 72 conjuntos, con todos los singletes neutros de fase 0
  que admiten D = 0 (26 a 82 vevs; todo vacío que conserve γ usa un subconjunto): en los 72 faltan de 2 a 4 tipos de pares, siempre dobletes
  (0, 0, 1, −3) y tripletes de color (0, 1, 0, −2), y en 52 además el rango up o down con los vevs baja de 3. La regla usada es la optimista,
  así que estos «sin masa» son firmes mientras γ se conserve (`numerical`, reglas de selección; `data/z4r_rest_34D1.json`).
- En los 72 queda además algún generador sin romper aparte de Y.
- Las γ que dejan QQQL y uude sí tienen conjuntos con todas las masas y rangos 3 con la regla optimista: 70 de sus 174.
- **Veredicto:** candidato ordenado, no excluido. Con una γ de solo uude: la γ y las masas de esos pares elegidas a mano, contra 3 reproducidos
  (μ, dimensión 4, QQQL); queda la prueba del protón por uude. Con una γ de QQQL y uude: solo la γ elegida, contra 2.

## Controles

- **E62FC0CF2572 con el programa general** (`data/z4r_rest_control.json`): 169 acoplos cúbicos exactos y 446 de los 449 cuárticos, 0 violaciones en las
  cuatro simetrías; los controles alterados fallan (W + 1/2: 169 y 446 violaciones; un campo cambiado: 2 y 18). Es lo que publicó `e62f-set`. Los 3
  cuárticos con cuatro campos de giro siguen sin mirar. El programa también da que su marco se mueve, como dice `plane_exchange.json`.
- **Contenido 10 por este camino** (`data/z4r_rest_control_78_10.json`), sin usar `plane_exchange_action.py` ni el barrido de `z4r-scan`: salen
  exactamente sus números en cada paso del filtro (4 194 304; 286 974; 128 558; 31 017; 43 598), 1100 γ, 88 «dim 5», 12 limpias en los mismos seis
  conjuntos, y para el de 42 vevs: D = 0, solo Y, ningún par sin masa, rangos 3, 3, 7 y 37 ecuaciones.
- **Marco:** mi representante (el que devuelve la cámara dominante) fija el marco exactamente en los mismos 29 contenidos, y por las mismas clases de
  simetría, que la prueba por órbitas de `plane_exchange.json`. 48 de 48.
- **Acoplos cúbicos exactos** en los 29: de 82 a 487 por contenido, 0 violaciones; con W + 1/2 fallan todos; con un campo cambiado fallan entre 1 y 8.

## Qué se programó (`scripts/z4r_rest_action.py`)

1. *Mapa lineal f de las 22 cargas.* El elemento de Weyl se sigue bloque a bloque (código de `e62f_set_halfturn.py`) y se compone con el elemento de
   Weyl del grupo gauge que devuelve la cámara dominante. f permuta las raíces simples; es único por simetría.
2. *Plano derecho.* **Hallazgo técnico:** en la red covariante una media vuelta es una transposición de las tres raíces de la supercorriente del plano.
   En los planos 1 y 2 es el intercambio de las dos coordenadas (lo que usaban `z4r-e16b` y `e62f-set`); en el plano 3 puede ser cualquiera de las tres
   y solo una conserva la red. El programa prueba las tres.
3. *Levantamiento* V_P → e(ξ(P)) V_(P F) exacto mód 1 (`a2cubed_28_z4r_symmetry.Lift`, estados de giro que se mueven como en `e62f_set_halfphase.py`).
   Potencia impar para que W tenga fase 1/2 y los ciclos sean de longitud 1 o 2 (no ha salido ninguno de longitud 4).
4. *Todas las γ de orden 4.* Un ciclo (i, j) con fases e_i, e_j y cargas c_i, c_j tiene autovalores de fase (e_i + e_j + θ(c_i + c_j))/2 y esa más 1/2.
   Así γ solo ve el carácter θ sobre la red de las sumas de ciclo; las congruencias se resuelven mód 64 con todas sus soluciones, y los generadores se
   hacen independientes por álgebra lineal exacta (no por tabla). Los filtros son los de `plane_exchange_vacuum.sweep`, sin cambios.

Un fallo que encontré y corregí por el camino: la primera versión contaba cada γ del contenido 10 dos veces (2200 en vez de 1100), porque la
independencia de generadores se comprobaba contra una tabla truncada. Lo delató el control.

## Estado de cada afirmación

| afirmación | tipo |
|---|---|
| En 18 contenidos (y en el control) todas las simetrías con W → −W mueven a, b, w e Y | numérico exacto, dos deducciones (órbitas en `plane-exchange`; representante explícito aquí) |
| Un vacío con exactamente el grupo del Modelo Estándar no puede conservar una simetría que mueve el marco | argumento a mano (simbólico), sin segundo revisor |
| Fases de la media vuelta sobre los campos de 29 contenidos | numérico: todos los cúbicos exactos invariantes, controles fallan; un solo programa |
| Ninguno de los 29 tiene una γ limpia de orden 4 | exacto en fases, barrido completo de γ⁴ = 1 en la clase g × (rotación gauge) × (signo de sector); un solo programa, validado en el contenido 10 |
| Orden de los 29 por lo que deja su mejor γ | numérico, mismas reglas |
| Masas y rangos de la penúltima columna | numérico con regla optimista donde hay parejas; solo el primer conjunto de la mejor clase (todos en 34D17760649D) |
| Media vuelta del plano 3 = transposición de raíces de la supercorriente, elegida por la red | numérico: es la única de las tres que conserva la red y da un levantamiento que pasa los cúbicos |

## Lo que no está mostrado

- **Copias.** En cuatro contenidos (78:46, 78:57, 440EEF657688, 5408EEF5DD3F) hay hasta 4 campos con el mismo vector de red. La imagen de la copia
  k-ésima se toma como la copia k-ésima: es una elección de base. Con ella la media vuelta del plano 3 pasa todos los cúbicos, pero en 78:57 y
  440EEF657688 la de los tres planos no los pasa, así que la elección no es siempre la buena. Si la acción verdadera mezcla copias, las fases de
  esos campos cambiarían. En los otros 25 no hay copias.
- Que no exista una Z₄ᴿ limpia de **orden 8**, con otro H_d, o que use una simetría con W → −W que no sea de la forma de la prueba de red.
- La regla exacta para términos con campos intercambiados (un monomio de autovectores existe si lo contiene el desarrollo de algún monomio invariante
  de los campos originales). Las reglas por fase usadas son necesarias: bastan para «prohibido», no para «permitido».
- D = 0 de las raíces ocultas, F = 0 y tamaños: nada, no hubo candidato.
- No hay segundo programa independiente para el barrido de los 29; el control del contenido 10 valida el método, no cada fila.

## Lo que no está hecho

- **Parte 2, contenido 10 a 8 vevs:** no empezada. El tiempo se fue en programar y validar la acción general (el plano 3, las copias, el recuento
  doble). Sigue como lo dejó `z4r-scan`: indeciso, con el árbol por rondas sin terminar.
- Los árboles de recuento de F: no hicieron falta, no hay γ limpia.

## Memoria y procesos

Un proceso de cálculo a la vez, `OPENBLAS_NUM_THREADS=1`, tope de 190 MB dentro del programa y vigilancia de bytes privados desde el padre.
Pico normal: 126 a 185 MB. **Cuatro procesos pasaron de 200 MB antes de que el vigilante los parase** (216, 223, 202 y, el peor, 329 MB durante unas
décimas de segundo): un bucle sin fin al buscar ciclos cuando la imagen no era biyectiva (las copias). Corregido; al repetirlos, 138 a 145 MB.
Otro paró él mismo a 195 MB por guardar todas las γ; ahora se cuentan al vuelo.

## Títulos propuestos para el registro

- **R7490** (`numerical`) *Half turn with W -> -W that is not by construction: its action on the massless fields of 29 contents (cases 11, 13, 14, 22) passes every exact cubic coupling (82 to 487 per content, 0 violated); altered controls fail.*
- **R7491** (`numerical`) *Controls of the general programme: E62FC0CF2572 gives 169 exact cubics and 446 of 449 quartics invariant; content 10 gives exactly the published sweep (1100 gamma, 88, 12 clean, set of 42 vevs and 37 equations).*
- **R7492** (`symbolic` for the argument, `numerical` exact for the list) *In 18 contents every lattice symmetry with W -> -W moves the Standard Model frame, so no vacuum whose unbroken group is exactly the Standard Model can keep it; agreement with the orbit test of plane-exchange in 48 of 48.*
- **R7493** (`numerical`) *None of the 29 contents has an order-4 gamma that forbids mu, dimension 4, QQQL and uude with up rank 3 by phase; in 18 no gamma passes the filter.*
- **R7494** (`numerical`) *Best order-4 symmetry of each: uude only in 34D17760649D (192 gamma, all of them with extra pairs massless at every order by selection rules); QQQL and uude with up rank 3 in 78:36, 440EEF657688, 78:68; the rest allow dimension 4 or have up rank below 3 (table).*
- **R7495** (`numerical`) *On the covariant lattice a half turn of a right plane is a transposition of the three supercurrent roots of that plane; for plane 3 exactly one of the three keeps the lattice.*

## Siguiente paso

1. **Contenido 10 a 8 vevs** sigue siendo el único caso con Z₄ᴿ limpia sin decidir. Método propuesto por `z4r-scan`: enumerar primero los conjuntos
   mínimos de vevs que dan todas las masas y rangos a 8 vevs (`SmallOrders.sup` de `z4r_scan_tree.py` ya da los soportes mínimos de cada entrada) y
   contar ecuaciones solo en ellos.
2. **Orden 8 y otro H_d** en los contenidos con γ «dim 5»: 34D17760649D, 78:36, 440EEF657688, 78:68, y 78:44, 78:54 de `z4r-scan`.
3. **Las copias:** fijar la base de las copias con los acoplos cúbicos (hay hasta 4 por vector) antes de fiarse de las filas 78:46, 78:57,
   440EEF657688 y 5408EEF5DD3F.
4. Que otro programa recalcule una fila, por ejemplo 78:36.

## Cómo repetirlo

Desde `agents/opus-5.5-high`, con `PYTHONPATH=scripts;../../src`, `OPENBLAS_NUM_THREADS=1`, `Z4R_CAP=190` y Z una carpeta de trabajo:

```
python scripts/z4r_rest_action.py E62FC0CF2572 Z/control.json quartic      # control, 1 minuto
python scripts/z4r_rest_action.py 78:10 Z/control10.json                   # control, 1 minuto
python scripts/z4r_rest.py Z/work Z/scan.jsonl 900                         # los 47, unos 70 minutos
```

Datos: `data/z4r_rest.jsonl` (una línea por contenido), `data/z4r_rest_control*.json`, `data/z4r_rest_34D1.json`. `ruff check` pasa en los dos
programas. No se ha corrido pytest ni Lean.

---

# Criterio de aceptación, escrito y subido antes de calcular

**Pregunta.** En los contenidos donde la prueba exacta de red de `plane-exchange` da una simetría con W → −W que no es por construcción (20 de los 78,
9 de los 91, 14 + 17 de `wide-2`), ¿hay algún conjunto de vevs que conserve una Z₄ᴿ limpia, dé masa a todos los pares extra y Yukawas de rango 3, y no
quede en contra por el recuento de F (ecuaciones − direcciones ≤ 0)?

**Alcance.** Las 60 filas son 48 contenidos distintos (las dos listas de `wide-2` comparten 12 claves): 20 + 9 + 19. Según `plane_exchange.json`, en 29 la
simetría conserva el marco del Modelo Estándar y en 19 no.
- *Saltados, de las listas que me dieron:* E62FC0CF2572 más allá del control (es de `allorders-scan`). Ningún otro de los 48 está en mis listas de
  prohibidos. El contenido 65 de los 78 aparece en la lista general de WAVE-10 (otra sesión, tarea de vacíos); aquí solo se le cuenta las simetrías y
  se marca la fila para que el coordinador la quite si no procede.
- Parte 2 (contenido 10, sexto conjunto, a 8 vevs) solo si la parte 1 termina.

**Qué se programa (parte 1).** Para cada simetría (g, pegado) que da `plane_exchange_test.Case.symmetries`:
1. *Mapa lineal.* El elemento de Weyl u se sigue bloque a bloque (como en `e62f_set_halfturn.py`) y se compone con el elemento de Weyl del grupo gauge
   que devuelve la cámara dominante a sí misma. Queda un mapa f de las 22 cargas, único por simetría, que permuta las raíces simples del grupo gauge.
   **El marco se conserva si y solo si f fija a, b, w e Y.** Si no los fija, ningún vacío cuyo grupo sin romper sea exactamente el del Modelo Estándar
   puede conservar la simetría (el álgebra sin romper es estable bajo f, y un espectro quiral no admite Y → −Y ni conjugar el color): veredicto
   **«no conservable por un vacío del Modelo Estándar»**, que es una afirmación matemática, con cero γ utilizables. Debe coincidir con la columna
   «marco» de `plane_exchange.json`; si no coincide, se dice y la fila queda «indecisa: marco».
2. *Acción sobre los campos.* Levantamiento exacto mód 1 sobre la red covariante (`a2cubed_28_z4r_symmetry.Lift`, con los estados de giro que se mueven
   como en `e62f_set_halfphase.py`): imagen y fase de cada campo y fase de W. Si sale 1/6 o 5/6 se usa el cubo.
   **Pasa** si todos los acoplos cúbicos exactos cumplen λ(g m) = fase · λ(m) y los dos controles alterados (W + 1/2; un campo cambiado) fallan.
   Si no hay levantamiento o falla la prueba: «indeciso: fases».
3. *Control obligatorio antes de creer nada:* E62FC0CF2572 con este programa general debe reproducir lo publicado por `e62f-set`: 169 cúbicos exactos y
   446 de 449 cuárticos invariantes, controles alterados fallan. Si no lo reproduce, se para y se informa.
4. *Todas las γ de orden 4.* γ = g × (rotación gauge) × (signo de sector), con γ⁴ = 1 sobre los campos y W de fase 2 (en cuartos). Donde g intercambia dos
   campos i ↔ j con etiquetas distintas, γ se diagonaliza: las dos combinaciones tienen fases y e y + 2, con 2y fijado por las fases de g y por el
   carácter evaluado en la suma de las dos cargas. (Ciclos de longitud 4: las cuatro fases. Otras longitudes: «no tratado».) Las reglas por fases
   así obtenidas son **necesarias**: lo que prohíben está prohibido a todo orden; lo que permiten puede no estar. Mismos filtros que `z4r-scan`:
   pares masivos por fase, un solo H_u protegido, rangos down y de leptones 3 por fase; después las clases «dimensión 4», «dim 5» y «limpia»
   (prohíbe μ, udd, QLd, LLe, L H_u, QQQL y uude con rango up 3 por fase).
   Se barre cada acción distinta (permutación distinta de los campos) de las simetrías que conservan el marco.

**Columnas de la tabla, por contenido:** clases de simetría y cuáles conservan el marco; campos intercambiados; cúbicos comprobados; γ que pasan el
filtro; cuántas son «dim 5 con rango 3» y cuántas limpias; qué deja permitido la mejor (de μ, dimensión 4, QQQL, uude); para la mejor γ, con todos los
singletes neutros de fase 0 encendidos: D = 0 de Cartan, pares sin masa, rangos y número de vevs (reglas por etiquetas exactas donde los vevs no se
intercambian; si hay vevs intercambiados con etiquetas distintas se dice y la columna queda «solo por fases»).

**Contenidos con alguna γ limpia.** Se sigue el criterio de `z4r-scan` (pasos 3 a 6 de su informe): masas y rangos con todos los vevs, grupo oculto
(raíces de fase 2 que atan ecuaciones: margen t₂; multipletes atados sin resolver: «indeciso (oculto)»), árbol optimista y, si deja supervivientes,
nivel finito a 8 vevs. Mínimo de ecuaciones − direcciones sobre subconjuntos, o «no terminado» con rondas, nodos y mejor margen visto.
Si los vevs de esa γ incluyen parejas intercambiadas con etiquetas distintas, el árbol actual no vale tal cual: se intenta con las parejas atadas
(los dos miembros encendidos a la vez) y, si no llega, la fila queda «limpia por fases, recuento no hecho».
**Candidato** = γ limpia, masas y rangos permitidos, recuento no en contra. Para el mejor o los dos mejores: F = D = 0 con coeficientes genéricos,
refinado a V < 1e-50 en precisión múltiple, y pares sin masa contados a orden coherente (masa con k vevs = término de W de grado k + 2). Se informa
en cuanto aparezca.

**Veredictos.** Solo experimento y consistencia matemática apartan un contenido. «Sin Z₄ᴿ limpia» ordena, no excluye: se da lo que su mejor simetría
deja permitido. «En contra para coeficientes genéricos» se escribe así, nunca como imposibilidad. Cada fila termina con «N elegido contra M reproducido»
(elegido: la γ que se conserva; reproducido: cuántas de las cuatro prohibiciones μ, dimensión 4, QQQL, uude salen).

**Presupuesto.** Un solo proceso de cálculo; tope de 190 MB de bytes privados dentro de cada programa (120 MB si corre el editor de Unity),
`OPENBLAS_NUM_THREADS=1`. Por contenido: 15 minutos para los pasos 1 a 4 (48 contenidos ≈ 12 h como máximo; los 19 sin marco se quedan en el paso 1,
unos minutos). Si un paso pasa de su tope: «no terminado», con lo alcanzado. Árboles: 40 minutos por contenido con γ limpia, repartidos entre sus
conjuntos (mínimo 5 minutos por conjunto). Control de E62FC0CF2572: sin tope propio, hasta 60 minutos.

**Lo que este criterio no decide.** Coeficientes reales de la cuerda (no son genéricos); γ de orden 8; simetrías con W → −W que no sean automorfismos de
red del tipo de la prueba exacta; vacíos con otro U(1) sin romper; tamaños de masas, fuerzas y neutrinos.
