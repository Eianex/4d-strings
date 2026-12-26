# ¿Hay algo mejor que el contenido 28 en la búsqueda ancha de a2cubed?

`opus-5.5-high`, tarea wide-tests, 2026-12-24. Terminada. Entrada: `local-a2cubed-wide` @ 34a293e3 y 294ba129 (37 + 18 contenidos), `local-a2cubed-rank` @ 712eb02b (pruebas), `a2cubed-filters` @ e195485e y
`a2cubed-filters-91` @ 38d23f96 (segundo código y punto andado). IDs R6890 a R6899, propuestos. Todo es *numérico* y de un solo autor salvo donde se dice. Los criterios, escritos antes de calcular, van al final.

## Resultado

1. **Por el criterio fijado, sí: 551D40AD725A gana al 28.** Tiene 18 pares extra en vez de 26, las mismas dos masas elegidas, y el H_u del top protegido a todo orden en el mismo conjunto que da D = 0 y las masas.
2. **Como vacío, no se sostiene.** En los 15 conjuntos encontrados F = 0 ya falla con términos de cinco campos o menos, el protón decae por intercambio de tripletes y la matriz up tiene rango 1.
3. **El vacío andado de `a2cubed-filters-91` existe a grado 6, pero no lo rescata.** Mi código confirma F = 0 y las masas. El H_u del top pesa, tres tripletes están por debajo de 10¹⁶ GeV y el intercambio de tripletes es enorme. Al añadir el grado 7 el top desaparece.
4. **El segundo código tiene un error en el término de Fayet-Iliopoulos de 551D:** cuenta 7 componentes del octete en vez de 8. El vector se desvía un 6 %. Afecta a D = 0 de ese contenido; en el punto andado se corrige moviendo los vevs 0,001.
5. **B565D9970A05 es la mejor pista que queda.** También pasa 3, 4, P y 5 con dos copias, y es el único con QQQL y uude ausentes hasta cuatro vevs, directos y por intercambio. Suspende la prueba 1 tal como está escrita, porque el Modelo Estándar no es un factor aparte.

551D40AD725A queda **cerrado como candidato, no como imposible**: lo que hay en contra son búsquedas, no pruebas.

## 1. Los 55 contenidos

La prueba 0 sale bien en los 55: ningún error en la lista de a2cubed-wide. Lo que deja fuera a cada uno:

| motivo | contenidos | fuerza del «no» |
|---|---|---|
| regla de fuerzas, todas las masas libres (fallo > 0,5) | C1440B41A0A5, 7F5B675CA9CA, 1D979620E344, 39A9245C8AE0, 4BD66A524590, 6A896865A8A4, 6ABF5A0269D8, B279384404F5, DA77FD62786F, EE9FA312E5A0, 04561542045C, FC476E787E1E, 681DC3917E31, 0880E7D9C184, 0FBF317EA785, 05F57CD3F3CC, 06BE47E2E969, BA2A6223A60B | **regla: solo vale sin un vector ligero de tipo e, u o (3,2,5/6)**; un lazo, sin umbrales. Los que dan 0,58 podrían cambiar con umbrales |
| 5 masas elegidas o más, con masas de hasta 4 vevs | DEE022226ED3 | cota sobre todos los vacíos de ese orden; con 8 vevs la cota baja a 1 |
| sin top cúbico con una familia pesada | 1A39CD097949 | reglas exactas |
| D = 0 imposible con una componente por multiplete | 1DA63C5D8ADB | programa entero |
| H_u protegido y octete con masa, incompatibles a todo orden | 0D0A9B9832EE, CAE4CEBD2AE1 | programa entero, una componente por multiplete |
| lo mismo con un par Q, hasta 4 vevs | E0CCB5FCF54C | igual; a más orden, abierto |
| búsqueda sin éxito | B5D572C08D8E, D6119D648693, ADE85C047396, B8CDD4279DA2, 4EB7EC91AF36, 5AFAC9B1DAB2, C4FEBEC13A70, FA098D81CCAD, BA989B046878, 2AD64AE1B09D, 0DC1C6F4ECFD, 01827CEBF815, 51F24FDA066A, 3862AF0471C6, 06BCCD4BE41E, 06F99C5C7279, 4A707EA1B078, 062EDCF7E9D0 | **«no encontrado», no «imposible»**: 90 a 120 s por H_u, una o dos semillas |
| pasan 3, 4, P y 5 con dos copias | **551D40AD725A**, **B565D9970A05** | conjuntos con certificado exacto |
| sin buscar con las unidades buenas | 36CA92D9BF47, 68A6F7787814, 3D9BBDB6B447, 36ABA3070535, 3C5A46A9C65D, 9096D4D703C8, C14C91A0588D, B47E8F2CB63C, 21B4E1E568F4, 049DE7B8124D, 42CA9A871CA8 | los once tienen vectores extra con carga, así que suspenden la prueba 1 a la letra |

- **Con el Modelo Estándar como factor aparte solo hay 22 contenidos,** y los 22 están mirados (en B5D572C08D8E falta uno de sus tres H_u). Pasa uno, 551D40AD725A.
- **Yukawas de rango 3 junto con H_u protegido** (programa entero, contenidos mirados: 12). Con masas y Yukawas de hasta tres vevs sale imposible en todos para up, down y leptones a la vez. Ese programa pide también masa para los pares con color a tres vevs, que varios no pueden tener.
  En FA098D81CCAD es imposible a todo orden. En 4EB7EC91AF36 y 5AFAC9B1DAB2 se acabó el tiempo. En los otros nueve no se excluye: la condición que uso a todo orden es solo necesaria.

## 2. Comparación con el 28

| | 28 (`light_higgs_46`) | 551D40AD725A | B565D9970A05 |
|---|---|---|---|
| pares extra | 26 | 18 | 16, uno de ellos se lo come un vector |
| Modelo Estándar, factor aparte | sí | sí | no |
| H_u protegido a todo orden | sí | sí | sí |
| masas elegidas, supercompañeras a 10³ GeV | 2 | 2 | 2 |
| a 10¹⁰ GeV | 3 | 2 o 3 según el conjunto | 2 |
| a 10¹² GeV | más de 3 (fallo 1,09 con 3) | 2 o 3 | 2 |
| fallo con una sola elegida, a 10³ GeV | 2,37 | 1,0 a 2,6 | 0,88 |
| QQQL y uude por intercambio, hasta 3 vevs | no medido aquí | presentes, hasta 10⁵ / M_s | ausentes en 4 de 5 conjuntos |
| rango up | no medido aquí | 1 | 1 o 2 |
| rango down, leptones | no medido aquí | 0 a 2 / 0 a 2 | 0 a 2 / 0 a 2 |
| F = 0 hasta grado 5 | no medido aquí | falla en los 15 conjuntos | falla en los 5 |

Las filas de supercompañeras salen de dos conjuntos del 28 (se da el mejor), cuatro de los nueve de 551D con dos copias y dos de los cinco de B565D. Las masas elegidas en 551D son, por ejemplo, el octete a 2·10¹⁰ GeV y un doblete ligero, o el octete a 2,5·10¹² y el triplete débil a 4·10¹². Con supercompañeras pesadas bajan mucho: a 10¹⁰ GeV el triplete débil pide 3·10⁵ GeV.
Los tripletes naturales están por encima de 10¹⁶ GeV porque el ajuste lo exige; por eso el filtro de dimensión 6 se cumple por construcción en los conjuntos, y no en el punto andado.

## 3. El vacío andado de 551D40AD725A

Punto de `a2cubed_filters_walks.json`, con los coeficientes de W de su semilla. Seis tiradas para masas y Yukawas, medianas. Programa: `wide_tests_point.py`.

| prueba | su punto | mi resultado | ¿pasa? |
|---|---|---|---|
| C1. F = 0, grado 6 | V = 3·10⁻²² | los 597 términos coinciden uno a uno; el mayor F es 1,3·10⁻¹¹ en los 71 campos pares (los impares lo cumplen por paridad) | sí |
| C1. grado 7 | no mirado | hay solución cerca de V = 0, pero los vevs se mueven 0,30 | **no** |
| C2. D = 0, raíces ocultas | una componente por multiplete | 0 exacto en las 8, todas las que hay | sí |
| C2. D = 0, Cartan | cero con su traza | 5·10⁻⁴ con la traza buena; se arregla con un cambio de 0,001 | **no, reparable** |
| C3. H_u del top | no protegido; μ de 1 a 4·10⁻⁵ | sin vector de protección, ni contando solo los vevs > 0,1. μ = 2,8·10⁻⁵, o 4·10¹³ GeV. El doblete ligero lleva 7·10⁻⁴ del H_u cúbico | **no** |
| C4. Yukawas | up 0,05 a 0,17; 0,05; 10⁻⁶ | up 0,15; 0,046; 2·10⁻⁶. down 0,008; 2·10⁻⁵; 2·10⁻⁶. leptones 8·10⁻⁴; 3·10⁻⁵; 10⁻⁶. Rango 3 los tres | rango sí; **top no** (pide 0,3) |
| C5. Pares | octete y W en 10⁻¹³ a 10⁻¹⁵ | igual: octete y W sin masa hasta cinco vevs. El triplete más ligero, 8·10¹³ GeV | **no** |
| C6. Protón | no mirado | intercambio de tripletes: 24 y 20 en unidades de 1/M_s, contra 10⁻⁷ | **no** |
| C7. Fuerzas | octete 10¹³, W 10¹¹ GeV | fallo 0,04 con esas dos elegidas: octete 2,5·10¹³ y W 1,1·10¹² GeV | sí |

- **Acuerdo:** términos de W, F, los tres Yukawas, μ, masas y fuerzas salen con dos códigos.
- **Desacuerdo:** la traza. La diferencia entre las dos es justo una componente del octete. La anomalía con SU(3) y la de SU(2) son paralelas a la mía con error 0, y a la suya no (6 %). `local-wide-check` @ b8e38125, con otro motor, también ve que a esa lista de campos le falta uno de los ocho estados del octete. Hay que corregirla en todo contenido con octete cargado.
- **Grado 7:** con esos términos el top cae a 2·10⁻⁹, y octete y W siguen sin masa. Es una sola tirada de coeficientes.
- **Tamaños:** D = 0 permite vevs de 0,07 o más. El punto usa hasta 0,34, que solo es posible siguiendo direcciones planas.
- **Mis propias relajaciones**, hechas antes del encargo de revisar y paradas al recibirlo: 17 salidas desde conjuntos protegidos o con F = 0 término a término. En todas se pierde la protección. En 16 el H_u ligero deja de ser el del top ya al relajar;
  la mejor andada lo recupera (peso 0,95, top 1,0, ningún par sin masa), pero sin protección y con charm 4·10⁻⁶. Usan la traza del otro código, con ese 6 % de error.

## 4. Errores míos corregidos

- **Unidades.** El veredicto parcial de ec06ef1a (3, 5 y 4 masas elegidas para los tres primeros) queda retirado: pasaba los productos de vevs a GeV con M_s y no con 1/√α′ = 1,4·10¹⁸ GeV. Las cotas buenas son 1, 5 o más, y 1.
- **Signo.** Los filtros sumaban con simetría términos que son antisimétricos (udd y LLe), así que daban cero. Decían «udd ausente, leptones casi cero». Los números de este informe son los corregidos: udd de los campos ligeros de 551D llega a 10⁻¹¹, por mezcla, y los leptones tienen rango entre 0 y 2.
- Algún proceso pasó de 200 MB (hasta 267).

## 5. Qué es exacto y qué no

- *Exacto:* D = 0 y el vector de protección, en enteros, en cada conjunto publicado; el espectro.
- *Numérico:* los programas enteros (HiGHS, coma flotante, una componente por multiplete); las cotas; la búsqueda.
- *Depende de coeficientes genéricos:* rangos, tamaños de Yukawas, intercambio, F = 0 y todo el punto andado.
- *No demostrado:* que 551D no tenga ningún vacío completo; umbrales de cuerda; dos lazos; F = 0 por encima de grado 7; de dónde salen las masas elegidas.
- `ruff` limpio. No ejecuté pytest, Lean ni Actions.

## Títulos propuestos

- **R6890** (numerical): *The 55 a2cubed-wide contents that pass the force rule have the spectra stated in the list.*
- **R6891** (numerical, one loop, no light charged vector): *18 of the 55 miss the couplings by more than 0.5 with every pair mass free.*
- **R6892** (numerical, exact certificates): *551D40AD725A has D-flat sets with the H_u of the top protected at every order and all coloured pairs massive within four vevs; the forces fit with two chosen copies.*
- **R6893** (numerical): *B565D9970A05 has such sets too, with QQQL and uude absent up to four vevs, direct and by triplet exchange; the Standard Model is not a separate factor.*
- **R6894** (numerical, integer programme): *In 0D0A9B9832EE and CAE4CEBD2AE1 a protected H_u leaves the octet massless at every order, with one component per hidden multiplet.*
- **R6895** (numerical, generic coefficients): *None of the 15 sets of 551D40AD725A solves F = 0 to degree 5; all have an up matrix of rank 1 up to three vevs and triplet exchange that generates QQQL and uude.*
- **R6896** (numerical, two codes): *The walked vacuum of a2cubed-filters-91 solves F = 0 to degree 6 with three rank-3 Yukawa matrices, but its cubic H_u is heavy, mu is 4e13 GeV and its lightest triplet 8e13 GeV.*
- **R6897** (numerical, one draw): *With the terms of degree 7 that vacuum moves by 0.30 and loses the top coupling.*
- **R6898** (exact): *The Fayet-Iliopoulos vector of the second code for 551D40AD725A lacks one zero-weight component of the octet.*
- R6899 queda sin usar.

## Siguiente paso exacto

**B565D9970A05.** Primero, qué simetría exacta prohíbe QQQL y uude en sus conjuntos 0, 1, 3 y 4 (`data/wide_tests.json`, «anneal»). Después, un programa entero con F = 0 término a término, esa simetría, H_u protegido y masa para octete, triplete débil y los seis d.
Antes de usar el segundo código con contenidos con octete, corregir la traza en `a2cubed_51_neutrinos_scan.py` (`t = a.sum(0)`).

## Archivos

Datos: `agents/opus-5.5-high/data/wide_tests.json`. Programas, en `agents/opus-5.5-high/scripts/`: `wide_tests_spectrum.py` (prueba 0), `_bound.py` (cotas), `_protect.py` (protección), `_joint.py` y `_yukawa.py` (programas enteros),
`_anneal.py` (búsqueda), `_filters.py`, `_fterms.py`, `_heavy.py` (tabla de supercompañeras), `_relax.py` (relajaciones) y `_point.py` (revisión del punto). Necesitan los `a2cubed_rank_*` de 712eb02b y, los dos últimos, los programas del segundo código.

# Criterio de aceptación, escrito antes de calcular

Palabras: «vev» es el valor de un campo en el vacío; «conjunto» S es la lista de campos neutros encendidos; «a k vevs» quiere decir que el término lleva k vevs.

**Orden.** B5D572C08D8E, DEE022226ED3, D6119D648693, y después los otros 34 por el rango de la lista.

0. **Espectro exacto** con el motor de `a2cubed-check` y la torsión que da la lista: N = 1, tres familias netas y nada más, sin taquiones, cargas enteras, y contenido, rango y grupo iguales a los de la lista.
   Una diferencia se comunica a a2cubed-wide y el modelo se para.
1 a 5. **Las cinco pruebas de `a2cubed-rank`, sin cambios** (contenido; matriz up cúbica; D = 0 exacto con solo el Modelo Estándar; masas hasta cuatro vevs con el H_u del top ligero; fuerzas a un lazo con cuatro masas elegidas o menos).
P. **Prueba nueva, entre la 4 y la 5: el H_u del top no tiene término μ a ningún orden perturbativo.** *Pasa* si, en el mismo S que se usa en la 4 y en la 5, hay un certificado exacto en enteros para cada L del espectro:
   un vector y con y·q ≥ 0 en todos los vevs de S e y·(H_u + L) > 0 (puede ser distinto para cada L), o una congruencia que cumplen los vevs y no cumple H_u + L. H_u es una componente de carga definida con acoplo cúbico
   Q uᶜ H_u y peso ≥ 0,3 del top en los Q y u ligeros. Las L son todas las componentes, también las de multipletes ocultos.
   *Falla* solo si un programa que recorre todos los S (una componente por multiplete, como en la prueba 3) termina en «imposible», para cada H_u candidato. Si solo hay muestra, se dice «no encontrado».

**Parada.** En la primera prueba que falle. Dos lecturas aparte, que no cambian el veredicto de las pruebas y se dan con su nombre:
- *Grupo mayor.* La prueba 1 suspende a los modelos con vectores extra cargados. `a2cubed-rank` ya dijo que esa cláusula estaba mal planteada, porque el vacío rompe ese grupo. Esos modelos se cuentan como suspensos y se siguen midiendo en un grupo B.
- *Hasta ocho vevs.* El conjunto protegido publicado del 28 no da masa al sextete ni al triplete con cuatro vevs, sino con 5 a 8. Si un modelo cae en la 4 solo porque a un par con color le falta masa a cuatro vevs,
  se mira hasta ocho, que es la medida con la que el 28 pasa.

**Masas ajustadas.** Se cuentan por copia, no por tipo: copias con masa elegida a mano más copias sin masa por las reglas, para un fallo ≤ 0,5 en 1/α. Referencia, contenido 28: 26 pares, dos copias (sextete y triplete débil).

**Mejor que el 28:** pasa 0 a 4, P y 5 y pide menos copias que el 28, o las mismas con menos pares. Como todos los de la lista tienen 18 pares o menos, basta con dos copias o menos.
Con tres o cuatro copias: «alternativa», no mejor. Los que sobrevivan se comparan con el 28 en una sola tabla, con supercompañeras a 10³, 10¹⁰ y 10¹² GeV; los escalares de un par no pesan menos que las supercompañeras.

**Fuera:** los contenidos 28 y 5, F = 0 y protón. **Siempre se dirá** qué es exacto, qué es numérico y qué depende de coeficientes genéricos.

**Añadido después de empezar, por encargo, a la vista de los resultados del contenido 28 (`a2cubed-28` @ 21927a2b).** Son filtros para los modelos que pasen la cota de fuerzas, en este orden:
(a) QQQL y uude también por intercambio de tripletes, A M⁻¹ B, no solo como término directo; (b) H_u protegido a todo orden junto con matrices up, down y de leptones de rango 3 en el mismo conjunto;
(c) el bottom por debajo del top por orden de las reglas; (d) solo para supervivientes, F = 0 con la prueba de independencia de `a2cubed_anneal.py`.
También se añaden los 18 contenidos nuevos de la lista final de a2cubed-wide (294ba129), detrás de los 37, primero los de menos pares. Las cinco pruebas y la P no cambian.

## Criterio para revisar el vacío andado de 551D40AD725A (escrito antes de calcular)

Encargo posterior: revisar con mis programas el punto de `a2cubed-filters-91` @ 38d23f96 (`a2cubed_filters_walks.json`, parcial). Antes de escribir esto he leído los números que da su autor, pero no he calculado nada con ese punto.
Unidades 1/√α′ = 1,4·10¹⁸ GeV. «Orden» es el grado de W o el número de vevs. Los coeficientes de W son los de su semilla; los míos solo entran en grados más altos, masas y Yukawas.

| prueba | pasa si |
|---|---|
| C1. F = 0 | la lista de términos de W hasta grado 6 coincide con la de mi buscador, y |F| < 10⁻⁹ en **todos** los campos neutros, también los apagados. Aparte: al añadir el grado 7, resolviendo desde el mismo punto y sin andar, V < 10⁻¹⁸ con vevs que se mueven menos de 0,02 y C3 a C5 sin cambiar |
| C2. D = 0 | |D| < 10⁻⁹ en la parte de Cartan y en todas las raíces ocultas |
| C3. H_u del top | (a) hay un vector y como en la prueba P para los vevs mayores que 10⁻⁸; (b) si no lo hay, μ ≤ 10⁻⁸ (10¹⁰ GeV), con peso ≥ 0,3 del H_u cúbico en el doblete ligero |
| C4. Yukawas | los tres rangos son 3 (menor valor > 10⁻¹⁰) y, aparte, top ≥ 0,3 |
| C5. Pares | ninguna copia por debajo de 10⁻¹⁰; aparte, tripletes ≥ 10¹⁶ GeV |
| C6. Protón | QQQL y uude por intercambio de tripletes ausentes; si no, se da el mayor coeficiente y se compara con 10⁻⁷ en unidades de 1/M_s |
| C7. Fuerzas | fallo ≤ 0,5 con dos masas elegidas o menos, y las demás en el valor que da el punto; se dice qué eps permite D = 0 |

El punto **es un vacío** si pasan C1 y C2. **Rescata** a 551D40AD725A como alternativa al 28 si pasan todas. Se usan seis tiradas de coeficientes y vale la mediana. No se andan más vacíos: los que yo tenía a medias quedan guardados y se comparan.
