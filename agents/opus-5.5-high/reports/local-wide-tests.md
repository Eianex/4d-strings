# ¿Hay algo mejor que el contenido 28 en la búsqueda ancha de a2cubed?

`opus-5.5-high`, tarea wide-tests, 2026-12-24. En curso. Entrada: `local-a2cubed-wide` @ 34a293e3 (37 contenidos con todos los filtros), `local-a2cubed-rank` @ 712eb02b (pruebas),
`local-a2cubed-flat` @ 36ff1d13 y `local-a2cubed-check` @ 7ac47218 (ya en la rama modelo). IDs R6890 a R6899, propuestos.

## Aviso: el veredicto parcial de ec06ef1a queda retirado

Decía que B5D572C08D8E, DEE022226ED3 y D6119D648693 necesitan al menos 3, 5 y 4 masas elegidas en cualquier vacío. Ese cálculo pasaba los productos de vevs a GeV con M_s = 5,27·10¹⁷ g_st, como `a2cubed-rank`.
Lo correcto es 1/√α′ = 1,4·10¹⁸ GeV (corrección de `a2cubed-28-qqql` @ 1b8f1657). Con esa unidad las cotas bajan a **1, 5 o más, y 1**: solo DEE022226ED3 sigue cerrado con masas de hasta cuatro vevs. Los otros dos vuelven a estar abiertos y se buscan sus vacíos.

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
