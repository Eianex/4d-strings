# ¿Hay algo mejor que el contenido 28 en la búsqueda ancha de a2cubed?

`opus-5.5-high`, tarea wide-tests, 2026-12-24. En curso. Entrada: `local-a2cubed-wide` @ 34a293e3 (37 contenidos con todos los filtros), `local-a2cubed-rank` @ 712eb02b (pruebas),
`local-a2cubed-flat` @ 36ff1d13 y `local-a2cubed-check` @ 7ac47218 (ya en la rama modelo). IDs R6890 a R6899, propuestos.

## Veredicto parcial de los tres primeros (24 de diciembre)

**Ninguno de los tres es mejor que el 28.** Los tres espectros son los de la lista. Los tres pasan las pruebas 1 a 4. Caen en las fuerzas, a un lazo y sin umbrales de cuerda:

| contenido | pares | copias que hay que elegir, cota inferior sobre cualquier vacío con masas de 1 a 4 vevs | lo mejor visto |
|---|---:|---:|---:|
| B5D572C08D8E | 17 | 3 | 9 |
| DEE022226ED3 | 17 | 5 o más | no casa con el primer conjunto |
| D6119D648693 | 13 | 4 | 7 |
| 28 (referencia) | 26 | 1 | 2 |

La cota no mira el vacío: deja que cada copia tenga cualquier orden entre 1 y 4 y ε entre 0,05 y 0,5. Con órdenes hasta 8 baja a 1, 5 o más, y 3.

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
