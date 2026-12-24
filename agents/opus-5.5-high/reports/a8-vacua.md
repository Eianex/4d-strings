# A8 (torsión 2, elevación 1): acoplos, protón y vacíos

Tarea `a8-vacua`, opus-5.5-high (Opus 5.6), 24 de diciembre de 2026. Sigue a [`local-z3xz6-siblings.md`](local-z3xz6-siblings.md) con las pruebas de [`z3xz6-yukawas.md`](z3xz6-yukawas.md) y [`z3xz6-couplings.md`](z3xz6-couplings.md).

**En curso.** Este primer commit solo fija las reglas.

## Reglas fijadas antes de calcular

Se copian las de `z3xz6-yukawas` (puntos 1 a 5 y reglas de selección a–d) y las de `z3xz6-couplings` (criterio 1 a 3), sin cambiar ningún umbral. Lo que el modelo obliga a adaptar:

1. **Un tipo fraccionario más.** A8 tiene un par con color y carga débil, (3, 2) con 6Y = 2. Tiene que pesar, como los demás fraccionarios.
2. **Dos tripletes débiles**, no uno. Pesan los dos: rango 2.
3. **Dos SU(2) ocultos** (niveles 1 y 2), no uno, y un singlete que es triplete del segundo. D = 0 y la invariancia se imponen para los dos grupos enteros, incluidas las partes no diagonales. Una condición que solo sea necesaria se dice.
4. **Dobletes H_u y L:** 7 y 10. «Un par ligero» es rango 6 con las tres L ligeras aparte.

**Orden y paradas.** 1, cúbicos y módulos. 2, tabla de órdenes. 3, caracteres discretos. 4, vacíos. 5, números. Se para en el primer fallo claro:
* paso 1: un cúbico permitido con coeficiente cero, o ningún top cúbico, es fallo;
* paso 2: sin bottom con el mismo Q, o sin tau, hasta orden 4, es fallo. Etiquetas iguales de D y H_u no eliminan: se anotan;
* paso 3: un carácter **pasa** si los neutros pares dan D = 0 y dejan solo hipercarga, todos los pares extra pueden pesar salvo como mucho uno de Higgs, permite top, bottom y tau, y prohíbe udd, o prohíbe QLd, LLe y L H_u, entre los campos ligeros. Se recorren todos los caracteres de orden 2 y 3, con W cargado o no; los de orden 4 y 9 solo si no hay ninguno, y si no caben se llaman «abierto». Si no pasa ninguno se anota y se sigue solo con el producto de órdenes de B y L;
* paso 4: pasa un conjunto con D = 0, F = W = 0, un solo par de Higgs ligero y fraccionarios y tripletes pesados. Versión fuerte: ningún término. Versión débil: ninguna ecuación F con un solo término dominante, solución genérica. Se dice hasta qué orden. Un «imposible» del programa entero solo cuenta si termina;
* paso 5: residuo relativo menor que 1e-8, y |v| ≤ 0,3 en unidades de 1/√α′ para llamar controlado al desarrollo.

m_t y charm/top salen de la composición del H_u ligero en los dobletes con top cúbico. El vacío **pasa** en este punto si el mayor valor singular up está entre 0,3 g y g y el segundo es menor que 0,05 veces el primero.

**Comparación con A6.** Gana el que pasa más pasos en este orden; a igualdad, el que tenga menos campos ligeros de sobra. Si ninguno pasa el 4, se dice cuál falla más tarde y por qué.
