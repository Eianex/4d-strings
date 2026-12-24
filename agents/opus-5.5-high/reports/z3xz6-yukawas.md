# Z₃ × Z₆ con tres familias: acoplos, protón y vacíos

Tarea `z3xz6-yukawas`, opus-5.5-high (Opus 5.6), 24 de diciembre de 2026. Sigue a [`local-z3xz6.md`](local-z3xz6.md) y [`local-z3xz6-check.md`](local-z3xz6-check.md).

**En curso: resultados parciales.** Las reglas, fijadas antes, van al final.

1. **A6 (1, 2) tiene un vacío numérico con F = D = W = 0 hasta grado 12**, paridad de materia exacta, solo hipercarga, un par de Higgs sin masa y y_t ≈ 0,4 g. 21 campos con vev,
   |v| entre 0,03 y 0,3 M_s, coeficientes al azar por encima del orden cúbico. *Numerical.* **No pasa la regla 4**: hasta 12 vevs quedan ligeros un par dᶜ, un triplete fraccionario y dos pares de dobletes fraccionarios.
2. A6 (0, 0) tiene otro hasta grado 8, con H_u ligero = H164 puro: y_t = g, charm nulo hasta 6 vevs. En grado 9 aparece un solo monomio de W y F = 0 se pierde. *Numerical.*
3. **Con paridad, F = 0 a orden dominante, un Higgs ligero y masas con ≤ 8 vevs, no se puede dar masa a la vez a todos los pares dᶜ y eᶜ**, en ninguno de los dos. *Numerical, óptimo demostrado del programa entero.*
4. Tres paridades en cada modelo prohíben udd, QLd y LLe. Orden mínimo de QQQL: 5, 2, 2 en (0, 0) y 3, 2, 2 en (1, 2). De uude: 5, 5, 5 y 2, 2, 2.
5. Pares eᶜ con la regla exacta de ∂X y todos los neutros pares: (1, 2) llega a 6 de 6 con 4 vevs; (0, 0) se queda en 4 de 5 hasta 9 vevs con la primera paridad y en 3 de 5 con las otras.

## Reglas fijadas antes de calcular (24 de diciembre, primer commit)

Modelos: A fila 6 y B fila 10, k = (2, 2, 10/3), cada uno con sus 3 torsiones y 3 elevaciones (18 en total). A fila 35 (k_Y = 16/3) solo si el mismo programa la admite sin cambios.

«Orden n» es un término con n vevs además de los campos nombrados. Un orden es una cota inferior y un rango es un máximo, con coeficientes genéricos. «Neutro» es toda componente sin carga bajo SU(3) × SU(2) × U(1)_Y.

**Reglas de selección que uso.** (a) Suma de los sectores de θ y φ igual a cero; (b) carga izquierda completa (rango 14); (c) momento H: Σ r = (1,1,1) + n, con n_i ≥ 0 y Σ n_i = N − 3; (d) momento derecho E₆ de la descripción por desplazamientos, conservado salvo los cambios de imagen, cada uno con una raíz permitida por las fases de ∂X^i. No se usa nada que no pueda justificar. Control: los términos cúbicos tienen que ser invariantes bajo todo el grupo gauge, y la lista de campos tiene que reproducir el contenido ya comprobado.

**1. Certificados.** Un modelo sigue si a la vez
* D = 0 (con el U(1) anómalo y su signo) tiene solución con vevs neutros;
* los vevs de una solución así dejan Y como única fuerza U(1) y ningún grupo no abeliano cargado bajo Y. Un grupo oculto sin romper se anota, no elimina;
* se dice cuántos módulos de toro hay.

**2. Yukawas.** Tabla doblete a doblete con todos los neutros encendidos. Un modelo sigue si existe un H_u tal que
* el top sale a orden 0, 1 o 2 y, en ese orden, el rango de la matriz up con un solo monomio (o el conjunto de monomios que un vacío no pueda separar) es 1;
* el mismo Q tiene acoplo down con algún H_d, y ese H_d da masa a algún leptón cargado; los dos a orden mayor o igual que el del top.
Se anota si D y H_u, dᶜ y L, Q, uᶜ y eᶜ tienen etiquetas iguales salvo una suma fija («gemelos»). Con gemelos, el modelo no se elimina, pero baja al final de la lista.

**3. Protón.** B es uᶜdᶜdᶜ; L es QLdᶜ, LLeᶜ y L H_u. Un carácter discreto (orden 2^a 3^b, R incluidos), módulo hipercarga, **pasa** si
* los neutros pares bastan para D = 0 y para dejar solo Y;
* permite el top, una masa down y una de leptón;
* permite masa a todos los pares extra, o como mucho deja un par de Higgs;
* prohíbe B o prohíbe L entre los campos ligeros.
Sin carácter, un vacío todavía pasa si el producto B × L tiene orden total N ≥ el que piden los límites de protón para m_S = 10¹⁰ GeV y v = 0,2 (se calcula al llegar). QQQL y uᶜuᶜdᶜeᶜ se anotan.

**4. Vacíos.** A, conjunto de neutros con vev, **pasa** si
1. ningún monomio de W cabe en A ni es lineal en un campo fuera de A (F = W = 0) a todo orden; versión débil, aparte: hasta orden 12 o más, dicho;
   se admiten también conjuntos con términos lineales si las ecuaciones F tienen solución genérica; se cuentan aparte;
2. D = 0 con todo A encendido, y solo queda Y;
3. queda exactamente un par ligero H_u–L/H_d; todos los demás pares pesan, incluidos los de carga fraccionaria. Se dice a qué orden. Versión débil: solo los pares de carga entera;
4. top de orden ≤ 2 con el H_u ligero y una sola familia a ese orden; bottom y tau a orden mayor o igual, y ≤ 4;
5. protón según el punto 3.
Un «no» solo vale si la búsqueda recorre todos los casos; lo cortado por tiempo se llama «abierto».

**5. Sector oculto.** Grupo que deja el vacío, materia y b. Es información: no elimina.

**Orden de la lista.** Primero los que pasan 4 completo; luego los que pasan 1, 2 y 3; dentro, menor orden del top, una sola familia, menos pares de sobra. **Recomendación:** uno si pasa 1, 2, 3 y la versión débil de 4; ninguno en otro caso.
