# B565D9970A05, clase 18: ¿está obstruido el grado 9?

Tarea `b565-degree9`, `opus-5.5-high` (Fable 5.2), 25 de diciembre de 2026. IDs propuestos R7560 a R7569 (solo propuestas). Un solo código; nadie más lo ha comprobado. Los criterios, subidos antes de calcular (e51dfca1), están al final sin cambios.

## Resultado

**Abierto, y mejor que esta mañana: el grado 9 no está obstruido. El primer vacío de la clase 18 sigue hasta grado 9 y hasta grado 10 con V < 10⁻⁵⁶ en precisión cuádruple, con el quark top, su H_u ligero y todos los pares extra con masa, en tres sorteos de los términos nuevos. El segundo vacío no sigue. Las tres faltas (fuerzas, protón de dimensión 6, masa del up) no son estructurales: las tres se mueven mucho a lo largo de las direcciones planas, aunque ningún punto encontrado las pasa todavía.** *Numerical, búsqueda; «no encontrado» no es «imposible».*

1. **Control pedido por el coordinador: los dos puntos guardados sí se reproducen.** Con la tabla regenerada desde una copia limpia, V = 6·10⁻⁷⁰ y 7·10⁻⁷⁰, y cada ecuación F y D por separado por debajo de 10⁻³³ de la suma de sus términos (aritmética de 40 cifras, `mpmath`). Ahora están guardados con nombres de campo, cargas y todos los coeficientes, y hay un programa `check` que no necesita la tabla. R7510-R7516 se mantienen.
2. **Qué pasa en grado 9.** No hay ninguna ecuación de un solo término hasta grado 10 (eso sería obstrucción segura). Lo que hay es una ecuación nueva que es un producto: la del campo (12, 0) vale (0,0)·(10,1)·(51,0)·(57,0) × [(11,0)(43,1) − (11,1)(43,0)] × [a·(0,0)(84,1) + b·(1,0)(85,0)]. Cerca del vacío de grado 8 ninguno de los tres factores es cero. La salida más barata es apagar el campo (10, 1), cuyo vev era 1,6·10⁻⁴: con eso el vacío sigue.
3. **Continuación.** De 18 arranques por ruta en el primer vacío: 9 ceros a grado 9 (7 con top y todos los pares con masa), 8 de 9 siguen de 9 a 10 (5 con todo) y 7 ceros directos de 8 a 10 (los 7 con todo). y_t = 0,79 y peso del H_u del top 1,00 en todos. Las masas contadas al mismo orden que F = 0 y con todos los términos de la tabla dan la misma cuenta en los 34 ceros.
4. **El segundo vacío (semilla 2) no aguanta:** a grado 9 se mueven 38 de sus ecuaciones, muchas del todo; solo aparecen ceros con 45 a 48 campos y cinco o más pares d sin masa.
5. **Las tres faltas dependen del punto.** El up no es cero por regla de selección: la matriz up tiene rango 3 a partir de 6 vevs. Las fuerzas se unirían (fallo 0,02) si las masas de los pares fueran libres. Los tripletes que median el protón reciben masa a partir de 6 vevs. Un descenso de dos minutos sobre el up llevó up/top de 2·10⁻¹⁴ a 3·10⁻⁵ y, de paso, el protón de dimensión 6 de 10¹⁸·⁵ a 10⁷·² veces el límite y las fuerzas de 3,0 a 1,95. Aún no pasan.
6. **En el punto 1 de dos una sola rotación del grupo oculto apaga todos los monomios de W** (los 1524 del primer vacío); en el segundo la búsqueda corta no llegó.

PENDIENTE_RESTO

---

# Criterios, escritos y subidos antes de calcular

**Leído antes de escribirlos.** `reports/b565-top-rule.md` (R7510-R7516), `b565_walk.py`, `b565_top_rule_walk.py`, `b565_top_rule_true.py`, `su3_551d_walk.py` (`fine`, `sharp`), `e62f_check_invariants.py`, el cierre de `e62f-check` en #857. No se ha lanzado ningún cálculo.

**Datos de partida.** Tabla exacta de la clase 18 (74 campos pares neutros, 14 U(1), 5 raíces ocultas; cúbicos y cuárticos exactos, grado 5 o más al azar con invariancia oculta) y los dos vacíos certificados de `data/b565_top_rule_vacua.json`. Para el grado 10 se construye la tabla con W hasta grado 10 y masas hasta 8 vevs.

**1. Cuenta con combinaciones invariantes (exacta donde se pueda).** Para cada soporte S (los campos encendidos de cada vacío, y S = los 74) y cada grado k = 3…10:
* (a) Monomios de W con todos los campos en S, y con un solo campo fuera (dan la ecuación F de ese campo apagado). Se agrupan por contenido en multipletes ocultos; en cada grupo, número de combinaciones invariantes independientes (núcleo de los generadores ocultos sobre los monomios, aritmética entera o racional).
* (b) **Obstrucción segura (exacta):** alguna ecuación F, de campo encendido o apagado, cuyo contenido hasta grado k es un solo monomio con todos sus factores encendidos. Entonces no hay cero con ese soporte, sean cuales sean los coeficientes.
* (c) **Peso común (exacto, racional):** ¿existe un vector y con x·y = 1 para todos los monomios encendidos hasta grado k? Si existe, W es homogénea, F = 0 obliga a W = 0 y las soluciones forman un cono: una ecuación más que direcciones. Se da el primer grado en que deja de existir.
* (d) **Cuenta numérica en el punto:** rango de la matriz jacobiana de F y D (ecuaciones relativas, variables log v) en el vacío de grado 8, es decir, número de direcciones planas f₈; y condición de primer orden para seguir a grado 9: la parte del residuo de grado 9 que cae fuera de la imagen de la jacobiana, medida a lo largo de la variedad plana (hay que anular f₈ condiciones con f₈ direcciones, menos las que quite una simetría de escala).
* **Obstruido** solo si (b) se cumple, o si (c)+(d) dan más condiciones independientes que direcciones para todo punto de la variedad plana y además ninguna búsqueda encuentra cero. **Solo difícil** si la cuenta cuadra (condiciones ≤ direcciones) y no hay (b). La cuenta numérica es *numerical*, no una demostración; se dice así.

**2. Continuación 8 → 9 → 10.** Desde los dos vacíos y desde arranques nuevos (al menos 40 arranques por grado, con los soportes de los vacíos y soportes reducidos cuando un vev cae por debajo de 1e-9: se apaga exactamente y se resuelve otra vez). Un cero cuenta solo con residuo relativo < 1e-9 ecuación por ecuación, V < 1e-50 en precisión cuádruple (`sharp` + `fine`), todos los generadores ocultos y los 14 U(1) rotos.
**Masas a orden consistente:** en un punto resuelto a grado k solo se usan términos de masa con ≤ k−2 vevs, Yukawas con ≤ k−3 y operadores de cuatro campos con ≤ k−4 (mismo grado total que W). Una masa cuenta si pasa de 1e-12 y de 10 √V. Se dan también los números con todos los términos de la tabla, aparte, para ver la diferencia.
Tres sorteos distintos de los términos de grado 9 y 10 como mínimo (los coeficientes de grado ≥ 5 son al azar; lo que dependa del sorteo se dice).

**3. Las tres faltas, a lo largo de las direcciones planas** de los vacíos que sobrevivan (si ninguno sobrevive a grado 9, de los de grado 8, y se dice). Al menos 200 puntos resueltos por vacío, moviéndose por las direcciones planas, más una bajada dirigida para cada falta por separado.
* *Fuerzas:* fallo en 1/α a un lazo con el desplazamiento medio de dos lazos (el mismo de `b565_walk.py`). Además la cota ideal: el mínimo del fallo con **todas** las masas de los pares libres entre 10³ GeV y la escala de cuerdas. Estructural si la cota ideal ya supera 0,5; del punto si la cota ideal pasa y el fallo se mueve a lo largo de la variedad.
* *Protón, dimensión 6:* qué triplete y qué acoplos dominan; estructural si los acoplos son cúbicos (sin vevs) y la masa del triplete que media no puede subir de ~10¹⁵ GeV en ningún punto de la variedad con los pares pesados; del punto si la bajada dirigida lo pasa.
* *Up:* rango genérico de la matriz 3×3 del tipo up con Q y H_u ligeros, por número de vevs (0 a k−3), con vevs y coeficientes genéricos en el soporte y en los 74 campos. **Cero por regla de selección** si el rango genérico es 2 a todo orden calculado; *suprimido* si el rango 3 aparece a orden n (se da n y el tamaño esperado v^n); del punto si la bajada dirigida da up/top ≥ 1e-6.
Umbrales de la tabla de doce puntos: los de `b565_walk.points`, sin cambios.

**4. Otras clases 0-20.** La cuenta (b)+(c) para todas las clases con tabla exacta ya construida (3, 6, 7, 8, 12, 13, 20) y las que dé tiempo a construir, con los conjuntos guardados. Paseo corto (10 minutos, grado 8 y continuación a 9) en las tres mejores: primero las que no tienen (b) ni peso común a grado 9; entre ellas, más direcciones planas menos condiciones. Los doce puntos en una tabla. Si el tiempo no llega, se dice cuáles quedan sin mirar.

**Veredicto.** *Vivo:* un vacío resuelto a grado 9 y 10 (V < 1e-50, masas a orden consistente) con y_t ≥ 0,4, H_u ligero el del top (peso ≥ 0,9) y todos los pares con masa, ningún punto en fallo y al menos nueve de doce, en dos sorteos. *Abierto:* el grado 9 no está obstruido y existe un vacío resuelto a grado 9 con top y pares pesados, pero falla algún punto que no es estructural; o la cuenta cuadra y no se encontró el cero. *Apartado:* obstrucción segura en los soportes con top y pares pesados, o alguna de las tres faltas es estructural en toda la variedad. «No encontrado» no es «imposible»: una búsqueda vacía nunca da *apartado* por sí sola.

**Límites conocidos de antemano.** Un solo código; coeficientes de grado ≥ 5 al azar; 36 cuárticos con osciladores sin fijar; una torsión. Un proceso, ≤ 2,5 GB, nice 10. Sin pytest ni Lean.
