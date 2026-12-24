# Contenido 28: ¿puede una simetría R dar el vacío y el Higgs ligero?

Tarea `a2cubed-28-rsym`, opus-5.5-high (Opus 5.6), 24 de diciembre de 2026. Parte de `a2cubed-28` @ 0de24d98, `a2cubed-28-challenge` @ a5ea5d0a y `z3xz6-yukawas` @ f427b939.

**En curso: resultados parciales.** Los criterios, escritos antes de calcular, van al final.

1. **Hay una sola clase de simetría R exacta: Z₃.** El grupo de simetrías de los operadores es U(1)¹¹ × Z₃ y W solo lleva carga bajo el Z₃. *Symbolic dado el grupo.*
2. **Con la paridad de materia, ninguna R exacta sirve:** las 354 294 de orden 3 se han recorrido y ninguna deja a la vez masas para los pares d, e y L y las tres matrices de Yukawa de rango 3. *Numerical, búsqueda completa.* Vale para toda R exacta, porque
   una de orden mayor contiene otro carácter de orden 3 y tampoco esos pasan.
3. **Hay doce casi:** D = 0, W = 0 y μ = 0 a todo orden, top cúbico, y una sola masa de familia prohibida (un leptón en ocho, un down en cuatro). En los ocho, la misma simetría deja ligeros el sextete y el triplete débil, que es lo que piden las fuerzas. Todos permiten QQQL.
4. **Además hay reglas de un solo lado.** Los siete números de osciladores h_a son ≥ 0 en todos los campos y cada término necesita Σ h_a ≥ 1/3 o 2/3. Por eso una carga R = g·q + c·h, c ≥ 0, protege W y μ a todo orden aunque los vevs no la conserven.
   W = 0 sobre un conjunto A a todo orden si y solo si hay R exacta o una de estas. *Symbolic (Farkas), salvo la parte impar de los momentos; comprobado en 200 conjuntos al azar.*

---

# Criterios, escritos antes de calcular

A = campos neutros con vev. «A todo orden» = con cualquier número de vevs. Coeficientes genéricos: un orden es cota inferior, un rango es máximo.

**0. Qué simetrías R hay.** Un término de W con N campos cumple: 15 cargas izquierdas suman cero; clase finita w fija; y el momento H y el momento derecho dan números de osciladores n_a = Σ h_a − k_a, enteros ≥ 0 (dos en cada plano que el intercambio toca, tres en el otro).
Las dos primeras son simetrías exactas. La última es de un solo lado: una carga R = g·q + c·h con c ≥ 0 obliga a que cada término tenga R ≥ c·k. Escribo R₀ = c·k y llamo a esto **R de un lado**.
Afirmación que hay que comprobar: W = 0 sobre A a todo orden si y solo si (i) A deja una simetría R discreta exacta (w fuera del grupo que generan las etiquetas de A), o (ii) hay una R de un lado con R(A) ≤ 0 y R₀ > 0. *Pasa* si los 217 cúbicos y todos los términos de los conjuntos guardados cumplen las reglas, y si en 200 conjuntos al azar la prueba (i)/(ii) coincide con la búsqueda directa hasta orden 8 sin contradicciones.

**1. Vacío.** Un candidato necesita: D = 0 con Fayet–Iliopoulos con todo A encendido, un solo miembro de cada doblete oculto; rango 11; W = 0 sobre A; y las ecuaciones F de los campos fuera de A, no más que |A| − 11 e independientes (razones genéricas de términos con rango igual al número de ecuaciones). Se hace con los 67 pares y aparte con los 99.
(i) se recorre entero: toda R exacta contiene una de orden potencia de 3, y toda la de orden 3ᵃ deja también un carácter de orden 3. (ii) con programa entero mixto.

**2. Masas.** Un solo par de Higgs ligero, con peso ≥ 0,3 del H_u del top. Pesados: todos los d, e y L extra. Sextete y triplete débil: pueden quedar ligeros; se dice. Matrices up, down y leptones de rango 3 (un rango 2 se anota como casi, no pasa). Charm y up, a orden mayor que el top.

**3. Protón.** m_S necesaria con las cotas de `a2cubed-28-challenge` sección 2, sumando el QQQL directo y A M⁻¹ B. *Pasa* si m_S ≤ 3·10¹¹ GeV; *bien* si ≤ 10⁹.

**4. Números.** F = D = 0 con residuo relativo < 1e-8 y |v| ≤ 0,3, tres sorteos. Orden más bajo de μ y de W sobre A.

**Imposible.** Solo cuenta si el programa termina con ese estado o si el recorrido es completo; se dice qué condición lo mata, quitando condiciones una a una. Si hay obstrucción, se aplica 1 y el Higgs de 2 a otros contenidos de los 78 con top cúbico.
