# Contenido 28: ¿Higgs ligero a todo orden y las tres familias con masa?

Tarea `a2cubed-28-cone`, opus-5.5-high (Opus 5.6), 24 de diciembre de 2026. Parte de `z3xz6-2790` @ 467fa478, `model/opus-5.5-high` @ e2ed46ac y `a2cubed-28` @ 4ccab8b5 (solo lectura).

**En curso.** Este commit solo fija los criterios.

---

# Criterios, escritos antes de calcular

A = conjunto de campos neutros con vev, todos pares bajo la paridad de materia de `a2cubed-28`. «Orden k» = k vevs. H = el H_u del único acoplo cúbico Q u H_u (id 73).
y = vector de cargas con y·q ≥ 0 en todo A. Un término X · (vevs) solo puede existir si y·q(X) ≤ 0; está prohibido a todo orden si y·q(X) > 0.

**0. Control.** 263 componentes sin diferencia con la exportación; un solo Q u H_u cúbico; el vector guardado con `parity_light_higgs_31` tiene que cumplir y·q ≥ 0 en sus 31 vevs e y·(H + L) > 0 en los doce L.

**1. ¿Son compatibles?** Se piden a la vez:
* *Protección:* y·(H + L) > 0 para todo L par. Los L impares ya los prohíbe la paridad.
* *(a)* emparejamiento completo de los 9 d, los 8 L restantes y los 7 e. Sextete y triplete débil: se dice si pueden pesar; no se exige.
* *(b)* rango 3 en up, down y leptones de las familias ligeras, contando la mezcla con los pares pesados impares y usando solo los H_d que el Higgs ligero puede contener.
* *(c)* D = 0 exacto con Fayet–Iliopoulos, rango de cargas 11 (solo queda el Modelo Estándar) y como mucho una componente de cada doblete oculto.

*Sí:* un conjunto explícito, con D = 0 en fracciones, y entero, y los rangos comprobados con las reglas completas hasta un orden que se dice. Que las cargas lo permitan sin ese conjunto se llama «no excluido».
*No:* el programa entero termina en «imposible» **y** hay certificado exacto en fracciones que cubre todos los emparejamientos. Sin el certificado se queda en numerical. Lo cortado por tiempo es «abierto».
Para `parity_light_higgs_31`: rango de cada matriz a todo orden, con cota superior por cargas y valor alcanzado con las reglas completas.

**2. Si (b) y protección chocan:** qué matriz y qué familia; el orden k más alto al que se puede retrasar el μ con (a), (b) y (c), y su tamaño M_s v^k con M_s = 5·10¹⁷ GeV y v = 0,1, 0,2 y 0,3. *Aceptable* si μ ≤ 10¹² GeV para algún v entre 0,1 y 0,3.
H_u mezcla: lo mismo con un bloque de ceros de u filas y 6 − u columnas en la matriz 5 × 5 de H_u L pares, con H entre las filas. Se da el peso de H en el Higgs ligero.

**3. Identidad del 2790.** ¿Hay Σ aᵢ (d̄ᵢ + dᵢ) = Σ cⱼ (H + Lⱼ), a, c ≥ 0, para todos los emparejamientos de los nueve d? Si no para todos, para cuántos pares sueltos.

**4. Los otros contenidos** con top cúbico de rango uno, menos el 5: la misma prueba 1 solo con cargas, sin paridad y con todos los neutros. *Descartado* solo si es imposible con el programa terminado. Se para si pasa de unos minutos por contenido.

**Muerte del 28:** 1 y 2 imposibles, también con mezcla y sin μ aceptable.

IDs reservados: R7020 a R7029.
