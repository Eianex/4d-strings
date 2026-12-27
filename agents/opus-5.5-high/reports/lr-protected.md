# Un vector derecho que se rompe tarde, con el protón protegido por una simetría exacta

Tarea `lr-protected`, opus-5.5-high (Opus 5.6 hasta el corte de uso, Fable 5.2 después), 25 de diciembre de 2026. IDs propuestos R7240–R7246. Cerrada.

## Resultado

**Sí existe el contenido que une las dos cosas sobre el papel, y no se ha encontrado su vacío.** C14C91A0588D tiene una raíz con la carga de e (SU(2)_R de nivel 1) que puede quedar sin romper en el paso 1, y a la vez una Z₃ exacta de tipo B + L − 2Y,
con N neto +3, que sobrevive a los dos pasos y prohíbe udd, QLd, LLe, LH_u, QQQL y uude. Pasa el techo y el programa entero. Al resolver F = D = 0 de verdad, ningún vacío tiene todos los pares con masa, y las fuerzas fallan por 8,5.
Veredicto con las palabras de los criterios: **abierto**, con vacío **no encontrado**. Ningún otro contenido de los 306 llega tan lejos.

1. **Repaso completo, 306 contenidos** (49 de los 78, 55 de los 91, 173 de `wide`, 29 de `wide2`). 234 tienen una raíz de tipo e. En 199 son posibles los dos pasos: 141 con nivel 1 y 58 con nivel 2.
   La paridad de materia sobrevive a los dos pasos en 176 (hay χ con paridad par). La Z₃ de tipo R3 en 88. Una Z₃ que protege del todo (B + L − 2Y o trialidad bariónica) sobrevive en **35**, todos de nivel 1.
   Los de nivel 2 (0:1:2, 5:0:0, 9:0:1, 25:0:0 y otros) solo tienen paridad de materia o R3: protección parcial, la dimensión 5 queda. *Numérico.*
2. **Techo, hasta seis vevs.** De los 35, solo pasan dos:
   - C14C91A0588D con B + L − 2Y y N neto +3. Con 44 invariantes, todos los pares tienen masa ya en el paso 1, salvo el par e que se come W_R; rangos 3, 3, 3; top cúbico. Con 35 invariantes, un par L recibe masa solo de v_R, como en 0:2:1.
   - 7F5B675CA9CA con B + L − 2Y y N neto +12: pasa con χ; quedan nueve fermiones neutros ligeros de más.
   - Caen: 37 (N neto −6 pasa con χ pero deja neutrinos sin masa a todo orden; +3 y trialidad dejan pares), 65, 68, 847A0ABC2637, 36ABA3070535, 9096D4D703C8 y 2AD64AE1B09D (algún par cargado sin masa).
   - Los 25 nuevos de `wide` caen: 20 no tienen H_u con acoplo cúbico del top; 6672506D7082 (falta un L), 19D2FCE1E728 (rango 2 en leptones), AB55FBE68E0B (un triplete débil), 35B4632E1A62 y AFAB34A73DFA (varios pares). *Numérico; ver límites.*
3. **Programa entero en C14C91A0588D** (ρ 0, 44 invariantes). Con D = 0, masas, rango 3, sin μ por debajo de 6 o 7 vevs y la condición necesaria de F hasta grado 8: hay conjuntos para tres de las cuatro parejas (H_u, H_d), con 27 a 42 vevs.
   Con la cuenta de dimensiones añadida (soluciones en el toro ≥ rango de las cargas): siguen existiendo hasta grado 8. *Numérico.*
4. **Paseo y resolución real, V < 10⁻³⁰.** 103 puntos resueltos desde esos conjuntos (22 con todas las U(1) rotas), 91 vacíos del barrido y un paseo de 15 minutos: **cero con todos los pares masivos**.
   F = 0 apaga siempre entre 2 y 10 campos del conjunto. El mejor (V = 7·10⁻³³, vev mayor 0,30, rango 13 de 13) deja dos pares L sin masa (10⁻²³ y 10⁻¹⁵ frente a √V = 10⁻¹⁶) y pares e por debajo de 10⁻¹²;
   neutrinos de Dirac de 10⁷ eV porque L H_u N aparece a orden bajo con un N ligero. Rangos 3, 3, 3, top con peso 1, μ pequeña. Con todos los campos del conjunto forzados a ser distintos de cero no hay solución (residuo normalizado ≥ 0,25 en más de 48 intentos). *Numérico.*
5. **Por qué.** W restringido a los 44 invariantes es cuasihomogéneo hasta grado 8 (298 términos, rango 30): existen pesos con peso total 1 en cada término. Por Euler, W = 0 en todo punto con F = 0. *Simbólico (rango exacto de enteros).*
   Si además cada invariante se anula por separado, ningún conjunto cumple masas y F a la vez (programa «free»: imposible para las cuatro parejas, grados 6 y 8). Ese paso extra vale para coeficientes genéricos y aquí los dobletes ocultos atan monomios: es **heurístico**.
   La versión segura («base», que respeta esos dobletes) sí encuentra conjuntos. Así que el fallo no está probado para todo vacío.
6. **Fuerzas, un lazo, v_R elegida con 1/α_R(v_R) ≥ 1.** Órdenes mínimos naturales, un ε común: C14C con 44 invariantes 1,22 (sin el vector 4,99; ε 0,5, v_R 10¹¹ GeV, 1/α_R = 1,0); con 35 invariantes 0,92 (sin vector 4,06), y 0,62 con m_S libre.
   7F5B: 1,61 y 1,35. El vector ligero mejora 3 o 4 unidades y no llega a 0,5. En los vacíos resueltos de C14C: 8,5 con W_R y 10,3 sin él, v_R de 10¹² a 10¹³ GeV. Cantidades elegidas: ε (o los vevs de D = 0), v_R y m_S. *Numérico.* **Dos lazos y umbrales: no hechos.**
7. **Neutrinos.** Con B + L − 2Y los N ligeros llevan carga de la Z₃: N N χ' χ' está prohibido, solo hay masa de Dirac y v_R² no da Majorana. Con trialidad bariónica o paridad de materia sí está permitida. *Simbólico (cargas).*
   En C14C con 44 invariantes toda la materia ligera es neutra bajo SU(2)_R: el vector derecho solo sirve para las fuerzas, no da masas.

## Una línea por contenido (para el mapa)

| contenido | estado | motivo |
|---|---|---|
| C14C91A0588D, B+L−2Y, N +3 | abierto, vacío no encontrado | pasa repaso, techo y programa; 0 de 194 vacíos con todos los pares masivos; fuerzas 1,22 (órdenes) y 8,5 (vacíos) |
| C14C91A0588D, 35 invariantes | abierto, sin pasear | un par L con masa solo de v_R; fuerzas 0,92 |
| C14C91A0588D, trialidad | cae en el techo | un par L sin masa hasta 6 vevs |
| 7F5B675CA9CA, N +12 | abierto, sin pasear | pasa el techo con χ; 9 neutros ligeros de más; fuerzas 1,61 |
| 7F5B675CA9CA, N +3 | cae en el techo | un par L y uno e |
| 37 | cae | N −6: neutrinos sin masa; lo demás deja u, d, L |
| 65, 68, 36ABA3070535, 9096D4D703C8, 2AD64AE1B09D | caen en el techo | pares cargados sin masa hasta 6 vevs |
| 847A0ABC2637 | cae en el techo | d y L sin masa (dato de referencia, no rehecho) |
| 25 contenidos de `wide` con Z₃ | caen en el techo | 20 sin top cúbico; 5 con pares o rango de menos |
| nivel 2 (0:1:2, 5:0:0, 9:0:1, 25:0:0, …) | protección parcial | solo paridad de materia o R3 |

## Calculado y supuesto

- Calculado: espectros, raíces, niveles, caracteres, D = 0 con Fayet–Iliopoulos (programa lineal y punto plano), reglas de selección completas hasta 6 vevs (techo) y grado 8 (W), F = D = 0 con W de grado 7.
- Supuesto: una torsión por contenido; coeficientes de módulo 0,5 a 1,5 y fase al azar (los cúbicos con su módulo); vevs ≤ 0,3 en unidad 1/√α′; m_S de 1 a 10 TeV salvo donde se dice.
- Comprobaciones hechas: `ruff` en los guiones `lr_protected_*.py` (limpio); jacobiano de la resolución logarítmica contra diferencias finitas (6·10⁻⁹); dos extractores de campos, 0 diferencias en 34 de 35 contenidos (48A73CFE2B9F difiere en una componente). Sin pytest ni Lean.

## Límites

- Techo de los 25 de `wide`: como mucho tres clases de caracteres por raíz. Un carácter no mirado podría pasar.
- Paseo solo en C14C con ρ 0 y 44 invariantes, un sorteo de W, grado 7. Los de 35 invariantes y 7F5B no se pasearon.
- «No encontrado» no es «imposible»: el argumento del punto 5 no cubre los invariantes de los dobletes ocultos.
- Fuerzas a un lazo, sin umbrales de cuerda. El criterio 3 pedía dos lazos: queda sin cumplir.
- Fuera: moduli, dilatón, Kähler.

## Títulos propuestos para el registro

- R7240 `Survey of 306 A2^3 contents for an unbroken SU(2)_R with an exact proton-protecting Z3: 35 survive both steps, all at level 1` (numerical)
- R7241 `Ceiling to six vevs: only C14C91A0588D (B+L-2Y, net N +3) and 7F5B675CA9CA (net N +12) keep all pairs massive and rank-3 Yukawas with SU(2)_R` (numerical)
- R7242 `C14C91A0588D: supports with D = 0, masses, Yukawas and the necessary F condition exist to degree 8` (numerical)
- R7243 `C14C91A0588D: no solved vacuum (V < 1e-30) of step 1 with every pair massive among 194` (numerical)
- R7244 `The superpotential of the 44 invariants of C14C91A0588D is quasi-homogeneous to degree 8, so W = 0 on F = 0` (symbolic)
- R7245 `One-loop forces with a light W_R and an exact Z3: miss 0.9 to 1.6 with natural orders, 8.5 at the solved vacua` (numerical)
- R7246 `With Z3 B+L-2Y the Majorana term N N chi' chi' is forbidden; with baryon triality or matter parity it is allowed` (symbolic)

## Siguiente paso exacto

`lr_protected_walk.py table … 11` y `walk` para C14C con 35 invariantes (el par L de v_R), y lo mismo para la línea 0 de 7F5B. Antes, decidir el punto 5: resolver los invariantes de dobletes ocultos uno a uno en el programa «free»; si sigue imposible, C14C con 44 invariantes cae de verdad.

## Archivos

Guiones `lr_protected_{survey,ceiling,forces,program,walk}.py` (el paseo usa `a2cubed_alist_*.py` de `opus-5.5-high/a2cubed-alist-walk` @ 7ca871ae en la ruta). Datos en `agents/opus-5.5-high/data/lr_protected_*`:
`survey.jsonl`, `ceiling.json`, `ceiling_wide.json`, `forces.json`, `program*.json`, `vacua.json`.

---

# Criterios, escritos antes de calcular

**Palabras.** «Vev»: valor de un campo en el vacío. SU(2)_R: el SU(2) cuya raíz ρ lleva la carga de e; Y = T3R + X. Paso 1: vevs grandes, singletes de SU(2)_R × U(1)_X, que cancelan Fayet–Iliopoulos. Paso 2: vev v_R de un par χ, χ' neutro bajo el
Modelo Estándar, con T3R opuestos. «Mecanismo»: un par extra o un Yukawa que solo existe gracias a v_R.

**Entrada.** Los 78 contenidos, los 400 de `a2cubed_wide.json` (los 91 van marcados) y los de `wide2.json` @ bc73d587. Una torsión por contenido, la publicada. 0:2:1 y 847A0ABC2637 no se rehacen: solo entran en la tabla como referencia.

**1. Repaso, sin búsquedas de vacíos.** Para cada contenido con una raíz ρ de tipo e:
- (a) *Paso 1 posible*: programa lineal con todos los campos neutros bajo ρ y el Modelo Estándar. D = 0 con Fayet–Iliopoulos, y rompe todo menos el Modelo Estándar, ρ y X. No queda ninguna otra raíz.
- (b) *Paso 2 posible*: hay χ y χ' con pesos opuestos de ρ.
- (c) *Nivel* de SU(2)_R por la longitud de ρ, y si puede cumplir 1/α_R(v_R) ≥ 1 con los dobletes que quedan ligeros (un lazo, b_R del espectro neto como cota).
- (d) *Simetría exacta*: todos los caracteres de orden 2 y 3 de las cargas gauge, con W neutro e iguales para las tres familias tras las masas, que sean cero en los campos encendidos del paso 1 **y** en χ, χ'. (a) y (b) se exigen usando solo campos invariantes.
  Se anota qué prohíbe cada uno: udd, QLd, LLe, QQQL, uude, Majorana. *Protege* si prohíbe udd, QQQL y uude. La paridad de materia sola prohíbe udd, QLd y LLe, pero deja la dimensión 5: cuenta como protección parcial.
  El intercambio de tripletes queda cubierto si la simetría es exacta y prohíbe QQQL y uude.
- (e) *Neutrinos*: número neto de N por carga y si la masa de Majorana N N χ' χ' está permitida.

Un contenido **pasa** el repaso si cumple (a), (b), (c) y (d) con protección completa. Si ninguno pasa, se dice, y se toman los mejores con protección parcial.

**2. Techo.** Para los dos o tres mejores: rango de cada matriz con todos los campos invariantes encendidos, hasta seis vevs por término, con v_R contado aparte. Hacen falta: todos los pares extra con masa (con o sin v_R),
rango 3 en up, down y leptones, y un H_u con acoplo cúbico. *Cae* si el techo ya deja pares cargados sin masa o rango menor que 3.
Después, programa entero con la condición necesaria de F (ninguna ecuación F con un solo término), y paseo con F = D = 0 a V < 10⁻³⁰ desde el principio, comparando cada masa con √V.

**3. Fuerzas.** Dos lazos, v_R como única escala elegida (se varía m_S de 1 a 10 TeV y se dice aparte si se libera), vevs de D = 0. *Pasa* con fallo ≤ 0,5 en 1/α y 1/α_R(v_R) ≥ 1. Se cuentan todas las cantidades elegidas como en `lr-check`.

**Veredicto por contenido.** «Aguanta»: pasa 1, 2 y 3 en el mismo vacío. «Abierto»: pasa el repaso y el techo, pero falta vacío. «Cae»: falla una prueba que cubre todos los vacíos, o se dice cuáles cubre. «No encontrado» no es «imposible».
**Fuera:** moduli, dilatón, Kähler, coeficientes reales de orden cuatro o más.
