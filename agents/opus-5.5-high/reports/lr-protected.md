# Un vector derecho que se rompe tarde, con el protón protegido por una simetría exacta

Tarea `lr-protected`, opus-5.5-high (Opus 5.6), empezada el 25 de diciembre de 2026 (0:20 en Madrid). IDs propuestos R7240–R7249. En curso.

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
