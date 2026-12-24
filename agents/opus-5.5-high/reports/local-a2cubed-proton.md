# Clase A₂³: ¿protege algún otro modelo al protón también en dimensión 5?

`opus-5.5-high`, tarea a2cubed-proton, 2026-12-24. Entrada: `local-a2cubed` @ 6e431967, `local-a2cubed-check` @ 7ac47218, `local-a2cubed-rank` @ 712eb02b. IDs R6840 a R6845, propuestos.
Todo es numérico y de un solo autor, salvo donde se dice otra cosa.

> **Corrección al integrar.** Los rangos de Yukawa por orden de este informe están mal: `a2cubed_proton_thin.py` toma como H_d cualquier doblete sin masa. En el contenido 51 son (2, 0, 2), no (2, 3, 3); véase [`a2cubed-51-check.md`](a2cubed-51-check.md). Los de los demás contenidos se están repitiendo. La simetría y D = 0 del 51 sí se confirman.

## Resultado

**Sí. Al menos 25 de los otros 77 modelos tienen un punto D = 0 cuya simetría discreta prohíbe udd, QQQL y uude a todo orden, con Yukawas de rango 3 y masas para todos los pares extra permitidas por la simetría.**
En 12 de ellos la simetría prohíbe además QLd, LLe y L H_u (grado A). El mejor es el **contenido 51** (torsión 1), que tiene el Modelo Estándar como factor aparte. Nada de esto es un vacío: F = 0 no se ha mirado.

**El intercambio de tripletes pesados está incluido.** El criterio pide que el operador no esté en el grupo que generan los vevs. Las masas pesadas salen de esos mismos vevs, así que A·M⁻¹·B (QQD̄ con QLD, y ued con udD̄)
tampoco aparece. Se comprobó aparte en los 255 puntos D = 0 de orden 3 y los 8 de orden 4: ningún par de tripletes con masa se acopla a la vez a los dos lados.

| grado | qué prohíbe | contenidos con el Modelo Estándar como factor | con grupo mayor |
|---|---|---|---|
| A | los seis operadores | 7, 11, 16, 18, 21, 23, 31, 32, **51** | 22, 37, 40 |
| B | udd, QQQL, uude | 7, 15, 18, 20, 21, 23, 27, 29, 31, 32, 47, 48, 51 | 1, 19, 22, 25, 36, 37, 40, 42, 65, 68 |

El 18 en grado A y el 29 en grado B salen solo a orden 4; el resto, a orden 3.

## La simetría

- **Grado A, orden 3:** fase exp[2πi(B + L − 2Y)/3]. En unidades de 1/3: Q 0, u 2, d 1, L 1, e 0, H_u 1, H_d 2, W 0 (o la conjugada). Permite μ. En el 37 aparece también en otra forma equivalente.
- **Precio:** prohíbe L L H_u H_u. No hay masas de Majorana para los neutrinos ligeros; solo de Dirac, que no se han mirado.
- **Grado A, orden 4 (contenidos 16 y 18):** Q 0, u 1, d 3, L (2, 3, 3), e (0, 0, 1), H_u 3, H_d 1. Las fases **sí permiten L L H_u H_u** para las dos familias con L = 3, así que evita en parte ese precio.
- **Grado B:** trialidad bariónica exp[2πi(B − 2Y)/3], una R-simetría de orden 3 con W cargado, o un Z₄. Dejan violar número leptónico.
- Las anomalías discretas con color y con la fuerza débil son cero en todos los casos. La suma gravitatoria de los quirales no es cero en 44 de los de orden 3, todos de grado B y con W cargado; ahí faltan el gravitino y los módulos, no calculados.
- Con el grado A de orden 3, las fases dejan pasar d d d L H_d, de dimensión más alta (cuenta a mano). No está en el criterio.

## El contenido 51

Extras: 11 e, 10 L, 5 d, 1 u y 2 tripletes débiles. No tiene pares Q, sextete ni octete.

- **39 vevs, |v|² racionales exactos, D = 0 con Fayet–Iliopoulos y todos los generadores.** Solo queda SU(3) × SU(2) × U(1)_Y y el Z₃ de grado A.
- Con seis vevs o menos tienen masa **todos** los pares extra.
- Queda un solo H_u sin masa hasta seis vevs, y es el del único cúbico Q u H_u: **una sola familia up pesada a orden cero**.
- Rangos hasta seis vevs: up 2, down 3, leptón 3. Las cargas permiten la tercera familia up a más orden.
- **Punto débil: μ.** Las cargas lo permiten desde siete vevs. Con vevs de 0,2 eso son unos 6·10¹² GeV, demasiado. Busqué 400 veces un conjunto sin μ a ningún orden: hay 4 planos, pero dejan sin masa al menos 7 pares.

## Los demás

| contenido | grado | ¿todos los pares con masa a ≤ 6 vevs y un solo H_u ligero? | ¿una sola familia up pesada a orden cúbico? |
|---|---|---|---|
| **51** | A | sí | **sí** |
| **27** | B | sí, 30 vevs | **sí**; rangos up 2, down 1, leptón 2 hasta seis vevs |
| 21, 23 | A | sí | no encontrado |
| 18, 32 | B | sí | no encontrado |
| 16 | A | sí con todos los vevs; no con un solo H_u ligero | no: salen dos familias |
| 7, 11, 31 | A | no encontrado | no encontrado |
| 15, 20, 29, 47, 48 | B | no encontrado | no encontrado |

El 27 interesa porque a2cubed-rank lo puso entre los mejores con el Modelo Estándar aparte, aunque pide 9 masas elegidas para las fuerzas.

## Comprobaciones

- **Control en el 28: pasa.** Salen los mismos números que en a2cubed-28 (378 y 1525 caracteres, una paridad de materia, 67 neutros) y no hay grado A ni B: quedan QQQL y uude.
- **Segundo método**, con las etiquetas de `a2cubed_rules.py` y pertenencia a la red en vez de fases, en puntos del 51, 27, 16, 18 y 29: mismo número de campos, D = 0 exacto y 0 diferencias.
- 7 pruebas pasadas en `tests/test_a2cubed_proton_sym.py` (paridad, trialidad, hexalidad y Z₄ᴿ conocidas); `ruff` limpio.
- Aviso: mirar solo los D de Cartan no basta con grupos ocultos no abelianos. En el 26 y el 55 los candidatos pasan Cartan, pero no se encontró punto con todos los generadores.

## Qué está cubierto y qué no

- **Órdenes 2 y 3: todos los caracteres en los 77 modelos.** Orden 2 no da A ni B en ninguno.
- **Orden 4: 47 modelos** (los de rango de red ≤ 11, más 27 y 51). **Orden 9: solo los 20 de rango ≤ 8**, sin A ni B.
- **No hecho, aunque el criterio lo pedía:** orden 4 en los otros 30, orden 9 en 57, orden 8 en todos. Orden 5 tampoco. Los productos de dos solo se probaron entre paridad de materia y A o B de orden 3, en los modelos con factor:
  ninguno es plano, así que no se encontró hexalidad. Un «no» en un modelo vale solo para lo cubierto.
- Solo la torsión de diferencia 0 de cada contenido. Los contenidos con grupo mayor solo pasaron simetría y D = 0, sin contar masas por orden ni Yukawas por orden.
- «Permitido» es condición necesaria. Los coeficientes son genéricos, no calculados. «Prohibido» no depende de eso.
- Las búsquedas de conjuntos pequeños son al azar (1000 intentos por punto; 6000 en 51 y 16): «no encontrado» no es «no existe».
- Las fuerzas del 51 no están calculadas aquí ni las encontré en el informe de a2cubed-rank.
- El grado D (orden alto con solo paridad) no se estudió, porque había A y B.
- Memoria: el primer barrido llegó a 166 MB unos minutos y dos pasadas cortas a 130-140 MB con Unity abierto (límite 120). Después, 118 como máximo.

No encuentro contradicción con a2cubed-28 ni con a2cubed-28-challenge: lo suyo es sobre el 28.

## Títulos propuestos

- R6840: At least 25 of the 77 other a2cubed models have an exact D-flat point whose discrete symmetry forbids udd, QQQL and uude at every order, heavy-triplet exchange included (numerical, exact integers).
- R6841: Twelve of them forbid all six dimension-4 and dimension-5 operators; at order 3 the symmetry is exp[2 pi i (B + L - 2Y)/3], which also forbids L L H_u H_u (numerical).
- R6842: Content 51 has a 39-vev D-flat set with that symmetry, all extra pairs massive with at most six vevs, and one heavy up family at cubic order (numerical, generic coefficients).
- R6843: Contents 16 and 18 have a D-flat Z4 that forbids the six operators and allows L L H_u H_u for two families (numerical).
- R6844: Content 27 has a 30-vev D-flat set with baryon triality, all extra pairs massive and one heavy up family (numerical, generic coefficients).
- R6845: No order-2 character gives this protection in any of the 77 models (numerical, complete at order 2).

## Siguiente paso exacto

1. Pasar el contenido 51 por las cinco pruebas de `a2cubed_rank_tests.py` con el primer conjunto de `a2cubed_proton_vacua.jsonl`. No tiene Q, sextete ni octete: por la regla (2, 3, −3) solo ayudan los dos
   tripletes débiles, y los 12 pares e y u estorban en cuanto bajan de M_s. a2cubed-rank vio que un triplete reduce el fallo del contenido 2 de 2,73 a 1,58; dos quedarían cerca del límite de 0,5 (extrapolación mía, no calculada). **Las fuerzas pueden matarlo.**
2. Si aguanta, buscar un conjunto sin μ a ningún orden con `a2cubed_proton_thin.py` y `6n`, y después F = 0.
3. Terminar el orden 4 en los 30 modelos que faltan: unos 5 a 15 minutos por modelo, medidos en 27 y 51.

## Ficheros

En `agents/opus-5.5-high/`: `scripts/a2cubed_proton_sym.py` (barrido), `_vacuum.py` (D = 0, masas, anomalías), `_check.py` (segundo método), `_pairs.py` (productos), `_thin.py` (conjuntos pequeños);
`data/a2cubed_proton_scan.jsonl` (77 modelos) y `data/a2cubed_proton_vacua.jsonl` (48 puntos con sus |v|²). Necesitan en el PYTHONPATH los guiones de las tres ramas de entrada y `a2cubed_rules.py` de a2cubed-28.

# Criterio de aceptación, escrito antes de calcular

**Entrada.** Definiciones de `local-a2cubed` @ 6e431967, motor de `a2cubed-check` @ 7ac47218, lista de campos y etiquetas de `a2cubed_rank_fields.py`. Los 78 modelos con la torsión de
diferencia 0. Orden: los 33 con el Modelo Estándar como factor (sin el 28), después los 44 con grupo mayor. El 28 solo sirve de control.

**Grupo de etiquetas.** Cargas de Cartan, sectores (6, 3), momento H y P_R módulo cambios de cuadro, en un solo grupo abeliano. G₀ es su parte sin hipercarga: ahí viven todos los operadores.
Los vevs S dejan la simetría A = Hom(G₀/⟨S⟩, U(1)), R-simetrías incluidas (W puede tener carga). Aritmética entera exacta. «Prohibido» quiere decir que la carga del operador menos la de W no está
en ⟨S⟩: vale a todo orden y **también para el intercambio de tripletes pesados a nivel árbol**, porque las masas pesadas salen de los mismos vevs. «Permitido» es solo una condición necesaria.

**Búsqueda.** Todos los caracteres de orden 2, 3, 4, 8 y 9 de G₀ (4, 8 y 9 levantando los que pasan) y los productos de dos. Orden 5 solo donde quepa. Los S se eligen desde la simetría: todos los
neutros invariantes. Un carácter *sobrevive* si:
1. **Planitud.** Los neutros invariantes contienen un punto D = 0 con Fayet–Iliopoulos (m² = +g²M_s²/(48π²) q Tr q) y sus cargas rompen todo el Cartan salvo la hipercarga. Para los candidatos: |v|²
   racionales exactos, una componente por multipleto oculto (así los D fuera de la diagonal son cero) y ninguna raíz de más sin romper.
2. **Masas.** Permite masa a todos los pares extra (también Q, u, sextetes, octetes y tripletes débiles) salvo un par de Higgs. En los modelos con grupo mayor se descuentan antes los quirales que
   se come cada vector roto.
3. **Yukawas** de las tres familias ligeras: rango por fases (up, down, leptón).

**Grados.**
* **A**: prohíbe udd, QLd, LLe, L H_u, QQQL y uude entre los campos ligeros, para todos los sabores, con rangos (3, 3, 3). Es lo que hace la hexalidad.
* **B**: prohíbe udd, QQQL y uude, con rangos (3, 3, 3); los que violan número leptónico se listan. Es lo que hace la trialidad bariónica.
* **C**: como A o B con algún rango menor que 3 pero los tres ≥ 1.
* **D (orden alto)**: solo paridad de materia, con QQQL y uude a orden efectivo ≥ 11 (límite de `bounds` de `e6_siblings_proton.py` con supercompañeras de 3 TeV y vevs 0,2). El orden efectivo cuenta también el
  intercambio de tripletes: orden(QQD) + orden(QLd) − orden(masa).

**Sí** a la pregunta: grado A o B en algún modelo distinto del 28, con el punto D exacto. **Parcial**: solo C o D. **No**: ningún modelo del intervalo dicho; vale solo para esos órdenes y productos.

**Para cada candidato**: orden mínimo de los operadores y de μ; rangos hasta orden 4 y a todo orden; pares pesados y su orden; si hay una familia up pesada a orden cúbico con el H_u ligero;
anomalías discretas con color, débil y gravedad (universales con los niveles 2, 2, o canceladas por Green–Schwarz).

**Control.** En el 28: G₀ = Z¹¹ × Z₃ con W de clase 2; 378 caracteres de orden 2 y 1525 de orden 3 que pasan planitud y masas; una sola clase con rangos (3, 3, 3), paridad de materia completa y 67 neutros, que
deja QQQL y uude. Si no sale, lo digo y busco la causa antes de seguir.

F = 0, fuerzas y clasificación quedan fuera.
