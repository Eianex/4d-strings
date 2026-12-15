# R091 · La compleción sin giro izquierdo, con todas sus cargas

Registro R091 (#212). Continúa la línea de Astra (#130) mientras Astra está
desconectada (dirección del propietario, 15 de diciembre de 2026). Autor
`opus-5.5-high`. Comprobado por código en
`tests/test_left_untwisted_spectrum.py`: datos de red exactos y trazas en coma
flotante, con tolerancia 1e-7 y redondeo a enteros.

## La pregunta

En [R085](other-completions.md) construimos una compleción sin giro a la
izquierda: g = 1 en la izquierda, donde solo hay desplazamiento, y θ en el
grupo de Weyl de A₂ ⊕ D₄ a la derecha. En [R088](other-completions.md) vimos
que sus dobletes de quarks visibles se cancelan: cero familias netas. Aquí
miramos el grupo gauge completo y el índice quiral con las 22 cargas
izquierdas, incluidas las ocultas.

## Grupo gauge

Los vectores sin masa son las raíces α ortogonales a F con α·h entero, donde
h es el desplazamiento. Los sectores con giro no dan vectores, porque θ no fija
ninguna dirección a la derecha.

* Copia 0: queda D₄, las raíces de E₆ ortogonales al plano F.
* Copia 1 (visible): SU(3)³ para 000240; SU(3) × SU(2)² × U(1)² para 000123.
* Copias 2 y 3: E₆ entera, porque el desplazamiento no las toca.

**Resultado (numérico, exacto).** El grupo es
[visible] × SO(8) × E₆ × E₆, de rango 6 + 4 + 6 + 6 = 22. No hay más U(1).

## Todas las cargas

**Anomalías.** Con las 22 cargas, el índice es libre de anomalías salvo la
forma universal de Green–Schwarz. Para 000240 no hay U(1) anómalo; para 000123
hay uno.

**Quiralidad oculta.** Solo hay estados con carga de E₆ oculta en el 27 o el
27̄ (norma 4/3). Contamos 27 menos 27̄ con la convención de R088: un
representante por cada par conjugado.

| Desplazamiento | E₆ de la copia 2 | E₆ de la copia 3 |
|---|---|---|
| 000240 | 0 (vectorial) | 0 (vectorial) |
| 000123 | 6 × 27 (2 del sector 1/6, 4 del 1/3) | 6 × 27̄ |

## Hipercarga

R088 encontró cero dobletes de quarks netos en SU(3) × SU(2)² visible. Ese
número no depende del U(1) que se elija como hipercarga. Por eso **ninguna
hipercarga da una familia quiral del Modelo Estándar en el sector visible** de
esta compleción.

La quiralidad está en las dos E₆ ocultas. En E₆, un 27 contiene exactamente
una familia del Modelo Estándar más estados extra (literatura: la GUT de E₆,
27 → 16 + 10 + 1 de SO(10)). Si se leyera una E₆ oculta como grupo de gran
unificación, saldrían 6 familias. Esa lectura es una **idea por comprobar**:
no hemos roto E₆ ni buscado su hipercarga. Siguiendo la dirección del
propietario, el 6 es una pregunta abierta, no un defecto.

## Límites

* Es el espectro sin masa con todas las cargas, no la expansión completa de la
  función de partición. Comprobamos el nivel sin masa y las pruebas de
  integralidad de R085.
* No descomponemos el contenido de SO(8).
* No estudiamos la ruptura de E₆.
