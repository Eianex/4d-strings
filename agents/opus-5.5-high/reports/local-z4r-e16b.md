# E16B8B00F3E2: ¿hay un vacío supersimétrico que conserve la Z₄ᴿ del MSSM?

`opus-5.5-high`, tarea z4r-e16b, 2026-12-25. IDs propuestos R7440-R7449.

# Criterio de aceptación, escrito y subido antes de calcular

**Pregunta.** Un vacío con D = 0 (todos los generadores) y F = 0, solo hipercarga sin romper, que conserve una γ con W → −W como la de
`local-plane-exchange` @ 8a4b0bb4, con μ, dimensión 4, QQQL y uude prohibidos, todos los pares extra con masa, Yukawas de rango 3 y un solo par de Higgs ligero.
Los coeficientes de W no se conocen: se usan genéricos y todo resultado sobre F vale «para coeficientes genéricos».

**Leído antes de escribirlo.** El informe de plane-exchange (22 ecuaciones contra 18 direcciones con los 29 vevs encendidos) y el de `a2cubed-28-z4r`. He mirado ya los
vectores sin masa: SU(3) × SU(2) × U(1) y dos SU(2) ocultos; ninguno extra con hipercarga.

**1. Fases.** Se deduce la media vuelta con el código de `a2cubed_28_z4r_symmetry.py` (red covariante, cociclos), sin las fórmulas de plane-exchange.
*Pasa* si existe el levantamiento, W tiene fase 1/2, todos los campos van en sí mismos y la diferencia con las fases publicadas es un carácter del grupo de etiquetas
(0 relaciones violadas, con una elección de signo por pareja intercambiada). Se dice cada desacuerdo. *No pasa*: se para y se rehace todo con las fases propias.

**2a. Pares y tripletes.** Con las fases propias se recorren todas las γ de orden 4 sobre los campos. Se guarda γ si los pares extra pueden tener masa, un solo par de Higgs queda y μ está
prohibido. *No* si para toda γ queda μ permitido o un triplete ligero con acoplo que desintegra el protón.

**2b. Recuento de F.** Con γ conservada, W = 0 y las F de los campos de fase 0 valen a todo orden; quedan las de fase 2.
* Direcciones = vevs encendidos − generadores gauge rotos que conmutan con γ.
* Ecuaciones = campos neutros de fase 2 con algún término encendido − identidades de Noether (un generador oculto de fase 2 bajo γ da una relación lineal entre las ecuaciones).
* Se mira **todo subconjunto** de vevs con un programa entero, no solo el máximo. Los términos de F se cuentan hasta el grado que se diga; contar menos términos favorece el «sí».
* Condición necesaria con coeficientes genéricos (Bernstein): ningún grupo de ecuaciones activas tiene más ecuaciones que dimensiones abarcan sus monomios.
* *No* si para toda γ de 2a ningún subconjunto con D = 0, rango 11 y masa para todos los pares cumple ecuaciones ≤ direcciones. *Sí provisional* si hay alguno. *Indeciso* si el
  programa entero no termina o si solo falla por el orden de las masas.

**3. D = 0 con todos los generadores**, raíces con hipercarga incluidas. *No* si ningún conjunto que pasa 2b lo cumple.

**4. Condición F fuerte y solución numérica.** La condición de Bernstein en todos los grupos; después F = D = 0 sobre vevs invariantes. Un vacío cuenta solo con V < 1e-30.
En ese punto: valores singulares de las matrices de masa y rangos de los Yukawas, con un doblete ligero justo por la simetría. *Sí* solo si se cumple todo a la vez.

Se para en el primer paso que decida «no». Si E16B8B00F3E2 queda decidido y queda tiempo, el contenido 10 con los mismos pasos.
