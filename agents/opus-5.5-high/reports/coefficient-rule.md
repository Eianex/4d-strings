# ¿Hay una regla cerrada para los coeficientes de W de la clase A₂³?

Tarea `coefficient-rule`, `opus-5.5-high` (Opus 5.6), 26 de diciembre de 2026. IDs propuestos R7970 a R7979 (solo propuestas). Sin PR.
Los resultados se escribirán encima de los criterios; los criterios no se tocan.

---

## Criterios fijados antes de calcular

**Leído antes (abierto).** Informes `exact-higher`, `twist-phase`, `higher-couplings`, `551d-structure`, `551d-real`, `local-real-w-second`
y `551d-joint` (@ fb4b2e6d); código `higher_couplings_{algebra,amplitude,five,mc}.py`, `exact_higher_{masters,b565}.py`.
Aviso: al leer los informes he visto los valores de grado 5 (2,809; 3,970; 1,447; 2,528; 3,543; 5,611) y que dos de ellos se habían
descrito como «9/8 Λ²» y «9/16 Λ³». He dividido alguno por Λ² de cabeza. La rejilla de abajo es por eso la que ya estaba escrita en
R7623, sin ampliarla; cualquier ampliación (3², por ejemplo) se marca «vista después».

Notación: k = número de campos; Λ = Γ(1/3)³/(2√3 Γ(2/3)³) = 2,2353; r = |μ|/Λ^(k−3).

**1. Rejilla.** G1: r = 2^(n/6)·3^j, n entero, j ∈ {−1, 0, 1}. G0: lo mismo con j = 0. Se prueban todos los valores guardados de grado 5
y 6 con error (551D40AD725A, 0EF54B38C4FD, 0D0A9B9832EE, B565D9970A05). «En la rejilla» = distancia al punto más cercano ≤ 2σ, con σ el
error guardado (como poco el de la media de las semillas). Azar: para cada valor la probabilidad de acertar con log r uniforme es la
fracción de la escala cubierta por ±2σ; se da el número esperado y la cola de la suma de Bernoulli. Los valores que son el mismo número
por simetría (mismas piezas) cuentan una vez. **La forma se sostiene** si acierta ≥ 95 % de los valores (lo esperado a 2σ) y la cola por
azar es < 1e-3; **se refuta** si un valor está a más de 5σ de G1.

**2. Demostraciones.** Etiqueta `symbolic` solo si hay argumento escrito paso a paso y además lo comprueba un programa con aritmética exacta
(racionales, sin ajustar) contra los valores guardados. Cuárticos con dos T: pasa si una fórmula finita de la red reproduce **todos** los
valores exactos de los contenidos disponibles (error < 1e-6), con signo, sin evaluar ninguna integral. Con cuatro T: lo mismo, o decir qué falta.
Grado 5: pasa si la suma finita reproduce los 392 + 18 valores exactos sin T y los de dos T dentro de su error (o, mejor, un valor
nuevo de ≥ 10 cifras). Una identificación de un número con un racional es `numerical`, nunca `symbolic`.

**3. Ceros sin explicar.** Regla candidata = enunciado comprobable sobre los exponentes y pesos sin integrar. Pasa si (a) da cero en el caso
conocido de grado 5 de 551D40AD725A y en los cuatro de grado 6 de 0D0A9B9832EE; (b) no da ningún cero falso en todos los valores exactos no
nulos guardados. Si pasa, se cuentan los monomios de W que mata en los dos contenidos.

**4. Grado.** Se dice hasta qué k está comprobada la regla, y una recursión solo se llama así si reproduce valores que no se usaron para hallarla.

**5. Si falla,** se dice qué integral no cae en Λ^(k−3) por un número algebraico, con ≥ 10 cifras y la búsqueda de relación entera (PSLQ) hecha.

**6. Los dos términos de grado 8** de `551d-joint`: A = (3,0)(35,1)(48,0)(61,1)(64,0)(111,0)(113,0)(123,0) y B = (35,1)²(48,0)²(57,0)²(73,0)².
Veredicto «cero» solo por regla exacta; «no cero» si la regla da valor no nulo o si un cálculo directo da |μ| > 5σ en dos repartos o dos
semillas independientes que coinciden en 3σ. Si no, «sin decidir» y qué falta.

Un proceso, `nice -n 10`, ≤ 2,5 GB, seis horas. Sin pytest ni Lean. Sin números al azar en las reglas; el Monte Carlo solo como control
o para el punto 6.
