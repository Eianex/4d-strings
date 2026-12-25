# E16B8B00F3E2: ¿hay un vacío supersimétrico que conserve la Z₄ᴿ del MSSM?

`opus-5.5-high`, tarea z4r-e16b, 2026-12-25. IDs propuestos R7440-R7446 (R7447-R7449 libres). Los criterios se subieron antes de calcular; están al final, sin cambios.

## Resultado

**No, en E16B8B00F3E2, para coeficientes genéricos de W.** La Z₄ᴿ existe y hace lo que se dijo: prohíbe μ y la desintegración del protón, y no deja tripletes ligeros.
Pero ningún conjunto de vevs que la conserve cumple a la vez F = 0, D = 0 y masa para todos los pares extra. **Siempre sobra al menos una ecuación.** Falla en el paso 2b, así que no he
buscado vacíos con números (paso 4).

**En el contenido 10 queda indeciso.** Un conjunto pasa el recuento, pero solo con masas a órdenes tan altos que no sirve tal como está.

| paso | E16B8B00F3E2 | contenido 10 | tipo |
|---|---|---|---|
| 1. fases de la media vuelta | iguales a las publicadas: 205 relaciones, 0 violadas | iguales: 245, 0 violadas | numérico, dos derivaciones |
| 2a. μ, tripletes, pares | sin μ ni tripletes ligeros; masas permitidas | lo mismo, en 1 de sus 6 γ | exacto en cargas |
| 2b. ecuaciones − direcciones, mínimo sobre todos los subconjuntos | **+1** | ≤ 0: un conjunto pasa | exacto en exponentes, coeficientes genéricos |
| 3. D = 0 con raíces con hipercarga | no hay ninguna raíz así | no hay ninguna | exacto |
| 4. solución numérica | no procede | no hecha | – |

## 1. Fases

He deducido la media vuelta con el código de `a2cubed-28-z4r`, sobre la red covariante y sus cociclos, sin las fórmulas de `plane-exchange`.

* W tiene fase 1/2. Todos los campos van en sí mismos y las parejas intercambiadas son las mismas (6 y 21).
* **Ningún desacuerdo.** Las dos listas de fases difieren en un carácter de las etiquetas conocidas. Cambiar una sola fase rompe la prueba (control).
* Los cúbicos sin campos intercambiados son todos invariantes: 154 y 138.
* Diferencia de convenio: en el contenido 10 mi levantamiento incluye un giro del color. Hay que quitarlo antes de usar los programas de `plane-exchange`; si no, salen cero γ. Ya está corregido.

El número de γ que pasan por fases coincide con lo publicado: 2 396 y 1 100. Las dos pruebas comparten la lista de campos.

## 2a. Pares extra y tripletes

De las 2 396 γ, 16 dan la Z₄ᴿ limpia: prohíben μ, dimensión 4, QQQL y uude. Son 8 conjuntos distintos, todos con 29 vevs y 22 ecuaciones.
Por las reflexiones de los dos SU(2) ocultos quedan **dos casos distintos**, que llamo γ0 y γ2.

* Con los 29 vevs encendidos todos los pares extra pueden tener masa. **No queda ningún triplete ligero**, al contrario que en el contenido 28.
* Los órdenes son altos. En γ2 los últimos pares e y L esperan a 7 vevs. En γ0 un par e no recibe masa ni con 10 vevs.

## 2b. El recuento de F

**Qué se cuenta.** Con la Z₄ᴿ conservada, W = 0 y quedan solo las 22 ecuaciones de los campos de fase 2. Las direcciones son los vevs encendidos menos 11.
Con coeficientes genéricos, si hay más ecuaciones que direcciones no hay solución con esos vevs distintos de cero. Es el teorema de Bernstein.

**Cómo.** Un árbol completo recorre los subconjuntos de los 29 vevs. Cada condición entra como corte exacto: D = 0, solo hipercarga sin romper, masa de todos los pares, rango 3 en up, down y leptones.
Las masas se admiten **a cualquier orden**, que es lo más favorable al «sí». Los términos de F son monomios reales de hasta 99 vevs, con todas las reglas.

| caso | F hasta | masas hasta | resultado |
|---|---|---|---|
| γ0 | 99 vevs | cualquier orden | ningún subconjunto; mínimo +1 |
| γ2 | 99 vevs | cualquier orden | ningún subconjunto; mínimo +1 |
| γ2 | 10 vevs | 10 vevs | ningún subconjunto |
| γ0 | – | 10 vevs | falta la masa de un par e |
| γ0 y γ2 | 20 vevs | cualquier orden | algún conjunto pasa |

* **La última fila no es una salida.** En los tres conjuntos de γ2, a 10 vevs quedan sin masa entre 6 y 11 pares extra, y hay ecuaciones con un solo término. El de γ0 no lo he evaluado.
* **Comprobación:** otro programa rehace el paso final con un método distinto y da +1 exacto en los dos casos. También revisa los 3 627 monomios añadidos, uno a uno, sin fallos. No repite la
  deducción de los cortes ni la tabla de términos hasta 10 vevs.
* Repetí las dos búsquedas con otro orden aleatorio de cortes: mismo resultado.
* En un subconjunto de γ2 el número de ecuaciones cuadraba, pero seis de ellas abarcaban menos de seis dimensiones. Lo descartó la condición fuerte.

**¿Atan los SU(2) ocultos las ecuaciones entre sí?** Era la duda más seria, porque el margen es de una sola ecuación. La he mirado campo a campo (`z4r_e16b_hidden.py`):

* Una raíz oculta rota quita una ecuación solo si su fase bajo γ es 2, y quita una dirección solo si es 0. Aquí **las cuatro raíces tienen fase ±1** en los ocho conjuntos.
  Su relación afecta solo a campos cuyas F ya son cero. No se pierde ninguna ecuación.
* Dos coeficientes estarían atados solo si un multiplete tuviera varias componentes en juego. Pasa en un triplete (campos 16 y 19), con una componente encendida y la otra como ecuación, y sus
  monomios no se repiten. Los campos 96 y 98 son dos dobletes distintos. No hay campos cargados bajo los dos SU(2).
* Sí hay un término que la simetría anula: la componente neutra de un triplete (campo 187) con solo singletes. Está quitado del recuento.
* El contenido 10 no tiene grupo oculto no abeliano.

## 3. D = 0 con todos los generadores

En E16B8B00F3E2 los vectores sin masa son los del Modelo Estándar y dos SU(2) ocultos. En ninguno de los dos contenidos hay raíces extra con hipercarga, así que la duda de `lean-fine` no se aplica.
No he comprobado D = 0 de las raíces ocultas conjunto a conjunto: no hizo falta, porque exigir menos favorece el «sí».

## Contenido 10

* Seis γ dan la Z₄ᴿ limpia. En cinco, la matriz down no llega a rango 3 ni con todos los vevs y a cualquier orden. **Queda una**, con 42 vevs y 37 ecuaciones.
* En ella hay al menos un conjunto con 25 vevs y 14 ecuaciones para 14 direcciones. El recuento no lo excluye.
* **Tal como está no sirve.** A 10 vevs faltan 3 pares e, 3 L, 4 d y los dos tripletes débiles, y con los términos reales las 14 ecuaciones solo abarcan 8 dimensiones.
* Buscar conjuntos con masas a 7 vevs no terminó: ni con F hasta 7 vevs ni hasta 99. No sé si existe uno mejor.

## Límites

* **«Genérico» es una hipótesis.** Los coeficientes de la cuerda no son libres. En el contenido 28 hay ceros que ninguna regla conocida explica. Con margen +1, bastaría un cero así bien colocado, o una
  relación entre coeficientes, para cambiar el «no».
* Solo γ con γ⁴ = 1 sobre los campos. No he mirado las de orden 8.
* Solo vacíos sin ningún otro U(1) sin romper. Con uno oculto de más hay una dirección más; no está contado.
* No he mirado las γ que permiten QQQL y uude (144 conjuntos en E16B8B00F3E2, 44 en el contenido 10). No son la Z₄ᴿ del MSSM.
* D = 0 y los cortes usan programas lineales en coma flotante; los exponentes y las etiquetas son enteros.
* «Ninguna solución exacta» no impide una energía muy pequeña si la ecuación que sobra nace a orden alto. No lo he calculado.
* No se han calculado tamaños de masas, fuerzas ni neutrinos.

## Títulos propuestos para el registro

* **R7440** (`numerical`) *E16B8B00F3E2 and content 10: the phases of the half turn with W -> -W agree with plane_exchange_action.py up to a character of the known labels (two derivations).*
* **R7441** (`numerical`) *E16B8B00F3E2: 16 gammas of order 4 give the clean Z4^R of the MSSM; 8 sets of 29 vevs and 22 F equations, two up to hidden Weyl reflections; no light colour triplet.*
* **R7442** (`numerical`, generic coefficients) *E16B8B00F3E2: over all subsets of vevs that keep the clean Z4^R with Cartan D = 0, only Y unbroken, every extra pair massive and ranks 3 at any order, F
  equations exceed flat directions by at least one; no F = 0.*
* **R7443** (`numerical`) *The hidden SU(2) x SU(2) roots have odd phase under these gammas: they relate no two of the 22 equations and no coefficients.*
* **R7444** (`numerical`) *E16B8B00F3E2, second gamma: no subset either with F terms and masses both cut at ten vevs.*
* **R7445** (`numerical`) *Content 10: only one of the six clean gammas allows down rank 3.*
* **R7446** (`numerical`) *Content 10, that gamma: a set of 25 vevs has 14 equations for 14 directions at any order, but ten vevs leave twelve extra states without a mass partner.*

## Siguiente paso

1. **Contenido 10:** acabar la búsqueda con masas a 7 y 8 vevs. El árbol visita ya 5·10⁸ nodos por ronda; hace falta una poda mejor, por ejemplo ramificar primero por las listas de vevs necesarios.
2. **E16B8B00F3E2:** solo merece volver si `higher-couplings` puede dar coeficientes exactos de este contenido. Tiene un solo estado de torsión (d = 1), así que su método se aplica. La pregunta concreta es si
   alguno de los términos cúbicos o cuárticos de W que entran en F es cero.
3. El recuento sirve para otros modelos de los casos 5, 6, 12, 20 y 21. Tarda entre 2 y 10 minutos con unos 30 vevs.

## Cómo repetirlo

Desde `agents/opus-5.5-high`, con `PYTHONPATH=scripts;../../src` y Z una carpeta de trabajo:

```
z4r_e16b_phases.py wide:41:0:1 Z/E.pkl          (contenido 10: 78:10:0:1 Z/T.pkl)
z4r_e16b_gamma.py Z/E.pkl Z/Eg.pkl
z4r_e16b_hidden.py Z/E.pkl Z/Eg.pkl clean
csc /o+ /platform:x64 /out:Z/enum.exe scripts/z4r_e16b_enum.cs
z4r_e16b_all.py Z/E.pkl Z/Eg.pkl clean 0 10 0 99 Z/enum.exe Z/a0_99.pkl      (γ0; γ2 con 2)
z4r_e16b_certificate.py Z/E.pkl
z4r_e16b_eval.py Z/T.pkl Z/Tg.pkl clean 0 Z/T0.pkl 10 10
```

`z4r_e16b_sets.py` es la primera versión, con programa entero: da +1 en γ0 y no terminó en γ2. `z4r_e16b_count.py` contiene la tabla de términos.
Datos: `data/z4r_e16b.json` (fases, γ y todos los cortes). Memoria máxima 108 MB en los cálculos terminados. `ruff check` pasa. No se ha corrido pytest ni Lean.

---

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
