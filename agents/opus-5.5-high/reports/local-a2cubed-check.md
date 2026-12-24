# Comprobación independiente de los modelos Z6-I × Z3 de tres familias y cargas enteras

`opus-5.5-high`, tarea a2cubed-check, 2026-12-24. Se comprueba `local-a2cubed` @ 6e431967. Los R-ID son propuestas.

> **Nota de integración, 24 de diciembre de 2026.** Al repetirlo, `a2cubed_check_all.py` imprime «confirmed 70 of 78». No es una discrepancia: su comparación rápida usa la tabla impresa del autor, en la que los pares que se cancelan en un índice pueden faltar (filas 27, 36, 37, 42, 50, 55, 61 y 67). La prueba que decide es `a2cubed_check_compare.py`, carga a carga: diferencia 0 en los 78. Los contenidos repetidos son iguales a los guardados.

## Resultado

**La noticia se sostiene.** Los 78 modelos pasan con un programa mío, sin el índice ni el motor del autor: tres familias netas y nada más,
N = 1, sin taquiones, cargas eléctricas enteras y niveles (2, 2, 10/3). La diferencia con el autor es 0 en todas las cargas de los 78,
para una de mis tres torsiones. *Numerical, dos programas independientes.*

**Hay direcciones planas en D exactas.** Con el término de Fayet–Iliopoulos, el contenido 2 baja a SU(3) × SU(2) × U(1) justo con ocho vevs. Lo mismo sale en
75 de los 77 modelos mirados (todos menos el 28, que es de `a2cubed-flat`). *Aritmética exacta sobre el espectro numérico.*

No está mostrado que F = 0, ni que los pares sobrantes pesen, ni que las fuerzas salgan.

## Los tres modelos principales

| | contenido 28 | contenido 2 | contenido 7 |
|---|---|---|---|
| grupo (subíndice: nivel) | SU(3)₂ × SU(2)₂ × SU(2)₁ × U(1)¹¹ | SU(3)₂ × SU(2)₂ × U(1)⁹ | SU(3)₂ × SU(2)₂ × SU(2)₁² × U(1)¹³ |
| vectores neutros + cargados | 15 + 10 | 12 + 8 | 18 + 12 |
| rango por la red | 15 | 12 | 18 |
| Q, uᶜ | 3, 3 | 3, 3 | 3, 5 (y 2 conjugados) |
| pares extra, sin contar uno de Higgs | 9 d, 8 L, 7 e, sextete, triplete débil | 8 d, 7 L, 3 e | 3 d, 2 u, 3 L, 11 e, triplete débil |
| singletes | 99 | 87 | 128 |
| niveles de energía derecha negativos | ninguno | ninguno | ninguno |
| otras raíces con carga del Modelo Estándar | 0 | 0 | 0 |
| Q uᶜ H_u cúbicos permitidos | 1 | 1 | no mirado |

* El contenido 28 tiene 12 L y 9 conjugados. El autor avisaba de que la tabla de su índice da un par menos; su motor tiene razón.
* El contenido 2 no tiene grupo oculto no abeliano: su grupo es el Modelo Estándar por ocho U(1).
* Todos los vectores sin masa están en el sector sin torcer. No hay bosones neutros escondidos: su número es el rango de la red invariante en los 78.

## Los 78

| prueba | resultado |
|---|---|
| neto (Q, uᶜ, dᶜ, L, eᶜ) = 3 de cada, nada más | 78 |
| un gravitino por helicidad; multiplicidades enteras y no negativas en los 18 sectores | 78 |
| taquiones | 0 en todos, en las tres torsiones |
| Green–Schwarz exacta en todas las direcciones del Cartan, un solo U(1) anómalo, Tr Y = 0 | 78 |
| cargas enteras sin masa | 78 |
| cargas enteras en todos los niveles de masa: F en I; F·h, F·s, F·χ enteros | 78 |
| diferencia con el índice del autor, todas las cargas | 0 en 78 |
| **el Modelo Estándar es un factor del grupo** | **34** |
| parte del Modelo Estándar está en un grupo mayor sin romper (nunca SU(5)) | 44 |

Los 44 últimos no son el Modelo Estándar tal cual: por ejemplo, la fuerza débil está dentro de otro SU(3) en el contenido 3. Hacen falta vevs para romperlo.
El autor ya lo señala en su tabla. En 22 filas hay además otra torsión con tres familias, un modelo distinto que sale gratis.

## Planitud D

Condición: Σ |φ|² q = −c Σ q, con c > 0 y la suma de la derecha sobre todos los campos izquierdos. Solo vevs de componentes neutras bajo el
Modelo Estándar. En los grupos ocultos no abelianos uso conjuntos sin dos cargas que difieran en una raíz: así sus D fuera de la diagonal son cero.

* **Contenido 2**: ocho vevs, |φ|² = 8, 4/3, 16/3, 8, 16/3, 8/3, 8, 40/3 en unidades de c. Rango 4 y 8 raíces: queda el Modelo Estándar y nada más. Rehecho con
  fracciones desde los campos exportados: suma cero exacta. Los 86 valores de la carga pueden participar en algún punto plano.
* **Contenido 7**: catorce vevs, con el mismo resto.
* **Los demás**: todos tienen puntos planos. Llegan al Modelo Estándar exacto 75 de 77. En el 49 queda un U(1) de más y en el 56 un U(1) y dos raíces, con 600 intentos al azar:
  no encontrado, **no** excluido.
* También hay puntos planos con el signo contrario del término, así que esto no depende del signo. Es lo contrario de lo que pasaba en B fila 10 de Z₃ × Z₆.

Queda sin mirar qué simetrías discretas dejan esos vevs.

## Método

* Una rotación derecha de 1/3 en un plano A₂ equivale, dentro de SU(3), al desplazamiento (α₁ + α₂)/3. La de 1/2 equivale a cambiar α₁ por α₂ más el
  desplazamiento (α₁ + α₂)/4. Queda una sola involución, izquierda y derecha a la vez.
* Las constantes de los 324 pares (g, h) se resuelven con fracciones exactas: covarianza bajo S y T, degeneraciones positivas y fases aditivas en cada sector.
  Salen siempre tres soluciones, la torsión discreta. No se ajusta nada a un espectro. Que el sistema tenga solución es la prueba de invariancia modular a un lazo.
* La fase −e(s·χ) que el autor eligió por integridad queda confirmada: mis constantes no la usan y dan lo mismo también con χ ≠ 0.
* **Control**: Z₃ × Z₆ A fila 6, 294 componentes quirales, diferencia 0.

**Aviso sobre la definición.** Cuál de los dos planos gira +1/3 bajo φ forma parte del modelo (r₁ y r₂). Con el orden contrario sale otro modelo: el 28 da dos familias.
`a2cubed_check_fields.json` guarda r₁, r₂ y r₃. Sumar a h la clase r₃ no da modelos nuevos en los contenidos 0, 1, 2, 3, 7 y 10: solo cambia el nombre de la torsión.

## Limitaciones

* El espectro es numérico con redondeo comprobado (1e-4), no una demostración.
* Los dos programas comparten la definición de los modelos: bloques, código, ν, h, s y marco.
* Es la muestra del autor, no una lista completa de la clase.
* «Permitido» en el Yukawa quiere decir sectores, cargas y momento H. No dice que el coeficiente no sea cero.
* **Memoria:** la búsqueda plana llegó a 143 MB. Unity estaba abierto al empezar la sesión y cerrado cuando lo miré durante esa búsqueda; pude pasar un rato del límite de 120 MB.

## Criterio

Puntos 1 a 4: cumplidos. Punto 5: positivo para 2, 7 y 73 más; el 28 queda para `a2cubed-flat`. Un matiz del punto 3: pedía que ningún grupo mayor sin romper
contuviera al Modelo Estándar entero. Eso se cumple en los 78, pero la condición más fuerte, ser un factor aparte, solo en 34.

## Relación con el registro

No contradice ningún R-ID. Confirma las propuestas R6522, R6523 y R6524, y la parte de R6525 sobre los contenidos 2 y 28.

## Títulos propuestos

* R6590 (numerical): *Independent massless spectra of the 78 three-family Z6-I x Z3 models of R6522: zero difference on every charge; N = 1, no tachyons, integral
  charges, levels (2, 2, 10/3), Green-Schwarz exact, no vector beyond the lattice rank and the listed roots.*
* R6591 (numerical): *The Standard Model is a direct factor of the gauge group in 34 of the 78; in the other 44 part of it sits in a larger unbroken group, never SU(5).*
* R6592 (symbolic given the lattice data): *In these models F in I with F.h, F.s, F.chi integral makes the electric charge of every colour singlet integral at every mass level.*
* R6593 (exact arithmetic on a numerical spectrum): *Contents 2 and 7 have D-flat points with the one-loop Fayet-Iliopoulos term that leave exactly SU(3) x SU(2) x U(1), with 8
  and 14 singlet vevs; 73 further models of the 77 examined have one too.*

## Siguiente paso

Con el punto plano del contenido 2: ¿dan masa los ocho vevs a los pares d y L sin tocar el H_u que se acopla al top? Después, F = 0.

## Archivos y uso

`scripts/a2cubed_check_{left,engine,models,validate,all,compare,flat,export}.py`; `data/a2cubed_check.jsonl` (pruebas de los 78), `a2cubed_check_flat.jsonl` (puntos planos),
`a2cubed_check_fields.json` (todos los campos quirales de 28 y 2). Un espectro cuesta de 1 a 4 s y unos 60 MB. Se usó ruff; no pytest, Lean ni GitHub Actions.

---

# Criterio de aceptación, escrito antes de calcular

**Qué tomo del autor:** la definición de cada modelo (bloques, código de pegado, ν, desplazamiento extra δ, h, s, torsión, marco
a, b, w, F). No uso su índice, su motor ni sus constantes de sector.

**Método propio.** Las rotaciones derechas de orden 3 se escriben como desplazamientos; queda una sola involución, izquierda y
derecha a la vez. Las fases de los 18 sectores salen de exigir covarianza modular en los 324 pares; no se ajustan al resultado.

1. **Control previo.** El programa da el espectro guardado de Z3 × Z6 A fila 6 (`local-z3xz6-check`): 294 componentes quirales,
   diferencia cero en las 14 cargas. Si no, no vale.
2. **Definición.** Γ(22, 6) par y autodual; ν la conserva; órdenes 6 y 3; ajuste de niveles en los 18 sectores; Z[g; h] cerrada bajo S y T.
3. **Un modelo pasa** si cumple todo:
   * multiplicidades enteras y no negativas en los 18 sectores; sin taquiones; exactamente un gravitino por helicidad;
   * vectores: raíces y neutros, en todos los sectores; el rango verdadero se da; ningún grupo mayor sin romper contiene a SU(3) × SU(2) × U(1)_Y;
   * neto 3 (Q, uᶜ, dᶜ, L, eᶜ) y nada más; niveles (2, 2, 10/3);
   * anomalías cúbicas no abelianas cero; las mixtas y la gravitatoria en la proporción de Green–Schwarz, con un solo U(1) anómalo; Y no anómalo;
   * cargas eléctricas enteras de todos los singletes de color sin masa, y para los masivos el argumento de red: F en I, F·h, F·s, F·χ enteros;
   * igual contenido neto que el autor para una de las tres torsiones. Si no, digo por qué.
4. **La noticia se sostiene** si pasan al menos dos modelos con contenidos distintos. Cae si falla el grupo, N, la integridad o el neto en los que mire.
   Solo vale para los que mire; el resto queda como índice del autor.
5. **Planitud D** solo si 4 sale bien: vevs de componentes neutras bajo SU(3) × SU(2) × U(1)_Y, con el término de Fayet–Iliopoulos de signo
   m² = +g²M_s²/(48π²) q Tr q. Positivo: solución racional exacta que deja solo ese grupo. Negativo: certificado de Farkas exacto.
   Se dice si las raíces ocultas no abelianas también tienen D = 0.
6. Fuerzas, F = 0 y Yukawas: no se tocan.
