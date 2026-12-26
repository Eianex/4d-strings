# SU(3)⁷: de la ruptura a un vacío

> **Nota de integración (26 de diciembre de 2026).** El SU(3) oculto no es puro: lleva un adjunto quiral P_Z sin masa a todo grado (b = 6, no 9), con dirección plana propia, no contada entre las cuatro.

Tarea `su3-7-vacuum`, `opus-5.5-high` (Opus 5.6), 26 de diciembre de 2026. IDs propuestos R7960 a R7969 (solo propuestas). Sin PR.
Lectura CNcNNW: color = diag(Y1, Y3bar), fuerza débil en X3, parte derecha en X1, familias = triplete de X2, hipercarga 6Y = (4,−2,−2) en X1 y (−1,−1,2) en X3.

## 1. Resultado en corto

Primero lo que cae:

* **Dos de los cuatro términos cúbicos del informe anterior son cero exacto**: det E_i y P_iE_iF_i. Los puntos de R7944 y R7945 (V = 4·10⁻¹²⁶) son ceros
  de un W cúbico que no es el del modelo. No valen como vacíos del modelo. La regla R de R7947 asignaba mal D y E.
* **El único vacío exacto deja todos los estados extra sin masa.** Tal cual no es nuestro universo.

Lo que se sostiene, sin sortear ningún coeficiente:

* **Existe un vacío exacto a todo orden de perturbación con el grupo exacto SU(3)×SU(2)×U(1)_Y** (más el SU(3) oculto puro). Son todos los neutros de A, B1, D2
  y E2 encendidos. F = 0 lo fuerza una simetría R discreta, sea cual sea el valor de los coeficientes. D = 0 con V_D = 2·10⁻¹²³.
* **Es el único.** Si F = 0 ha de salir solo de reglas de selección, no hay otro conjunto de campos con ese grupo. La lista de casos es finita y está recorrida.
* Le quedan 4 direcciones planas complejas.
* En él, ni los extra ni el quark top reciben masa a ningún orden. Romper solo la simetría R permitiría masa a todos los extra salvo tres e y tres dobletes.

Preguntas finitas de los criterios añadidos:

| pregunta | respuesta | qué enseña |
|---|---|---|
| P1. ¿Hay un vacío exacto con el grupo del Modelo Estándar, sin coeficientes desconocidos? | **Sí, y uno solo** | el modelo se puede leer sin sorteos |
| P2. ¿Da masa a todos los estados extra? | **No** (falla en los siete sectores) | hace falta romper la simetría R o encender campos cuyas ecuaciones F dependen de números que no sabemos |
| P3. ¿Hasta qué orden es exacto el punto especial del informe anterior? | **Hasta grado 13; en grado 14 ya hay un término permitido** | no es exacto a todo orden |
| P4. ¿Qué fuerza la familia como triplete gauge? | El término arriba D1D3 da masas **1 : 1 : 0** | ese término solo no puede dar c/t; el top grande tiene que venir de un singlete de familia |

## 2. Signos (R7960, numerical)

Los dos signos que se habían fijado con anomalías salen de la función de partición, con sumas de Gauss y cocientes de theta, sin anomalías ni motor
(`su3_7_signs.py`). La traza de g⁻¹ da módulo ½ exacto. En el sector g² sobreviven los 27 que ya se usaban. En g³ sobreviven los adjuntos (1+ω) y C (1+ω̄), y no
sobrevive (3̄,3,3) (ω+ω̄ = −1). **Coinciden con los dos signos anteriores.** El contenido de campos no cambia.

## 3. Términos cúbicos (R7961, symbolic: argumento a mano y comprobación con un caso conocido)

* **Exacto:** W₃ = B1B2B3 + Σ_i B3[P_i, C], con un solo coeficiente común. Sale de la supersimetría N = 2 del orbifold por g³.
* **Cero exacto:** det E_i, P_iE_iF_i, A³ y D_i³. Lo impide el momento derecho de Cartan en el marco en que g² es un desplazamiento.
* Comprobación: el cociente conocido Θ₁/Θ₀ = 1/2 del orbifold simétrico en T = e^{2πi/3} exige que ⟨σσσ⟩ se anule ahí.

## 4. Reglas exactas y lista de términos (R7962, symbolic)

`su3_7_rules.py`. Con n_X = número de campos X en el término:

1. trialidad cero en los seis SU(3) y n₁ + 2n₂ + 3n₃ ≡ 0 mod 6 (sectores g, g², g³);
2. k_i = (suma de H_i) − 1 es un entero ≥ 0 en cada plano;
3. n_B1 + n_E + n_P = 1 + 3m₀, con 0 ≤ m₀ ≤ k₁;
4. n_B2 + n_A + n_B3 + (n_C + n_P + n_F)/2 = 2 + 3m, con m ≥ 0;
5. k_i = 0 si ningún campo del término ve girar el plano i.

Contenidos permitidos por grado: 4 (grado 3), 34 (4), 105 (5), 289 (6) y 937 (7). En los grados 4, 5 y 6 los invariantes no abelianos de los contenidos con a lo sumo dos
campos de color se han construido con tensores (`su3_7_w.py`, `su3_7_poly.py`). En los neutros actúan 8, 14 y 40 contenidos de grado 4, 5 y 6. En grado 7 solo están contados los contenidos.
Los contenidos hechos solo de campos A, B, C y P más allá de W₃ se quitan por N = 2 (argumento físico, *heuristic*). El vacío exacto no usa ese paso.

## 5. El vacío exacto (R7963, symbolic + numerical)

Vacío S = {A, B1, D2, E2}: 3 + 6 + 6 + 9 = 24 escalares neutros. **Prueba de F = 0 a todo grado, a mano:**

* Un término hecho solo de S necesita trialidad cero en X2, la de familia. La llevan B1 (3) y E2 (3), así que n_B1 + n_E2 ≡ 0 mod 3.
* La regla 3 pide n_B1 + n_E2 ≡ 1 mod 3. Las dos cosas a la vez son imposibles, luego W = 0 en S.
* Con un campo X fuera de S, la misma cuenta define una carga r (módulo 3) con r(W) = 1. Vale 0 en A, B1, D2, E2, F1, F3; 1 en C, P, D1, D3, E1, E3, F2; 2 en B2, B3. F_X
  solo puede no ser cero si r(X) = 1.
* Los neutros con r = 1 son C, P y F2, que son de sector impar (g o g³). La regla 1 exige un número par de esos campos, así que F_X = 0 también en ellos.

El programa `su3_7_cert.py` da el mismo resultado: 41 certificados exactos de retículo, uno para W y uno para cada neutro de fuera.
**D = 0:** se parte de enteros en S y se aplica un elemento del grupo complexificado, que no toca F = 0. Con 60 cifras, D máximo 3·10⁻⁶² en los 48 generadores que actúan y V_D = 2·10⁻¹²³.
**Grupo:** 12 generadores sin romper. El mayor autovalor «cero» es 2·10⁻⁶² y el menor no nulo 8,6·10⁻³ (vev mayor 0,3). Datos en `data/su3_7_exact_vacuum.json`.
No hay U(1) anómala (todo el grupo es semisimple), así que no hay término de Fayet-Iliopoulos que lo mueva. No están incluidos los efectos no perturbativos.

**Unicidad (R7964, symbolic + numerical).** Un punto D = 0 con solo U(1)_Y sin romper es estable, y entonces (Hilbert-Mumford) las cargas de los campos encendidos tienen rango 6 y
una relación con todos los coeficientes positivos. En ese caso las desigualdades de las reglas siempre se pueden cumplir, y un término está permitido si y solo si lo está en el retículo de cargas.
Los conjuntos posibles son núcleos de caracteres de orden primo. `su3_7_lattice.py` los recorre todos, salvo permutaciones de índices: 186 conjuntos con D = 0 posible y **2 planos**: S y S sin A.
Sin A el grupo sin romper tiene dimensión 22. Queda S. Los primos 5, 7, 11 y 13 no dan ningún caso, y el índice está acotado por 16. Cada caso descartado lleva un certificado racional;
la cota 16 es numérica (elipsoide, 16,006).

Límite de la unicidad: «permitido» no es «distinto de cero». Podría haber otro vacío si algún coeficiente permitido se anula o si varios términos se cancelan. Eso depende de números que no sabemos.

## 6. Masas en ese vacío (R7965, symbolic)

Parejas extra tras quitar los Goldstone (`su3_7_unique.py`, prueba de retículo, a todo grado):

| sector | parejas comidas | con masa permitida | **sin masa a todo orden** |
|---|---|---|---|
| Q | 0 | 0 | 1 |
| u | 0 | 0 | 1 |
| d | 0 | 0 | 6 |
| e | 2 | 0 | 6 |
| dobletes | 1 | 6 | 15 (uno podría ser el Higgs) |
| octetes | 1 | 0 | 2 |
| triplete débil | 0 | 0 | 1 |

* Los 6 dobletes pesados toman masa del término cúbico exacto B1B2B3. Entre ellos están los H_u de B2 y B3, los únicos que acoplan con el top.
* Neutros: de los 64, 20 los comen los bosones gauge, 12 (B2, B3) pueden tener masa y **32 quedan sin masa a todo orden** (4 son las direcciones planas).
* **Choque con el experimento, válido para cualquier coeficiente.** Con esos extra ligeros, a un lazo b₃ = +12, b₂ = +20, b₁ = +26,4. Si pesan 1 TeV, la fuerza fuerte diverge hacia 400 TeV. Para llegar
  a la escala de la cuerda sin divergir tendrían que pesar en común más de unos 2·10¹⁵ GeV (*heuristic*: un lazo, compañeros a 1 TeV).
* **Qué falta para darles masa.** Si solo se rompe la simetría R (por ejemplo, por condensación del SU(3) oculto puro), quedan permitidas las masas de Q, u, las seis d, los octetes, el triplete débil y todos los
  dobletes menos tres. Tres parejas e y tres dobletes (las de C) siguen protegidas por la paridad de sector (C, P, F impares). El tamaño de esas masas no está calculado.

## 7. Yukawas y familias (R7966, R7967)

Q (en D1) y u^c, d^c (en D3) son los dos 3̄ del SU(3) de familia.

* **Primer término sin singletes de familia:** D1D3·A E2·B2 (o B3), grado 5, con **un solo invariante, antisimétrico en familia** (comprobado con tensores). Para los quarks de tipo arriba da
  masas 1 : 1 : 0 para todo valor de los vevs y del coeficiente (*numerical*). Medido: c/t ≈ 0,004. Ese término solo queda descartado como origen del top.
* **Término de grado 4:** B2 D1 F1 P (y B2 D3 F3 P). F1 y F3 son singletes de familia, así que solo dan masa a **una** familia. Es el único origen posible de un top grande y separado. Patrón: y_t ~ v, y_c e y_u ~ v²
  (*heuristic*). Que y_u sea mucho menor que y_c no lo fuerza nada.
* Abajo: hay seis d^c en D3 (dos por familia) y el patrón depende de cuáles queden ligeros. No hay predicción.
* Leptones: el término cúbico exacto B1B2B3 también es antisimétrico en familia. Solo él, dos masas iguales y una cero.
* **En el vacío exacto el top no tiene masa a ningún orden:** solo acopla con H_u de B2 y B3, que son pesados.

**Protón en el vacío exacto (R7968, symbolic).** Con quarks de las tres familias gauge (D1, D3) no hay u^c d^c d^c, QQQL ni u^c u^c d^c e^c a ningún orden: todos llevan al menos dos F1 o F3. Sí está permitido
Q d^c L (grado 5), o sea que la paridad R no es exacta y falta decir quién es L. Los F siguen siendo ligeros, así que esto no prueba que el protón sea estable.

## 8. Las trece comprobaciones: elegidos contra reproducidos (R7969)

Solo cuenta lo que vale para todo valor de los coeficientes desconocidos. No hay sorteos ni ley A o B porque nada de esto depende de ellos.

| | comprobación | vacío exacto |
|---|---|---|
| 1 | grupo y tres familias | **pasa** |
| 2 | cargas enteras | **pasa** (del informe anterior) |
| 3 | μ ≤ m_S | **pasa** (hay dobletes sin masa a todo orden) |
| 4-5 | fuerzas | falla |
| 6, 7 | protón de dimensión 5 y 6 | sin decidir (F ligeros) |
| 8 | parejas extra pesadas | falla |
| 9 | y_t ≥ 0,4 | falla (cero) |
| 10 | charm/top, up/top | falla (los tres sin masa) |
| 11, 12 | bottom/top, tau/bottom | falla (no hay top; el resto depende de números desconocidos) |
| 13 | neutrinos | sin decidir (no hay candidato pesado fijado) |

Filas estrictas: ninguna de las nueve masas cargadas y ninguna de las dos diferencias de oscilación sale.
**Recuento: 0 números ajustados y 4 direcciones planas complejas libres (8 números reales), más el dilatón, contra 3 comprobaciones de 13.**

## 9. Literatura (solo lo abierto: páginas de resumen en arXiv)

* hep-th/9610106 (clasificación de modelos de tres familias SO(10) y E₆): orbifolds asimétricos Z₆, E₆ a nivel 3, un solo adjunto. Es lo más cercano en construcción.
* arXiv:1012.1690 y 1104.0765: E₆ con tres generaciones, orbifolds asimétricos Z₁₂ que permutan los tres E₆ de un retículo E₆³.
* arXiv:1304.5621 y 1311.4687: retículos para orbifolds asimétricos Z₃ y modelos de tres generaciones con el grupo del Modelo Estándar o el izquierda-derecha; uno tiene simetría gauge de sabor.
* hep-ph/0305002: trinificación SU(3)³ con tres familias en un orbifold Z₃ simétrico de E₈×E₈′.

En esos resúmenes y en dos búsquedas no aparece el grupo SU(3)₁³×SU(3)₂⁴. **No encontrado** no quiere decir que sea nuevo.

## 10. Calculado, supuesto y límites

* **Calculado sin coeficientes:** signos, reglas aplicadas, certificados, unicidad, masas prohibidas, carga r.
* **Supuesto:** las reglas 3 y 4 se deducen a mano del momento derecho y no están en Lean. Todo lo exacto de aquí se apoya en la regla 3 (módulo 3), la trialidad y el sector.
* La unicidad es para la lectura CNcNNW y para el grupo exacto. Las otras lecturas no se han mirado.
* **Descartado durante la tarea.** (a) Hice unas búsquedas de ceros con coeficientes sorteados antes de la orden «sin ruleta»; se pararon, el programa está fuera de la rama y no cuentan. (b) Encontré decenas de conjuntos
  «planos» con grupo del Modelo Estándar en doble precisión; eran falsos: su órbita no es cerrada y el redondeo la abandonaba. Lo destaparon las 60 cifras. `su3_7_supports.py` ya los rechaza. (c) Una nota mía decía que
  {A, B1, D2, E2} dejaba un grupo de dimensión 24; estaba mal.
* No se han corrido pytest ni Lean. Solo los programas citados y `ruff`.

**Correcciones propuestas al registro:** R7944 y R7945: falso como vacío del modelo (usan det E y PEF, que son cero); quedan como hechos de un W de juguete. R7946: el top sigue empezando en grado 5 entre familias gauge, pero en grado 4 con
F1 o F3. R7947: la regla R estaba mal; con la correcta el primer término F del punto especial está en grado 14 (los otros tres puntos: 8, 7 y 7).

## 11. Títulos propuestos para el registro

* **R7960** (numerical): *SU(3)^7 order-6 model: the two projection signs fixed by anomalies follow from the modular transform of Z(1, g).*
* **R7961** (symbolic): *Its cubic superpotential is B1B2B3 + sum_i B3[P_i, C] with one common coefficient; det E_i, P_iE_iF_i, A^3 and D_i^3 vanish exactly.*
* **R7962** (symbolic): *Exact selection rules of W (H-momentum and right-moving Cartan momentum); 34, 105, 289, 937 allowed contents at degree 4, 5, 6, 7.*
* **R7963** (symbolic, D = 0 numerical): *All neutral components of A, B1, D2, E2 on is a supersymmetric vacuum to every degree of W for any value of the coefficients, with unbroken group exactly SU(3)xSU(2)xU(1)_Y times the pure hidden SU(3); four complex flat directions.*
* **R7964** (symbolic + numerical): *For colour = diag(Y1, Y3bar) it is the only vacuum with that group whose F = 0 follows from selection rules alone.*
* **R7965** (symbolic): *In it 1 Q, 1 u, 6 d, 6 e and 15 doublet pairs, two octets and one weak triplet stay massless to every degree.*
* **R7966** (numerical): *The first top coupling between gauged families is antisymmetric: masses 1 : 1 : 0 for any coefficient.*
* **R7967** (heuristic): *A large top must come from the degree-4 coupling with the family singlets F1, F3, which reaches one family only.*
* **R7968** (symbolic): *In the exact vacuum u^c d^c d^c, QQQL and u^c u^c d^c e^c need at least two of the family-singlet quarks F1, F3; Q d^c L is allowed at degree 5.*
* **R7969** (symbolic): *Exact vacuum: no tuned number, four complex flat directions free, 3 of 13 checks for any coefficient; forces, extra pairs and top fail.*

## 12. Siguiente paso exacto

Pregunta finita: **¿puede la condensación del SU(3) oculto, que rompe la simetría R, dar a los extra una masa por encima de 2·10¹⁵ GeV?** Entradas ya fijadas: nivel del SU(3) oculto, su función beta sin materia y
las cargas r. Sí = el vacío exacto sigue vivo y solo faltan las tres parejas protegidas por la paridad. No = este vacío queda descartado por las fuerzas para cualquier coeficiente. Se responde con una cuenta de una página.
Después, la misma clasificación de `su3_7_lattice.py` en las otras lecturas de SU(3)⁷: es finita y tarda menos de un minuto por lectura.

Para repetir (desde la carpeta de programas, con `PYTHONPATH=../../../src:.`): `su3_7_signs.py`; `su3_7_rules.py 7`; `su3_7_lattice.py 2,3` y con 5, 7, 11, 13; `su3_7_cert.py SALIDA 0,1,…,8,31,…,45`; `su3_7_unique.py SALIDA`.

---

## Criterios (fijados antes de calcular)

Leído antes: `RULES.md`, los informes `su3-7-breaking.md` y `a2-11-build.md`, las secciones 200, 205, 207 y 215 a 221 de la nota y los programas `su3_7_*`.
Nada calculado con código. A mano, antes de escribir esto, he visto que las dos reglas de momento derecho que en la clase A₂³ se llaman
«conservación en el marco del desplazamiento» no se usaron en el informe anterior, y que podrían anular det E_i y P_iE_iF_i. Lo digo porque cambia W cúbico.

1. **Signos.** Los dos signos que se fijaron con anomalías se derivan de la función de partición Z(1, g) por transformaciones modulares
   (sumas de Gauss sobre I*/I), sin usar anomalías ni el motor. Si no salen los mismos, es lo primero del informe.
2. **Coeficientes cúbicos.** Exactos si salen de supersimetría N = 2 del orbifold por g³ o de campos libres; lo demás, «permitido». Un
   coeficiente cero cambia los ceros de F del informe anterior, y se dice.
3. **W.** Términos por contenido de bloques, con toda regla exacta; los invariantes no abelianos se cuentan con caracteres y se construyen con
   tensores. Coeficientes de grado ≥ 4 sorteados, módulo uniforme 0,5 a 1,5 (ley A) y logarítmico uniforme 1/3 a 3 (ley B).
4. **Vacío.** Cuenta solo con F = 0 en todas las componentes neutras, D = 0 en los 48 generadores que actúan, V < 10⁻⁵⁰ con ≥ 34 cifras, y grupo
   exacto SU(3)×SU(2)×U(1)_Y (más el oculto). «Continúa a grado k» = cero certificado de W cortado en k. «A todo orden» solo con una demostración
   por reglas de selección. Búsqueda sin éxito = «no encontrado».
5. **Masas** con orden consistente (masas con ≤ k − 2 vevs, Yukawas con ≤ k − 3), multiprecisión, sin masa si el valor singular es < 10⁻³⁵ del
   mayor de su matriz; Goldstones fuera.
6. **Trece comprobaciones** con la lista y los umbrales de `551d-chosen`: 1 grupo y tres familias; 2 cargas enteras; 3 μ ≤ m_S; 4-5 fuerzas con fallo ≤ 0,5
   en 1/α; 6, 7 protón de dimensión 5 y 6; 8 parejas extra > 2,5 TeV (color) y > 1 TeV; 9 y_t ≥ 0,4; 10 charm/top ≤ 0,03 y up/top en 10⁻⁷–10⁻³; 11 bottom/top en
   10⁻³–0,6; 12 tau/bottom en 0,1–10; 13 ν₃ en 0,03–0,5 eV sin otro neutro ligero que se mezcle. Aparte, sin sumar: las nueve masas cargadas y las dos diferencias
   de oscilación. Dos leyes, por sorteo. «N elegidos contra M reproducidas», con las direcciones planas ajustadas contadas.
7. Solo el experimento y la consistencia matemática excluyen. Presupuesto seis horas, un proceso.

## Criterios añadidos a mitad de la tarea (26 de diciembre, 14:35 UTC, tras las órdenes «sin ruleta» y «solo preguntas finitas»)

Sustituyen a los puntos 3, 4 y 6 de arriba en lo que chocan. Ningún coeficiente desconocido se sortea para buscar o ajustar un vacío. La búsqueda con
sorteo que ya estaba hecha se para y no cuenta. Escrito después de conocer los signos, los coeficientes cúbicos, las reglas exactas y que hay soportes
planos hasta grado 60; antes de tener los certificados de «todo grado» completos y de decidir P2 y P3.

- **P1. ¿Tiene el modelo un vacío supersimétrico exacto a todo orden de perturbación, sin usar ningún coeficiente desconocido, con el grupo exacto del
  Modelo Estándar en el sector que actúa?** Sí = un conjunto de campos S con certificado exacto (retículo o Farkas racional) de que ningún monomio con a lo
  sumo un campo fuera de S está permitido, más un punto D = 0 en ≥ 34 cifras con grupo de dimensión 12. No = demostración de que ningún S rompe del todo.
  Un sí quita la incógnita principal (los coeficientes); un no diría que todo vacío depende de números que no sabemos. Basta un caso; parada al tenerlo.
- **P2. ¿Puede un vacío así dar masa a todos los estados extra?** Lista finita: una pregunta por sector (Q, u, d, e, dobletes, octetes, triplete débil).
  Sí = S y los términos de masa con rango completo permitidos. No = un sector en el que ningún S plano permite el término; se demuestra a mano o con un programa entero que
  añade cortes hasta quedar sin solución (con el grado máximo dicho). Un no enseña que ese vacío exacto no es el nuestro sin un paso más
  (cancelación entre términos de F o rotura de supersimetría). Parada: una respuesta por sector, una hora de cálculo en total.
- **P3. ¿Hasta qué orden es exacto el punto especial del informe anterior?** Respuesta = primer grado con un término F permitido por las reglas exactas.
- **P4. ¿Qué fuerza la familia como triplete de un SU(3) gauge en las matrices de Yukawa?** Respuesta = forma exacta del primer invariante de cada una, para todo
  valor de los coeficientes; se dice si choca con c/t, s/b, μ/τ medidos.
- **Recuento.** «Reproducido» = sale para todo valor de los coeficientes desconocidos. Al lado, número de cantidades libres que quedan (direcciones planas incluidas).
