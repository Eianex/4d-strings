# La permutación 2·3·6 sobre A₂¹¹ construida como modelo de cuerdas

Tarea `a2-11-build`, `opus-5.5-high` (Opus 5.6; la primera parte, hasta los tres espectros sin desplazar, con Fable 5.2), 26 de
diciembre de 2026. IDs propuestos R7920 a R7928 (solo propuestas). Sin PR. Los criterios se subieron antes de calcular (286237e4) y la
enmienda antes de calcular ningún espectro desplazado; los dos están al final sin cambios. Un autor, nadie lo ha revisado.

## 0. Resultado

1. **Se construye y es consistente.** La permutación literal de planos (1)(2)(3)(6) en D = 4 da modelos de cuerda heterótica con
   invariancia modular (defecto < 2·10⁻¹² en los 36 pares), multiplicidades enteras y no negativas, sin taquiones, sin anomalías y con
   N = 1. Hay **tres** sin desplazamiento, uno por giro derecho posible: Z3, Z6-I y Z6-II.
2. **Sin desplazamiento no hay quiralidad, y no puede haberla.** Cambiar de signo todo el espacio de momentos conmuta con el giro,
   invierte las cargas y conserva la helicidad. Grupo SU(3)₂ × SU(3)₃ × SU(3)₆ con Z6-I y Z6-II. Además, de las 12 clases de
   desplazamiento de orden 6 **solo la nula** cumple la igualdad de niveles.
3. **Con un desplazamiento de orden 18 sí hay quiralidad, y un caso conserva el grupo literal.** Con Z6-I o Z6-II y el
   desplazamiento de la clase (3,1,1): exactamente SU(3)₂ × SU(3)₃ × SU(3)₆, rango 6, ninguna U(1), sin anomalías ni taquiones, N = 1, y
   materia quiral neta **3 (1,3,3) + 3 (1,3,6̄) + (1,10̄,1) + 2 (1,1,10)**. La materia girada sale de tres en tres. **No es el Modelo
   Estándar**: con el color en cualquiera de los dos SU(3) quirales quedan sextetes o decupletes de color quirales, sin masa posible.
4. **Otro desplazamiento (clase (3,3,3)) da tres familias netas con las hipercargas medidas.** El grupo es SU(3)₁³ × SU(3)₂⁴ (rango 14).
   Con color y fuerza débil en dos SU(3) distintos con materia común, a cualquiera de los niveles 1 o 2, hay una hipercarga que deja
   **exactamente tres familias completas netas** y nada más quiral. Con los dos a nivel 2 una elección da niveles
   (k₃, k₂, k_Y) = (2, 2, 10/3), o sea k_Y/k₂ = 5/3, y los 358 fermiones sin masa tienen carga eléctrica entera una vez confinado el color.
   *Comprobado con código.* **Lo que falta:** el grupo sin romper es SU(3)⁷; llegar al del Modelo Estándar exige valores de campos que
   no se han buscado, y color, débil e hipercarga están **elegidos**.
5. **Pero ese modelo no es propiedad de la permutación 2·3·6.** g⁶ es allí un desplazamiento solo izquierdo de orden 3; dividiendo
   primero por él la red pasa a tener raíces E₆³A₂² y el giro es de orden 6, intercambia dos E₆ y dos A₂. Construido directamente así, el
   espectro coincide sector a sector (656, 54, 216, 236, 216, 54 estados). Es de una red que ya está en nuestra familia (la de los tres
   E₆ pegados, R7692), alcanzada desde la regla de cuatro. Es el aviso de R173 en un caso concreto.
6. **D = 4 sigue siendo una elección** (R7916): nada aquí la deriva.

| modelo | giro derecho | grupo gauge | quiral | ¿la permutación literal es la estructura? | candidato a Modelo Estándar |
|---|---|---|---|---|---|
| sin desplazar | Z6-I, Z6-II | SU(3)₂ SU(3)₃ SU(3)₆ | no | sí | no |
| sin desplazar | Z3 | SU(3)₁² SU(3)₃³ | no | no: g³ es solo izquierdo | no |
| orden 18, (3,1,1) | Z6-I, Z6-II | SU(3)₂ SU(3)₃ SU(3)₆ | **sí** | grupo y rango, sí (sección 4) | no: sextetes y decupletes |
| orden 18, (3,3,3) y (0,3,3) | Z6-I | SU(3)₁³ SU(3)₂⁴ | **sí** | no: es E₆³A₂² | contenido neto sí, 3 familias; ruptura sin estudiar |

## 1. La red y los pegados (R7920)

`a2_11_build.py glue`. Aritmética exacta.

* Para la permutación σ = (1 2)(3 4 5)(6…11) hay **exactamente 24 códigos** ternarios de dimensión 4 invariantes, autoortogonales, sin
  palabras de peso 3 y con el cociente de A₂³ (búsqueda exhaustiva). Todos con pesos 0¹ 6⁴² 9³⁸.
* Bajo las permutaciones con signos que conmutan con σ son **dos clases de 12**. Se distinguen por cómo actúa σ sobre el grupo de
  pegado Z₃³:
  * **red A**, acción trivial. Ejemplo, código 0: (0,0,0,0,0,1,2,1,2,1,2), (0,0,0,1,2,0,1,2,0,1,2), (0,0,1,0,2,0,1,1,2,2,0), (1,2,0,0,0,0,1,1,0,2,2).
  * **red B**, σ invierte una dirección y permuta las otras dos con signo menos. Código 2: las tres primeras iguales y (1,1,0,0,1,0,2,1,2,0,0).
* El pegado con A₂³ derecha es único en cada clase, porque las 48 isometrías del grupo de pegado se levantan a automorfismos de A₂³ (o,
  en la red B, las 8 que conmutan con el giro). Γ es entera, par y de determinante 1: comprobado.
* **El giro derecho no es libre.** Tiene que actuar sobre el pegado como σ. Las rotaciones de Z6-I y Z6-II plano a plano actúan con
  signos (−,−,+) sin permutar, y **no pegan con ningún código**. En la red A valen los giros con acción trivial (Z3 con N = 1; también
  uno con N = 2 y el giro nulo, no construidos). En la red B, Z6-I y Z6-II pero **intercambiando dos planos derechos** y girando 60° (los
  mismos autovalores 1/6 y 1/3). Es una rotación de A₂³ y cae en el «otro orden» del criterio solo a medias: el intercambio de
  planos derechos era la opción (e) y es lo que cambia respecto a la lectura literal del encargo.

## 2. Consistencia de los tres modelos sin desplazar (R7921)

Motor exacto de R1120 (características exactas, coeficientes en doble precisión).

| | Z3 (red A) | Z6-I (red B) | Z6-II (red B) |
|---|---|---|---|
| levantamiento de g de orden 6 (p·g³p par en todo Γ) | sí | sí | sí |
| defecto de T y S en los 36 pares | 9,9·10⁻¹³ | 8,0·10⁻¹³ | 1,7·10⁻¹² |
| multiplicidades enteras y ≥ 0 (error < 10⁻⁶) | sí | sí | sí |
| estados por debajo de masa cero | 0 | 0 | 0 |
| gravitinos (N) | 1 | 1 | 1 |
| fermiones de Weyl sin masa | 382 | 234 | 234 |
| parte quiral neta | 0 | 0 | 0 |
| tensor cúbico y traza | 0 | 0 | 0 |

La energía del vacío izquierdo en los sectores de g, g², g³ es −1/6, −1/3, −1/2 (R7914). No hace falta doblar el orden.

Materia (además de los adjuntos): en Z6-I, 4 [(3,1,1) + (3̄,1,1)], 3 [(1,3,3̄) + (1,3̄,3)] y (1,3,6) + (1,3̄,6̄); en Z6-II, los mismos
4, 3 y 1 repartidos en otros sectores. En Z3 el sector de g³ trae 16 bosones gauge más: g³ no gira el lado derecho y deshace
los intercambios (2 → 1 + 1 y 6 → 3 + 3). El grupo SU(3)₁² × SU(3)₃³ se deduce por conteo (40 vectores, rango 10): *heuristic*.

**Por qué son vectoriales** (R7922, *symbolic*). −1 sobre Γ conmuta con cualquier rotación. En el lado derecho es una rotación de
180° en los tres planos, que conserva la quiralidad cuatridimensional; en el izquierdo invierte todas las cargas. Con desplazamiento h
lleva el modelo al de −h. Hay quiralidad (en las cargas sobre la red fija) solo si h y −h no son equivalentes.

## 3. Todos los desplazamientos de orden 6, 12 y 18 (R7923)

`a2_11_shifts.py count`. h = v/N con v en la red fija I, módulo I*; condición N h²/2 entero. Exhaustivo en estos tres órdenes.

| N | clases | de orden N | con igualdad de niveles | con h ≁ −h | inequivalentes (Weyl de los tres SU(3), signo global) |
|---|---|---|---|---|---|
| 6 | 12 | 12 | **1** (h = 0) | 0 | 1 |
| 12 | 768 | 756 | 36 | 0 | 2 |
| 18 | 8748 | 8736 | 240 | **240** | 9 |

Los números son los mismos en las redes A y B. (En N = 6 la columna «de orden N» cuenta las doce.) Por tanto **el primer orden que puede
dar quiralidad es 18**. Con el giro derecho de orden 6 g⁶ es entonces un desplazamiento solo izquierdo de orden 3.

## 4. Los nueve modelos de orden 18 con Z6-I (R7924, R7925)

`a2_11_shifts.py run`, `a2_11_read.py`. Los nueve pasan: invariancia bajo T en cada sector < 10⁻¹² (S se comprobó entre sectores solo
en 10 pares del modelo (3,1,1): peor 7·10⁻¹⁴, y en 8 de ellos el motor llega al par destino por el mismo camino, así que no prueban nada), multiplicidades enteras, 0 taquiones, N = 1, anomalías canceladas o de Green-Schwarz.

| clases (raíces positivas que quedan en los ciclos 2, 3, 6) | raíces de la red tras dividir por g⁶ | grupo | Weyl | materia quiral neta |
|---|---|---|---|---|
| (3,1,1) | D₄³A₂² | SU(3)₂ × SU(3)₃ × SU(3)₆ | 242 | 3(1,3,3) + 3(1,3,6̄) + (1,10̄,1) + 2(1,1,10) |
| (0,1,1) | D₄³A₂² | SU(3)₃ × (G₂)₂ × U(1)² | 242 | (10,1) + 27 (3̄,1) con cargas + 6 singletes; G₂ sin materia quiral |
| (1,0,3) y una de (1,1,1) | A₅⁴ | Sp(6)₃ × SU(3)₂ × U(1) | 266 | 3(6,1) + 3(14,1) + (1,6) + 7(1,3̄) + 3(1,1), con cargas |
| la otra de (1,1,1) | A₅⁴ | 32 vectores, rango 14; SU(3)₂ y seis SU(2) | 262 | 90 estados netos; el color no lleva carga de ningún SU(2) visto en I |
| (3,3,3) y (0,3,3) | E₆³A₂² | SU(3)₁³ × SU(3)₂⁴ | 358 | sección 5 |
| (3,0,0) y (0,0,0) | A₂¹¹ | SU(3)₂ × U(1)¹² | 214 | solo cargas U(1); el SU(3) no tiene materia quiral |

* **La U(1) anómala.** En las dos filas de A₅⁴ el tensor cúbico es exactamente c·(traza ⊗ métrica) con c = 1/12 (desviación 3·10⁻¹⁴):
  una sola U(1) anómala con las proporciones de Green-Schwarz. En las demás, tensor y traza cero.
* Las parejas de clases que comparten fila dan los mismos números por sector plegado (0, 6, 12 juntos, etc.); que sean la misma teoría
  solo está leído así, salvo (3,3,3), que tiene la segunda construcción.
* **¿Cuándo es la permutación literal la estructura?** En las filas de rango 6 no aparece ningún vector neutro extra: el rango es el de
  la red fija de rango 6. En las de rango 14 el sector de g⁶ aporta ocho Cartan y la lectura 2·3·6 se deshace. Pero también en las
  de rango 6 la red tras dividir por g⁶ tiene otras raíces (D₄³A₂², A₅⁴), así que «permutación de once planos A₂» es
  una presentación de la teoría y no la única.
* Relación entre la primera y la quinta fila: si los tres SU(3)₁ y los tres SU(3)₂ se rompen a sus diagonales, los niveles son 3 y 6 y la
  materia quiral neta de la quinta es la de la primera, conjugada. La cuenta es exacta; que sea un proceso físico de Higgs es una *idea por comprobar*.

## 5. El modelo de las tres familias (R7926, R7927)

`a2_11_second.py run Z6I-swap 0`, `a2_11_sm.py`. Construido por segunda vez sobre E₆³A₂² (palabra 11100, dos E₆ y dos A₂ intercambiados con
signo, h = (ω₄/3; ω₄/3, ω₄/3; 0, 0)). Cierre 2,5·10⁻¹⁴. Factores: Y₁Y₂Y₃ a nivel 1, X₁X₂X₃ y Z a nivel 2. Escribiendo X₃ conjugado:

    neto = (3̄,3̄,3̄)_Y + 2 (3̄,3̄,3̄)_X + (3; X₂X₃: 3,3)_Y₁ + (3; X₁X₂: 3,3)_Y₂ + (3; X₁X₃: 3,3)_Y₃

* **Comprobación a mano del sector sin girar** (*symbolic*). El E₆ fijo da (3̄,3̄,3̄)_Y con fase ±1/3, que casa solo con el plano derecho −1/3: una
  copia. En el par de E₆ la combinación simétrica casa con el plano −1/3 y la antisimétrica (fase 1/3 + 1/2 = −1/6) con los dos planos 1/6:
  tres copias del mismo signo. Es lo que da el motor; una más, conjugada, sale en el sector 3 y deja el 2 neto.
* **Tres dobletes de quark sin mirar la hipercarga.** Para color = X₁ y débil dentro de X₂: tres copias de (3,3) (las tres componentes de Y₂) y
  seis de (3̄,3̄) (2 × las tres de X₃). Neto 3. El 3 es 6 − 3: dimensiones de otros SU(3), no puntos fijos.
* **Hipercarga.** Barrido sobre todos los pares (color, débil) con valores múltiplos de 1/3 (o t = ±1/6, ±1/3, ±1/2, 0 en el débil) en
  los fundamentales. De los 30 pares ordenados de factores con materia, 24 tienen materia quiral con color y en **los 24** existe la
  hipercarga: siempre tres familias completas netas y nada más quiral. Ejemplo con los dos a nivel 2: Y₁ → (2/3, −1/3, −1/3),
  Y₃ → (1/3, 1/3, −2/3), débil → (−1/6, −1/6; 1/3).

| (k₃, k₂) | k_Y posibles | k_Y/k₂ |
|---|---|---|
| (2, 2) | **10/3**, 22/9 | **5/3**, 11/9 |
| (1, 1) | 17/3, 35/9 | 17/3, 35/9 |
| (1, 2) | 14/3, 26/9 | 7/3, 13/9 |
| (2, 1) | 13/3, 31/9 | 13/3, 31/9 |

* **Cargas eléctricas.** Con (2, 2, 10/3) los 358 estados cumplen la regla de carga entera tras confinar el color; con 22/9, 48 no. Solo
  estados sin masa.
* **Z6-II con el mismo desplazamiento** (R7928): consistente (5·10⁻¹⁴), mismo grupo, N = 1, sin anomalías, 358 fermiones, otra materia: 3 [un
  par nivel 1 – nivel 2 con (3̄,3) + (3̄,6̄)] + (3,3,3)_Y + 2 (3,3,3)_X. **Ninguna hipercarga del barrido deja familias completas.** Con
  color y débil a nivel 1 el neto de dobletes de quark es también 3; con los dos a nivel 2 es 6 y hay sextetes.
* **La clase (3,1,1) con Z6-II** (primera presentación, orden 18): también consistente, sin taquiones, N = 1, con SU(3)₂ × SU(3)₃ × SU(3)₆ y 242
  fermiones, y **la misma materia quiral neta que con Z6-I**, conjugada, aunque repartida en otros sectores. El modelo literal quiral
  no depende de cuál de los dos giros se elija, en su contenido neto.

## 6. Lectura contra el experimento

| pregunta del criterio | literal, clase (3,1,1) | clase (3,3,3), Z6-I |
|---|---|---|
| (i) SU(3) con tripletes quirales | sí (niveles 3 y 6), pero con 10 o 6 quirales: **no sirve de color** — derivado | sí, sin exóticos netos — derivado |
| (ii) SU(2) con dobletes | dentro de otro SU(3) — elegido | dentro de otro SU(3) — elegido |
| (iii) hipercarga con las cargas medidas | no | existe en el barrido — **elegida** entre dos por par |
| (iv) quiral | sí — derivado, dado el desplazamiento elegido | sí — derivado, dado el desplazamiento elegido |
| (v) familias netas | no definido | **3** — derivado, dadas las elecciones de arriba |
| ruptura al grupo del Modelo Estándar, masas, vacío | desconocido | **desconocido** |

Los SU(3) de niveles 2, 3 y 6 como color, familia y oculto: el de nivel 2 no lleva materia quiral en ninguno de los casos leídos
(solo valdría de oculto); los de niveles 3 y 6 sí, juntos, pero ninguno puede ser el color. En el modelo de las tres familias color y
débil salen del ciclo de **6** (que se abre en tres SU(3) de nivel 2) y la hipercarga y la multiplicidad, del ciclo de **3** (que se
abre en tres SU(3) de nivel 1). El ciclo de 2 queda oculto. Es una lectura de esta presentación, no un principio.

**Elegido:** la red (A₂¹¹, y la permutación), el giro derecho (3 posibles), el desplazamiento (9 clases), qué SU(3) es color y cuál contiene
la fuerza débil, la hipercarga. **Reproducido (contenido neto, sin masas):** tres familias, sus cinco hipercargas, cargas enteras y
k_Y/k₂ = 5/3. El 5/3 no es evidencia (R7691, R7693: está en cientos de modelos de la clase).

## 7. Control en D = 2

A₂¹² con ciclos 1·2·3·6: los cuatro códigos guardados por la tarea anterior tienen acción no trivial sobre el pegado Z₃⁴ (9 clases fijas de
81; en tres códigos 9 invertidas y en uno 1). El giro derecho tendría que reproducirla. **No se construyó**: el motor es de D = 4.

## 8. Límites y desviaciones

* Los modelos desplazados son una prueba añadida después de ver que los tres sin desplazar son vectoriales (enmienda). Con N > 18 o con un
  segundo elemento independiente (líneas de Wilson) hay más modelos; no se han mirado.
* Desplazamientos: nueve de nueve clases con Z6-I. Con Z6-II, dos de nueve: (3,1,1) y (3,3,3), esta en la segunda presentación. **Con Z3 (red A), ninguno.** Orden 12: las dos clases con Z6-I, consistentes, 246 y 270
  fermiones y quiralidad neta cero, como predice la simetría. El
  tope de dos horas de la enmienda se superó (unas tres horas y cuarto de un proceso), sin cambiar criterios.
* A orden 18 los sectores 10 a 17 salen por CPT. Los taquiones se cuentan en los sectores 0 a 9; en la segunda presentación no
  se contaron (N = 1 los excluye).
* Coeficientes en doble precisión. Dos construcciones distintas del modelo (3,3,3), pero **el mismo motor**.
* Punto racional de los módulos, árbol. Ningún campo encendido: ni D = 0, ni F = 0, ni superpotencial, ni masas, ni destino de lo vectorial.
* En las filas de A₅⁴ (segunda) y (0,3,3), el lector solo ve las cargas sobre I; los grupos se dan por conteo.
* La búsqueda de hipercarga es solo de elementos de Cartan con SU(2) dentro de un único SU(3), y con pasos de 1/3.
* La identificación de los 40 vectores del modelo Z3 es por conteo.
* Seis de los nombres de grupo se leen del número y la norma de las raíces.

## 9. Registro propuesto (solo propuestas)

* **R7920** (numerical): *The 2.3.6 block permutation of A2^11 keeps exactly 24 ternary glue codes, in two classes; the gluing to A2^3 is
  unique in each, admits the Z3 rotation in one and Z6-I or Z6-II with two right planes exchanged in the other, and never the plane-by-plane
  Z6 rotations.*
* **R7921** (numerical): *The literal 2.3.6 permutation of A2^11 gives three consistent unshifted D = 4 heterotic models (right Z3, Z6-I,
  Z6-II): modular closure below 2e-12, integral spectra, N = 1, no tachyon, no anomaly; gauge algebra SU(3) at levels 2, 3, 6 for Z6-I and
  Z6-II; all vector-like.*
* **R7922** (symbolic): *An unshifted lattice-rotation orbifold is vector-like in its Cartan charges, because -1 on the Narain lattice
  commutes with the twist and preserves four-dimensional helicity; a shift h gives chirality only if h and -h are inequivalent.*
* **R7923** (numerical): *For the 2.3.6 permutation only the zero shift of order 6 is level matched (1 of 12 classes); at order 12 all 36
  matched classes are self-conjugate and at order 18 all 240 are not, in 9 inequivalent classes per lattice.*
* **R7924** (numerical): *With Z6-I or Z6-II and one shift of order 18 the 2.3.6 model keeps exactly SU(3)_2 x SU(3)_3 x SU(3)_6 at rank 6 and is chiral
  and anomaly free, with net 3(1,3,3) + 3(1,3,6b) + (1,10b,1) + 2(1,1,10); colour in either chiral factor leaves chiral sextets or decuplets.*
* **R7925** (numerical): *The nine shift classes of order 18 with Z6-I are all consistent, tachyon free and N = 1, with six different
  spectra; only the class with E6^3 A2^2 roots has coloured weak doublets without chiral colour exotics.*
* **R7926** (numerical): *The order-18 model with all roots kept is the order-6 orbifold of the E6^3 A2^2 lattice with two E6 and two A2
  exchanged and each E6 broken to SU(3)^3: the two constructions agree sector by sector; gauge group SU(3)_1^3 x SU(3)_2^4.*
* **R7927** (numerical): *In that model every choice of colour and weak SU(3) with common chiral matter admits a hypercharge with exactly
  three net Standard Model families and no other net chiral matter; with both at level 2 one choice has levels (2, 2, 10/3) and no
  fractional charge among the 358 massless Weyl fermions. The breaking of SU(3)^7 is not studied.*
* **R7928** (numerical): *The same lattice and shift with the right twist Z6-II is consistent but has no hypercharge with complete families in
  the scanned range.*

Dependencias: R173, R1120, R2180, R2242, R7690 a R7693, R7912, R7914, R7916.

## 10. Paso siguiente exacto

1. **Decidir si el modelo de las tres familias rompe a SU(3) × SU(2) × U(1)_Y**: listar los campos sin masa neutros bajo el Modelo Estándar
   (color X₁, débil en X₂, la hipercarga de arriba), y buscar D = 0 con todos los generadores de SU(3)⁷; no hay U(1) anómala, así que el
   punto sin valores de campos es ya un vacío y la ruptura sería por direcciones planas. Es la única prueba que puede hundirlo o subirlo.
2. Comparar con los modelos guardados de la clase sobre E₆³A₂² (R7691). Son Z6-I × Z3, así que este modelo solo puede ser su «padre» sin el
   segundo Z3: ver si alguno sale dividiéndolo, porque su ruptura y su superpotencial ya están calculados.
3. Un segundo código para el espectro (3,3,3). El de la clase (`a2cubed_index.py`) **no sirve tal cual**: calcula Z6-I × Z3, con un segundo
   giro derecho (1/3, −1/3, 0) que aquí no está. Habría que escribir la versión sin ese Z3; o añadirlo aquí y comparar los hijos.
4. Los desplazamientos de orden 18 con Z3 en la red A.

## Criterios (fijados antes de calcular)

Leído antes de escribir esto: `RULES.md`, `MANDATE.md`, la conversación original, el informe `d4-left-order6.md` y su programa, las
secciones 207 a 214 de la nota, los últimos comentarios de #605, #606 y #857, los registros R126, R130, R173, R185, R220, R254,
R263, R361, R398, R1120, R1127, R2242, R5008, y el código `strings4d.front_a3` (motor exacto de R1120) y `strings4d.front_a29`
(obstrucción y caracteres del levantamiento, R2242). Nada calculado todavía. A mano solo he contado: los ángulos izquierdos de g
(1/2; 1/3, 1/3; 1/6, 1/6, 1/3, 1/3, 1/2 en ocho planos complejos) y que el giro de 60° o de 180° de un plano A₂ derecho actúa
como −1 sobre su grupo de pegado Z₃ y el de 120° como +1. Lo digo para que conste qué espero: que la condición que decide sea si
la permutación actúa sobre el grupo de pegado de L como lo hace el giro derecho, y que sin desplazamiento el grupo sea
SU(3)₂ × SU(3)₃ × SU(3)₆.

**Objeto.** L = A₂¹¹ más un código ternario C de dimensión 4, autoortogonal, sin palabras de peso 3, invariante bajo la
permutación de bloques σ = (1 2)(3 4 5)(6 7 8 9 10 11), con C⊥/C = Z₃³ y la forma de A₂³. Se toman **todos** los códigos que
devuelva la búsqueda de `d4_left_order6.invariant_codes` para ese tipo (se dirá si es exhaustiva) y se clasifican por la clase
de conjugación de la acción de σ sobre C⊥/C dentro del grupo ortogonal de la forma (48 elementos: permutaciones con signos).

**Pegado.** Γ = {(x, y) en L* ⊕ (A₂³)*: φ[x] = [y]} con φ una isometría de C⊥/C en el grupo de pegado de A₂³ (norma por norma
módulo 2), de modo que Γ es par y autodual de signatura (22, 6). Hay 48 pegados por código. Se toman los invariantes: los φ con
φ σ = ρ φ, donde ρ es la acción del giro derecho. Dos pegados que difieren en un automorfismo de A₂³ que conmuta con el giro
derecho dan el mismo modelo.

**Giro derecho.** Rotaciones de los tres planos A₂ con supersimetría de la hoja de universo intacta (el giro actúa igual sobre
bosones y fermiones derechos): Z6-II = (1/6, 1/3, 1/2) y Z6-I = (1/6, 1/6, −1/3), en cualquier orden de planos. Las dos actúan
sobre el grupo de pegado como (−, −, +) en algún orden. La supersimetría del espacio-tiempo no se exige: se dirá cuántas
quedan (gravitinos sin masa).

**Qué cuenta como consistente. Solo esto puede excluir el modelo:**
1. g conserva Γ (matriz entera) y la forma.
2. Levantamiento: f(p) = p·g³p mod 2 sobre Γ. Si es cero, levantamiento estándar de orden 6. Si no, el orden se dobla; se toma
   entonces el desplazamiento λ/12 que lo devuelve a orden 6 (R2242) y se dice. El desplazamiento es parte del modelo, no un
   arreglo, pero cambia el grupo: se dirá cuál queda.
3. Invariancia modular: cierre de los 36 pares Z(gᵃ, gᵇ) bajo T y S en el motor exacto (defecto < 10⁻⁸). La igualdad de niveles
   en cada sector girado es parte de este cierre (T⁶ sobre el sector de g); además se dará a mano la energía del vacío por sector.
4. Multiplicidades enteras y no negativas en todos los estados sin masa de los seis sectores.
5. Taquiones: se cuentan los estados con niveles iguales por debajo de masa cero, sector por sector. Un taquión **no** excluye:
   se informa (sector, nivel, cargas).

**Si falla.** Variante consistente más cercana, por este orden y diciendo exactamente qué se cambió: (a) otro pegado u otro
código; (b) otro orden de los planos derechos; (c) desplazamiento en la red fija (múltiplos de 1/6 de I*, y los de 1/12 si el
orden se dobla); (d) otro giro derecho de orden divisor de 6 con supersimetría de hoja de universo (incluidos los que no dejan
supersimetría en el espacio-tiempo, y el giro con (−1)^F); (e) permutar además planos derechos (ya fuera de la clase: se diría).
No se cambia nunca la permutación izquierda: si con ella no hay modelo, el resultado es «no hay modelo consistente con la
permutación literal bajo estas hipótesis», con las hipótesis.

**Espectro sin masa** (solo si pasa 1 a 4). Grupo gauge con niveles (raíces = vectores sin masa con carga; nivel = 2/norma);
materia quiral por sector con multiplicidades, descompuesta en representaciones por sus pesos; anomalías: tensor cúbico de las
cargas de Cartan (cero equivale a que no hay anomalía cúbica no abeliana ni abeliana), traza lineal (gravitatoria mixta) y, si
hay U(1), las mixtas con cada factor; se admite una sola U(1) anómala con las proporciones de Green-Schwarz.

**Lectura contra el experimento, fijada:** (i) ¿hay un SU(3) con tripletes quirales (color)? (ii) ¿un SU(2) (factor propio o
dentro de otro SU(3)) con dobletes? (iii) ¿una U(1) con las cargas medidas de Q, u, d, L, e? (iv) ¿el espectro es quiral?
(v) número neto de familias, el que sea. Cada respuesta con una de tres palabras: derivado, elegido, desconocido. Un número de
familias distinto de 3, estados extra o niveles distintos entre color y débil son preguntas abiertas, no defectos.

**Control.** A₂¹² en D = 2 solo si sale barato con el mismo programa (red fija, pegado, levantamiento, cierre); si no, se dice
que no se hizo.

**Límites aceptados de antemano.** Punto racional de los módulos (la red derecha es A₂³ exacta). Coeficientes en float64 con
características exactas (motor de R1120). Un código, un autor, nadie lo revisa. Solo los primos 2 y 3.

## Enmienda a los criterios (26 de diciembre, después de ver los tres espectros sin desplazar)

Ya visto al escribir esto: los tres modelos sin desplazar (Z3, Z6-I, Z6-II, este con intercambio de dos planos derechos) pasan 1 a
4, no tienen taquión y son **vectoriales**; ninguna de las otras 11 clases de desplazamiento de orden 6 cumple la igualdad de
niveles. La vectorialidad tiene una razón: −1 sobre Γ conmuta con g, invierte las cargas y conserva la helicidad.
Los criterios solo preveían desplazamientos «si falla». No falla, pero la pregunta (iv) se queda en «no» por esa simetría, así
que se añade una prueba **no prevista**: desplazamientos h = v/N con v en I y N = 12 o 18 (g de orden N), clases módulo I*,
con N h²/2 entero. Se cuentan todas; se calcula el espectro solo de una muestra, elegida por el álgebra que queda en el sector
sin girar (primero las que dejan un SU(3) y además un SU(2) o SU(3)), y se dirá cuántas de cuántas. Las mismas condiciones 1 a 5.
No se busca un número de familias ni se optimiza nada. Tope: dos horas de cálculo.

## Nota al integrar (29 de diciembre, integración 59)

R7922 vale para las cargas de la **red fija**. En A₂¹¹ son todas. En la cuerda E₈ × E₈ × E₆ no lo son, y hay 612 campos netos con mano sin añadir ningún desplazamiento (R10811). «Sin desplazamiento no hay quiralidad» es falso en general.
