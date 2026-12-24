# ¿Pueden las fuerzas ocultas de los modelos Z₃ × Z₆ fijar el acoplo?

`opus-5.5-high`, tarea z3xz6-dilaton, 2026-12-24. Partida: 3d21d9d5 y `local-z3xz6-siblings` @ 148ae138. IDs: R6610 a R6619.
El criterio se subió antes de calcular (primer commit de la rama) y está al final, sin cambios.

Palabras: «vev» es el valor de un campo en el vacío. «Doblete oculto» es un par de campos que siente el SU(2) oculto. x = 1/α de la cuerda = 4π Re S.
Un «condensado» es la energía que aparece cuando una fuerza oculta se hace fuerte. b > 0 significa que la fuerza crece a baja energía.

## 1. Respuesta

**No. Ninguno de los tres modelos fija el acoplo con lo que tiene.**

| | A6 (0, 0) | A6 (1, 2) | A8 (2, 1) |
|---|---|---|---|
| grupos ocultos (nivel) | SU(2) (1) | SU(2) (1) | SU(2) (1) y SU(2) (2) |
| con los vevs D planos publicados | roto | roto | rotos los dos |
| ¿puede dejarse sin romper? | sí en D, pero entonces **rompe la hipercarga** | igual | el de nivel 1, sí; el de nivel 2 no se hace fuerte |
| condensados posibles | **0** | **0** | **1** |
| ¿fija x? | no | no | no: el condensado solo empuja x a acoplo cero |

* **A6 y su vecino: cerrado sin depender de números.** El SU(2) oculto lleva cuatro dobletes que nunca pueden pesar, tres de ellos con carga eléctrica. Si no se rompe antes, al hacerse
  fuerte rompe el electromagnetismo. Así que los vevs lo tienen que romper, y no queda condensado.
* **A8 tiene un condensado posible, y solo uno.** Sin nada más, el acoplo se escapa. No hay carrera entre dos.
* **Lo que sí sale bien en A8 es el tamaño.** Con una constante W₀ puesta a mano, el acoplo se fija en el valor que piden las fuerzas y m₃/₂ queda sobre todo entre 10³ y 10⁷ GeV. Por el
  criterio cuenta como **«no, falta la fuente»**: no sé de dónde saldría W₀ ≈ 10⁻¹⁵ a 10⁻¹¹ (unidades de Planck).

## 2. Grupos y materia (`numerical`, exacto sobre el espectro)

| factor | dobletes ocultos por hipercarga | ΣT | b | b en el mejor caso |
|---|---|---:|---:|---:|
| A6, SU(2)₁ | 9 neutros; 3 de Y = −1/2; 1 de +1/2; 1 de +1 | 7 | −1 | 4 |
| A6 (1, 2), SU(2)₁ | 9 neutros; 2 de +1/2; 1 de −1 | 6 | 0 | 4 |
| A8, SU(2)₁ | 4 neutros; uno de cada: ±1/2, ±1 | 4 | **2** | **6** |
| A8, SU(2)₂ | 44 dobletes y 2 tripletes, muchos con color o carga débil | 26 | −20 | −7 |

«Mejor caso» quita toda la materia que puede emparejarse respetando el Modelo Estándar. En A8 el SU(2)₂ sigue con b = −7: lleva tres tripletes de color, dos antitripletes y otros sin pareja.
Ningún campo siente a la vez dos SU(2) ocultos con efecto en el SU(2)₁.

Controles: ΣT·q = k Tr q/24 exacto en todas las cargas y factores; rango 14; y el recuento de `z3xz6-thresholds`, campos = 3 × vectores + 222, da 294, 294 y 300.

## 3. Por qué A6 se cierra (`symbolic` dado el espectro; usa hep-th/9402044)

1. Mientras SU(2) oculto e hipercarga sigan enteros, solo pesan parejas de cargas opuestas. En A6 sobran −1/2, −1/2, +1 y un neutro (son nueve, impar). En (1, 2), los conjugados.
2. SU(2) con cuatro dobletes sin masa no genera energía de vacío. Impone Pf M = Λ⁴, donde M son los seis productos de dos dobletes: **alguno tiene que ser distinto de cero**.
3. Las hipercargas de los seis son ±1/2, ±1/2 y ±1. Ninguna es cero. Luego se rompe la hipercarga a la escala Λ, y con ella la carga eléctrica.
4. Si más dobletes neutros se quedan sin masa, tampoco sirve: con seis o más dobletes hay solución en el origen, W = 0 para todo S. No hay condensado, y quedan partículas cargadas ligeras o sin masa.

Roto por los vevs, el grupo solo deja instantones del orden de e^(−2πx), 10⁻²⁷ a x = 10: demasiado pequeños para servir (`heuristic`).

Las reglas permiten masa a los ocho neutros emparejables (k ≤ 4), así que el caso normal es el 2.

**Para la otra sesión:** en A6 (0, 0) y (1, 2), un vacío que deje entero el SU(2) oculto no vale, aunque cumpla F = D = 0. Que esté roto es una condición, no un detalle.

## 4. A8: el único condensado

**Hay sitio para él.** Los conjuntos publicados rompen los dos SU(2). Uno de 40 vevs, con solución racional exacta de D = 0, deja SU(3) × SU(2) × U(1)_Y × SU(2)₁ y nada más.

**Masas de sus cuatro parejas** (permitidas, no calculadas; igual con las reglas de nueve raíces y con las de tres de `z3xz6-yukawas`):

| pareja | vevs necesarios |
|---|---:|
| Y = ±1/2 | 1 |
| neutras (dos) | 4 y 4 |
| **Y = ±1** | **7** |

* La de Y = ±1 es la pieza delicada. Con SU(2)₁ entero, dos de los seis pares de tipo eᶜ de A8 se quedan ligeros, y eso cambia las fuerzas.
* Fuerzas a un lazo con ese par a menos de 0,3⁷ M_s: el fallo mínimo sin masas libres sube de 3,5 a 5,5. Con dos masas libres cuadra para **x entre 6 y 9**; con tres, entre 5 y 9. Con el SU(2)₁
  roto eran 6 a 11 y 5 a 11. (Malla de 0,5 en x, de 5 a 14.)

**U(1) anómalo** (`symbolic`, aritmética exacta en las 14 cargas). El desplazamiento de S da a e^(−8π²S) la carga −Tr q/12, los ocho dobletes suman +Tr q/12, y los vevs de sus masas llevan −(+Tr q/12).
Dos consecuencias:

* El condensado permitido es (m₁m₂m₃m₄)^(1/2) e^(−4π²S). Un e^(−4π²S) desnudo, con coeficiente constante, está prohibido.
* S y los vevs no se fijan por separado. El término D ata una combinación (|v|² ∝ 1/Re S); la otra es la que hay que fijar. Al integrar el fotón pesado, la métrica de S cambia en un factor
  1/(1 + r), con r ≤ Σ|v|²/M_P² (`symbolic`). El mínimo de esa suma es 0,06 a x = 9.

**Solo, no lo fija.**

* Potencial con r y Σ|v|² entre 0 y 0,5: ningún punto estacionario entre 1/α = 0,6 y 30 (`numerical`). V cae siempre hacia acoplo débil.
* Con S sola se ve a mano: V ∝ e^(−z)[(z + 1)² − 3]/z, con z = 2a Re S; su único punto estacionario con V > 0 es un **máximo** en z = √2 (`symbolic`). Las fuerzas piden z ≈ 35 a 60.

**Dos condensados.** No los hay. El instantón del SU(2)₂ roto va como e^(−4πx), contra e^(−πx) del condensado: a x = 8 es unas 10³³ veces más pequeño. No compite.

## 5. Con una constante W₀ puesta a mano

D_S W = 0 da W₀ = −w (1 + 8π² Re S). El mínimo del potencial sale en el mismo punto (error < 0,1 %). La masa del par Y = ±1 se toma del ajuste de fuerzas.

| x (con tres masas libres) | 5 | 6 | 7 | 8 | 9 |
|---|---:|---:|---:|---:|---:|
| masa del par oculto Y = ±1 (GeV) | 3·10⁸ | 2·10¹⁰ | 2·10¹² | 10¹⁴ | 10¹⁴ |
| W₀, las otras parejas en M_s | 2·10⁻¹¹ | 7·10⁻¹² | 3·10⁻¹² | 2·10⁻¹² | 7·10⁻¹⁴ |
| m₃/₂ (GeV), las otras parejas en M_s | 4·10⁷ | 2·10⁷ | 7·10⁶ | 3·10⁶ | 10⁵ |
| m₃/₂ (GeV), las otras a 0,3; 0,3⁴; 0,3⁴ | 2·10⁵ | 7·10⁴ | 3·10⁴ | 10⁴ | 6·10² |

* La ventana usable era 10³ a 10⁶ GeV: se cumple en la mayor parte de la tabla si las parejas neutras pesan menos que M_s. Las fuerzas se ajustaron con supercompañeras de 1 a 10 TeV.
* **No es una predicción.** La fórmula del condensado vale como orden de magnitud (un factor 10), las masas son hipótesis y W₀ se elige.
* El punto es anti-De Sitter con todas las F nulas: por sí solo **no rompe la supersimetría**. m₃/₂ sería la escala después de subir la energía a cero con otro sector, que no tenemos.
* Con x = 10 a 12, la ventana que escribí en el criterio, y el par a 0,3⁷: m₃/₂ ≤ 6·10³ GeV y baja a 13 GeV. Esa ventana era la del SU(2)₁ roto; con él entero es 5 a 9.
* Con coeficientes 1 y Σ|v|²α′ ≤ 1, los vevs D planos dan como mucho ∏m ≈ 6·10⁻⁸ M_s⁴ (óptimo local de 12 comienzos). Entonces m₃/₂ ≈ 5·10⁴ GeV a x = 8.

**Umbrales** (`z3xz6-thresholds` @ 2edc4a04, parcial, no comprobados aquí): Δ_a = 0,0680 b_a − 9,888 k_a. Restan 0,787 a x para todas las fuerzas a la vez y añaden −0,011 al SU(2)₁. Por eso el x que ajustan las
fuerzas sirve directamente para el condensado, y no hace falta el margen de ±3 del criterio.

## 6. Qué se supone

* **Kähler:** −ln(S + S̄) + Σ|φ|², con el efecto exacto del U(1) anómalo, y ninguna corrección más. Un mínimo obtenido eligiendo una corrección no cuenta y no lo he buscado.
  Eso significa: no digo que S no pueda fijarse así, digo que hoy nada calculado lo hace.
* **Los demás vevs, dados.** Supongo que F = 0 los sujeta con masas mucho mayores que m₃/₂. Si alguno queda suelto, el condensado también lo empuja. Lo decide `a8-vacua`.
* No hay módulos de toro (`z3xz6-couplings`): solo S y campos cargados. Aquí eso ayuda.
* No está mostrado: que los coeficientes permitidos no sean cero; F = 0 con SU(2)₁ entero; el origen de W₀; el término que sube la energía.
* A6 (1, 1), el cuarto superviviente, no se ha mirado.

## 7. Métodos y controles

| resultado | comprobación |
|---|---|
| materia y niveles | cargas exactas del archivo; anomalías; recuento con los vectores; lista igual, campo a campo, a la que genera el programa de espectros |
| masas permitidas | dos formas de la regla del momento derecho; el orden 7 repite 0 términos hasta k = 6 solo por carga |
| ningún mínimo | expresión analítica y potencial numérico |
| punto con W₀ | D_S W = 0 y mínimo de V |
| control de texto | SU(6) × SU(7): Re S = 0,718, igual que en `local-dilaton`; SU(N) sola: máximo en √2, sale 1,41421 |

El argumento de la sección 3 tiene un solo autor. Memoria máxima 140 MB. `ruff` pasa. No se ha corrido pytest, Lean ni GitHub Actions.

**Criterio:** aplicado. Dos cosas mal puestas por mí: la ventana de x suponía el SU(2)₁ roto, y el punto 2 no preveía que en A6 el grupo tuviera que romperse por la hipercarga. No cambian el veredicto.

**Registro:** no contradice ningún R-ID. Corrige la lectura fácil de «dejar un grupo oculto sin romper es solo información»: en A6 no lo es.

## 8. Títulos propuestos

* R6610 (numerical): *Hidden non-abelian groups of Z3 x Z6 A6 (0, 0), A6 (1, 2) and A8 (2, 1): SU(2)_1; SU(2)_1; SU(2)_1 x SU(2)_2, with their exact matter and beta coefficients; every published D-flat set breaks them.*
* R6611 (symbolic given the spectrum): *In A6 (0, 0) and (1, 2) an unbroken hidden SU(2) either breaks hypercharge at its strong scale or gives no superpotential; hence no hidden condensate with electromagnetism unbroken.*
* R6612 (numerical): *A8 (2, 1) has a D-flat set that keeps SU(2)_1; its Y = +-1 doublets need seven vevs, and the one-loop couplings then fit only for 1/alpha_st between 5 and 9 with up to three free masses.*
* R6613 (symbolic): *The SU(2)_1 condensate of A8 is invariant under the anomalous U(1) only with the four doublet masses in front; the heavy vector changes the dilaton metric by at most 1 + sum |v|^2 / M_P^2.*
* R6614 (numerical): *With canonical Kaehler potential the single condensate of A8 has no stationary point for 1/alpha between 0.6 and 30.*
* R6615 (heuristic): *A constant W0 of 1e-15 to 1e-11 in Planck units would hold the dilaton of A8 at the coupling the forces need, with m_3/2 of about 1e3 to 1e7 GeV; no source is known.*

R6616 a R6619 quedan libres.

## 9. Siguiente paso

En los vacíos F = D = 0 que encuentre `a8-vacua` para A8, dos preguntas de minutos: ¿sigue entero el SU(2)₁?, y ¿qué orden tiene el primer término de W que no se anula? Si W₀ ∼ v^n sale con n alto por una simetría R
aproximada (arXiv:0812.2120), A8 sería el primer modelo nuestro con el acoplo fijado. Si W = 0 a todo orden, A8 queda como los demás.

## 10. Reproducir

SIB es una carpeta con los `z3xz6_sib_*.py` y los dos JSON de `local-z3xz6-siblings`. `PYTHONPATH=src;agents/opus-5.5-high/scripts;SIB`.
`z3xz6_dilaton_hidden.py SIB --save` (17 s) y después `z3xz6_dilaton_scale.py SIB --save` (1 min). Datos: `z3xz6_dilaton_hidden.json`, `z3xz6_dilaton_scale.json`.

**Referencias abiertas (solo el resumen):** hep-th/9402044, hep-th/9607172, arXiv:0812.2120. Lo de Pf M = Λ⁴ es conocimiento estándar citado de memoria a la primera.

---

# Criterio de aceptación, escrito antes de calcular

**Notación.** x = 1/α de la cuerda = 4π Re S; un grupo de nivel k tiene 1/α = k x más umbral. Condensado de SU(N): w ∝ (∏m)^(1/N) e^(−8π²kS/N).

1. **Grupos y materia.** Factores ocultos, nivel, dobletes con sus cargas del Modelo Estándar, b = 3N − ΣT con todo y con lo que ninguna masa puede quitar mientras
   el grupo y el Modelo Estándar sigan enteros. Control: ΣT·q = k Tr q/24 en las 14 cargas; número par de dobletes.
2. **¿Sigue vivo el grupo?** Con los conjuntos D planos publicados, qué queda del grupo oculto. Si lo rompen, se busca (solo D plano, no F = 0) el mayor conjunto de
   vevs neutros bajo ese grupo. Solución racional exacta o vector de Farkas.
3. **Masas de su materia.** Rango de la matriz permitida por orden, k ≤ 4, con ese conjunto. Permitido no es distinto de cero.
4. **U(1) anómalo.** El condensado cuenta solo si ∏m·e^(−8π²kS) es neutro en las 14 cargas. Comprobación exacta.
5. **Ventana de x.** La de las fuerzas en `z3xz6-siblings`: 10 a 12. Ancha: 5 a 14. Umbral oculto: el calculado si lo publica `z3xz6-thresholds`; si no, 0 ± 3 como parámetro.
6. **Escala usable.** m₃/₂ entre 10³ y 10⁶ GeV: las fuerzas se ajustaron con supercompañeras de 1 a 10 TeV.
7. **«Fija el acoplo»** = mínimo local del potencial real en la ventana, en S y en los campos que el U(1) anómalo mezcla con S, con K = −ln(S + S̄) + Σ|φ|² y sin añadir
   ninguna corrección a K. Un mínimo que solo sale eligiendo una corrección de K cuenta como «no». Uno que sale con una constante W₀ puesta a mano cuenta como «no, falta
   la fuente», y se da el W₀ que haría falta.
8. **Varios condensados.** Solo con factores que de verdad puedan condensar. Se da el cociente de prefactores necesario y el que dan las masas permitidas.
9. **Los otros vevs se toman como dados.** No se buscan vacíos F = 0.
10. **Control de texto.** SU(N) puro solo: máximo en 2 a Re S = √2 y ningún mínimo; SU(6) × SU(7): el valor del informe `local-dilaton` (0,718). Más dos métodos (D_S W = 0 y mínimo de V)
    para lo que sostenga el veredicto.

Un «no» con su razón vale igual que un sí.
