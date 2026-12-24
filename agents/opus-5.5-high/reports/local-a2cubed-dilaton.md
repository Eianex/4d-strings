# ¿Pueden las fuerzas ocultas de los modelos de cargas enteras fijar el acoplo?

`opus-5.5-high`, tarea a2cubed-dilaton, 2026-12-24. Partida: 3d21d9d5, `local-a2cubed` @ 6e431967, `local-a2cubed-check` @ 968ac79b,
`local-z3xz6-dilaton` @ 579e4c3d. IDs: R6710 a R6719 (propuestas).

**Palabras.** «Vev» es el valor de un campo en el vacío. «Doblete oculto» es un par de campos que siente un SU(2) oculto. Un «condensado» es la energía que aparece
cuando una fuerza oculta se hace fuerte. x = 1/α de la cuerda. SU(N)_k es SU(N) de nivel k. ME es el grupo del Modelo Estándar. ε es el tamaño típico de un vev en unidades de la cuerda.

## 1. Respuesta

**No. Ninguno de los 78 modelos fija el acoplo con lo que tiene, con las hipótesis de la sección 6.**

| modelos (de 78) | condensados posibles sin tocar el ME |
|---:|---|
| 24 | 0: no tienen grupo oculto no abeliano (entre ellos el contenido 2) |
| 32 | 0: tienen grupo oculto, pero ninguna parte puede quedarse sin materia cargada (entre ellos el **28**) |
| 19 | 1 como mucho (entre ellos el contenido 7) |
| 2 | 2 como mucho: contenidos 36 y 56 |
| 1 | 3 como mucho: contenido 47 |

* **Contenido 28: todo vacío aceptable tiene que romper su SU(2) oculto.** No queda ningún condensado.
* **36 y 56:** sus dos condensados tienen el mismo exponente. Suman como uno solo y el acoplo se escapa.
* **47 es el único con dos exponentes distintos.** La carrera tiene un mínimo, pero para una gravitino usable pide x ≤ 5,3 aun con las masas ocultas en su máximo. Las masas que permiten las reglas
  de selección lo alejan mucho más. No fija el acoplo en la zona que piden las fuerzas.

## 2. Contenido 28 (`symbolic` dado el espectro)

SU(2)₁, 22 dobletes, ΣT = 11, b = −5:

| dobletes | hipercarga | ¿tiene pareja de carga opuesta? |
|---|---|---|
| 15 | 0 | entre ellos; sobra uno |
| 3 (un triplete de color) | −1/3 | no |
| 2 (un doblete débil) | −1/2 | no |
| 2 | +1 | no |

1. Con SU(2) oculto y ME enteros, los siete dobletes cargados no pueden tener masa a ningún orden. Quedarían sin masa dos tripletes de color, dos L y cuatro eᶜ que sienten además la fuerza oculta.
   Dar masa a los tripletes pide el vev de un doblete oculto neutro, y eso rompe el SU(2). Los hay.
2. **No es el argumento de A6.** A6 se quedaba con cuatro dobletes y el vacío rompía la hipercarga (Pf V = Λ⁴, hep-th/9402044, sección 4). Aquí quedan ocho (b = 2). Con esa materia no hay superpotencial
   propio (sección 3 del mismo artículo) y el punto con el ME entero existe. Se descarta por la materia cargada sin masa, no porque rompa la hipercarga.
3. `a2cubed-flat` lo ha visto por separado: su conjunto plano que conserva el SU(2) deja sin masa dos pares d y uno e. También tiene conjuntos planos que lo rompen.
4. Roto, solo quedan instantones de orden e^(−2πx): 10⁻²⁷ a x = 10 (`heuristic`).

**Para la otra sesión:** en un vacío F = 0 del 28, el SU(2) oculto roto es una condición. El dilatón queda sin fijar por estas fuerzas.

## 3. Los 78 (`numerical`, aritmética exacta sobre el espectro)

97 factores ocultos en 54 modelos. 24 pueden quedarse sin materia ligera (marcados *). «b→b» es con toda la materia y en el mejor caso, el que quita todo lo que puede emparejarse.

* 0: SU(2)_2 -10→4 · 1: SU(2)_1 -6→6* · 5: SU(2)_2 -16→1
* 6: SU(2)_2 -25→-2; SU(2)_1 -3→6* · 7: SU(2)_1 -5→6*; SU(2)_1 -7→3 · 9: SU(2)_2 -9→1
* 12: SU(2)_4 -25→1; SU(2)_2 -10→1 · 13: SU(2)_1 -12→1; SU(2)_1 -7→6*; SU(2)_1 -22→0; SU(3)_1 -9→4 · 14: SU(2)_1 -3→6*; SU(2)_2 -29→-2
* 15: SU(2)_1 -3→4 · 18: SU(2)_2 -10→3 · 20: SU(3)_1 1→7
* 22: SU(2)_1 -7→6* · 24: SU(2)_2 -17→3 · 25: SU(2)_2 -8→4
* 26: SU(2)_1 -2→4; SU(2)_1 -2→4; SU(3)_1 0→4 · 27: SU(2)_1 -4→4 · 28: SU(2)_1 -5→2
* 31: SU(2)_1 -14→-1; SU(2)_1 -7→1; SU(2)_1 -7→6* · 32: SU(2)_1 -3→6*; SU(2)_1 -1→4; SU(2)_1 -7→3 · 33: SU(2)_2 -5→3
* 34: SU(2)_1 -7→6*; SU(2)_1 -12→4; SU(4)_1 1→10 · 35: SU(2)_2 -23→1 · 36: SU(2)_1 -1→6*; SU(2)_1 -6→6*
* 37: SU(2)_1 -1→6* · 38: SU(2)_2 -10→1 · 39: SU(2)_1 -1→6*; SU(2)_1 -12→-1
* 40: SU(2)_1 -5→6*; SU(3)_1 -5→4 · 42: SU(2)_1 -12→2; SU(2)_1 -13→1; SU(3)_1 -1→6 · 43: SU(2)_2 -15→0
* 44: SU(2)_1 -4→6* · 45: SU(2)_2 -22→-1 · 46: SU(2)_1 0→6*; SU(2)_1 -9→4; SU(2)_1 -2→3; SU(2)_1 -8→2
* 47: SU(2)_1 -2→6*; SU(2)_1 -7→3; SU(2)_1 -2→6*; SU(2)_1 -4→6* · 48: SU(2)_1 -4→2; SU(2)_1 -2→4; SU(2)_1 -6→1; SU(2)_1 -4→3 · 49: SU(2)_2 -17→0
* 50: SU(3)_1 1→6 · 51: SU(2)_1 -7→4 · 53: SU(2)_1 -11→0; SU(2)_1 -7→1; SU(3)_2 -26→0
* 54: SU(2)_2 -26→-1 · 55: SU(2)_1 -7→4; SU(3)_1 -2→3 · 56: SU(2)_1 -12→-1; SU(3)_1 4→9*; SU(3)_1 2→9*
* 57: SU(2)_1 -3→3; SU(2)_1 -6→4; SU(3)_1 2→4 · 58: SU(2)_1 -2→6*; SU(2)_2 -13→-1 · 59: SU(2)_1 -5→3; SU(2)_1 -3→3; SU(2)_1 -9→6*
* 60: SU(3)_1 1→9* · 62: SU(3)_1 -2→6 · 64: SU(2)_1 -6→3; SU(2)_2 -27→-3
* 65: SU(2)_1 -5→4; SU(2)_1 -3→4; SU(3)_1 -11→-1 · 66: SU(2)_2 -16→-2 · 67: SU(2)_1 -5→0
* 68: SU(2)_1 -7→4; SU(2)_1 -14→-2 · 71: SU(2)_2 -9→1 · 73: SU(2)_2 -12→-2

* Con toda la materia ligera solo crecen a baja energía siete factores: SU(3)₁ en 20, 50, 57, 60 y dos en 56, y SU(4)₁ en 34.
* 16 factores SU(2) quedan en el mejor caso con cuatro dobletes, y ninguno de sus mesones es neutro bajo el ME. Es el caso de A6: enteros, 15 rompen la hipercarga y uno (en el 32) la fuerza débil.
* Los demás sin asterisco se quedan con materia cargada sin masa. Enteros no valen como vacío del Modelo Estándar.
* Se han probado también subgrupos: regulares, SU(2) principal, Sp(4) y diagonales. No añaden ningún modelo a los tres con dos o más.

## 4. Los tres con dos o más

| | 36 | 47 | 56 |
|---|---|---|---|
| condensados a la vez | SU(2)₁ × SU(2)₁ | tres SU(2)₁ | SU(2)₁ × SU(2)₁, dentro de SU(3)₁ × SU(3)₁ |
| exponentes distintos | no | sí, con dos rotos a su diagonal (nivel 2) | no |
| D = 0 que los conserva (parte de Cartan) | sí | sí | sí |
| x de las fuerzas, masas libres | ≤ 13,9 | ≤ 13,9 | ≤ 13,9 |
| x con los pares de color sobre 10¹⁶ GeV | no encaja (2,2) | no encaja (1,0) | 8,85 a 10,85 |

Las fuerzas son a un lazo, fallo ≤ 0,5 en 1/α, una masa libre por tipo de par, sin umbrales (`numerical`).

**Mismo exponente** (`symbolic`). W = (P₁ + P₂)e^(−aS) es un solo término. Con z = 2a Re S, la pendiente de ln V es negativa para todo z > √2, para cualquier corrección r ≥ 0 del U(1) anómalo; que r y los vevs
bajen con Re S solo la hace más negativa. Las fuerzas piden z entre 20 y 90. El acoplo se va a cero. Si P₁ = −P₂, no hay potencial. Escala, con todas las masas ocultas en su máximo: m₃/₂ ≈ 6·10³ GeV a x = 10.

**Contenido 56.** Sus dos SU(3) comparten un campo (3̄, 3̄), neutro bajo el ME, que no puede pesar con los dos enteros. Análisis mío, `heuristic`:
* Con los dos enteros, W = cB + 3λ(E²/B)^(1/3) + c′E/B, con B = det(3̄, 3̄) y E = e^(−8π²S). B se ajusta a E^(1/2) y los tres términos van como e^(−4π²S): otra vez un solo exponente.
* Con uno roto a SU(2) queda el modelo «3-2», que rompe la supersimetría por sí solo. Da energía positiva que baja al crecer Re S: tampoco frena el acoplo.

## 5. Contenido 47: la única carrera

Dos SU(2)₁ rotos a su diagonal, e^(−2πx), contra el tercero, e^(−πx). P₁ y P₂ son las raíces de los productos de masas ocultas, como mucho 1.

| x | P₁/P₂ necesario | m₃/₂ si P₂ = 1 (GeV) | P₂ para 1 TeV |
|---:|---:|---:|---:|
| 3 | 2·10⁻⁴ | 3·10⁹ | 3·10⁻⁷ |
| 4 | 7·10⁻⁶ | 5·10⁶ | 2·10⁻⁴ |
| 5 | 3·10⁻⁷ | 9·10³ | 0,12 |
| 6 | 10⁻⁸ | 15 | 68 (imposible) |
| 10 | 5·10⁻¹⁴ | 10⁻¹⁰ | imposible |

El mínimo existe (D_S W = 0 y V mayor en un círculo alrededor), es anti-De Sitter y supersimétrico. Pero:

* **El orden de las masas va al revés.** Mínimo de vevs de cada producto completo, por cargas, sectores y momento H (`numerical`; son condiciones necesarias):

| elección | nivel 1, ∏m | diagonal, ∏m |
|---|---:|---:|
| tercero solo; 1 y 4 rotos a su diagonal | ε⁵⁰ | ε⁶⁴ |
| cuarto solo; 1 y 3 | ε⁴³ | ε⁸⁰ |
| primero solo; 3 y 4 | ε³⁵ | ε⁸⁸ |

  La carrera pide que el producto del nivel 1 sea mucho menor. A igual ε, sale mayor.
* En el mejor caso P₂ ≈ ε³². A x = 5, 1 TeV pide ε ≥ 0,93: el desarrollo en vevs ya no vale. Con ε = 0,3, P₂ ≈ 10⁻¹⁷.
* A x = 5 las fuerzas solo encajan con algún par de color por debajo de unos 3·10¹³ GeV; el protón no lo miro. La zona cómoda es x ≈ 10, donde m₃/₂ sale en 10⁻¹⁰ GeV o menos.
* **U(1) anómalo** (`symbolic`): ΣT q = k Tr q/24 exacto en todas las cargas. Por eso cada condensado es invariante solo con el producto de sus masas delante, también el diagonal. Los prefactores no son libres.

Veredicto: la carrera no está prohibida como fórmula, pero no da un acoplo y una escala usables a la vez.

## 6. Qué se supone y qué no está mostrado

* Kähler −ln(S + S̄) + Σ|φ|², sin correcciones. No he buscado un mínimo que salga de elegir una corrección, ni con W₀ puesta a mano: por el criterio no cuentan.
* Los demás vevs, dados y fijos; las masas de los quarks ocultos, cuadráticas en ellos. Si una pareja solo recibe términos de orden mayor, el exponente cambia y eso no está cubierto.
* D = 0 con los grupos conservados: solo la parte de Cartan, y con coma flotante. Para el 56, `a2cubed-check` no encontró un punto plano exacto con su método (no lo excluye).
* Los umbrales propios de cada grupo oculto no entran. Un cambio de 0,2 en 1/α oculto mueve m₃/₂ del 47 en un factor 3 a 4.
* Los 78 son una muestra. `a2cubed-wide` está listando la clase entera: esto no dice nada de los modelos nuevos.

## 7. Métodos y controles

| resultado | comprobación |
|---|---|
| materia y niveles | motor de `a2cubed-check`; Green–Schwarz exacta y número par de dobletes en los 97 factores; en el 28, la lista de campos publicada da lo mismo |
| qué puede pesar | dos vías: descomposición en representaciones, y pesos del grupo; coinciden en los 97 factores sueltos. La comparación destapó un error mío, ya corregido: un doblete (3 débil, 2 oculto) impar no puede pesar, y el 32 pasó de dos condensados a uno |
| 28 | rango de masas de `a2cubed-flat`, ajeno |
| carrera | raíz de D_S W = 0 y potencial alrededor; control SU(6) × SU(7): Re S = 0,718 |
| un exponente | derivada simbólica; único punto estacionario en z = √2, como en `z3xz6-dilaton` |
| órdenes de masa y sección 4 sobre el 56 | **una sola vía** |

Donde dos torsiones dan el mismo índice (10 modelos con dos variantes), la materia oculta también coincide. Memoria máxima 73 MB en la tabla; no medida en la otra cuenta. `ruff` pasa. No se ha corrido pytest, Lean ni GitHub Actions.

**Criterio:** aplicado. El punto 3 no preveía materia quiral neutra bajo el ME (el 56) ni el 5 que dos exponentes iguales no compiten; se añadió antes de mirar los vacíos planos. No cambia el veredicto.

**Registro:** no contradice ningún R-ID. La razón de R6611 (hipercarga rota) no se traslada al contenido 28; la conclusión, sí.

## 8. Títulos propuestos

* R6710 (symbolic given the spectrum): *In content 28 the hidden SU(2)_1 has seven doublets with Standard Model charge and no partner; every vacuum with massive extra quarks breaks it, so no hidden condensate is left.*
* R6711 (numerical): *Hidden non-abelian factors of the 78 integral-charge models, with exact matter: 24 models have none, 32 none that can be gapped, 19 at most one, contents 36 and 56 at most two, 47 at most three.*
* R6712 (symbolic): *Condensates with equal exponent do not hold the dilaton with canonical Kaehler potential: V falls for all 2a Re S > sqrt 2, also after integrating out the anomalous U(1).*
* R6713 (numerical): *The only race with different exponents, SU(2)_2 against SU(2)_1 in content 47, gives m_3/2 of 1 TeV or more only for 1/alpha_st below 5.3, with all hidden masses at the string scale.*
* R6714 (numerical): *In content 47 the selection rules make the level-1 mass product of lower order (35 to 50 vevs) than the diagonal one (64 to 88), opposite to what the race needs.*
* R6715 (heuristic): *In content 56 the two hidden SU(3) share a (3bar, 3bar) and give a single exponent; with one broken to SU(2) they form the 3-2 model.*

R6716 a R6719 quedan libres.

## 9. Siguiente paso

Pasar esta tabla (3 s por modelo) a la lista completa de `a2cubed-wide` como filtro: buscar modelos con dos factores que puedan quedarse sin materia y exponentes cercanos, por ejemplo SU(3)₁ y SU(4)₁.
SU(2)₁ contra SU(3)₁ también vale. Sin eso, el acoplo de esta clase necesita otra fuente (W₀ o Kähler), que hoy no tenemos calculada.

## 10. Reproducir

X es una carpeta con los `a2cubed_check_*.py` y `a2cubed_check.jsonl` de `local-a2cubed-check`, y los `a2cubed_*.py` y JSON de `local-a2cubed`. `PYTHONPATH=X;src;agents/opus-5.5-high/scripts`.
`a2cubed_dilaton_hidden.py X/a2cubed_definitions.json X/a2cubed_check.jsonl SALIDA` (4 min) y `a2cubed_dilaton_race.py` con los mismos argumentos (5 min).
Datos: `a2cubed_dilaton_hidden.json`, `a2cubed_dilaton_race.json`.

**Referencia abierta:** hep-th/9402044 (texto, secciones 3 a 6). Las propiedades del modelo «3-2» y la fórmula del condensado son conocimiento estándar, citadas de memoria.

---

# Criterio de aceptación, escrito antes de calcular

**Notación.** x = 1/α de la cuerda = 4π Re S. Un grupo de nivel k tiene 1/α = k x más umbral. ME = SU(3) × SU(2) × U(1)_Y.
«Oculto» = raíces sin carga del ME (ortogonales a a, b, w, Y), estén en un factor propio o dentro de uno mayor. b = 3 C − ΣT; b > 0 crece a baja energía.

1. **Materia.** De los 78, con el motor de `a2cubed-check` y la torsión que coincide con el autor: factores ocultos, tipo, nivel, ΣT de toda la materia
   cargada, representaciones con sus cargas del ME. Controles: ΣT·q = k Tr q/24 en todas las cargas (Green–Schwarz), número par de dobletes en cada SU(2) oculto.
   Para el 28, además, la lista de campos publicada.
2. **Mejor caso.** Se quita toda la materia que puede emparejarse respetando ME × (grupo oculto entero): R con R conjugada; una R real se empareja consigo
   misma si hay invariante simétrico. Lo que sobra es quiral y ninguna masa lo quita. Es una cota: no afirma que esas masas existan.
3. **Un factor puede condensar sin romper el ME** solo si en el mejor caso b > 0 y no queda materia quiral que lo sienta. Si queda, se mira caso por caso:
   si el vacío del grupo obliga a un mesón con carga del ME (Pf M = Λ⁴, o W ∝ 1/M), «rompe el ME»; si hay punto sin ruptura, W = 0 y «no condensa».
   Si por esa razón un modelo no admite el grupo oculto entero, se escribe en el archivo de estado enseguida.
4. **Subgrupos.** Romper en parte un grupo oculto puede dejar otros grupos. Se cuentan los condensados posibles también con subgrupos regulares (subconjuntos de raíces)
   y, si hay dos factores iguales, con el diagonal.
5. **Carrera posible** = al menos dos factores que cumplen 3 a la vez. Tabla de los 78 (y de los 71 contenidos). Es condición necesaria.
6. **Solo para los que pasen 5:** ventana de x de las fuerzas a un lazo con el contenido completo de cada modelo (una masa libre por tipo; niveles A, B, C de `a2cubed_forces`);
   potencial con K = −ln(S + S̄) + Σ|φ|², sin corrección añadida; U(1) anómalo exacto; cada condensado neutro en todas las cargas con las masas delante.
   «Fija el acoplo» = mínimo local en la ventana, en S y en lo que el U(1) anómalo mezcla con S, con prefactores que las masas permitidas puedan dar. Si solo se sabe que
   el cociente de masas necesario no está prohibido, se dice «no excluido», no «sí». Se da m₃/₂; usable: 10³ a 10⁶ GeV.
   Un mínimo que necesita una corrección de K elegida o una constante W₀ puesta a mano cuenta como «no».
7. **Controles del potencial.** SU(N) sola: solo un máximo en 2a Re S = √2. SU(6) × SU(7): Re S = 0,718 (`local-dilaton`). Dos métodos para lo que sostenga el veredicto.
8. **No se mira:** existencia de vacíos F = 0, protón, Yukawas, umbrales de cuerda, modelos nuevos.

Un «no» con su razón vale igual que un sí. Los 78 son una muestra de su clase: nada de aquí vale para la clase entera.

## Precisiones añadidas durante el cálculo (13:58), antes de mirar vacíos planos

* El punto 3 se aplicaba a materia quiral *con carga del ME*. En 56 sobra materia quiral bajo SU(3) × SU(3) ocultos pero neutra bajo el ME: se cuenta aparte.
* Punto 6: dos factores iguales del mismo nivel dan el mismo exponente. «Carrera» exige dos exponentes distintos.
* Para el único caso con exponentes distintos y b de mejor caso positivo (47: SU(2) diagonal de nivel 2 contra SU(2) de nivel 1) se comprueba además, como condición necesaria:
  D = 0 con el término de Fayet–Iliopoulos dejando enteros ME, el diagonal y el otro SU(2); y el orden mínimo de cada masa por cargas y sectores.
