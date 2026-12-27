# V18: el ajuste de las fuerzas no sobrevive, y la segunda familia sí tiene un sitio, V12

Tarea `vacuum-v18`, opus-5.5-high (Opus 5.6), 23 de diciembre de 2026. Continúa [`vacuum-v21.md`](vacuum-v21.md), [`thresholds-s5c.md`](thresholds-s5c.md) y [`large-torus-s5c.md`](large-torus-s5c.md).

«Vev» es el valor de un campo en el vacío. «Orden n» es un término con n vevs. m_S es la masa común de las superpartículas y los sobrantes. A es el área del toro del plano 3. δ₁ − δ₂ y δ₃ − δ₂ son los umbrales de la cuerda en 1/α. Un «par» es aquí un D–dᶜ más un H_u–L. t ≈ 0,35–0,45 es lo que multiplica cada vev.

## 1. Resultado

1. **El ajuste de PR #852 no sobrevive.** Usaba el contenido de V, sin pares ligeros. V20 deja 4 pares y V18 deja 5. Con ellos los acoplos se hacen fuertes antes de llegar a la cuerda si m_S < 4·10¹⁰ GeV (V20) o < 1,3·10¹¹ GeV (V18). El ajuste necesita m_S ≈ 5–9·10⁹ GeV.
2. **Con V18 y A ≈ 25 falla la hipercarga.** A la m_S que da el condensado faltan 3,1 unidades de 1/α₁. El color queda a 0,7. En la m_S más baja posible faltan 2. Con el criterio fijado en `vacuum-v21` (más de 2 unidades), **V18 queda descartado en esa dirección del toro.**
3. **La segunda familia no pide romper la simetría σ. Pide apagar cuatro vevs.** En el extremo de V18 donde 3, 5, 6 y 19 son cero (**V12**) el strange y el muon tienen masa al mismo orden que el bottom y el tau: 2.
4. **Tres familias pesadas son imposibles así.** He mirado los 2²⁸ conjuntos de vevs que respetan σ. Ninguno da masa a las tres familias down y de leptones, ni a dos de ellas junto con tres up. El patrón «dos familias pesadas y una casi sin masa» sale de las reglas.
5. **Cada familia down con masa cuesta un par ligero más:** 4, 5 y 6 en V20, V18 y V12. Por eso V12 empeora las fuerzas.
6. **El gravitino sale en 4–8·10¹¹ GeV en V18**, dentro de la ventana de 10⁹–10¹² GeV. Es un orden de magnitud: el dilatón rueda.
7. **El área no queda fijada cerca de 25.** Hay un mínimo en A ≈ 14 solo si algo ajeno sujeta el dilatón. Con el dilatón del propio condensado desaparece.
8. **Problema nuevo y serio: los quarks ocultos rompen la paridad de materia.** El par 3 + 3̄ no tiene masa a ningún orden. El condensado lo empuja hasta la escala de la cuerda, y en V18 eso hace pesado al Higgs y desestabiliza el protón.

## 2. ¿Sobrevive el ajuste de las fuerzas?

### 2.1. El contenido

Un par pesa por W si sus fases bajo σ suman 1/2. Si suman 0, W lo prohíbe, pero el potencial de Kähler lo permite. Entonces pesa m₃/₂ por los vevs que haga falta. *Symbolic.*

| campos en V18 | masa por W | masa por Kähler |
|---|---|---|
| octetes, tripletes, par (3,2) | nunca | orden 0: ≈ m₃/₂ |
| un par D–dᶜ (174–171) y un H_u–L (167–118) | nunca | orden 0: ≈ m₃/₂ |
| otros cuatro D–dᶜ y cuatro H_u–L | uno de cada a orden 12; el resto nunca | orden 2: ≈ 0,1–0,5 m₃/₂ |
| par de Higgs | orden 12 | orden 7 |

> **Reserva añadida el 24 de diciembre de 2026.** La primera fila puede ser falsa para el par (3,2) y para el octeto y el triplete de θ³: `local-soft-masses` §4 y §11 encuentran que sin vevs el potencial de Kähler no les da masa de fermión. Son dos argumentos analíticos, simetría y modos cero, del mismo autor; nadie más lo ha repetido. Si m₃/₂ viene del condensado oculto, la masa puede volver a ser del orden de m₃/₂ (R6317). La cuenta de abajo no se ha rehecho.

Los pares son multipletes completos: a un lazo no cambian las diferencias entre fuerzas. Lo que hacen es **aumentar el acoplo** y obligar a subir m_S. Y al subir m_S, α₁ y α₂ dejan de encontrarse.

### 2.2. La cuenta

Dos lazos, Modelo Estándar por debajo de m_S. «Pide» son los umbrales que harían encajar las tres fuerzas.

| | V | V20 | V18 | V12 |
|---|---:|---:|---:|---:|
| pares ligeros | 0 | 4 | 5 | 6 |
| m_S mínima (GeV) | 1,3·10⁸ | 4,1·10¹⁰ | 1,3·10¹¹ | 3,8·10¹¹ |
| pide δ₁ − δ₂, en esa m_S | +1,1 | −2,4 | −3,2 | −3,8 |
| pide δ₃ − δ₂, en esa m_S | −2,8 | −1,3 | −1,0 | −0,7 |
| ¿encaja con A = 22,6; 25; 29,5? | sí: α₃ = 0,111–0,123 | **no** | **no** | **no** |

En A = 25 los umbrales son δ₁ − δ₂ = −1,1 a −1,3 y δ₃ − δ₂ = −0,9 a −1,1.

* **No es un problema de las masas de los sobrantes.** 60 sorteos con factores de 1/3 a 3, y los pares de orden 2 más ligeros: en A = 25 no se salva ninguno.
* **¿Cuánto tendrían que pesar los cinco pares?** Unas 10⁴–10⁵ veces m_S. Con 10⁵ sale α₃ = 0,1145.
* **Una dirección distinta podría.** En (−1,2x, 0) hace falta A > 50 con masas iguales, y entonces m_S > 10¹⁴ GeV. Con las masas sorteadas encajan 26 de 60 casos, pero solo 4 con m_S < 2·10¹² GeV. Son diez factores libres más el área: no predice nada. Y ese toro no se ha comprobado para el top ni para el charm.
* **El Higgs aprieta.** λ se anula en 3·10¹⁰ GeV con los valores centrales, y entre 2·10⁹ y 2·10¹² al mover m_t y α₃. V18 vive por encima del centro.

### 2.3. ¿Cuántos números se ajustan?

| | datos | ajustados | resultado |
|---|---|---|---|
| V con A | 3 acoplos | g_st, m_S, A | encaja; no predice |
| V con A y m_S = m₃/₂ | 3 acoplos | g_st, A | falla solo 0,3 unidades en α₁ y 0,06 en α₃ |
| **V18 con A y m_S = m₃/₂** | 3 acoplos | g_st, A | **falla 3,1 unidades en α₁ y 0,7 en α₃** |

La segunda fila es llamativa, pero V no es un vacío y tiene los octetes sin masa. No la cuento como acierto.

## 3. La simetría espejo

* **Qué es.** La red de partida es la de cuatro bloques E₆. Dos los intercambia θ: de ahí salen el color y la fuerza débil. El tercero da el SU(3) oculto. Del cuarto queda a la izquierda un SU(3) roto a U(1)². **P refleja una sola dirección, y está entera en ese cuarto bloque**, junto con la dirección compañera del toro del plano 2. *Numerical, cálculo exacto de red.*
* **No intercambia los dos bloques transpuestos** ni toca el color, la fuerza débil o la fuerza oculta. En el lenguaje usual de orbifolds equivale a cambiar entre sí dos de los tres puntos fijos del plano 2. *Heuristic: el plano 2 solo gira por la derecha.*
* **Qué la rompe.** Ningún módulo: el plano 2 no tiene, y los del plano 3 la respetan. Solo los vevs que no van por parejas.
* **σ es P por una fase, y es una simetría R:** cambia W en −W. Su anomalía es 1/2, 1/2 y 1/4 para color, débil y oculto, en la proporción 2 : 2 : 1 de los niveles. Es lo que el dilatón puede cancelar, como con el U(1) anómalo. *Symbolic.*

### ¿Se puede romper un poco?

**No de forma continua.** Hay 12 combinaciones neutras impares bajo σ. Una se la come un U(1). Las otras 11 pesan en V18 y V20. Cualquier empujón pequeño queda dividido por esa masa: con m₃/₂ ≈ 10¹² GeV sale 10⁻⁴ o menos. El strange pide 0,02 veces el bottom y el muon 0,06 veces el tau. **El efecto del orden de W no basta.** *Heuristic para el tamaño.*

> **Corrección a `vacuum-v21`:** en V18 los campos neutros con masa son 22, no 24. Aquel programa sorteaba aparte cada derivada de W. Con un solo W consistente V18 sigue siendo solución: 8 de 8, V < 10⁻²⁹. Además, Q Q Q L con el L del tau empieza a orden 4 y no a 3, como dice R6146: es el mínimo exacto por programación entera.

## 4. La segunda familia: V12

**La regla.** El H_d ligero se acopla solo a tres dᶜ, de fase 11/12. Esos mismos tres se emparejan con los D de fase 7/12. Cada pareja que pesa quita un down con masa. V20 forma tres parejas, V18 dos y **V12 una**.

V12 son 12 vevs: 10 = 15, 11 = 16, 18 = −28, 34 = −35, 20, 40, 43 y 45.

| | V18 | V12 |
|---|---|---|
| términos D, solo hipercarga y paridad | sí | sí, con un Z2 más |
| ecuaciones F hasta orden 5 | se resuelven moviendo módulos | **no hay ninguna** |
| W | 0 a todo orden | 0 a todo orden |
| down y leptones con masa a orden 2 | 1 y 1 | **2 y 2** |
| up a orden 2 | 3 | 2; el tercero, a orden 20 |
| masa de Higgs por W | orden 12 | orden 20 |
| segundo / primero, down | 0 | 0,26 (0,15–0,42) |
| segundo / primero, leptones | 0 | 0,30 (0,17–0,46) |
| medido | | 0,02 y 0,06 |

Los cocientes usan coeficientes al azar; el paréntesis es del 16 al 84 %.

* **El tamaño natural es 5–13 veces demasiado grande.** En el toro grande los coeficientes caen con el área y puede cambiar. Son cuatro entradas por matriz: Q 128 y 132 con dᶜ 52 y 55, y L 31 y 33 con eᶜ 200 y 201. La otra tarea ya calcula ese tipo de amplitud.
* **El charm queda sin vevs que ajustar.** Los dos up de V12 llevan los mismos vevs (20 y 40), así que y_c/y_t es solo geometría. Con las integrales de `large-torus`: **0,013, 0,008 y 0,003 para A = 22,6, 25 y 29,5**. Se mide 0,0028. *Heuristic: orden más bajo.*
* **El top se puede ajustar.** Queda una dirección plana, y α′|s s′| puede tomar cualquier valor.
* **El vacío no está cerrado del todo.** Aparecen términos F a orden 10 y 13. No los he resuelto.
* **La primera familia queda desacoplada.** σ prohíbe a todo orden la masa del down ligero y del electrón. Tampoco hay un ángulo de Cabibbo de 0,22. Son dos problemas abiertos.
* Hay 144 conjuntos sin ecuaciones F hasta orden 5; los seis más pequeños son variantes de V12.

## 5. Ruptura de la supersimetría

**La masa del 3 + 3̄ es cero a todo orden, y no solo por σ.** M = 3·3̄ es impar bajo la paridad de materia. Ningún vev par puede darle masa. *Symbolic.*

* **El potencial.** Con un solo sabor, W = 2 (Λ⁸/M)^½ ([hep-th/9509066](https://arxiv.org/abs/hep-th/9509066)). Es invariante bajo el U(1) anómalo: la carga de Λ⁸ que da el dilatón es justo la de M. *Symbolic.*
* **M huye.** El primer término que lo frenaría tiene 11 vevs, con un neutrino derecho, o 27, con M². Con masas blandas κ m₃/₂ para los quarks, el equilibrio da |q| ≈ 0,84 M_P/√κ, que es la escala de la cuerda. No depende de Λ. *Heuristic.*
* **Dilatón: runaway.** Su término F vale (1 + 2π/α_h) ≈ 25 veces m₃/₂ M_P. El potencial es positivo y cae hacia acoplo débil.

| contenido, A = 25, m_S = m₃/₂ | g_st | Λ (GeV) | m₃/₂ (GeV) |
|---|---:|---:|---:|
| V | 1,35 | 1,4·10¹⁶ | 7·10⁹ |
| V20 | 1,48 | 3,8·10¹⁶ | 4·10¹¹ |
| **V18** | 1,51 | 4,6·10¹⁶ | **8·10¹¹** |
| V18, punto racional | 1,72 | 3,9·10¹⁶ | 4·10¹¹ |
| V12 | 1,54 | 5,4·10¹⁶ | 1,6·10¹² |

En V18, si m_S es 0,1 o 30 veces m₃/₂, m_S queda entre 6·10¹¹ y 1,4·10¹² GeV. Depende poco porque m₃/₂ cae muy rápido al bajar g_st.

**El área.** |W|²e^K ∝ exp(−Δ_h/2), con Δ_h el umbral del SU(3) oculto.

| dirección | dilatón sujeto por otra cosa | con su propio término F |
|---|---|---|
| (−0,4x, −x) | mínimo en A ≈ 14 | sin mínimo: A baja |
| (0, −3x) | giros en A ≈ 2,2; 2,8 y 6; luego A crece | sin mínimo: A crece |

El ajuste de V pedía 22,6–29,5. Además `large-torus` ya vio que los otros módulos deshacen ese mínimo. *Heuristic.*

## 6. Protón y neutrinos en V18

* **Q Q Q L pasa.** Existe a orden 4 para el L del tau. Su tamaño típico es 0,01–0,04, el que ya daba `vacuum-v21`. A 4–8·10¹¹ GeV el límite, escalado de `high-scale-susy`, es de orden 1.
* **Pero la paridad no aguanta.** Con M encendido aparecen u d d y Q L d a orden 6. Eso da λ′λ″ ~ t¹² ≈ 3·10⁻⁶ o más. El límite a 4–8·10¹¹ GeV es 3·10⁻⁸ a 1·10⁻⁷. **Se pasa por un factor 10 a 100.**
* **También aparece L H_u a orden 6,** unos 10¹⁵ GeV. Haría pesado al Higgs ligero.
* En V12 esos términos suben a orden 14–18 para los campos ligeros. u d d y Q L d dejan de ser un problema, y L H_u baja a unos 10¹² GeV, todavía del orden de m₃/₂ o más.
* **Neutrinos: no cuadra con los datos.** El único acoplo sin vevs lo usa el L 118, que pesa m₃/₂. Los tres ligeros empiezan a orden 9. Con neutrinos derechos de 10¹¹ GeV salen 10⁻⁶–10⁻⁴ eV. Las oscilaciones piden al menos uno de 0,05 eV y otro de 0,009. El término directo con la escala de la cuerda da 10⁻⁵ eV. *Heuristic.*

## 7. Estado y límites

| afirmación | estado |
|---|---|
| contenido ligero de V20, V18 y V12 | symbolic en las reglas; órdenes de Kähler calculados hasta 8 |
| el ajuste con A = 22,6–29,5 no existe con 4, 5 o 6 pares | numerical, dos lazos |
| P vive en el cuarto bloque | numerical |
| 11 campos impares pesan | numerical, coeficientes al azar |
| 2²⁸ conjuntos: nunca tres familias | numerical: enumeración completa, masas de pares hasta orden 5 y Yukawas hasta 4 |
| V12: D = 0, W = 0, F = 0 hasta orden 5 | symbolic |
| cocientes s/b y μ/τ | heuristic |
| M sin masa, impar bajo la paridad | symbolic |
| gravitino, área, huida de M | heuristic |
| protón y neutrinos | heuristic |

* «Acoplo fuerte» quiere decir 1/α < 1,5 por debajo de la cuerda. Cerca de ese borde los dos lazos no son fiables, pero subir el corte empeora las cosas.
* No incluyo Yukawas de los campos nuevos en las fuerzas.
* Solo cuento vevs neutros, pares bajo la paridad y que respetan σ. Podría existir otra rama sin σ. No la he buscado.
* Los umbrales de cuatro de las nueve clases de toro solo llegan a A = 16. Por sus coeficientes, ninguna de las cuatro baja δ₁ − δ₂ al crecer el área, que es lo que V18 necesita.
* El potencial del condensado usa Λ a un lazo y métrica canónica para los quarks.
* No he ejecutado pytest.

## 8. Títulos propuestos

* *S5c with the light content of its supersymmetric vacua: 4, 5 and 6 pairs D-d^c plus H_u-L stay at m_S in V20, V18 and V12, and the couplings become strong below the string scale unless m_S > 4e10, 1.3e11 and 3.8e11 GeV; the fit of the three forces with a torus area of 22.6-29.5, found with the content of V, has no solution.* (`numerical`)
* *S5c, V18 at A = 25 with m_S equal to the gravitino mass: 1/alpha_1 misses by 3.1 and 1/alpha_3 by 0.7.* (`heuristic`)
* *S5c: the mirror P reflects one direction of the SU(3) left over from the fourth E6 block together with plane 2; it does not exchange the transposed blocks, and no modulus breaks it.* (`numerical`)
* *S5c, V12: twelve vevs (10, 11, 15, 16, 18, 20, 28, 34, 35, 40, 43, 45), D-flat, only hypercharge and matter parity (and one more Z2) left, W = 0 to every order and no F term below order 10; two families of up quarks, down quarks and charged leptons have couplings at order 2.* (`symbolic`)
* *S5c: none of the 2^28 supports of sigma-even vevs gives three massive families of down quarks and charged leptons, or two together with three massive up quarks (pair masses to order 5, Yukawa couplings to order 4).* (`numerical`)
* *S5c: the hidden meson 3 3bar is odd under the matter parity of the 40 fields, so it has no mass term at any order and the condensate breaks matter parity; in V18 the terms u d d M, Q L d M and L H_u M start at order 6.* (`symbolic`)
* *Correction to the evidence of R6146: with one coefficient per monomial of W the neutral masses of V18 have rank 22, not 24; and QQQL with the lepton of the tau starts at order 4, not 3.* (`numerical`)

## 9. Reproducir y siguiente paso

    export PYTHONPATH=src:agents/opus-5.5-high/scripts:agents/opus-5.5-high/exotics
    python agents/opus-5.5-high/scripts/e6_v18_family.py --save ORB5          # 30 minutos con la máquina cargada
    python agents/opus-5.5-high/scripts/e6_v18_forces.py table|plane TORUS    # una hora
    python agents/opus-5.5-high/scripts/e6_v18_forces.py all --save           # 6 minutos

Scripts: [`e6_v18_family.py`](../scripts/e6_v18_family.py), [`e6_v18_forces.py`](../scripts/e6_v18_forces.py). Datos: [`e6_v18_family.json`](../data/e6_v18_family.json), [`e6_v18_forces.json`](../data/e6_v18_forces.json). Los límites del protón y las masas de neutrinos de la sección 6 son cuentas a mano con los órdenes de esos datos.

**Siguiente paso exacto:** buscar en S5c un vacío con otra de las seis paridades de materia, una en la que 3·3̄ sea par. Hay que exigir tres cosas: masa para el 3 + 3̄, dos familias down, y como mucho un par D–dᶜ y H_u–L ligero. Si ninguna paridad lo permite, S5c no puede tener a la vez paridad, supersimetría rota por su fuerza oculta y las tres fuerzas. En paralelo, calcular en A = 25 y 29,5 las cuatro entradas down y las cuatro de leptones de V12.
