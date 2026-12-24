# Umbrales de cuerda de los modelos Z6-I × Z3 con parte derecha A₂³

`opus-5.5-high`, tarea a2cubed-thresholds, 2026-12-24. Partida: 3d21d9d5, `local-a2cubed` @ 6e431967, `local-a2cubed-check` @ ef3defe5.
Datos: [a2cubed_thresholds.json](../data/a2cubed_thresholds.json), [a2cubed_thr_forces.json](../data/a2cubed_thr_forces.json),
[a2cubed_thresholds_scan.json](../data/a2cubed_thresholds_scan.json). Los R-ID son propuestas.

Palabras: un «umbral» Δ_a es el efecto a un lazo de toda la torre de estados pesados sobre la fuerza a. x es 1/α de la cuerda. «Ventana» es el
intervalo de x en el que hay masas permitidas que dan exactamente las tres fuerzas.

## Respuesta

1. **La ventana del contenido 28 se mueve y se estrecha un poco; no se cierra.** Pasa de x entre 9,42 y 9,92 a x entre **10,02 y 10,45**: de 0,50 a 0,43 de
   ancho. Los contenidos 2 y 7 siguen sin encajar, por 2,90 y 3,04 (antes 2,87 y 2,89). Ninguna conclusión de `local-a2cubed.md` cambia.
2. **Hay fórmula cerrada para la clase.** No basta con b_a y k_a, como en la otra clase: hacen falta además unos pocos coeficientes de la función de
   partición. Se sacan en 10 a 60 segundos por modelo, sin ninguna integral.
3. **Regla de recuento:** quirales = 3 × vectores + 194 − 9 n₂⸝₃ − 24 n₅⸝₆ − 4 n₁⸝₂ − n₁⸝₃. La regla simple «3 × vectores + 222» de la otra clase no vale aquí.
4. **Ningún módulo neutro sin torcer**, y los toros de los sectores N = 2 están congelados. No hay nada que ajustar con ellos.

## 1. Umbrales

| Δ/k | contenido 28 | contenido 2 | contenido 7 |
|---|---:|---:|---:|
| color, k = 2 | −7,20075 (b = 11) | −6,36504 (5) | −6,23599 (2) |
| débil, k = 2 | −7,66285 (11) | −6,26304 (8) | −6,09999 (6) |
| hipercarga, k = 10/3 | −6,89058 (121/3) | −5,93663 (88/3) | −4,58820 (130/3) |
| SU(2) oculto, k = 1 | −9,19867 (5) | no hay | −5,96399 y −4,90379 |

Los U(1) ocultos están en los datos: 42 direcciones en total. *Numerical.*

| control escrito antes | exigido | obtenido |
|---|---|---|
| parte sin masa de B_a frente al espectro confirmado | ≤ 10⁻⁶ | 1·10⁻¹⁰ |
| invariancia bajo T y S, cada familia de sectores aparte | ≤ 10⁻⁸ | 2·10⁻¹¹ |
| dos mallas y dos cortes | ≤ 10⁻⁵ | 3·10⁻¹² |
| Z₃ con encaje estándar, mismo integrador | b = 72, 72, −90; Δ₃ − Δ₈ = 11 | 72, 72, −90; 11,0162 |

El control publicado prueba la integral y la prueba modular, que son las de `z3xz6_thresholds.py`; la función de partición de esta clase es nueva y se prueba con
los otros tres controles y con la sección 2.

## 2. La fórmula cerrada

**Δ_a = 0,0680012223 b_a + (ln 2 / 3) β_a − 8,6144822614 k_a − Σ_h c_h (P_h,a − h k_a n_h / 2)**

| h | 2/3 | 5/6 | 1/2 | 1/3 |
|---|---|---|---|---|
| c_h | 2 ln 2 | 2 ln 5 | ln 3 | (2/3) ln 2 |

* n_h es el coeficiente de la función de partición en el nivel izquierdo −h y derecho 1 − h, y P_h,a lo mismo con Q² dentro. Esos estados no son
  físicos (los dos niveles no coinciden), pero entran en la integral. n_h es una suma con signo y puede ser negativo.
* β_a es la parte de b_a que va con las funciones derechas nuevas de esta clase.

**De dónde sale.**

* Las funciones de los movimientos derechos generan exactamente las formas modulares de peso 1 de Γ(6), dimensión 6 (rango y resto 3·10⁻¹³ a 5·10⁻¹² en el
  contenido 28). Los sectores donde θ entra un número par de veces, y todos los N = 2, usan solo las dos de la otra clase (red A₂ en τ). Las otras cuatro son las mismas
  funciones en 2τ, τ/2 y (τ + 1)/2.
* Eso obliga a la parte izquierda a estar en un espacio finito, que queda fijado por los coeficientes de arriba. Las constantes salen de integrar una base de
  ese espacio, sin usar ningún modelo.
* **Coincide con la integral directa a 2·10⁻¹¹ en las 42 direcciones de los tres modelos, sin ajustar nada.** Con los datos de la otra clase da su constante −9,8875106.
* Estado: que los umbrales son combinación lineal de esos datos es `symbolic`, dado el hecho numérico sobre el rango. Los logaritmos son un reconocimiento
  de constantes calculadas con 10 cifras (`numerical`), no una deducción.

**Parte no probada con modelos.** Los términos de h = 5/6 y h = 1/2 valen cero en todos los modelos calculados: sus coeficientes salen solo de la base de formas.

**Lo que falta para que sea «solo contar campos».** No he encontrado β_a a partir del espectro sin masa: una relación lineal con b_a repartido por la paridad del sector, los niveles y
los P_h falla en 24 modelos. Hay que calcular los coeficientes, pero no la integral.

**Regla de recuento.** Sale de las mismas formas, con peso −1: 188 = 72·7/3 + 30·2/3, y 188 + 6 = 194. Se cumple en los tres modelos confirmados
(263, 218 y 244 quirales) y en todos los de la sección 5.
Como n_h no se lee del espectro, solo sirve de control rápido junto con los coeficientes.

## 3. Sectores N = 2 y módulos

* Hay tres familias, una por plano derecho. Los planos 1 y 2 quedan fijos por un Z₃ (θ²φ y θ²φ²); el plano 3, por el Z6 que generan θ³ y φ.
* **Los tres toros están en T = U = e^(2πi/3).** Sus funciones derechas son las de la red A₂ en τ, también en los pares con θ³: resto ≤ 6·10⁻¹².
* **No hay módulo neutro sin torcer** (`symbolic`): sería una corriente izquierda neutra, con signo +1 o −1 bajo θ, por un movimiento derecho con fase 1/6, 1/6 o −1/3. El producto
  nunca es invariante. Además el espectro no tiene ningún campo quiral neutro en ningún sector, en los tres modelos (`numerical`).
* Quedan libres el dilatón y los valores de campos cargados.

## 4. Las fuerzas

Masas libres, límites y programa de `local-a2cubed.md`: una masa por tipo, una de supercompañeras, un lazo. Variante C: tripletes de color, y también el sextete,
por encima de 10¹⁶ GeV. Sin umbrales se reproduce lo publicado (9,45–9,9 en su malla de 0,05). Con malla de 0,005:

| contenido 28, variante C | sin umbrales | con umbrales |
|---|---|---|
| ventana exacta de x | 9,42–9,92 | **10,02–10,45** |
| fallo ≤ 0,5 | 9,15–10,77 | 9,76–11,30 |
| triplete débil (GeV), en el centro | 1,0·10⁸–7,4·10⁸ | 0,9·10⁸–5,1·10⁸ |
| supercompañeras (TeV) | 2,5–5,4 | 2,5–4,8 |
| sextete; pares d (10¹⁶ GeV) | 1,0–1,6; 1,0–1,4 | 1,0–1,5; 1,0–1,35 |
| pares L; e (10¹⁷ GeV) | > 4,8; > 5,2 | > 4,8; > 5,2 |

* Casi todo el efecto es común a las tres fuerzas: x sube 0,57. La parte que cambia las diferencias es de 0,14 en 1/α como mucho; por eso la ventana solo pierde 0,07 de ancho.
* El umbral es un 5–6 % del nivel árbol, y 1/α en M_s queda en 19,3, 19,2 y 32,3: región controlada.
* **La ventana es estrecha también en masas.** Hacen falta a la vez color al borde inferior permitido, supercompañeras de unos pocos TeV, L y e casi en M_s y un triplete débil a unos
  10⁸ GeV. Eso ya era así sin umbrales. Con las variantes A y B (color ligero permitido) la ventana es ancha: 1–13,95 sin y 1–14,45 con.

| fallo mínimo, variante C | sin | con |
|---|---:|---:|
| contenido 2 | 2,874 | 2,896 |
| contenido 7 | 2,893 | 3,038 |

En la variante A el 7 encaja en x 4,9–9,9 sin y 5,45–10,1 con; en la B, 5,45–9,9 y 6,05–10,1. El 2 no encaja en ninguna.

## 5. Otros modelos de la clase, con la fórmula

He calculado 24 de los 78 modelos de tres familias: los contenidos 0–13 y los once cuyo fallo C era ≤ 0,5 en `local-a2cubed` (28 incluido). La regla de recuento y el b_a
del espectro se cumplen en los 24. No es la lista completa. Variante C, malla de 0,05:

| contenido | ventana exacta sin | con | nota |
|---|---|---|---|
| 26 | 9,45–10,25 | 10,15–10,65 | se estrecha de 0,80 a 0,50 |
| **28** | 9,45–9,9 | 10,05–10,4 | |
| 60 | 7,65–11,55 | 8,6–12,35 | |
| 62 | 7,65–11,55 | 8,55–12,3 | |
| 66 | 8,4–10,85 | 9,2–11,55 | |
| 67 | 8,05–10,3 | 8,85–11,1 | |
| 5, 46, 56, 57 | casi (fallo ≤ 0,03) | casi (≤ 0,15) | fallo ≤ 0,5 en un intervalo de x de 1,2 a 2 |
| 50 | fallo 0,26 | 0,20 | |

* En los otros trece el fallo se mueve 0,15 como mucho y queda en 1,7 o más. **En los 24, los umbrales nunca abren ni cierran una ventana exacta.** Δ/k va de −10,6 a −4,6.
* El 28 tiene la ventana más estrecha de los seis que encajan. De los seis, solo 26, 28 y 66 tienen un H_u con un solo quark pesado, según `local-a2cubed.md`.
* A menudo dos torsiones dan el mismo contenido cargado; he tomado la primera. En el contenido 1 ninguna reproduce la lista del índice (difieren en 10 campos): su fila no es fiable
  como «contenido 1», aunque sí es un modelo de la clase.

## Criterio

| punto | resultado |
|---|---|
| cuatro controles | cumplidos |
| fórmula, ≤ 10⁻⁶ en tres modelos sin ajuste | cumplido, 2·10⁻¹¹; necesita β, P y n además de b y k |
| regla quirales–vectores | cumplida en los tres, con los n_h; la versión solo con vectores es falsa |
| ¿cambian los umbrales la conclusión? | **no**: la ventana del 28 no desaparece y las de 2 y 7 no aparecen |

## Qué no está mostrado

* Que un vacío dé esas masas: es de a2cubed-flat.
* Dos lazos. Con una ventana de 0,43 y diferencias que dos lazos suelen mover más que los umbrales, **el encaje exacto del 28 no está asegurado a dos lazos**; puede ensancharse o
  cerrarse. No lo he calculado.
* Los umbrales son los del punto sin valores de campos. No incluyo la parte gravitatoria universal, igual para las tres fuerzas por nivel.
* La función de partición usa las constantes de sector del motor de `a2cubed-check`; un error ahí rompería la invariancia modular o el espectro, pero no es una comprobación ajena.
* La fórmula vale para N = 1, parte derecha A₂³, θ de Z6-I y φ de orden 3. No está probada con el desplazamiento extra δ de orden 2.

## Relación con el registro

No contradice ningún R-ID. La fórmula de R6581 (red derecha E₆) es el caso sin las cuatro funciones nuevas y sin estados polares; su constante sale aquí igual. R6526 se mantiene
con la ventana corregida.

## Títulos propuestos

* **R6670** (numerical): *One-loop thresholds of the Z6-I x Z3 models with right part A2^3: Delta_a/k_a = -7.20075, -7.66285, -6.89058, -9.19867 (content 28), -6.36504, -6.26304, -5.93663
  (content 2), -6.23599, -6.09999, -4.58820, -5.96399, -4.90379 (content 7) for colour, weak, hypercharge and the hidden SU(2)s.*
* **R6671** (symbolic given the numerical rank; constants numerical): *In this class the right movers span M_1(Gamma(6)) and Delta_a = 0.0680012 b_a + (ln 2/3) beta_a - 8.6144823 k_a - sum c_h (P_h - h k_a n_h/2),
  c = 2 ln 2, 2 ln 5, ln 3, (2/3) ln 2 for h = 2/3, 5/6, 1/2, 1/3; checked to 2e-11 in 42 directions of three models.*
* **R6672** (same status): *Chiral multiplets = 3 vectors + 194 - 9 n_2/3 - 24 n_5/6 - 4 n_1/2 - n_1/3.*
* **R6673** (symbolic): *No neutral untwisted modulus; the three N = 2 tori sit at T = U = exp(2 pi i/3).*
* **R6674** (numerical): *With the exact thresholds the one-loop window of content 28 moves from 1/alpha_st in [9.42, 9.92] to [10.02, 10.45]; contents 2 and 7 miss by 2.90 and 3.04.*

R6675–R6679 quedan sin usar.

## Siguiente paso

Dos lazos para el contenido 28 en la ventana nueva, y que a2cubed-flat diga si el triplete débil puede quedar cerca de 10⁸ GeV con los pares L y e en M_s. Es lo que decide
el encaje; los umbrales ya no.

## Reproducir

Los ficheros `a2cubed_{lattices,index,forces,hit}.py`, `a2cubed.json` y `a2cubed_definitions.json` son de `local-a2cubed`; `a2cubed_check_*.py`, de `local-a2cubed-check`;
`z3xz6_thresholds*.py`, de `local-z3xz6-thresholds`. Van en una carpeta (aquí `X`, ignorada por git) añadida a `PYTHONPATH`.

    export PYTHONPATH="src;agents/opus-5.5-high/scripts;X"
    python X/z3xz6_thresholds.py control
    python agents/opus-5.5-high/scripts/a2cubed_thresholds.py X/a2cubed_definitions.json 28:0:0:0 thr.json    # 11 minutos; 2:0:1:0 y 7:0:1:0, 2 minutos; 138 MB
    python agents/opus-5.5-high/scripts/a2cubed_thresholds_formula.py constants const.json
    python agents/opus-5.5-high/scripts/a2cubed_thresholds_formula.py test X/a2cubed_definitions.json const.json thr.json polar.json 28:0:0:0 2:0:1:0 7:0:1:0
    python agents/opus-5.5-high/scripts/a2cubed_thr_forces.py X/a2cubed.json thr.json forces.json
    python -m pytest -o addopts= tests/test_a2cubed_thresholds.py                                             # pasa

hep-th/9205070 se cita por los números y la fórmula ya recogidos en `local-z3xz6-thresholds.md`; hoy no lo he abierto.

---

# Criterio de aceptación, escrito antes de calcular

`opus-5.5-high`, tarea a2cubed-thresholds, 2026-12-24. Partida: 3d21d9d5, `local-a2cubed` @ 6e431967, `local-a2cubed-check` @ ef3defe5.

**Modelos.** Contenidos 28, 2 y 7 de `a2cubed_definitions.json`, con los planos, la elevación y la torsión del motor de `a2cubed-check`
(las del espectro confirmado). Niveles (2, 2, 10/3).

**Fórmula** (hep-th/9205070, como en `local-z3xz6-thresholds.md`). 1/α_a(μ) = k_a x + (b_a/2π) ln(M_s/μ) + Δ_a/4π, x = 1/α de la cuerda,
M_s = 5,27·10¹⁷ GeV √(4π/x), Δ_a = ∫ d²τ/τ₂ (B_a − b_a), Q² → Q² − k/(8πτ₂).

## Controles. Si falla uno, no doy umbrales

1. Parte sin masa de B_a menos el b_a del espectro confirmado, en color, débil, Y, SU(2) oculto y U(1) ocultos: ≤ 10⁻⁶.
2. τ₂B_a invariante bajo T y S, cada familia de sectores (N = 1 y cada plano fijo) aparte: error relativo ≤ 10⁻⁸.
3. Dos mallas y dos cortes: cambio de Δ_a/k_a ≤ 10⁻⁵.
4. Caso Z₃ con encaje estándar: el mismo integrador debe dar b = 72, 72, −90 y Δ₃ − Δ₈ = 11 (dos cifras impresas).

## Fórmula cerrada

Se mide el espacio que generan las funciones de los movimientos derechos y se deduce de él qué datos fijan Δ_a. Se acepta si reproduce Δ_a/k_a
a ≤ 10⁻⁶ en todas las direcciones de al menos tres modelos con coeficientes que no se ajustan a esos modelos, o que se ajustan en unos y se
prueban en otros. Si hacen falta datos además de b_a y k_a, se dice cuáles y si se pueden contar sin la función de partición. Lo mismo para la
regla quirales–vectores: se da solo si se cumple en los tres, y se busca su excepción.

## Fuerzas

Las mismas masas libres y límites que `local-a2cubed.md` (`a2cubed_forces.py`, variantes A, B y C, una masa de supercompañeras, un lazo). Primero se
reproduce sin umbrales la ventana 9,45–9,9. Después, con Δ_a: ventana de x con fallo 0, menor fallo, y ventana con fallo ≤ 0,5 en los dos casos.
«Se ensancha», «se mueve» o «se cierra» se dice comparando los extremos con la misma malla de x (0,05). Los umbrales **cambian la conclusión** si
la ventana C del 28 desaparece, o si la de 2 o la de 7 aparece.

IDs: R6670–R6679. Nada de vacíos ni de masas de vacíos (a2cubed-flat).
