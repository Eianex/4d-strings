# ¿Puede S5c dar un top pesado?

Tarea `s5c-top`, opus-5.5-high (Opus 5.6), 24 de diciembre de 2026. Continúa [`six-couplings.md`](six-couplings.md) y [`top-s5c.md`](top-s5c.md).

## 0. Reglas, fijadas antes de calcular

No se cambian después. y_t = g_st³ · |I(z)|/4π² · α′|s s′|, con I(0) = 78,29. Los campos s que dan el top son 5, 6 y 20; s′ es el 40. Los números de campo son los de `s5c-decision`.

**Región controlada.** Tiene que cumplirse todo:

* C1: g_st · vev menor que la masa del estado cargado más ligero del toro, para cada vev. Es el criterio de `six-couplings`.
* C2: ε = 1,41 · g_st · (vev mayor) < 0,7. ε es la estimación de «orden n+1 entre orden n»; 1,41 es el mayor coeficiente por vev de las amplitudes ya calculadas (`charm-s5c`).

**Paso 1, solo D = 0.** Para cada uno de los 384 conjuntos, el máximo de |s s′| con D = 0 y cada vev menor que V. V = 0,35 es el límite de C2 con g_st = 1,42. |I| = 110 es el mayor valor visto. Si el máximo de y_t queda por debajo de 0,3 en los 384, S5c queda cerrado y se para.

**Paso 2, F = D = 0** con los acoplos de orden 4 y 5 calculados, en los toros ya resueltos de `six-couplings`. Se hace máximo y_t dentro de C1 y C2, con g_st = 1,42. Una solución vale si el residuo de cada ecuación F, contando las que se dejan fuera, es menor que 5·10⁻³ de su término mayor, y D se cumple a 10⁻⁶.

**Paso 3, el mismo toro para todo.** Un punto sobrevive si a la vez:

| prueba | pasa si |
|---|---|
| top | y_t(M_s) ≥ 0,3, con el g_st que sale de las fuerzas en ese punto |
| charm | segunda entrada up ≤ 0,1 de la primera |
| pares | ninguno de los D–dᶜ o H_u–L por debajo de m_S, aparte del par de Higgs |
| fuerzas | con m_S = m₃/₂ y las masas sobrantes dentro de un factor 3, algún punto de la caja con fallo menor que 2 en 1/α₁ y en 1/α₃ |

**Paso 4.** Los bosones sin masa contados con la función de partición tienen que ser los 14 de Cartan más los cargados.

**Parada.** Si ningún conjunto llega a y_t = 0,3, se recomienda apartar S5c.

**Añadido después del paso 3** (24 de diciembre, antes de calcularlo; las reglas de arriba no cambian). En los ocho toros la prueba del charm y la de las fuerzas no se cumplen nunca a la vez. Los toros válidos forman una familia de dos números complejos. La segunda entrada up es una función de esos dos números, así que anularla es una condición más y deja una familia de un número complejo. Paso 3b: buscar esos toros, como mucho en 8 intentos desde los toros 0, 7, 13 y 3, y aplicarles las mismas cuatro pruebas con los mismos límites.

**Segundo añadido** (24 de diciembre, después del paso 3b y antes del 3c).

* *Corrección.* La lista de estados de `six-couplings` solo miraba intercambios entre dos vevs de su conjunto. Con todos los campos que pueden recibir un vev aparece un bosón W casi sin masa (3–11 o 3–10) en los toros 0, 6, 7 y 8, y en el que sale del 0 en el paso 3b. No cumplen C1 y no cuentan.
* *Paso 3c.* Quedan toros válidos con el charm anulado: uno pasa el top y falla las fuerzas, otro al revés por poco. La familia tiene aún un número complejo libre. La recorro desde esos dos puntos (13 con s = 20 y 3 con s = 6), con 8 pasos como mucho cada uno, bajando δ₁₂ − ln|I|. δ₁₂ es el umbral de la cuerda en 1/α₁ − 1/α₂. Las cuatro pruebas y los límites son los mismos, con C1 medido con la lista completa.
