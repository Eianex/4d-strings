# S5c en un toro grande: una sola área da la fuerza fuerte y el charm, pero no en la dirección esperada

Tarea `large-torus-s5c`, opus-5.5-high (Opus 5.6), 23 de diciembre de 2026. Continúa [`thresholds-s5c.md`](thresholds-s5c.md). Las pruebas y lo que contaba como fallo se guardaron antes de calcular (commit 8222b209; sección 2).

A es el área del toro del plano 3; A = 1 es el punto racional. x = A/6,93 o A/13,86, según el plano. «Dirección (a, b)» quiere decir que δ₁ − δ₂ y δ₃ − δ₂ crecen como a y b. V es el vacío de [`model-s5.md`](model-s5.md) y ℓ su fuente F pendiente. Los dos acoplos up de V son Q124 u147 y Q195 u159.

## 1. Resultado

1. **En la dirección del encargo, (0, −3x), no.** Hay un plano donde ℓ = 0 en toda la línea, sin extras con carga y con el grupo bueno. Pero en A = 4,6–5,5 el segundo quark up pesa entre 0,29 y 0,43 veces el top. Debería pesar 0,003.
2. **En otra dirección, (−0,4x, −x), sí.** Con A = 25, fijada solo por α₃ = 0,118, sale **y_c/y_t = 0,003**. Se mide 0,0028. Al cambiar las hipótesis sobre las masas, A va de 22,6 a 29,5 y el cociente, de 0,005 a 0,0012.
3. **La fuente ℓ se anula cerca** de esa línea, moviendo los otros módulos |z| ≈ 0,26. Los quarks extra pesan más de 0,8/√α′. El choque de `charm-s5c` entre el charm y la unificación desaparece.
4. **La cuenta: seis datos, cinco números ajustados y una dirección elegida.** Queda una predicción, el charm, y acierta. Pero de los seis tipos de plano permitidos solo uno lo da, y lo elegí después de verlos. **Es un indicio, no una prueba.**
5. **Nada fija el área.** El condensado oculto tiene un mínimo en A ≈ 19 si solo se mueve el área. Los otros módulos lo deshacen.
6. **Ese toro es demasiado grande para fiarse del desarrollo.** El estado neutro más ligero pesa 0,15/√α′ y los vevs de V valen 0,31/√α′ en las mismas unidades. Los términos con más vevs pueden ser igual de grandes.

## 2. Las pruebas

| prueba, fijada antes | (0, −3x), A = 4,6–5,5 | (−0,4x, −x), A = 22,6–29,5 |
|---|---|---|
| ℓ = 0 | **pasa**: cero en toda la línea | **pasa**: cero cerca; α₃ baja 0,0025 |
| grupo y extras con carga | **pasa** | **pasa** |
| primer estado del toro > M_s/10 | pasa: 0,37/√α′ el primero con carga; hay neutros a 0,08, que en A = 5 se quedan sin masa | pasa: 0,15/√α′, un tercio de M_s |
| m_t entre 150 y 190 GeV con los vevs de V | 187 y **191** | 190 y 189, en el límite |
| y_c/y_t entre 0,001 y 0,01 | **falla**: 0,43–0,29 | **pasa**: 0,005–0,0012 |
| caen como exp(−cA) | sí, c = π/6,93 | sí, c = 0,20 |
| fondo, tau, muon | no se puede calcular entero | tampoco |
| algo fija A | **falla**: mínimo en A = 1 | **falla**: ver sección 6 |

El intervalo de A recorre las dos variantes de `thresholds-s5c`: sobrantes iguales en M_s y una sola masa.

## 3. Cómo se calcula

* Las amplitudes son las de `charm-s5c`, sumas sobre una red de 10 dimensiones. Antes se cortaba por la longitud sin mover el toro, y eso solo vale para |z| pequeño. Ahora se cortan por la longitud ya movida. **Sirve en cualquier punto.**
* Los estados están normalizados: la métrica de Kähler a nivel árbol, sin vevs, ya está dentro.
* Con el toro grande hay estados ligeros y la integral tiene una cola larga. La cola es una exponencial y se suma aparte.
* **Una corrección de marco.** Los marcos derechos de los dos programas anteriores difieren en una reflexión. La fijan las clases de D₄. Afecta a las filas «ℓ·z = 0» de `thresholds-s5c`: usaban z en vez de su conjugado. Allí ya se vio que el efecto es del 1–3 %.

| comprobación | resultado |
|---|---|
| \|z\| = 0,1, contra el programa anterior | 77,7 y 77,4; 9,21 y 9,25 |
| ℓ a \|z\| pequeño, contra su pendiente | 0,0821 y 0,0820 |
| encajan las seis ordenaciones | error 10⁻³ a 10⁻² |
| dos versiones del código en A = 4,6–8 | iguales al 1 % |
| malla más fina, A = 25 | acoplo pequeño 0,633 → 0,629; grande 208 → 224 |

Con la malla fina el cociente baja de 0,0030 a 0,0028.

## 4. Todos los planos

Tres direcciones suben α₃. Tienen 52 planos en la lista de vectores cortos, de once tipos. A es la que da α₃ = 0,118 con los sobrantes iguales en M_s.

| dirección | planos | A | \|ℓ\| | segundo / primero |
|---|---:|---:|---:|---:|
| (0, −3x) | 2 | 4,6 | 3,4 | 0,87 |
| **(0, −3x)** | 2 | 4,6 | **0** | 0,42 |
| (0, −3x) | 4 | 10,4 | 8,8 | 0,56 |
| (0, −3x) | 4 | | | descartado: par de tripletes sin masa |
| **(−0,4x, −x)** | 8 | 22,6 | 0,77 | **0,0058** |
| (−0,4x, −x) | 8 | 22,6 | 0,77 | 0,58, y los dos muy pequeños |
| (−0,4x, −x) | 4, 8 y 8 | | | descartados: Q + Q̄ sin masa |
| (+1,6x, −2x) | 8 | 19,4 | 1,5 | 0,99 |
| (+1,6x, −2x) | 8 | | | descartado: par de tripletes sin masa |

**En (0, −3x) el fallo no depende de V.** El Higgs ligero solo tiene seis acoplos a orden 2. En 20 000 sorteos de los tres vevs que los acompañan, con A = 5, el segundo quark nunca baja de 0,21 veces el primero.

## 5. Los puntos buenos, con ℓ = 0

| A | α₃, una masa | α₃, sobrantes iguales | m_S (GeV) | Q195 u159 | Q124 u147 | cociente |
|---:|---:|---:|---:|---:|---:|---:|
| 22,6 | 0,111 | 0,115 | 5–6·10⁹ | 201 | 1,01 | 0,0050 |
| **25** | 0,113 | **0,118** | 6–7·10⁹ | 208 | 0,63 | **0,0030** |
| **29,5** | **0,118** | 0,123 | 8–9·10⁹ | 218 | 0,26 | **0,0012** |
| medido | 0,118 | 0,118 | | | | 0,0028 |

Las dos columnas de acoplos son la integral I; en el punto racional el top tiene 78,3.

* **Los papeles se cambian.** El top es Q195 u159 y el charm, Q124 u147.
* **Por qué sale pequeño.** Es el origen geométrico de siempre: los campos están en puntos fijos separados y el acoplo cae como exp(−área). El área que baja 1/α₃ de forma lineal baja el charm de forma exponencial.
* **La sensibilidad es alta.** Un 10 % en A cambia el charm un factor 1,7 y α₃ en 0,003.
* **ℓ = 0 fija un número complejo de tres.** He tomado el punto más cercano. Otros dos puntos con ℓ = 0 y A = 22,6 dan cocientes 0,006 y 0,008, con α₃ = 0,102–0,112.
* **El top.** Crece 2,7 veces respecto al punto racional. Casi la mitad viene del intercambio del estado ligero de 0,15/√α′. Para 172,6 GeV hacen falta α′|s s′| = 0,035–0,036; V tiene 0,051.

### Fondo, tau y muon

En V, los acoplos calculables dan una sola masa down y una sola de leptón, a través de una mezcla de H_d. Faltan los términos directos con el H_d de θ⁴. En (0, −3x) con A = 5 los de cuatro campos caen con pasos exactos: exp(−nπA/6,93), n = 0, 1 o 2. La parte de mezcla da b/τ ≈ 1,3; hacen falta 0,66–0,71. **No cuenta como prueba.**

## 6. ¿Qué fija el área?

* **El superpotencial de V, no.** W = 0 a todo orden, y ℓ = 0 se cumple para cualquier área.
* **Las masas de los pares, no.** No conozco ningún término que prefiera un área.
* **El condensado oculto, tampoco.** Uso |W|²e^K ∝ exp(−Δ_h/3), con el umbral Δ_h del SU(3) oculto calculado en cada punto.
  * Con el dilatón libre, V crece con |W|² y no hay mínimo. Ya se sabía.
  * Con el dilatón fijado por otra cosa y moviendo solo A: en (0, −3x) el mínimo está en A = 1, el punto autodual. En (−0,4x, −x) hay uno en **A ≈ 19** (17 a 23 según el exponente). α₃ pide 22,6–29,5.
  * **Ese mínimo no aguanta.** En A = 18 la pendiente en los otros módulos es mayor que en el área: 5,2 en total frente a 1,4. El potencial pasa de negativo a positivo y el punto no está en equilibrio.

*heuristic.* Lo apunto porque la zona es la correcta, no porque sea un resultado.

## 7. La cuenta

| | datos | ajustados | se predice |
|---|---:|---|---|
| punto racional | 5 | m_S, g_st, tan β, \|s s′\| | α₃: falla |
| (0, −3x) | 6 | los cuatro y A | m_c: **falla por 100–150** |
| **(−0,4x, −x)** | 6 | los cuatro y A, más la dirección y el tipo de plano | **m_c: acierta dentro de un factor 2,4** |

Los datos son los tres acoplos, m_t, m_h y m_c. m_b, m_τ y m_μ no se pueden calcular todavía.

**Qué vale el acierto.** Una ventana de un factor 10 es ancha, y he mirado seis tipos de plano. Que uno caiga dentro por azar no es raro. Haría falta un segundo dato con la misma A.

## 8. Con V21

V21 ([`s5-vacua.md`](https://github.com/Eianex/4d-strings/blob/opus-5.5-high/s5-vacua/agents/opus-5.5-high/reports/s5-vacua.md)) enciende los cuatro campos s₃₅, s₃₆, s₈₆ y s′. Cambian cuatro cosas.

* **Usa los seis acoplos up, no dos.** La matriz tiene rango 3. Con las filas Q122, Q124, Q195 y las columnas u147, u158, u159, y A = 25:

  | 2,3 s₃₆ | 0 | 208 s₈₆ |
  |---|---|---|
  | 0,63 s₃₅ | 1,7 s₈₆ | 0 |
  | 0 | 0,94 s₃₆ | 208 s₃₅ |

* **El charm sigue siendo pequeño sin ajustar los vevs.** Con vevs al azar entre 0,05 y 1, el segundo quark va de 0,004 a 0,027 veces el top (5 y 95 %), con mediana 0,008. En (0, −3x) nunca baja de 0,21. **La conclusión sobre las dos direcciones no cambia.**
* **ℓ ya no hace falta.** Era la fuente F de V. Las ecuaciones F de V21 son otras y sus coeficientes también dependen del área.
* **Los vevs del top son libres** en V21, así que |s s′| es un ajuste sin cota.
* **Dependen del área** todos los acoplos de cuatro y cinco campos torcidos: los seis up, los down y leptones de orden 2, y las masas D–dᶜ y H_u–L. V21 tiene down y leptones de rango 3 a orden 2 con el H_d de θ⁴: ahí sí se pueden probar fondo, tau y muon.

## 9. Límites

* **El desarrollo en vevs no está controlado en A = 25.** g_st|s| ≈ 0,31 frente a una masa de 0,15, las dos en 1/√α′. En A = 5 es 0,35 frente a 0,37, sin contar los neutros más ligeros. Los cocientes son de orden más bajo.
* La acción por debajo de M_s usa un solo escalón. Con estados del toro a 2,5·10¹⁷ GeV el umbral los incluye, pero solo a un lazo.
* La lista de planos es la de vectores cortos. Puede haber otros.
* α₃ hereda la incertidumbre de los pares de V: ±0,006.
* El intervalo del charm viene de A. La corrección de los vevs a la métrica no está calculada.
* V no tiene neutrinos realistas, y V21 no cumple todavía sus ecuaciones F.
* No he ejecutado pytest en la parte A.

## 10. Estado

| afirmación | estado |
|---|---|
| acoplos y ℓ en cualquier punto | numerical |
| ℓ = 0 en una línea de (0, −3x) y cerca de la de (−0,4x, −x) | numerical |
| (0, −3x) no da el charm con ningún vev de orden 2 | numerical (muestra de vevs, planos de la lista) |
| y_c/y_t = 0,0012–0,005 en (−0,4x, −x) | heuristic: orden más bajo en vevs; el valor de A, ajustado |
| m_t = 187–191 GeV con los vevs de V | heuristic |
| condensado y área | heuristic |

## 11. Reproducir y siguiente paso

    export PYTHONPATH=src:agents/opus-5.5-high/scripts:agents/opus-5.5-high/exotics
    python agents/opus-5.5-high/scripts/e6_large_torus_s5c.py ORB5 FIELDS LOCUS CACHEDIR --save   # 25 minutos

Script: [`e6_large_torus_s5c.py`](../scripts/e6_large_torus_s5c.py). Datos: [`e6_large_torus_s5c.json`](../data/e6_large_torus_s5c.json). CACHEDIR es el de `e6_thresholds_s5c.py`. Los 20 000 sorteos, los valores de m_t y los dos puntos extra con ℓ = 0 salieron de código auxiliar con las mismas funciones.

**Siguiente paso exacto:** en el punto (−0,4x, −x) con A = 25, calcular los acoplos Q dᶜ H_d s s′ y L eᶜ H_d s s′ de orden 2 con el H_d de θ⁴e(δ), que V21 enciende. Es la misma amplitud de cinco campos con `a = 4` en `Five`. Si m_b, m_τ y m_μ salen con la misma área, el acierto del charm deja de poder ser azar. Si no, la dirección cae.
