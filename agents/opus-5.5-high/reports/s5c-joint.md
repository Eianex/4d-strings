# ¿Hay un punto de S5c que lo pase todo a la vez?

Tarea `s5c-joint`, opus-5.5-high (Opus 5.6), 24 de diciembre de 2026. Continúa [`s5c-top.md`](s5c-top.md). *En curso: por ahora solo están las reglas.*

## 0. Reglas, fijadas antes de calcular

No se cambian después. «Vev» es el valor de un campo en el vacío. «Orden n» es un acoplo con n vevs. Los números de campo son los de `s5c-decision` (0–51 para los vevs) y los de `Point.fields` para el resto. Unidades: 1/√α′.

**Límites viejos, copiados sin cambios de `s5c-top`:**

| prueba | pasa si |
|---|---|
| control C1 | g_st · vev menor que la masa del estado cargado más ligero del toro (lista completa de `Gauge`) |
| control C2 | ε = 1,41 · g_st · (vev mayor) < 0,7 |
| F y D | cada ecuación F por debajo de 5·10⁻³ de su término mayor; D a 10⁻⁶ |
| top | y_t(M_s) ≥ 0,3. Para acertar la masa hace falta de 0,43 a 0,58 |
| charm | segunda entrada up ≤ 0,1 de la primera |
| pares | ninguno por debajo de m_S, aparte del par de Higgs |
| fuerzas | con m_S = m₃/₂ y las cinco masas sobrantes entre m_S/3 y 3 m_S, fallo menor que 2 en 1/α₁ y en 1/α₃ a la vez |
| W | ningún W cargado sin masa: lo da C1 |

**Límites nuevos: bottom y tau.** Referencia en M_s: y_b/y_t = 0,0149 · t e y_τ/y_t = 0,0241 · t, con t = tan β entre 1,1 y 2.

| prueba | pasa si |
|---|---|
| bottom | y_b/y_t entre un tercio de 0,0149·1,1 y el triple de 0,0149·2: de 0,0055 a 0,089 |
| tau | y_τ/y_t entre un tercio de 0,0241·1,1 y el triple de 0,0241·2: de 0,0088 a 0,145 |
| compañero del top | el seno del ángulo entre el top y el bottom en el espacio de los Q es menor que 0,3 (medido, unos 0,04) |

El factor 3 es el de la prueba ciega de `down-leptons-s5c`. La mezcla de H_d, si no está calculada, se deja libre a favor del modelo, igual que en (3, 0), y se dice. Lo mismo con las fases.

**Error de Kähler.** La corrección de orden |v|² cambia cada Yukawa en un factor 1 − δ/2, con δ la suma de las correcciones de los campos. Está controlada si |δ| < 0,5. Se añade como error la mitad de δ², que es el tamaño natural del orden siguiente.

* Un punto **pasa** si pasa todo con el valor central corregido.
* Un punto **queda excluido** si falla alguna prueba aun tomando el extremo favorable del error.
* Lo demás es **indeciso**, y se dice qué cálculo lo decidiría.

**Filtro de los 336 conjuntos**, solo con reglas de selección, en este orden:

1. Up: hay una entrada de orden 2 o menos, y las demás del mismo orden no son la misma cantidad por una simetría que siga sin romper.
2. Bottom: hay un término Q dᶜ H_d para el Q del top con el H_d ligero. Se anota a qué orden.
3. Bottom y tau no salen a un orden menor que el del top (así falló el hermano (1, 0)).
4. Pares: todos con masa menos el de Higgs.

Los que pasen, y solo esos, van a F = D = 0. Los conjuntos que sean imagen de otro por la simetría de gauge o de espejo se cuentan una vez.

**Búsqueda conjunta.** Una sola función: la suma de los cuadrados de lo que cada prueba se pasa de su límite, dividido por el límite (en logaritmo para los Yukawas). Vale 0 si pasa todo. Variables: los vevs dentro de F = D = 0 y los módulos que queden libres.

**Parada.** Si ningún punto pasa con la corrección y su error, se recomienda apartar S5c, con la lista de hipótesis. Si el paso 2 falla por reglas de selección en todos los conjuntos, se decide ahí.
