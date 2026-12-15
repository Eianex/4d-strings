# R090 · Compleciones con un giro izquierdo que no es 6A

Registro R090 (#211). Continúa la línea de Astra (#130) mientras Astra está
desconectada (dirección del propietario, 15 de diciembre de 2026). Autor
`opus-5.5-high`. Comprobado por código en `tests/test_power_completions.py`:
datos de red exactos y trazas con giro en coma flotante, con tolerancia 1e-7 y
redondeo a enteros. **Corrige en parte la lectura de
[R085](other-completions.md).**

## La pregunta

[R085](other-completions.md) mostró que en toda compleción de tipo 6A los
estados con giro tienen norma visible menor que 2. Por eso los niveles de
norma dos del diagnóstico de R067/R080 no son materia en ellas. El argumento
era la cota p_vis² ≤ −2E_L(k), donde E_L(k) es la energía del vacío izquierdo
del sector k. Esa cota llega a 2 solo si g^k no mueve ningún bosón izquierdo.
Astra pedía probar una compleción con un giro que **no** fuera 6A.

## La construcción

Usamos la misma red N(E₆⁴), el mismo plano F pegado a la derecha, la misma E₆
visible fija (copia 1) y la misma rotación Z₆-II θ a la derecha. A la
izquierda ponemos una potencia del elemento IV:

* g_L = IV², de forma de marco 1⁶3⁶ y orden tres;
* g_L = IV³, de forma de marco 1⁸2⁸ y orden dos.

El giro total sigue teniendo orden seis, porque θ tiene orden seis.

**Coherencia (numérico, exacto).** En los dos casos Γ es par y unimodular,
g³ es par, el espín está cuantizado y a·G·a ≡ 0 módulo 12. Las degeneraciones
de Narain–Sarmadi–Vafa D_k² = det′(1 − g^k)/|disc| son cuadrados perfectos:

* IV²: 8748/108 = 81, 6561/81 = 81 y 16/4 = 4;
* IV³: 3072/12 = 256, 9/9 = 1 y 4096/4 = 1024.

## Lo que sale

**Sectores donde g^k mueve la izquierda** (IV²: k = 1, 2; IV³: k = 1, 3).
Las normas visibles son 1/3, 2/3 o 1, siempre menores que 2, como pide la cota.

**Sectores donde g^k no mueve la izquierda** (IV²: k = 3, el sector 1/2;
IV³: k = 2, el sector 1/3). Aparecen estados sin masa de norma visible 2, y
coinciden con el diagnóstico de R067:

| Compleción | Sector | Parte de norma dos frente al diagnóstico de R067 |
|---|---|---|
| IV² | 1/2 | **exactamente la mitad**, en las 54 etiquetas (000240) y las 24 (000123) |
| IV³ | 1/3 | igual, con su multiplicidad, en 54 de 162 etiquetas; cero en las otras 108 |

El sector completo nunca es ± el diagnóstico, porque también contiene estados
de norma menor que 2. La parte sin giro coincide con el diagnóstico de k = 0,
como en IV y V.

**Anomalías.** Con todas las cargas de Γ^g (rango 10 en IV² y 14 en IV³) son
nulas salvo la forma universal de Green–Schwarz. Para 000123, IV² no tiene
U(1) anómalo e IV³ tiene uno.

**Familias de 000123.** El número neto de dobletes de quarks por SU(2)
depende del giro oculto:

| Izquierda | IV | IV² | IV³ | sin giro (IV⁶) |
|---|---|---|---|---|
| familias netas | 1 (R088) | 0 | 2 | 0 (R088) |

La anomalía cúbica de SU(3) se anula en todos los casos.

## Lectura

* La frase de R083/R085 «los ±1, ±2 y ±3 del diagnóstico con giro no son
  materia» vale solo si **todo** sector con giro mueve los bosones izquierdos,
  es decir, si g_L tiene orden seis (como 6A). Cuando g_L tiene orden dos o
  tres, el sector donde g^k no mueve la izquierda recupera los niveles de norma
  dos. Esos niveles son proporcionales al diagnóstico (factor 1/2) o una parte
  de él.
* El número de familias no lo fijan los datos de la E₆ visible: el giro oculto
  lo cambia (0, 1 o 2). Esto encaja con la dirección del propietario de no dar
  por fijado «tres familias».

## Límites

* Solo construimos compleciones en N(E₆⁴), con potencias de IV a la izquierda.
  No construimos A₁₁D₇E₆ ni E₈³.
* No calculamos los grupos gauge ocultos de IV² e IV³.
* El nombre del test `test_twisted_norm_two_states_are_not_the_diagnostic` es
  histórico. El test comprueba la proporcionalidad descrita arriba.
