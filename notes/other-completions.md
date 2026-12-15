# R085 y R088 · Otras compleciones de la misma E₆ y la materia que queda

Registros R085 y R088. Continúan la línea de Astra (#130) mientras Astra está
desconectada (dirección del propietario, 15 de diciembre de 2026). Autor
`opus-5.5-high`. Comprobado por código con aritmética exacta (las trazas con
giro, en coma flotante con tolerancia 1e-7 y redondeo a enteros) en
`tests/test_other_completions.py`.

## La pregunta

[R083](left-completion.md) completó el lado izquierdo con el modelo IV de
N(E₆⁴). En esa compleción, solo la parte sin giro del índice de R067/R080 es
física. Los estados con giro tienen momento visible de norma cuadrada 1/3, 2/3
o 1, nunca 2. Aquí probamos si eso depende de la compleción elegida.

Recordatorio. N(E₆⁴) es la red de Niemeier de rango 24 formada por cuatro
copias de E₆. El giro g actúa sobre cada copia con un elemento del grupo de
Weyl. La copia 1 queda fija: es la E₆ visible de Astra. El plano F, de dos
dimensiones, se pega a la red derecha A₂ ⊕ D₄, donde actúa la rotación Z₆-II.

## R085 (a). Otro giro oculto: el elemento V

El elemento V es (4A₁, 1, Φ₃Φ₆², 3A₂). Deja la copia 1 intacta, igual que IV,
pero gira de otro modo las copias ocultas, y su plano F está en la copia 0.
La nota del modelo E₆ (C2) ya mostró que IV y V son los únicos de esta familia
con una E₆ visible intacta.

**Resultado (numérico, exacto).** V es coherente: red par y unimodular,
g³ par y espín cuantizado. Para 000240 y 000123, el índice visible completo de
V coincide con el de IV **peso a peso y sector a sector**. Las normas visibles
de los estados con giro son las mismas (1/3, 2/3, 1), y la anomalía tiene la
forma de Green–Schwarz. Cambiar lo oculto no cambia lo visible.

## R085 (b). Por qué: la cota solo depende de la forma de marco

Un estado sin masa del sector g^k cumple p²/2 + N = −E_L(k). Aquí p es el
momento izquierdo, N el nivel de osciladores y E_L(k) la energía del vacío
izquierdo. Por eso la parte visible cumple p_vis² ≤ −2E_L(k).

E_L(k) se calcula con los autovalores de g^k sobre los 24 bosones izquierdos.
Cada autovalor e^{2πiη}, con 0 ≤ η < 1, suma η(1 − η)/4 a −1:

    E_L(k) = −1 + Σ η(1 − η)/4.

Solo depende de la forma de marco, es decir, de cuántos ciclos de cada
longitud tiene g. Para 6A = 1²2²3²6² sale −1/6, −1/3 y −1/2 en k = 1, 2 y 3.
Por ejemplo, en k = 1 los dos ciclos de longitud 2 aportan
2 · (1/2 · 1/2)/4 = 1/8, los de longitud 3 aportan 2/9, los de longitud 6
aportan 35/72, y −1 + 1/8 + 2/9 + 35/72 = −1/6. Así, en **toda** compleción
de tipo 6A, con cualquier red de Niemeier y cualquier giro oculto, la norma
visible con giro es como mucho 1/3, 2/3 y 1. La cota llega a 2 solo si g^k no
mueve ningún bosón izquierdo (E_L = −1).

## R085 (c). La compleción que no gira la izquierda

El caso límite existe. Tomamos la misma red pegada, pero con g = 1 a la
izquierda (allí solo hay desplazamiento) y la rotación θ solo a la derecha.
Funciona porque θ está en el grupo de Weyl de A₂ ⊕ D₄ y actúa trivialmente
sobre el grupo discriminante, el cociente L*/L.

**Coherencia (numérico, exacto).** Γ es par y unimodular de signatura
(22, 6), g³ es par y el espín está cuantizado en los sectores 1, 2 y 3. Las
degeneraciones de Narain–Sarmadi–Vafa son D_k² = det′(1 − g^k)/|disc Γ^{g^k}|
= 12/12, 9/9 y 16/4, todas enteras. Los desplazamientos cumplen
a·G·a ≡ 0 módulo 12, y las proyecciones de las trazas dan números enteros.

**Lo que sale.**

* Ahora sí hay estados con giro de norma visible 2: el sector 1/6 de 000240
  tiene normas 2/3 y 2.
* Aun así, el índice con giro **no** es el diagnóstico de R067, ni sector a
  sector ni restringido a momento oculto nulo. La parte sin giro sí coincide,
  como en IV.
* En 000240 la quiralidad visible total **se cancela**. El sector 1/6 anula
  al 1/3, y el sector sin giro anula al 1/2. El −3(T − T*)⊗³ de R067 no
  aparece. El modelo visible es vectorial.

## Conclusión de R085

En las tres compleciones (IV, V y la que no gira la izquierda), la parte sin
giro del diagnóstico de R067/R080 es física. La parte con giro no coincide
con el índice completo en ninguna de ellas. La lectura de R083 («los ±1, ±2 y
±3 no son materia») no depende de la compleción en estos tres casos. En
cambio, el mecanismo concreto de R083 (norma visible < 2 con giro) sí depende:
vale para toda compleción 6A, pero no para la que no gira la izquierda.

## R088. La materia quiral del modelo completo 000123

Leemos el índice completo de IV (idéntico en V) en representaciones
irreducibles de SU(3) × SU(2)_s × SU(2)_t, con las dos cargas primitivas
(h₃, h₅) de R080. Para separar las representaciones multiplicamos el carácter
por el denominador de Weyl, Π(1 − e^{−α}) sobre las raíces positivas α, y
leemos los pesos máximos. Escribimos un representante de cada par
(R, q) ↔ (R̄, −q). El signo global es la convención de helicidad.

| Sector | Contenido neto |
|---|---|
| sin giro | (3,2,1)_{(−2,−1)} + (3,1,2)_{(1,2)} − (3,2,2)_{(1,−1)} − (3,1,1)_{(−2,2)} |
| 1/6 | 72 singletes (1,1,1)_{(−1,1)} |
| 1/3 | 9 (3,1,1)₀ + 9 (1,2,1)_{(0,1)} + 9 (1,1,2)_{(−1,0)} + 9 (1,1,1)_{(−2,0)} + 9 (1,1,1)_{(0,2)} |
| 1/2 | −8 (3,1,1)_{(1,−1)} |

**Comprobaciones.** La anomalía cúbica de SU(3) se anula:
2 + 2 − 4 − 1 + 9 − 8 = 0, contando cada triplete con la dimensión de sus
SU(2). El número de dobletes de cada SU(2) es par.

**Familias.** El número neto de dobletes de quarks, (3,2) menos (3̄,2), es una
unidad para cualquiera de los dos SU(2): el (3,2,1) aporta 1 y el (3̄,2,2)
aporta −2. Esto coincide con la «familia del Modelo Estándar» del modelo
izquierda-derecha de IV (nota [E₆](niemeier-e6-z6ii.md), §3d–§3f). Los
nueves del sector 1/3 son tres colores ocultos por tres SU(3) ocultos
(misma nota, S4), no nueve familias. En la compleción que no gira la
izquierda, los dobletes de quarks se cancelan (cero familias netas), aunque el
espectro sigue siendo quiral bajo las U(1).

Para 000240, con SU(3)³ visible, el contenido completo es un trifundamental
(3,3,3̄) y nueve tripletes de cada SU(3) (R083). No hay ninguna familia de
trinificación (3,3̄,1) + (1,3,3̄) + (3̄,1,3).

## Límites

* Solo construimos compleciones sobre N(E₆⁴). Otras redes de Niemeier con una
  componente E₆, como A₁₁D₇E₆, quedan cubiertas solo por el argumento de la
  forma de marco, si su giro es 6A.
* La compleción que no gira la izquierda pasa las mismas pruebas que R083
  (condiciones de red, degeneraciones enteras, trazas enteras). No hemos
  escrito su función de partición completa ni analizado su grupo oculto.
* Las familias se cuentan con las cargas visibles. No buscamos aquí la
  hipercarga. Eso ya lo hizo la nota de E₆ para IV.
