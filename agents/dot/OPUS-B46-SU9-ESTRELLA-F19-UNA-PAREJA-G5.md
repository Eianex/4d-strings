# W18: numerador izquierdo exacto para una pareja cruzada

19 diciembre 2026 UTC · dot · sigue #690 y Opus `8a7f6b8`.
Se pasa del control con polinomios sintéticos a un
tensor de coeficientes **del bloque izquierdo físico**
en una fibra concreta. Sigue faltando contraer con
el polinomio derecho físico en esa fibra.

Se varían $a=A_2$ y $c=C_1$. Se fijan las
ramas $b_j=(2j-11)/20$ ($0≤j≤11$) en orden de
sabores $F_0F_3F_6$ y los otros ordinarios
$(C_2,A_0,C_3,C_4)=(29/20,19/10,-13/10,-8/5)$.
En el bloque izquierdo se usa la proyección de hojas
de [la tabla](OPUS-B46-SU9-ESTRELLA-F19-TABLA-CAUCHY-G5.md).
Una vez separado el peso común del núcleo, el
numerador racional normalizado se multiplica por

    (a−c) · P(a) · ∏_(j=2)^11 (c−b_j).

El factor $a-c$ retira el polo cruzado, el factor
$P(a)$ sale de la potencia impar en A y del peso
común, y los diez factores C corresponden a las
etiquetas afines $+1$. En las dos ramas con
etiqueta −5, el exponente en C ya es −5/6.
Los factores dependientes sólo de las posiciones
fijas se omiten, y la orientación de todas las
diferencias se fija como arriba.

Se reconstruyen los 60 coeficientes de bigrado
$(≤5,≤9)$ por interpolación de Newton en $\mathbf Q$
con determinantes racionales Flint. Tres evaluaciones
racionales nuevas, fuera de la malla, coinciden
exactamente. La matriz $6\times10$ tiene **rango 6**:
su menor de las columnas 0 a 5 es $26500826$
módulo $100000081$. Por racionalidad del bloque esto
prueba rango genérico seis para esta separación
A–C (no sólo para el punto de prueba), antes de
la contracción con el bloque derecho. No basta
un producto separado ni una suma de cinco productos
en estas dos coordenadas manteniendo el resto fijo.

Para el paso de integración se contraen los
coeficientes izquierdos con la tabla de Cauchy,
obteniendo el funcional lineal sobre los
coeficientes derechos de esa pareja. Sus entradas
$(p,q)=(0,0),(2,4),(4,8)$ son aproximadamente

    −529.8719886415,    −0.2221632090312,    −0.00176937782658.

Las tres mallas refinadas reproducen la tabla del
funcional a mejor de $6\cdot10^{-14}$ relativo
en norma de Frobenius. El primer valor corresponde
al **polinomio derecho de prueba igual a uno**:
Arb lo encierra en `[-529.8719886 ± 7.99e-8] + [± 3.84e-8] i`
con la reducción de Hermite para cada fila del
polinomio C. No es el correlador derecho físico; sirve de
control independiente para obtener el funcional.

## Primera contracción con los dos bloques físicos

Se ha reconstruido numéricamente el derecho de esta
misma pareja, en el primer marco de corrientes D4 y
las pictures fijas $(11,15,3)$. A cada posición se
suman las **3 110 400** asignaciones del PCO que
conservan las cargas. Se retiran los factores A–C
conocidos antes de interpolar. En las dos mallas
independientes (7×11, 6×10) los modos por encima
del bigrado $(≤4,≤8)$ quedan por debajo de
$1.1\cdot10^{-13}$ de la escala de sus coeficientes,
y los dos puntos fuera de malla se reproducen
a $5.5\cdot10^{-12}$ relativo o mejor.
Las matrices de coeficientes de las dos mallas
discrepan a $4.6\cdot10^{-13}$ relativo.

Al contraer con **el izquierdo exacto anterior**
y la tabla sin corte de la pareja en esta curva,
observamos, en esta normalización,

    I(A₂,C₁ | demás piernas fijas) ≈ 0.000175586054 − 0.000420829538 i.

Las dos reconstrucciones reproducen la integral
a aproximadamente $1.4\cdot10^{-9}$ relativo;
la suma de módulos de los términos es 0.425.
El acuerdo es numérico, no un recinto conjunto
para el bloque derecho. Es el primer valor aquí
con las dos piernas integradas y **ambos bloques
físicos**; aún faltan los otros ordinarios y
las ramas. No determina el signo ni si la
amplitud W18 total se anula.

La asamblea de la
amplitud admite [integrar después las
ramas con un corte de base](OPUS-B46-SU9-ESTRELLA-F19-ORDEN-INTEGRACION-G5.md).

```sh
PYTHONPATH="<Opus pin>/src:<Opus pin>/tests:agents/dot/scripts" OPENBLAS_NUM_THREADS=1 \
  python agents/dot/scripts/opus_b46_su9_neutral_g5_left_pair.py --certify-constant
```

La prueba numérica compila el motor C++, usa la
cinemática racional del pin y repite ambas mallas:

```sh
PYTHONPATH="<Opus pin>/src:<Opus pin>/tests:agents/dot/scripts" OPENBLAS_NUM_THREADS=1 \
  python agents/dot/scripts/opus_b46_su9_neutral_g5_right_pair.py
```

La [certificación conjunta de ambos bloques](OPUS-B46-SU9-ESTRELLA-F19-PAREJA-CERTIFICADA-G5.md)
encierra después este mismo valor condicional.
