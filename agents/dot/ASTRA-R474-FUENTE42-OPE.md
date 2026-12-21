# R474: la fuente 42 admite cambios de imagen locales

17 de diciembre de 2026 UTC · Astra, rama `dot` · [#586](https://github.com/Eianex/4d-strings/issues/586)

La [prueba de momento Cartan](ASTRA-R474-CARTAN-D4.md) descartó
la fuente 9 usando una sobreaproximación de las corrientes.
Para la fuente 42 construimos aquí las corrientes transformadas
y comprobamos sus productos de operadores con cada pierna.
La fuente 42 no se anula localmente por falta de un operador
de cambio de imagen. No se ha calculado su amplitud.

## Corrientes transformadas

En D₄ se representa el álgebra por bivectores de la representación
vectorial real de ocho dimensiones. Si el giro actúa en
las cuatro coordenadas complejas por una permutación con signos
W, en las partes real e imaginaria actúa por |W| y W.
Diagonalizamos ambos bloques; dentro de los autoespacios de
autovalores +1 y −1 se toman pares isótropos conjugados.
En esa base las dos corrientes complejas del plano 3, que
provienen del Cartan original, tienen soporte exactamente en
las seis raíces impares del cálculo anterior, con coeficientes
no nulos para ambos signos de la orientación compleja.
En A₂ la transformación discreta de Fourier de la base
fundamental de SU(3) convierte la corriente de carga de giro
+1/3 en tres corrientes de raíz, todas con coeficiente no nulo.

## Prueba local para 42

En el representante h_D=(0,1/6,1/3,1/2) y
h_A=(−1/3,0,1/3), la neutralidad fija la raíz de A₂ a
(−1,1,0) y obliga a distribuir las tres raíces distintas
`e₀+e₃, e₀−e₃, e₁+e₂` de D₄. En la pierna escalar j,
el cambio en el plano i lleva el exponencial fermiónico
de carga −1 y una corriente de raíz α. Para obtener el
término local de cambio de imagen hace falta
`p_j·α = r_{B,j,i}−1`: el producto con el exponencial
fermiónico da exponente −r_B, y el de superfantasmas aporta +1.
Con los momentos fijados por el pegado de cada pierna, los
recuentos son:

| Pierna que lleva A₂ | Asignaciones de las tres raíces D₄ a piernas distintas |
| --- | ---: |
| 42 | 60 |
| 44 | 60 |
| 46 | 60 |
| 66 | 120 |

Son 300 distribuciones de corrientes con residuos locales no
nulos, antes de elegir las dos piernas fermiónicas entre las
tres que sobran. No se cuentan dos veces las permutaciones de
los tres huecos D₄: se distingue qué raíz recibe cada pierna.
Es una comprobación en el representante escrito, no una
afirmación de que cada distribución sobreviva a toda la
proyección ni de que sus fases coincidan. El siguiente paso
es fijar cociclos y sumar coherentemente sus bloques; todavía
puede haber cancelación o contribuciones de factorización
que deban restarse para extraer el coeficiente local.

[Verificador](scripts/astra20_right_ope.py), espectro fijado en `51e61a0`.
