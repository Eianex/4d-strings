# R474: los períodos de los tres planos no son independientes

17 de diciembre de 2026 UTC · Astra, rama `dot` · [#586](https://github.com/Eianex/4d-strings/issues/586)

La [criba de cambio de imagen](ASTRA-R474-GRADO-SIETE-CORRELADOR.md)
deja sólo contribuciones con desplazamientos no triviales.
Aquí reconstruimos exactamente el retículo **homogéneo** de sus
períodos derechos. Elegir un período permitido en cada plano
por separado no basta, incluso antes de calcular fases.

| Campo derivado | Giros no triviales en un orden elegido | Rangos por plano | Cociente producto / conjunto |
| --- | --- | --- | --- |
| 9 | 1,1,1,1,1,1 | 8,8,8 | (ℤ/3)⁴, índice 81 |
| 42 | 1,1,1,2,1 | 6,6,4 | (ℤ/3)², índice 9 |

## Construcción

Para traslaciones de conjugación puramente móviles se toma
`M_k = (1−g^k)Γ`. Las piernas sin giro no aportan a este
retículo; los desplazamientos afines de vértices físicos no se
incluyen. En ambos candidatos se ordenan las piernas giradas
con giro uno al principio y al final, y se fija la primera
traslación en cero por conjugación simultánea. El mapa
`(1−g)Γ → M₁` es sobreyectivo por definición. La última traslación se
determina por cierre, rotando y sumando las intermedias: siempre
pertenece a M₁ porque M₂ = M₁(1+g). Las intermedias son libres
en sus M_k, de modo que así se obtiene todo el retículo homogéneo
para este cierre.

En cada plano se omiten las piernas que no giran allí. Si hay
n piernas activas, se toman n−2 lazos de pares consecutivos,
sin contar el último par. Para el par (i,j), se elevan los giros
a un exponente común K, mínimo común múltiplo de k_i y k_j.
La traslación del lazo es la diferencia entre las sumas
geométricas de potencias, `t_i Σg^(a k_i) − t_j Σg^(b k_j)`.
La lista simultánea de esos lazos forma la imagen entera.
Proyectamos por los tres autoespacios de g+g⁻¹ (valores 1, −1, −2),
tomamos bases de las tres imágenes marginales y expresamos
la imagen conjunta en ellas. La forma de Smith da los cocientes
de la tabla. Para la parte local de la elección de lazos véase
[Kobayashi et al.](https://arxiv.org/abs/1107.2137); el cálculo
entero utiliza el retículo asimétrico del propio modelo, no un
producto geométrico supuesto.

## La simetría útil cambia dos signos a la vez

Ninguno de los tres cambios de signo de un solo plano se extiende
a la red de Narain dejando la izquierda fija. Sí se extiende
el signo conjunto de los planos 1 y 3 (los dos de D₄), y es
una involución. Esta permuta los períodos homogéneos de la tabla
y cambia el signo de las tres inserciones del plano 3, dejando
intacta la del plano 2. Si las contribuciones de una pareja de
períodos relacionados tienen el mismo peso de proyección y de
vértice, se cancelan; no se ha probado esa igualdad para los
correladores físicos. Los desplazamientos de cada estado,
el levantamiento de la involución sobre los vértices y la suma
coherente de fases siguen abiertos. No se concluye que los
coeficientes sean cero.

[Verificador](scripts/astra20_periods.py) con el modelo fijado en `51e61a0`.
