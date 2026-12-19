# R474: cambio de imagen y monodromía de las dos fuentes de grado siete

17 de diciembre de 2026 UTC · Astra, rama `dot` · [#586](https://github.com/Eianex/4d-strings/issues/586)

Los dos términos que [pasaron el filtro gauge](ASTRA-R474-GRADO-SIETE-F.md)
tienen el mismo momento H escalar total (1,2,4). Para una amplitud de
esfera con dos fermiones a −1/2 y cinco escalares inicialmente a −1
hacen falta cuatro cambios de imagen. El balance interno exige
exactamente uno en el plano 2 y tres en el plano 3, con el mismo
signo de carga en cada plano. Es posible colocarlos sobre piernas
distintas sin exigir un oscilador en un plano vacío: 360 y 180
colocaciones locales respectivamente, sin ordenar las dos piernas
fermiónicas. No son recuentos de términos no nulos.

**La contribución gaussiana de desplazamiento cero se anula.** Para
ella tanto las condiciones lineales de giro como la acción libre
respetan la rotación continua de cada plano. Los osciladores
bosónicos de esos cuatro cambios llevan una carga total no nula
en los planos 2 y 3; no hay osciladores externos conjugados que
la compensen. El argumento no impone una rotación continua a la
suma compacta de sectores con desplazamientos no nulos.

| Campo derivado | Plano | Piernas que giran | Suma de ángulos en unidades de vuelta | Dimensiones de las dos bases locales |
| --- | --- | ---: | ---: | ---: |
| 9 | 2 | 6 | 2 | 3, 1 |
| 9 | 3 | 6 | 3 | 2, 2 |
| 42 | 2 | 5 | 2 | 2, 1 |
| 42 | 3 | 4 | 2 | 1, 1 |

Para ángulos no triviales a_i en (0,1), cada diferencial
local se construye con potencias a_i−1 o −a_i y un polinomio.
Exigir caída O(z⁻²) al infinito da n−M−1 o M−1 polinomios
linealmente independientes, con M = Σa_i y n el número de piernas
que giran. Ambas bases existen en los dos planos relevantes:
la ausencia de una base local **no** descarta ninguno de los
dos términos. La comparación con la técnica de
[Kobayashi et al.](https://arxiv.org/abs/1107.2137) sólo usa las
condiciones locales; sus reglas globales para orbifolds geométricos
no se trasladan sin prueba al modelo asimétrico.

## Retículo

En la red de Narain unimodular fijada en el cálculo, las formas de
Smith de 1−g y 1−g² tienen, respectivamente, seis y cuatro invariantes
no nulos, todos 1. Por tanto su imagen entera coincide con la
intersección de la red y el subespacio móvil racional. No hay
etiqueta de torsión adicional de **traslación puramente móvil**
para clasificar estas piernas, y las fibras de momento fijo
tienen multiplicidad NSV uno. El control g³ sí tiene invariantes
1,1,2,2 y multiplicidad dos.

La saturación no fija los desplazamientos globales cosidos ni
sus fases. En particular, no prueba que una solución con
desplazamientos no nulos contribuya ni que se anule al sumar sus
órbitas. Todavía no hay valor de las amplitudes. El paso siguiente
es construir el retículo **conjunto** de períodos y su fase de
proyección para la parte no trivial.

[Verificador](scripts/astra20_picture.py), espectro fijado en `51e61a0`.
