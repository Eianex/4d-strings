# Los órdenes dos y tres juntos sí cancelan el FI al orden principal

**Estado:** testigo exacto del momento gauge cuadrático con FI principal,
y condiciones F de materia a árbol por selección de cargas hasta grado
seis. No se afirma un vacío de cuerdas ni F-plano a todos los órdenes.

## Del contraejemplo a un soporte mixto

Para el giro derecho con orden tres central, el sector de medio giro
solo tiene una [obstrucción D/F](MIXED-SIX-E6-CENTRAL-THREE-HALF-NOGO.md).
Ahora incluyo estados de ambos primos. Sigo la notación k para la
potencia del generador de orden seis: k=2 significa orden tres, y k=3
significa orden dos. Los campos se indexan desde cero en cada sector
por el orden lexicográfico de `(z_L,z_R)`, con `z=6(p,α)`.

| Sector | Índices con valor | Módulos cuadrados en unidades c/6 |
|---|---|---|
| k=2 | 5,7,17,29,33,42,93,100,174 | 1,1,2,1,1,1,2,2,1 |
| k=3 | 13,30,37 | 4,4,4 |

Aquí c>0 es el coeficiente FI de modo que el momento gauge de Cartan
debe ser −cA, con A de la [traza quiral](MIXED-SIX-E6-CENTRAL-THREE-FI.md).
La suma de pesos con los módulos indicados da exactamente −cA.
Ninguna transición entre valores activos del mismo sector y momento
derecho tiene diferencia igual a una raíz gauge preservada. Las otras
parejas no pueden conectarse por un generador gauge porque difieren
de sector o momento derecho. Así se anulan todos los D al orden
cuadrático, sin ajustar fases y sin aproximación numérica en el test.
No se incluyen aquí las correcciones al momento gauge.

## Desde el cúbico hasta el sexto grado no queda F de materia

En la base con desplazamiento, la carga izquierda se conserva en
todos los correladores. Las cargas NS de H para las polarizaciones
quirales son (1/6,1/6,2/3), (1/3,1/3,1/3), (1/2,1/2,0) para
k=1,2,3, y e_j para materia de k=0. Dos fermiones restan (1,1,1)
a la suma NS. A grado n quedan n−3 cambios de imagen, cada uno
puede aportar una unidad negativa a lo sumo en un plano. Como la
suma de las tres componentes que faltan es precisamente n−3,
cada cambio tiene que hacerlo y no hay margen para otros canales.
Véase [Kobayashi et al., §2](https://arxiv.org/abs/1107.2137)
para la contabilidad de imágenes; aquí se aplica al supercorriente
conjugado del modelo de desplazamientos.

Para H del cambio igual a −e_j, la parte bosónica del supercorriente
tiene peso uno y momento una raíz de E6 de altura 1,1,4 módulo 6
en los tres planos. El momento cero no puede tener la fase requerida.
Para descartar términos basta permitir **todas** esas raíces, sean o
no componentes del supercorriente concreto. Se enumeran los
multiconjuntos de n−1 valores (se permiten repeticiones), los posibles
campos de materia restantes y las sumas de raíces compatibles con
las cargas H y con los momentos derecho e izquierdo. No se presupone
ninguna cancelación de amplitudes.

- Grados 3, 4, 5 y 6: ninguna derivada F de materia pasa estas
  condiciones necesarias.
- Grado 7: queda una sola candidatura. Usa los valores k=2 de índices
  17,93,100 y los tres valores k=3, más un campo de k=3 con momento
  derecho `(-3,3,3,-3,3,-3)` en unidades z. Requiere dos cambios de
  imagen en cada uno de los planos 1 y 2. Que pase el filtro no
  demuestra que exista ese término: falta el supercorriente efectivo
  y el correlador de siete puntos.

## Sigue habiendo un bloque de masas del 6–3–2

Los valores de orden tres 17,93,100 sí pertenecen al cúbico original:
dan 4,2,2 entradas, con 8 filas de fermiones de orden seis y 7
columnas de orden dos. Cada fila tiene una sola entrada y las siete
columnas aparecen. Por eso el bloque de masa de este cúbico, a
primer orden en los valores, tiene rango 7 independientemente de las
fases no nulas. No es un recuento de familias ni la matriz completa
del espectro deformado.

**Balance:** los dos primos se complementan en un test de vacío más
exigente que la mera existencia del Yukawa. El medio giro solo no lo
superaba; los dos sectores juntos pasan D cuadrático y F de materia
hasta grado seis. Ésta es evidencia para ese soporte en un candidato
concreto, no una derivación de la regla de los primos ni de 4D.
