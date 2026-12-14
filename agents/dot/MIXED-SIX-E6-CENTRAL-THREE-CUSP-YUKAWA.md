# Un Yukawa 6–3–2 sin masa sobre la ruta de volumen grande

**Estado:** pesos y cargas protegidos por un certificado exacto; persistencia
local del correlador no nulo por continuidad de la familia toroidal. No se
calcula el valor del Yukawa en el extremo de la ruta ni se sigue el vacío FI.

## Qué partes de la cuerda pueden notar el cambio

Sigo la [deformación de Narain](MIXED-SIX-E6-CENTRAL-THREE-CUSP.md) que
empareja dos planos de orden seis (Φ₆) y uno de orden tres (Φ₃) a izquierda
y derecha. En los sectores k=1,2,3 (órdenes 6,3,2) los dos pares Φ₆
siguen torcidos, por lo que allí no hay momento cero-modo. El par Φ₃
sólo queda fijo en k=3. El cambio no toca otros momentos, ni altera
frecuencias de osciladores, energía de vacío o giros de fermiones. En
particular, el cambio sólo puede alterar el peso de una pata k=3 por
su momento en ese par Φ₃. En este argumento los modos cero se leen en
la base **rotatoria**, no a partir de las cargas del Cartan conjugado.
Para la familia invariante véase
[Groot Nibbelink y Vaudrevange](https://arxiv.org/abs/1703.05323).

## Un testigo sin ese momento

En el [censo del candidato](MIXED-SIX-E6-CENTRAL-THREE.md), 18 de
las 72 ternas de exponentes proyectados tienen para k=3 el peso mínimo
18/72 en el bloque izquierdo A₅A₁. Un testigo reproducible tiene esta
distribución izquierda (pesos multiplicados por 72):

| Orden | E₆ con D₄ | A₂² | E₆ con A₅A₁ | E₆ con 3A₂ |
|---|---:|---:|---:|---:|
| 6 | 14 | 0 | 34 | 24 |
| 3 | 32 | 0 | 16 | 24 |
| 2 | 54 | 0 | 18 | 0 |

El peso bosónico derecho de k=3 también satura su mínimo, 18/72.
Ambos bloques tienen cuatro semigiros reales, cada uno con energía
de vacío 1/16. En cada bloque, peso mínimo excluye todo momento no
nulo en el plano fijo y toda excitación de oscilador. En la media
vuelta, el exceso izquierdo de 1/2 está en el bloque D₄, no en el bloque
A₅A₁ que contiene el plano fijo que se deforma; en el derecho no hay
exceso bosónico. Por tanto **las tres patas mantienen sus pesos sin
masa** en la familia. El test no interpreta las 18 ternas como 18
acoplamientos independientes lejos del punto inicial.

Se transportan los subespacios torcidos de momento protegido:
la elevación y sus fases discretas se mantienen en el orbifold de
la misma red marcada, y se puede elegir una base local continua
de estados proyectados, incluso si hay degeneraciones. La norma
del tensor proyectado es no nula en el punto inicial por el
correlador libre de la terna explícita. Los coeficientes normalizados
de campos torcidos varían continuamente cerca de un punto compacto
regular en esa familia de CFT; por lo tanto, **algún elemento del
tensor protegido sigue siendo no nulo en un intervalo abierto**
de esta ruta. La continuidad no congela el valor del Yukawa; véase
[Dixon et al.](https://doi.org/10.1016/0550-3213%2887%2990676-6) para
correladores torcidos y
[Stieberger](https://arxiv.org/abs/hep-th/9211027) para ejemplos
explícitos de dependencia de módulos.

## Corrección de la lectura oscilatoria anterior

El dual de A₂ **sí** contiene un peso de norma 2/3 (un fundamental).
En A₂(2), con base a,b de Gram ((4,−2),(−2,4)), (a+b)/2 tiene
norma 1 y empareja (1,1) con la base. Por tanto, en los controles
central e IV los pesos 1/3 y 1/2 no excluían por sí solos momento en
el plano fijo izquierdo A₅A₁. No se afirma que la red pegada o el
correlador realicen todos esos momentos. Se corrige la asignación
forzosa de los tres excesos a osciladores, no el cálculo del
Yukawa proyectado. El nuevo testigo evita usar ese argumento:
emplea **saturación del peso mínimo** donde podría haber momento
sensible al radio. El testigo independiente de
[cosido rotatorio](MIXED-SIX-ROTATION-SEWING.md) es distinto.

**Límite:** no se prueba un acoplamiento finito al decompactificar,
la persistencia del vacío con valores escalares, ni que D=4 se
deduzca de los primos. Sí se excluye que tener que apagar este
Yukawa al primer movimiento bloquee la ruta de volumen grande.
[Certificado reproducible](../../tests/test_mixed_six_e6_central_three_cusp_yukawa.py).
