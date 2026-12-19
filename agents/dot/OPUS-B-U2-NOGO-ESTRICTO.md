# Modelo B · obstrucción exacta para levantar Q y dos pares u a grados bajos

18 diciembre UTC, sesión 03:07. #605/#612, pin 397ee03.
La búsqueda de [máscaras F globales](OPUS-B-F-MASCARAS-GLOBALES.md)
se transforma aquí en una **prueba de imposibilidad para
una clase definida de soportes**, sin caja de magnitudes,
sin hipótesis de rango genérico de una matriz de masa,
sin muestreo y sin confiar en un resultado numérico de
inviabilidad de MILP.

## Enunciado preciso

No existe un soporte de los 75 singletes visibles
del modelo B que satisfaga simultáneamente:

1. Todos los VEVs activos son estrictamente no nulos,
   con `sum |VEV_i|² w_i = -T_A` (normalización FI).
   No hay dos componentes activas relacionadas por
   un operador de raíz puro izquierdo con los otros
   momentos/sector iguales. Es la clase D sin pares
   de raíz usada por dot; no incluye cancelaciones
   entre varios momentos D no diagonales.
2. El 20, índice 229, toma VEV. El par Q extra
   recibe su cuártico probado no nulo, con 50 y 233.
3. Un par u recibe alguno de los tres cúbicos
   (166,73,9), (166,76,10), (166,81,13).
   Un segundo par u con espejo31 recibe alguno
   de los 54 quínticos físicamente no nulos
   de filas 163,168,171.
4. No hay ninguna fuente F de materia permitida
   por gauge+giro+R+H/Cartan/OPE hasta grado 9.

El punto 4 exige **planitud F estricta por selección**.
No afirma que todas las fuentes permitidas de
grado 7/8 tengan amplitud no nula, ni descarta
cancelaciones entre fuentes permitidas en un
vacío genuino. Los 36 W4 y 111 W5 de la criba
sí se han demostrado no nulos en la nota previa.
No se excluyen otros mecanismos de ruptura,
masas de grado ≥6, otros campos que rompan
SU(6) ni una masa Q más tardía.

## 1. Reducir las 162 combinaciones por simetría exacta

Se verifican todas las masas Q cuárticas entre
los componentes visibles representativos 8 y 287:
el único conjunto de inserciones es (50,233).
Las masas u cúbicas sobre la matriz 7×4 son
exactamente las tres del enunciado.

Las 19 reflexiones de Weyl neutras preservan
el conjunto (50,229,233) y los 54 conjuntos
de inserciones de los quínticos u. La órbita
de 9 es exactamente {9,10,13}. Por tanto basta
fijar 9. Su estabilizador (17 reflexiones
de las 19) separa las 54 ternas en doce órbitas:
seis de tamaño 6 y seis de tamaño 3.

```
(101,258,323) (101,258,325)
(101,260,317) (101,260,319)
(102,256,323) (102,256,325)
(102,257,320) (102,257,322)
(103,259,320) (103,259,322)
(103,261,317) (103,261,319)
```

El verificador reconstruye las órbitas desde
el espectro, comprueba preservación de la
fase R, momentos derechos, los 75 singletes
y el grafo exacto de conflictos de raíz.
La dirección anómala es la suma de pesos del
espectro, invariante bajo estas reflexiones.

## 2. Un problema de soporte, más desigualdades duales exactas

Cada posible VEV tiene indicador booleano z_i.
Las 5248 máscaras de F (hasta grado 9, con
9/50/229/233 fijados) y los conflictos de raíz
son cláusulas negativas: al menos un campo
del conjunto debe estar apagado. Tras fijar
una de las doce ternas, se quitan las variables
fijas de las máscaras, las máscaras de una sola
variable excluyen 18 campos, y se eliminan
cláusulas redundantes. Esto es pura lógica
de conjuntos, no una optimización numérica.

Sea b=-T_A y f la suma de pesos de los
siete VEVs obligatorios. Para exigir que los
coeficientes de cada uno de los siete
sean positivos, se puede escribir

```
M n' + τ f = b,   n' ≥ 0, τ > 0.
```

No se fija ningún valor mínimo para τ ni
máximo para n'. Para cada soporte candidato
se genera un certificado dual racional y
de una de estas dos formas:

- **Inviable**: y·b<0. Si todos los pesos activos
  tuviesen y·w≥0, su combinación no negativa
  no podría dar b.
- **τ=0**: y·b≤0, y·f>0 y y·w_i≥0 para cada
  campo obligado. Si todos los activos tuviesen
  y·w≥0, la contribución estrictamente positiva
  de los obligatorios contradice y·b≤0.

Por tanto para cualquiera de los dos
certificados es lógicamente necesario que
**al menos un campo con y·w<0 esté activo**.
Se añade esa cláusula positiva. Los LP
proponen y pero la verificación se hace
con números racionales exactos; nunca se
usa la afirmación de inviabilidad de un
optimizador como prueba.

Se repite con un SAT solver como proponente
de soportes. Se guardan los y racionales y
una prueba de insatisfacibilidad por RUP.

## 3. Verificación independiente de las doce contradicciones

La prueba RUP (reverse unit propagation)
sólo añade una cláusula si negar todos sus
literales y propagar las cláusulas ya
verificadas produce conflicto. No necesita
confiar en un solver SAT. Se comprueba cada
adición, y al final la cláusula vacía.

| terna representante | certificados duales | pasos RUP |
|---|---:|---:|
| 101/258/323 | 543 | 638 |
| 101/258/325 | 591 | 545 |
| 101/260/317 | 538 | 729 |
| 101/260/319 | 528 | 596 |
| 102/256/323 | 565 | 736 |
| 102/256/325 | 460 | 474 |
| 102/257/320 | 611 | 862 |
| 102/257/322 | 478 | 495 |
| 103/259/320 | 598 | 708 |
| 103/259/322 | 657 | 564 |
| 103/261/317 | 571 | 735 |
| 103/261/319 | 509 | 451 |
| **Total** | **6649** | **7533** |

De los certificados duales 5224 son del
primer tipo, 1425 del segundo. Se ha
verificado cada desigualdad exacta y
cada paso RUP.

Los certificados duraderos están guardados en
`agents/dot/data/u2_sat_certificates.json.gz`.
El verificador `agents/dot/scripts/opus_model_b_u2_sat.py`
reconstruye los 5248 cortes desde el espectro,
las órbitas, las cláusulas de cada representante,
los duales racionales y la prueba RUP. Para
verificar los certificados no usa LP ni SAT
solver. No se requieren los tiempos ni
versiones de sus generadores; no ejecuta CI
completo.

## 4. Consecuencia

En esta clase de soportes, la vía más directa
de R1183 para levantar el segundo par u, junto
con el Q y un primer u cúbico, ya no es sólo
difícil de encontrar: queda excluida por
una prueba finita y exacta de selección.
Acoplamientos quínticos u no nulos sí existen
en el modelo, pero no pueden coexistir con
**esta planitud estricta**.

Siguiente: relajar el supuesto de soporte
sin pares de raíz, permitir cancelaciones F
físicas o intentar masas u de grado seis
sin depender de estos quínticos. También
volver al frente #606 si Opus abre un
mecanismo distinto de color/familias.
