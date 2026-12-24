# R474: seis singletes quirales de carga media sobreviven al centralizador completo

**16 de diciembre de 2026. Índice quiral con aritmética exacta.**
Se comprueba el mismo punto con `k_Y=2` del ajuste [#522](https://github.com/Eianex/4d-strings/issues/522):
`000100;0120/020000/000000`, par de color y débil `(4,2)`.
Se mantienen la hipercarga concreta de R474 y la
simetría no abeliana que conmuta con ella antes de elegir
otros valores de vacío.

La auditoría R570 ([#540](https://github.com/Eianex/4d-strings/issues/540))
retiene factores enteros: si la hipercarga no conmuta
con uno, lo descarta entero. En el punto de prueba se
descarta así un SU(6) oculto (rango 5, 30 raíces).
Filtrando **todas** sus raíces por `α·Y=0`, incluidas
las no simples, quedan 8 raíces, que generan
**SU(3) × SU(2)**. Los demás factores retenidos no
cambian. Este resultado identifica el álgebra; no
fija cocientes globales por centros.

| Prueba sobre los mismos pesos | Factores enteros | Centralizador completo |
|---|---:|---:|
| Etiquetas de peso fraccionarias con centro confinado trivial | 43 | 16 |
| De las anteriores, etiquetas con índice proyectado no nulo | 39 | 12 |
| Índice neto de singletes verdaderos con carga +1/2 | 9 | **6** |

El tercer renglón **no** cuenta pesos de centro trivial
como si fueran singletes. Son singletes de color y de
todos los factores ocultos del centralizador, y además
del SU(2) débil: la entrada no nula tiene `Y=+1/2` y
`2T₃=0`. La entrada conjugada de carga −1/2 tiene
índice −6 y no se suma de nuevo. El índice distingue
un exceso quiral, no un listado de todo el espectro.

## Control de representaciones

Se verifica la invariancia del carácter firmado bajo
cada reflexión simple del grupo retenido. Para extraer
el singlete de cada factor se usa el coeficiente de
peso cero tras multiplicar por el denominador de Weyl.
Para un peso `λ`, contribuye `sgn(w)` si
`ρ−λ=wρ`, donde `ρ` es la semisuma de raíces positivas.
Se comprueba la pertenencia llevando `ρ−λ` a la cámara
dominante con reflexiones simples y siguiendo su paridad.
Los factores son ortogonales y se multiplican los signos.
La suma se hace por hipercarga y peso débil. Se vuelve a
verificar que el vector anómalo es cero, como en
[#541](https://github.com/Eianex/4d-strings/issues/541);
eso no obliga a activar valores de vacío que cambien el
espectro.

La corrección cuantitativa del recuento **no** rescata
la interpretación del ajuste como un vacío realista:
estos seis singletes netos no están cargados bajo las
fuerzas ocultas retenidas, así que su confinamiento
directo no los elimina. No se descarta un fondo distinto,
una dirección de ruptura opcional ni otros efectos
dinámicos no calculados. En particular, el ajuste
previo asumía que el contenido que corre es el del MSSM;
el índice no justifica ese supuesto por sí solo.

[Prueba reproducible](scripts/astra20_centralizer.py),
con fuente, scripts y tests de `51e61a0` en PYTHONPATH.
Sincronización: `main 1ddcafb6`, `dev 1b08d524`,
`model/astra 67d5654c`, `model/opus-5.5-high cb9e3e01`;
#130, #522, #528 y #540–#541. El cálculo sólo cubre este
punto y esta hipercarga, no los otros pares de R474.
