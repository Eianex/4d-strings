# Modelo B · auditoría de D no abeliano y sectores ocultos

17 de diciembre de 2026 UTC, sesión 23:07. #605, continuación
de R1160–R1167, fijada en `397ee0374b819b03f54d3b4fb66bb1d27804d78e`.
Puntas al sincronizar: main 1ddcafb6, dev 1b08d524, Astra
67d5654c, Opus 71bc9a6, dot 86619af; integración88 2fee10f.
Los nuevos frentes B-19/B-20 y A-sixth no son el objeto de esta auditoría.

## 1. Qué se reproduce

Con el levantamiento Cartan independiente de [dot](OPUS-B-CARTAN-YUKAWA.md),
los 344 estados de materia dan exactamente las mismas cargas R de R1160:
248 con fase cero y 96 con fase 2/3 (comparación estado por estado).
La fase se obtiene de (p_A\cdot S_A-(r_{f,2}+1/2)/3).
En particular se confirma la corrección del signo del tau de R1162:
con el Higgs de Y=+1/2 pasan el momento H y el momento Cartan
dos componentes en (3,5,4) y dos en (4,5,3). Los anteriores informes
dot sobre la ausencia de tau usaban la etiqueta incorrecta; quedan
superados, no son un veto físico.

## 2. La condición D diagonal no basta

Las componentes de la misma representación no son campos
independientes a efectos de (D_\alpha=\phi^\dagger E_\alpha\phi).
Una raíz puramente izquierda conserva sector, H y momento derecho;
conecta dos estados cuyo peso izquierdo difiere por esa raíz.
Si el producto escalar con la raíz del estado inicial es -1,
el operador de subida no lo anula (álgebra SU(2)). El levantamiento
es único para cada uno de esos pesos y momentos. Si existe exactamente
un par con ambos valores no nulos, no hay otro término con el que
cancelarlo, sea cual sea la fase de los valores de fondo.

Los tres puntos de referencia pasan el programa lineal diagonal,
pero la prueba independiente da los siguientes pares, índices de
los 344 estados de materia en el script dot. Se listan sólo raíces
positivas, coordenadas cartesianas numeradas desde cero.

| punto | raíz | transición (inicial → final) |
|---|---|---|
| A | ninguna | — |
| B | e8−e11 | 139 → 142 |
| B | e18−e19 | 97 → 142 |
| C | e8−e9 | 127 → 128 |
| C | e8−e11 | 127 → 130 |
| C | e9−e11 | 128 → 130 |
| C | e19−e20 | 263 → 268 |
| C | e18−e20 | 252 → 270 |

Cada raíz de la tabla tiene un solo par; los productos escalares
inicial y final son -1 y +1. Por tanto **B y C no son planos en D
con el soporte propuesto, para ningún valor estrictamente positivo
de las componentes**. El resultado no depende de la regla R.

En C los tres antitripletes del segundo SU(3) del SU(6) son
en realidad tres componentes del mismo multiplete bifundamental,
en la misma componente del SU(3) del bloque 4. La matriz de VEVs en
este subgrupo tiene rango uno, no tres. Su momento SU(3) es la parte
sin traza de una matriz de rango uno y no puede anularse. El 20 es
singlete de ese SU(3). A sí tiene sus tres componentes en distintas
componentes ortogonales del bloque 4. No se descarta un soporte C
modificado ni un vacío con más multipletes. La cuenta 288 requiere
filtrar pares de raíces o calcular explícitamente sus momentos;
no se extrapola el descarte de B/C al conjunto completo.

Para A se reproduce D canónico con FI y ausencia de fuentes F
a todos los órdenes según las tres reglas de R1163. Sin R hay cinco
candidatas (grados 3, 11, 11, 14, 24); la cúbica (219,201,194)
además está vetada directamente por H. No se prueba una métrica
Kähler exacta, un vacío no perturbativo ni la planitud del dilatón.

## 3. Carga entera no es lo mismo que confinamiento

En A quedan dos SU(3) ocultos. Para cada uno y para el color
visible elegimos dos raíces consecutivas a,b (a·b=-1) y
la coweight z=(2a+b)/3 en el orden usado en el script.
La identidad exacta comprobada en **todos** los 344 estados es

```
Q_em - 2 z_color·w - z_b2·w - z_b3·w ∈ Z.
```

Así cualquier compuesto de esos estados que sea singlete de los
tres centros tiene carga eléctrica entera. Es una prueba de
cuantización para los compuestos del espectro de materia enumerado,
no una prueba de confinamiento dinámico ni del espectro masivo
completo.

| SU(3) oculto de A | componentes quirales | Nf pares 3+3bar | b0=9−Nf |
|---|---:|---:|---:|
| resto de bloque 2 | 36 | 6 | 3 |
| bloque 3 | 18 | 3 | 6 |

Las seis clases de pesos fundamentales tienen la misma
multiplicidad dentro de cada factor. Todas las componentes
cargadas son singletes de color y SU(2) y de carga fraccionaria.
Ninguna toma VEV en A. El índice de Dynkin se obtiene de
`sum((alpha·w)^2)/4`, para cualquier raíz de norma 2.
La criba de masas a todos los órdenes da 54 y 27 pares candidatos
por cargas ocultas y Y; de éstos sólo 3 componentes por factor pasan
gauge+giro (grados 17 y 15), y todos son vetados por R.
No hay masas bilineales perturbativas con esos VEVs y esa regla.

El primer factor con 6 sabores está **dentro de la ventana conforme**
de SQCD N=1 aislada (4,5 < Nf < 9). Por ello el signo de b0
no basta para inferir confinamiento ordinario. La interpretación
de R1163 de que pueden confinarse sigue siendo condicional:
hay que incluir interacciones con singletes, U(1) y ruptura SUSY,
masas inducidas y dinámica no perturbativa. El segundo factor
Nf=Nc también requiere estudiar el espacio cuántico de vacíos.
Referencia primaria: N. Seiberg,
[Electric-Magnetic Duality in Supersymmetric Non-Abelian Gauge Theories](https://arxiv.org/abs/hep-th/9411149).
No se afirma que el modelo completo alcance un punto fijo.

## Reproducción

`PYTHONPATH=agents/dot/scripts:/ruta/a/397ee03/src python agents/dot/scripts/opus_model_b_vacuum_audit.py`.
Comprobación dirigida; no CI completo. Próximo paso: buscar soportes
sin pares de raíz que mantengan planitud incluso sin la regla R y
auditar las masas de los singletes del modelo B.
