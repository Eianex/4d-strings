# W18: contracción física de los dos axiales del marginal

20 diciembre 2026 UTC · dot · sigue #690 y Opus `8a7f6b8`.
Se mantienen fijas las ramas y la pareja cruzada
exterior. Ahora se integran ambos C axiales junto
con el par interno ya integrado. Se usan los
**coeficientes físicos** del término de costura,
no los tensores sintéticos del control anterior.
Esto no es la integral W18.

## El polinomio axial de cada bloque

Se usa el testigo racional de la
[contracción de la burbuja](OPUS-B46-SU9-ESTRELLA-F19-CONTRACCION-TERNA-G5.md):
terna interna $(0,2,5)$ con raíces $(-7,2,-3)$,
ramas externas $3,7,11,19,29,37,43,47,53$,
y la pareja externa alineada $a=61,c=17$.
La comparación original entre cortes X e Y
tiene las dos axiales fijadas en $(31,59)$,
que ahora sólo sirve para anclar la
normalización relativa de ambos cortes.

Para cada axial $z$, el factor extraído del
bloque completo es $z^{-1/2}P_9(z)^{-5/6}$.
Se calcula el factor entero que queda de la
matriz de potencias, por separado en L y R:
en el nodo es la suma de las potencias
cruzadas hacia S, más $1/2$; en cada rama
exterior se suma $5/6$ a la potencia base.
Las diferencias de los ordinarios que no
colapsan se tratan como tales. Se conserva el
orden de las diferencias. Los signos fijos de
agrupar las diferencias hacia el nodo se cancelan
al comparar con el valor de referencia en cada
bloque: no se retocan pesos en función del valor
de una muestra.

Tras retirar esos pesos, la cota probada de
grado individual en las axiales es seis
([reducción exterior](OPUS-B46-SU9-ESTRELLA-F19-EXTERIOR-TERNA-G4.md)).
Para obtener L se calcula exactamente el
coeficiente $q^{-9}$ de los determinantes en
la serie racional, y se retira el par
polinómico interno $(a-c)(c-b_*)$ de la
normalización local. Para R se calcula el
nivel mínimo de 163 296 hojas con el cociclo
exacto en $\mathbf Q(\sqrt{-3})$, dejando
dos evaluaciones en el C interior $c=5,6$.
Éstas determinan las dos componentes de la
recta de c. En cada muestra se restauran
las potencias exteriores que dependen de
las axiales antes de interpolar.

Se evalúan 49 posiciones axiales ordenadas
para L en cada carta. Cada fila usa siete
nodos distintos, omitiendo la diagonal
mediante un octavo nodo común. No se
supone simetría para fijar datos que no
se hayan evaluado: la interpolación
racional bivariada prueba después la
simetría de las matrices en este testigo.
Cuatro posiciones de control (incluidas las
intercambiadas) comprueban los tensores.
Se acelera el determinante de tamaño 10
mediante pivote de valuación mínima.
Tras escalar filas y columnas se trabaja
módulo la menor precisión certificada.
Si el pivote vale $q^v$ por una unidad,
el cociente sólo cuesta $v$ órdenes;
al multiplicarlo por la fila pivote
se recuperan exactamente esos órdenes.
50 matrices de prueba y el determinante
directo del testigo comprueban la
superposición con el motor anterior.

Para R no se rehace el inventario en las
49 distintas posiciones. En cada hoja se
agrupa por la máscara M de las ocho ramas
en el perfil axial de la fibra separada.
En cero colapsa un número $d$ de las ramas
de M. El cambio del peso $-5/2$ al peso
nodal $-1/2$ quita dos potencias de z; queda

    W_M(z) = z^(d−2) ∏_(b ∈ M, b fuera de S) (z−b).

El inventario exacto da **243 máscaras en cada
carta**, todas con $d=2$, sobre las 252
combinaciones de dos ramas en la terna y seis
exteriores. Es un conteo de soporte de las
hojas, no que todos los coeficientes de grupo
sean no nulos. W
tiene grado seis. Los axiales comparten
máscara, así que cada grupo aporta
$W_M(z)W_M(w)$, reconstruido con su amplitud
entera en $(31,59)$. Se verifica contra
evaluaciones directas, con todas las hojas,
en el testigo y en los cuatro controles.

## Contracción de los cuatro ordinarios

Los dos tensores R coinciden, coeficiente por
coeficiente, tras restituir la misma escala de
las posiciones cruzadas de referencia. Se
reproduce la raíz compleja original de R y
la razón de L anclada
$62776645111370691/65841694358376625$.
Las dos rectas locales izquierdas siguen
distintas ($c+3$ y $c+7$), y no se supone
proporcionalidad de los dos tensores
izquierdos completos.

Sean $G$ los momentos axiales de $|z|^{-1}
|P_9(z)|^{-5/3}d^2z$. Se calculan con bolas
de Arb aplicando $z=40/u$ para mover el nodo a
infinito. Así se reutiliza el Gram certificado
de las nueve raíces reales $40/b$, con
reversión de grado y el factor $40^{i+j}$.
Para dar números de escala moderada se
divide por $G_{00}^2>0$. Cada tensor derecho
se contrae como $G\overline R G^T$ y luego
contra L; las dos componentes derechas se
pesan con los momentos locales de c y se
multiplican por el Gram escalar de A. La
conjugación se aplica una sola vez. No se
usa la tabla numérica de Cauchy para
certificar esta contracción.

En la misma escala común del testigo anterior,
dividida además por $G_{00}^2$, se obtienen:

| Término | Parte real | Parte imaginaria |
| --- | ---: | ---: |
| X | −0.0005399035266449 | −0.0004065034467165 |
| Y (antes de multiplicar por la razón de L) | 0.003425856126595 | −0.002061573407418 |
| X+Y alineados | 0.002726472838023 | −0.002372106905584 |

Los radios de las dos componentes de la suma
son menores que $3.3\cdot10^{-16}$ y
$2.0\cdot10^{-16}$ respectivamente.
Así, **la suma no se cancela tras integrar
cuatro de las seis posiciones ordinarias**
en esta geometría. No se asigna a W18 ni ese
valor ni esa fase normalizada.

Quedan las posiciones externas de la pareja
cruzada, para las que se dispone de la
[tabla de Cauchy](OPUS-B46-SU9-ESTRELLA-F19-CAUCHY-MIXTO-G4.md),
y luego las ramas. Una contracción axial
no nula no evita cancelaciones en esas
integrales ni cambia el espín del marginal.

### Reproducción

```sh
PYTHONPATH=<pin-Opus>/src:<pin-Opus>/tests:agents/dot/scripts OPENBLAS_NUM_THREADS=1 \
  python agents/dot/scripts/opus_b46_su9_neutral_g5_outer_axial.py
```
Requiere GMP y python-flint. El pin físico
de Opus es `8a7f6b8`.
