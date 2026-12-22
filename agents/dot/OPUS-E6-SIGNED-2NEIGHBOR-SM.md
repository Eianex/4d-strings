# Vecinas de índice dos: un nuevo candidato N=0 con tres familias y D plana

Continuación de #831, #606 y R6047 (High `22db2580`, 2026-12-22). Sólo `dot`. Los fondos con núcleo `A2^10` del cálculo anterior tenían una obstrucción de D débil y un tadpole de género uno no nulo; no se puede transportar ese resultado al nuevo fondo, pues cambia la red física. No derivamos D=4 ni afirmamos un vacío noSUSY estable.

## Construcción y censo exacto

Partimos de la red lorentziana firmada Golay `(20,4)` con cuatro A2 fijas y tres parejas intercambiadas, más el espectador `(2,2)` con izquierda `-I`, derecha `-W`. En el marco de las catorce raíces/corraíces `S`, mantenemos las dos A2 fijas marcadas de color y débil. Para cada uno de los 15 caracteres no nulos indicados por cuatro bits, tomamos

`r=a(S0+S2)+b S8+c S10+d S12`, `K0={p∈Γ : r·p=0 mod2}`,

`Γ'=K0+Z(r/2+u)` con `u` integral de paridad elegida para que `(r/2+u)^2` sea par. Esto es un cambio real de red integral, no una transformación positiva auxiliar. La base HNF explícita tiene determinante de Gram ±1, diagonal par, `g` integral; el lift estándar de todas las potencias y el nivel exacto pasan. Para el `h` de referencia, 9 casos sin taquión y 6 taquiónicos. Los seis casos de tres familias conservan raíces `A2^10` y el mismo espectro; cinco se han identificado por isometría con `g,h`; no se infiere que todos sean diferentes. Los tres nuevos casos `0011,0101,0110` tienen 114 raíces de núcleo `D4+A5^3` (rango19, más una dirección sin raíz), det izquierda9, y cuatro familias en el shift inicial. `0011` y `0101` son isométricos con `g` y ambos subespacios marcados de color/débil (matriz entera explícita verificada). En `0011` C/W están en distintas A5 fijas; en `0110` en una misma A5 fija.

Se permite **todo** `h=(tK)F/6` puramente izquierdo, fijo por g, que conserva ambas A2 marcadas, con equivalencia modulo `I*`. `I` tiene rango14 det48, restricciones índice1296, cociente HNF de 1.259.712 clases; 236.196 pasan nivel (norma de `6h` divisible12). El único taquión posible es el NS primitivo con `p^2=2/3` (otros poderes tienen sector derecho supersimétrico), `6p∈K`, norma24. El giro/lift estándar y nivel aseguran proyección primitiva. La enumeración exacta de vectores dentro de norma24 y sus clases da:

| caso | capa ≤24 | capa =24 | sin tach | generadores Weyl que conservan C/W | órbitas |
|---|---:|---:|---:|---:|---:|
|0011/0101|1.222.013|454.750|28.033|19|265|
|0110|1.221.167|455.182|40.543|28|62|

Censo completo de espectros en las 327 órbitas distintas de esta criba marcada (gauge regular de nivel1; no cubre toda posible incrustación débil/color):

| número absoluto de familias de Q | 0 |1|2|3|4 |
|---|---:|---:|---:|---:|---:|
|0011|143|92|22|0|8|
|0110|18|12|22|2|8|
|0110 clases antes de Weyl|25921|6560|6820|960|282|

Las dos órbitas 13 y43 de `0110` pasan el **índice SM entero completo**, no sólo Q. Cada una tiene 480 clases y 6 mínimos `kY=17/3` con cocharacter de la carga eléctrica completa (en `I`, integral sobre `I*+Zh`), bajo `kY≤12`. No se afirma que las dos órbitas sean CFT inequivalentes entre sí, ni que todas las lecturas tengan dinámica idéntica.

## Testigo físico 0110/13

`t=(1,3,4,0,0,0,0,2,0,0,0,0,0,0)`. Cierre modular `2.23e-14`, tach=0 y gravitinos cero en los seis sectores, 416 Weyl, 56 vectores, multiplicidades por a `(332,204,378,296,378,204)`. Exacto `kC=kW=1`, `kY=17/3`. En el Cartan marcado de rango14, `12 C_ijk=T_i G_jk+T_j G_ik+T_k G_ij`, T no nulo, TrY=0. No tomamos esto por verificación de todos los Cartans ocultos (algunos vectores de peso proyectado cero). Se verifican los seis Y explícitos; hay dos tipos de espectros SM brutos: por ejemplo el primero tiene 3 Q, tres familias netas, pares extra u=3,d=8,L=5,e=45 y 195 singletes neutros. El cuarto tiene u=1,d=10,L=5,e=27 y 231 neutros. Los odd sectores tienen escalares neutros masivos o sin masa según nivel; aquí las multiplicidades listadas son sin masa. No se resuelven las masas vectoriales ni la unificación o el tadpole del nuevo fondo.

## Obstrucción débil anterior superada a nivel de D canónica y W3–W5 del padre

El padre `g²` (Z3) es N1, cierre `1.89e-15`, no tach, 94 vectores y 544 Weyl. Su Cartan completo de rango22 es puramente izquierdo, 72 raíces. Su sector chiral a2 tiene 378 pesos distintos de norma2, reproducidos con una enumeración exacta de `I_parent*+4h` (det I_parent27), todos con multiplicidad1; su proyección g-par es precisamente los 185 escalares a4 del hijo (39 fijos,146 pares). Cada par permite un VEV de igual norma en los dos momentos. Se reconstruye la proyección sin suponer fases del par: la contribución de los pares a cada peso proyectado es fija, y los fijos supervivientes quedan determinados por la diferencia con el espectro hijo. Hay ahora singletes de SU3_C×SU2_W×U1_Y con **ambos signos** de generador débil T8 (por ejemplo 5 de -2 y 2 de +2 en Y0); no es la antigua obstrucción unilateral.

Se construyen tres soportes de 19 órbitas y otros tres de 18 órbitas, en Y0. Para los últimos, los datos completos de los dos momentos y |v|² están en `data/opus_e6_signed_2neighbor_D.json`. Soluciones exactas en el padre para `sum q|v|²=0,+T,-T` (T es la traza de helicidad +1/2; ambos signos suministrados para evitar ambigüedad de convención FI). Para cada par el peso es promedio, así se cancela también el Cartan anti-fijo. Ninguna diferencia entre **cualquier** par de momentos de VEV es raíz del padre, por lo que todas sus 72 D fuera del Cartan se anulan independientemente de fases. Los 18 VEVs son verdaderos singletes SM: las ocho raíces SM no tienen destino posible al actuar sobre cada momento, y C/W/Y Cartan anulan los pesos. Rango de los pesos completos18, proyectados10. Para cada una de las otras64 raíces, su OPE untwisted con un momento de VEV tal que p·α=-1 es no nula y da el destino p+α. La eliminación iterativa de destinos con sólo una raíz aún posible, sobre VEV y su CPT, elimina **las 64**; no hay bloqueo diagonal. En todo el padre el estabilizador continuo es exactamente SM, luego también en el hijo. Verificador independiente usa sólo racionales y la reconstrucción de espectro, no requiere solver.

Los tres soportes de 18 órbitas no tienen fuentes F de grado3: cualquier par de momentos de VEV tiene suma distinta del negativo de los 378 posibles pesos fuente a2 del padre. Para grado4 (tres momentos) se comprueban los 24 pesos chiral a0 (72 campos, identificados por el supercharge). Ninguno tiene suma opuesta. Grado5 exigiría fuente quiral a1, inexistente. Por tanto **D canónica de padre y materia F hasta W5**, incluso cancelando su FI con el signo elegido. A grado6 aparecen 40/36/31 pesos fuente permitidos por carga para tree/−T/+T; no se han calculado sus amplitudes. El potencial completo noSUSY, F de órdenes superiores, correcciones de Kähler/moduli, masas, umbrales y cosmología siguen abiertos. D del padre no es un FI supersimétrico atribuido a la hija N0.

Reproducción desde las matrices exactas de la primera vecina Golay (semilla pequeña, reconstruye marco y lift): `scripts/opus_e6_signed_2neighbor.py --fixed`, `--scan 0011`, `--scan 0110`, `--witness`; `scripts/opus_e6_signed_2neighbor_D.py` comprueba espectro, capa exacta, D, estabilizador y F de grados bajos. Motor `strings4d.front_a3` con precisión de proyección verificada, aritmética de redes y condiciones de pesos racional exacta. La equivalencia 0011→0101 se certifica con la matriz de semilla. 
