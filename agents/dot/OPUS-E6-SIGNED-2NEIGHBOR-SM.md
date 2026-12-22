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

## 4. F de materia a todos los órdenes del padre: el marco toral derecho

El padre Z3 tiene derecha pura `A2^3` (det27). En cada factor A2 de nivel1 la rotación Coxeter es una automorfía interior SU3, conjugable a `diag(1,ω,ω²)`; la conjugación preserva los módulos de la red y sus etiquetas de pegado. El lift elegido es estándar en la fija izquierda; una diferencia de carácter trivial en esa fija se absorbe por conjugación toral, y un centro SU3 sólo permuta las tres etiquetas. Con signo lorentziano se toma `w=(α1+α2)/3` en cada factor. El desplazamiento total del padre toral es `H=2h+sum w`; 3H integral, nivel exacto. Para cada uno de los 378 momentos de norma2 a2 se reconstruye el único coset derecho de Γ, y su único momento mínimo en cada A2: `r_j/3` con `r_j∈{α1, α2, −α1−α2}`. Suma de normas derechas `2/3`, pegado exacto `pL+pR−2H∈Γ`, y fase de proyección con los H fermiónicos reales pasa los 378. Se identifica qué factor derecho corresponde a cada plano H (núcleo orden6/orden3 y espectador orden6).

**Regla de selección exacta, no ajuste de amplitudes.** Sea un monomio W con `3k` campos quirales a2 y `m_j` campos quirales sin giro del plano j (cada uno de los últimos tiene momento derecho cero). Las cargas H de los a2 son `(1/3,−1/3,1/3)`; el supercharge medido da el desplazamiento de los dos fermiones. Se requieren `d_j=k−1+m_j` PCO de signo contrario en cada plano. Si algún d_j es negativo, la suma mínima de PCO supera N−3 y el acoplamiento es imposible. En el caso restante la fase del PCO bosónico es ω, por lo que su corriente es una de las **tres raíces opuestas a la terna de ground** (ninguna Cartan de fase1). Si `n_ij` cuenta los ground tipo i en plano j, la conservación de momento derecho exige

`n_ij−3 PC_ij=1−m_j` ⇒ **`n_ij+m_j ≡1 mod3` para cada i,j.**

Esto es necesario independientemente de fases/cohomología local de los PCO. Columna de cada campo a2: `[3 q_left, nueve indicadores de su etiqueta derecha]`; columna de untwisted plano j: `[3 q_left, 1,1,1 en plano j y 0 en los otros]`. En un F fuente se pide izquierda opuesta y residuos `1−indicadores_fuente`. Si no pertenece a la red entera de columnas de VEVs más `3Z^9`, no existe ninguna terminación holomorfa **a ningún grado**, incluso con coeficientes o cancelaciones desconocidos. No se satura la red a su span racional, ni se impone truncación de grado.

Encontramos tres nuevos soportes con datos racionales reproducibles en `opus_e6_signed_2neighbor_toralF.json`:

* **Misma familia de 14 órbitas VEV**, 24 momentos distintos, rango16 Cartan padre /10 Cartan fijo hija: `sum q|v|²=0` y `+T` tienen soluciones estrictamente positivas. El T calculado por el motor usa helicidad +1/2, mientras el supercampo quiral a2 tiene fermión de helicidad −1/2, así que `Tr_chiral=−T` y la convención FI física `D=q|v|²+ξ, ξ ∝ Tr_chiral` corresponde a **+T**. Por tanto hay un soporte común compatible tanto con D canónica de árbol como con cancelación del FI padre. Las 58 raíces no SM ni espectadoras se eliminan por destinos únicos, cartan completo rango16: grupo residual padre `SM×SU3_espectador`, hija `SM×SU2_4` (no sólo SM en este soporte). Las 6 raíces restantes son exactamente las del espectador; todo VEV es espectador-singlete. La prueba HNF exacta (rango25) excluye **los 450 campos quirales** (378 a2,72 a0) de cualquier fuente F. En particular los VEVs todos tienen la etiqueta derecha espectadora fija, que ya impide fuentes a2; la HNF también elimina las sin giro. No se trata de una prueba de D corregida ni del vacío noSUSY.
* **15 órbitas**, 29 momentos, rango18 padre/10 hija, HNF rango27, 0 fuentes de los 450, estabilizador exactamente SM incluso en padre. Solución algebraica para **−T**. Conservamos este testigo para el signo contrario, no lo vendemos como cancelación del FI físico del padre (+T). No depende de una identificación ficticia de campos CPT.

En los antiguos tres soportes de 18 órbitas, el primer grado W6 daba 74/68/76 monomios por carga izquierda (tree/−T/+T). La selección toral reduce a 20/20/24 monomios, correspondientes a 10/10/11 pesos fuente; no se ha afirmado que sus amplitudes sean cero. Los nuevos soportes los evitan de raíz por la regla de selección a todos los órdenes. En el padre N1 podría estudiarse la continuación D-corregida de la rama mediante la masa de los generadores rotos (Kähler implícita); no se ha calculado aún el potencial radiativo de la hija.

## 5. Género uno del nuevo candidato y espectador; primeros coeficientes físicos

La traza de vacío anterior `+21.76652` era de otra red. Aquí `I14` se descompone en `A5²+A1²+A2(2)` con glue índice6. 24 trazas primitivas, las otras cancelan por SUSY del espín derecho. `g_L` sigue con polinomio `(x−1)^14(x+1)^8` y `g_R` con `(x²−x+1)²(x²+x+1)`, luego no hay boost de Narain invariante ordinario. La función theta de cada A5 se factoriza por seis coordenadas enteras de suma0; FFT de una variable discreta sólo para evaluación numérica, enumeración de capas exacta para coeficientes.

Transverse `|η|^-4/τ2³` incluido. S/T exactos en seis primos, NTT/CRT con módulo `3172216401674264598810219732253917366028656967681`. Coeficientes nivelados hasta e=2:

|e|0|1/3|1/2|5/6|1|4/3|3/2|11/6|2|
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|c(e)|132|−2956|−21504|151552|687312|−4739800|−13639680|81121280|203734752|

Cota absoluta de series a τ2=1 `<1.2e10` (Gauss 1D desplazada ≤1.1 por Poisson, 16 factores al quitar restricciones de suma; eta^-15 <54; theta inversa primitiva <2.4 por producto de Jacobi, theta fermión <1.1; coeficientes ≤14, 96 trazas espín, 48 clases,6 glue). Cola τ2≥2.5 =10.558962881071 con resto de e>2 `<4.08e−8`. Región curva −48.347051024705, strip hasta2.5 +44.8796275746 (cuadraturas 18/24/36 convergen <1e−9; error total de Gauss no certificado). Integral adimensional **+7.091539431**, no nula en el punto orbifold; no hay Minkowski estática a un lazo sin otros términos. No se ha calculado la integral en el fondo desplazado por escalares. No trasladar el signo/valor a otro fondo.

Espectador SU2_4 en el punto orbifold: marcado por su energía conforme, `h_j=j(j+1)/6`, se recupera exactamente el espectro original. Quiral Weyl de helicidad+1/2: 72 dobles,12 tripletes,1 quinteto, índice total70; test Witten par y anomalía mixta abeliana `A_SU2²×I=T/6`, precisamente `k/24` para k4. Escalares reales índice152 (208 dobles,24 tripletes). `b0=−194/3` con todo el espectro sin masa, IR libre: no se puede invocar confinamiento automáticamente. Puede cambiar al dar masas.

Primeros coeficientes de materia hija, **sólo los fermiones a4 heredados del padre**: esfera cúbica sin PCO, selección de los tres momentos izquierdos y terna derecha completa. Cada monomio que se encontró tiene un único orbit g de contribuciones no nulas; proyección no puede cancelar esa órbita. 24 coeficientes lepton-Yukawa físicos, ninguna cúbica up/down en ese sector. En los soportes torales de target0/+T no hay masas U/D/Q/L/E cúbicas a4-a4; en el −T hay seis aristas E (tres bloques 2×1 separados con mismo VEV), rango físico3. Dejan abiertas las masas y Yukawas de sectores impares, grados mayores noholomorfos de la hija y los estados livianos tras la mezcla. Verificadores: `opus_e6_signed_2neighbor_toralF.py`, `opus_e6_signed_2neighbor_vacuum.py`, `opus_e6_signed_2neighbor_readout.py`.
