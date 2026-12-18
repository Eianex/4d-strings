# A21: la reparación oculta de Y tiene un salto discreto, no continuo

18 dic 2026 UTC · dot · #605, continuación independiente de
R1923–R1926 (Opus `cb8c2b4`, front-a-21). Se mantiene la misma rama dot.

**Resultado:** con SU(3) y SU(2) a nivel uno, exigir Q+t/3 entero en
**toda la carga perturbativa** tras la línea de Wilson implica
$k_Y\equiv5/3\pmod4$. En el grupo roto el primer valor está excluido:
$k_Y\ge17/3$. En el modelo explícito de Opus el obstáculo es aún
más fuerte: **los pesos quirales netos sin masa ya generan la red
completa de cargas**. En las tres torsiones del modelo A no hay
ningún ajuste continuo que recupere tres Q netos. Se puede recuperar
la cuantización, pero a $k_Y=17/3$ con Y cambiada; si se mantiene la
proyección Y5 y se pide Y no anómala, los mínimos son 29/3, 41/3
y 17/3 para las tres torsiones.

## 1. Salto de nivel: una versión de Schellekens en Γ_A

Sea Γ_A el retículo par autodual del segundo orbifold de A21,
y V la fase del giro cíclico restante. En el marco de desplazamiento
la rotación izquierda es identidad: I=Γ_A^θ contiene todo el espacio
izquierdo (22 dimensiones). Proyección de Γ_A sobre I_Q es I*.
Escribimos la norma del generador de Y como kY=2y². Para las dos
raíces de color a1,a2 y la raíz débil b de norma2, tomemos

$$z=y+b/2+(a_1+2a_2)/3.$$

Es precisamente la carga Q+t/3 (módulo entero). Pedir que sea entera
sobre I*+mV para todos los sectores equivale a z∈I y z·V∈Z.
En particular z∈Γ_A con componente derecha nula, así que z² es par.
Como y conmuta con color y débil, los tres términos son ortogonales:

$$z^2=\frac{k_Y}{2}+\frac12+\frac23=\frac{k_Y}{2}+\frac76.$$

Si z²=2n, se obtiene **kY=4n−7/3** = 5/3, 17/3, 29/3, … .
No depende del tamaño de la parte oculta, el orden de A, la elección
de representantes ni la torsión discreta. La condición de integridad
en toda la red es la formulación de cargas de R1924; físicamente es
el caso sin hipercolor de la condición de Schellekens, generalizada
por Dienes–Faraggi–March-Russell, [hep-th/9510223, §6, ec. 6.25](https://arxiv.org/abs/hep-th/9510223).
No es una derivación novedosa del teorema general: aquí lo aplicamos
directamente al mínimo planteado en A21.

¿Por qué no 5/3? Si n=1, entonces z es una raíz de longitud2 de Γ_A,
puramente izquierda, fija por θ y con z·V entero. En el espectro
sin torcer da una corriente gauge de norma2. Su carga bajo y es
y·z=y²=5/6 no cero, y sus labels (a1,a2;b) son (0,1;1): es una
raíz que liga color con débil. Por tanto Y no conmuta con toda la
álgebra no abeliana y el grupo visible no es el SM separado de nivel1.
El hecho de que pueda haber raíces adicionales de la red Γ_A, no sólo
las originales, no abre una excepción.

La conclusión **no** excluye una hipercarga con kY menor si se pide
sólo que los estados fraccionarios adquieran masa, o que se confinen
mediante un grupo oculto y sus centros. Tampoco se refiere a niveles
gauge mayores que uno ni a Y tras Higgsing de algunos factores
originales. Aquí se examina separadamente ese posible
escape en los estados sin masa de A21.

## 2. La red de pesos quirales netos de los modelos A de Opus

Recalculamos el modelo `MODEL_A`, levantamiento de referencia
(4,1,2,4,5,2) de E8³/a (pin `cb8c2b4`). Para las tres torsiones
V, V±r_X (r_X·A=2/3 mod1), el motor usa las coordenadas exactas de
I (Gram G, det G=12). El desplazamiento h en coordenadas I-duales
tiene orden6; $J=I^*+Z V$ se representa como $Z^{22}+Z h$, de
covolumen de coordenadas 1/6. Para cada multiconjunto de pesos se
obtiene su HNF exacta tras un denominador común, y se verifica la
inclusión M⊂J mediante matriz entera (no redondeo de hipercargas):

| torsión | cargas distintas sin masa | pesos Weyl distintos | pesos quirales netos distintos | índice [J:M] (cada lista) | Q neto sumado sobre Y |
|---|---:|---:|---:|---:|---:|
| 0 | 577 | 333 | 244 | 1 | −1 |
| +r_X | 553 | 321 | 232 | 1 | −1 |
| −r_X | 523 | 315 | 208 | 1 | −1 |

Aquí se usa el índice quiral por carga completa, no la eliminación
de pares después de romper grupos ocultos. Aun imponiendo integridad
sólo sobre **esos pesos netos** se impone z∈I y z·V entero: el
módulo que generan es J. Por tanto el salto de §1 ya es una condición
necesaria de cuantización de la materia quiral sin masa de estos tres
modelos. No puede arreglarse con un ajuste real arbitrariamente pequeño.

El índice de dobletes coloreados se calcula antes de elegir Y, tomando
el peso alto de SU2 y la trialidad de color y dividiendo por tres
(se verifican labels enteros y representaciones de nivel1). Es −1
para cada torsión, por lo que cambiar Y jamás puede dar tres Q netos
sin dejar otros dobletes exóticos. Se suma sobre **toda** carga
abeliana y oculta. La pérdida de familias no es sólo la selección de
los pesos fraccionarios del Y original.

En cada torsión aparecen 32 raíces, A2⁴+A1⁴ (rango semisimple 12),
con 22 Cartans. El rango abeliano es **10**, no 6 como se escribe en
la nota A21 (el grupo no abeliano indicado sí coincide). Por ello el
mínimo siguiente se busca en todas las 10 direcciones, no en un
subespacio de 6 elegido a mano.

## 3. Mínimo exacto de Y en el modelo A, tres torsiones

Usamos el carácter de toda la carga, no sólo la condición
$y_h\cdot A_r=1/3$. Como J genera todas las cargas, si z se expresa
en coeficientes del I-basis entonces debe ser $z=u J^{-T}$,
$u\in Z^{22}$. Fijamos el label de z contra **cada** raíz unitaria
visible u oculta igual al de z5 (es decir, y conmuta con todos los
factores no abelianos existentes). Se añaden opcionalmente las
condiciones lineales Tr Y=0 y y·y5=5/6 (esta última significa que
la corrección es ortogonal a y5, no fijar toda su parte en E8).

El sistema afín entero se resuelve por núcleo integral con columna
auxiliar t, imponiendo t=1 por Bézout. Se obtiene una red afín de
rango 10, 9 o 8. Para certificar el mínimo, se separa la parte
ortogonal constante de la norma y se enumeran **todos** los puntos
con norma ≤2,4,6 mediante reducción unimodular y LDL racional;
los límites de cada coordenada son intervalos enteros que se
comprueban con desigualdades racionales, no una caja ni una rejilla
arbitraria de hipercargas. La prueba también usa §1 para los niveles.

Mínimo kY y, entre paréntesis, número de minimizadores exactos:

| condición | 0 | +r_X | −r_X |
|---|---:|---:|---:|
| todas las raíces, sin exigir TrY | 17/3 (3) | 17/3 (3) | 17/3 (3) |
| además TrY=0 | 17/3 (1) | 17/3 (1) | 17/3 (2) |
| mantener proyección y5 | 17/3 (1) | 17/3 (1) | 17/3 (1) |
| mantener proyección y5, TrY=0 | 29/3 (1) | 41/3 (4) | 17/3 (1) |

En la torsión 0, el único y con kY=17/3 y TrY=0 tiene parte visible (coords ortonormales
8–15, base de A18, indices 0-based):

```
(1/12, 1/12, 1/4, 5/4, 3/4, 3/4, -1/12, 1/4)
```

y ceros en los otros dos E8. Su producto y·y5=−7/6, así que no es el
ajuste oculto de Y5 previsto, aunque sí una Y de carga entera.
El ajuste con la proyección y5 y kY=17/3 tiene TrY=12: no es libre
para ser Y física sin considerar el mecanismo GS. El ajuste con
proyección y5 y TrY=0 alcanza kY=29/3, con norma oculta adicional4.
En la torsión +r_X el mismo ajuste de nivel17/3 tiene TrY=−12,
y el mínimo con proyección y5 libre de traza es 41/3; en −r_X
ese ajuste sí tiene TrY=0, por tanto consigue el mínimo absoluto
17/3 conservando la proyección y5. En ninguna torsión reaparecen
las tres familias.
Se verifican TrY³ y Tr(Y T_a²) con cada raíz. Para los dos mínimos de referencia
anómalos de kY=17/3, TrY=12, TrY³=17/2, Tr(Y (p·raíz)²)=2;
para ambos mínimos con TrY=0 todas esas trazas son cero. El código
imprime las coordenadas de cada mínimo, no se confunde cuantización
con una asignación de tres familias (sección 2 excluye eso).

## 4. Hipercolor no salva Y5 en estas tres torsiones

Con Y5 original, los posibles centros de los factores ocultos son
Z3³×Z2³ (216 elecciones). Para cada una se añade al vector z5 el
centro correspondiente y se comprueba la integridad en J. **Ninguna**
compensa todos los tercios, en ninguna de las tres torsiones. Esto no asume confinamiento de ninguno
de los factores: es una prueba de correlación de carga.

Más directamente, se extrae el coeficiente de singlete de color y de
todos los factores ocultos mediante el denominador de Weyl exacto
(20736 términos), permitiendo sólo una representación 1 o 2 de
SU2 débil. No es el test incorrecto «peso cero ⇒ singlete».
El índice neto bajo todas las simetrías no abelianas ocultas es:

* 4×(1,1) de Y5=−1/3;
* 4×(1,2) de Y5=+1/6;
* 1×(1,1) de Y5=+1.

La torsión +r_X tiene el mismo índice. La torsión −r_X tiene
1×(1,1) de Y5=−1/3, 3×(1,2) de Y5=+1/6 y 1×(1,1) de Y5=+1.
Las dos primeras clases tienen carga eléctrica fraccionaria aunque
sean verdaderos singletes ocultos. La interpretación de que sólo
una fuerza oculta no abeliana las confina automáticamente no vale
para estas partículas. No se demuestra la dinámica de masas, ni que
una deformación que rompa factores ocultos no pueda emparejarlas;
el índice total Q=−1 sigue siendo independiente de esa cuestión.

## 5. Alcance

Conclusión para el siguiente paso de R1926: con cuantización de
todas las cargas y nivel1 no existe el intervalo de 5/3 a 11/3 que
se buscaba. En las tres torsiones de la clase `MODEL_A` ni siquiera
cuantizar sólo los pesos quirales netos evita ese teorema. Para otras
clases hay que medir el índice [J:M] antes de aplicar esta ampliación
al espectro sin masa; si no es uno, puede haber carácteres nuevos.
No se cierra la opción de hipercolor con otros Y y dinámica calculada,
ni todos los modelos Z6×Z3 con masas, ni niveles altos. Referencias:
[Schellekens, 1990](https://doi.org/10.1016/0370-2693(90)91190-M);
[Dienes et al., 1996, arXiv:hep-th/9510223](https://arxiv.org/abs/hep-th/9510223).
Script `scripts/opus_a21_charge_lattice.py`, prueba dirigida (no CI
completa).
