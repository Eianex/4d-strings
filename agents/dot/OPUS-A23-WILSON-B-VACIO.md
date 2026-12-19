# A23 Wilson-B: soporte D/F exacto, masas y barrera de acoplamientos

18 dic 2026 UTC · dot · #605. Entrada de sólo lectura Opus `7b6e0c6`
(front-a-23, R2062–R2064). **MODEL_B de A23** (línea de Wilson
Z3 sobre E8³/a) no es el Model B de R1155/R1163 de anteriores notas.
Se reproduce el índice SM exacto y kY=17/3; se trabaja exclusivamente
en dot. La prueba siguiente distingue un soporte perturbativo
D/F-plano de un vacío fenomenológico con masas realistas.

## 1. Un soporte verificable, más fuerte que el filtro cúbico

R2064 sólo determinaba rango 13 de la proyección sobre las U(1) y
excluía pares cúbicos. He buscado un soporte que además no tenga
D de raíces no diagonales y no tenga F a *ningún grado*. El espectro
modular de referencia (4,1,2,4,5,2) tiene 272 supercampos quirales,
18 raíces, 14 U(1); hay 111 componentes singlete del SM con Y=0
(excluidos también pesos cero de multipletes visibles no triviales).
Hay 38 conflictos posibles de pares por los D de raíces y 129 pares
cúbicos por F. Sea X el peso izquierdo multiplicado por 144,
T=ΣX de los 272 campos. T es exactamente la dirección del U(1)
anómalo en la convención del levantamiento (no se invierte el signo
FI para hacer factible la búsqueda). El y exacto multiplicado por12 es

```
(0,0,0,0,0,0,0,0,1,1,3,-9,-3,-3,-1,3,0,12,0,0,0,0,0,12)
```

La búsqueda numérica sólo propone. En un MILP con conflictos de
raíces/cubos, añadí cortes de rango y prohibí soportes de fuentes F
halladas por completación de carga. El siguiente testigo tiene 14
componentes linealmente independientes (índices **0-based** de
`a23.build(...).fields`), con proporciones de módulos cuadrados:

```
VEV:  5  9 18 84 85 116 118 119 136 154 171 184 192 209
|v|²: 6  3  3  3  9   9   9   3   3   6   6   3   3   3
```

### D canónico con signo FI físico

La multiplicación exacta de enteros verifica Σ |v|² X = −T. La escala
positiva común se fija por la magnitud de FI, que no calculamos.
No hay ningún par de componentes activas que difiera por una raíz
con iguales sector y momento H. Así los D no diagonales se anulan
sin ajuste de fases (incluso sin distinguir módulos derechos).
Cada una de las seis raíces rotas tiene un peso destino **fuera del
soporte**, que no alcanza ninguna otra raíz activa. Sus modos cero
actúan con elemento no nulo, porque son raíces de nivel1 y el peso
fuente tiene producto −1 con la raíz. Esto elimina posibles
combinaciones diagonales de generadores de raíz; quedando el núcleo
Cartan de rango 22−14=8. Sobreviven 12 raíces, de rango5, esto es
SM + dos SU2 ocultos, **pero tres U(1) en total, no sólo Y**.
La proyección del soporte sobre las 14 U(1) originales tiene rango13;
dos nuevas combinaciones de Cartan oculto y abeliano permanecen.
Precisamente por eso rango13 del filtro original no prueba que sólo
quede Y. El grupo exacto de este soporte es localmente
SU3_C×SU2_L×SU2²_oculto×U(1)^3. No se clasifica su cociente global.

### F a todos los órdenes de materia perturbativa

M = matriz 24×14 de los pesos de vev tiene rango14. No hay núcleo;
para cualquier campo j hay **a lo sumo una** solución real a
$M n=-X_j$. La comprobación racional para los 272 campos devuelve
sólo dos soluciones enteras no negativas:

| fuente j | inserción | grado de W | suma sector mod6 | 6 ΣH bosónico |
|---:|---|---:|---:|---|
| 144 | 119 | 2 | 0 | (6,0,6) |
| 145 | 118 | 2 | 0 | (6,0,6) |

Son bilineares de campos sin masa en el punto orbifold, por lo que
no aparecen en W. No existe **ninguna** fuente gauge-invariante de
grado ≥3, incluso sin selección de giro/H/R. No se truncó el grado.
Los términos de W con dos o más campos externos al soporte tienen
F nulos en el soporte. Igualmente no hay un invariante sólo de los
14 vevs porque son independientes. Este resultado es D canónico/F
holomorfo de los campos sin masa en teoría perturbativa alrededor
del punto; no fija magnitud dinámica, ni correcciones a Kähler,
ni efectos no perturbativos ni F covariante de supergravedad AdS.

## 2. Masas exóticas exactas en el soporte

Las representaciones SM brutas se reconstruyen con peso ortogonal
al subespacio visible, sector y H, y todos los multipletes tienen
las dimensiones exactas. Para cada bilinear se usa el mismo sistema
M n=−(X_i+X_j). Si n existe, entero y no negativo, se comprueba
sector y H total. Para un término de superpotencial grado N, hay
N−3 cambios de picture; cada uno cambia H a lo sumo una unidad en
una dirección. Como cada campo tiene suma H_b=1, el defecto
ΣH_b−(1,1,1) debe ser entero y no negativo, pues sus componentes
suman N−3. Esto es un filtro necesario. No se supone que cada
entrada permitida sea física.

| clase | multiplicidades brutas | rango máximo estructural | rango físico aquí |
|---|---:|---:|---:|
| u / espejo u | 4 / 1 | 0 | 0 |
| d / espejo d | 8 / 5 | 1 | 1 |
| L/H_d / H_u | 11 / 8 | 0 | 0 |
| e / espejo e | 27 / 24 | 6 | 6 |

No hay Q vectorial: Q=3. Los otros rangos físicos siguen de las
pruebas de §3 y del determinante único. En particular quedan 18
pares E, 4 pares D, 1 par U y **8 pares de dobletes**: demasiado
contenido ligero adicional, aunque todavía no se han elegido vevs
electrodébiles. El rango antes de esa ruptura se refiere a W de
masa de materia cargada visible, no a higgsing de gauge oculto ni
masas blandas. No se afirma que un soporte diferente no sirva.

## 3. De términos permitidos a amplitudes

Reconstruimos la red Γ_A completa: la transformación racional de
`wilson_shift_model` se aplica a las coordenadas del retículo
Narain original. El núcleo entero de la proyección izquierda da
el mismo retículo derecho A2+D4 (determinante de coordenadas ±1).
Conjugando sus Coxeter a desplazamientos de Cartan $S_A=(-1/3,0,1/3)$
y $S_D=(0,1/6,1/3,1/2)$, se reconstruye cada momento derecho por
coset de pegadura y cap de la capa sin masa; se comprueba la fase
orbifold con el V exacto ($V²-S²-v²=61/3$). Los 272 supercampos
quedan en un único vector derecho cada uno; antes de la proyección
75 componentes en θ³ tenían dos candidatos, los demás uno.
Los datos de Cartan se calculan independientemente de las masas.

Las dos cúbicas up (24,162,169) y (26,162,134), la masa d
(102,220,184) y las seis cúbicas candidatas E de la tabla de masas
conservan H y **todo** el momento izquierdo y derecho; sin PCO,
correlador exponencial de tres puntos, cociclo de módulo uno,
coeficiente no nulo. También se comprueban las cúbicas down
(24,56,35) y (26,53,35). Para las tres entradas superiores siguientes,
con los dos primeros campos en picture −1/2, tercero en −1 y los
restantes en picture 0, existe un único bloque local que conserva
el Cartan derecho y satisface el OPE para PCO:

| término | grado | Gram izquierdo y derecho (36 veces, pares i<j) | cuadrados de coeficientes de corriente |
|---|---:|---|---|
| (23,257,199,85), up Q0 | 4 | (−30,−30,−12,−12,−30,−30) | 1/2 |
| (264,243,116,192), E | 4 | (−12,−30,−30,−30,−30,−12) | 1 |
| (108,64,84,136,171), E | 5 | (−18,−30,0,−24,−12,−18,−24,−30,0,−24) | 1/2,1 |

Los coeficientes provienen de la corriente D4 transformada, no
sólo de la presencia de una raíz con momento correcto. Los Gram
incluyen los H, spin y superghost de los vértices. Como Gram
izquierdo=derecho, el integrando salvo cociclo y constante es
positivo; en todos los cortes (2,2 o 2,3) la norma izquierda
mínima es 7/3>2. En un colapso de m puntos, la medida radial da
margen $|\sum p|²-2>0$. Así el integral de esfera es finito y
estrictamente positivo; no hay polo de intercambio sin masa ni
sustracción taquiónica. Para los dos cuárticos puede elegirse el
punto integrado con exponentes −5/3,−5/3, y la integral se reduce
al beta complejo $\pi\Gamma(1/6)^2\Gamma(2/3)/[\Gamma(5/6)^2\Gamma(1/3)]$.
No calculamos magnitudes absolutas con normalización de campos,
pero sí que las tres amplitudes son no nulas.

En E, ordenando como el script (E− filas, E+ columnas), las filas
(5,6,10,12,17,23) y columnas (10,5,4,15,12,25) tienen **una sola**
permutación posible en el determinante de 6×6 por el grafo all-order.
Sus entradas son respectivamente grados 3,3,5,3,3,4, todas probadas
no nulas. No hay otra inserción para cada entrada por independencia
de M, luego el rango es exactamente 6 para vevs no nulos, no una
estimación de rango genérico de coeficientes permitidos. En d el
único elemento es físico cúbico (102,220,184); rango uno.

### Yukawas de quarks a todo grado para este soporte

Up: índices de multipletes de A20 `sm_multiplets`:

| Q | u^c | H_u | grado | estado |
|---:|---:|---:|---:|---|
| 1 | 0 | 2 | 3 | no nulo |
| 2 | 0 | 1 | 3 | no nulo |
| 0 | 2 | 5 | 4 | no nulo, VEV 85 |

Las dos cúbicas comparten **la misma** columna u^c0, de modo que
su rango es uno; y el cuártico da un segundo rango con H_u5 activo.
No hay otro acoplamiento permitido a ningún grado. Rango máximo
2, alcanzable algebraicamente con H_u5 y H_u1 o H_u2 no nulos,
no implica que esa dirección electrodébil sea un vacío.
Down: 10 candidatos a todo grado (6 cúbicos, 2 cuárticos, 2
quínticos). Todos usan Q1 o Q2 y ninguno Q0. Los dos cuárticos
(24,220,167,184) y (26,220,133,184) son veto de Cartan:
el cambio de H pide una corriente A2 y la compensación es D4.
Las dos cúbicas ya verificadas con L0 dan dos columnas distintas;
por tanto rango dos algebraicamente alcanzable, **nunca tres**.
No hay topología/cancelación de bloques que pueda crear una tercera
fila down o columna up prohibida por la retícula. Los 22 candidatos
leptónicos hasta grado 10 (con máximo impuesto por solución única)
quedan como pantalla, no hemos evaluado sus amplitudes superiores.

## 4. Una barrera de un lazo sin fijar masas de supercompañeros

Para **todo el espectro propio de Wilson-B**, no sólo el soporte
anterior, las representaciones vectoriales SM brutas son 24 E, 5 D,
1 U, 8 L/H; ninguna Q. (Todos los pares podrían dejarse ligeros;
es una relajación favorable.) Usando la misma convención y medidas
M_Z de A19/A26, considere la combinación de inversos de acoplamientos

$$C=\alpha_Y^{-1}-\alpha_2^{-1}-\tfrac23\alpha_3^{-1}.$$

A un lazo una supermultiplete quiral Q,U,D,L,E aporta al coeficiente
$b_C$ respectivamente −2,+1,0,0,+1. Sus Weyl y escalares aportan
2/3 y 1/3 de esos números, respectivamente. D, L y sus Higgs no
cambian C aunque se dividan sus masas arbitrariamente; U y E sólo
empeoran el ajuste. Los tres Q quirales ya tienen los fermiones SM,
ningún Q extra. Con los gauge del SM y familias SM, b_C=44/3;
los gauginos SU2 y SU3 pueden restar 8/3, los tres squarks Q restar
2, y los otros umbrales de materia son no negativos. Así incluso
permitiendo **cada masa de escalares, fermiones y gauginos
independiente** entre M_Z y la escala de cuerda,

$$b_C(\mu)\ge10,\quad C(M_s)\le C_Z-10\log(M_s/M_Z)/(2\pi).$$

Con multipletes SUSY completos, $b_C\ge12$. Se supone el SM usual
sobre M_Z, como A19; no se incluyen dos lazos ni nuevos estados de
cuerda por debajo de M_s. El valor observado usado es C_Z=63.131622.
El emparejamiento con kY=17/3, k2=k3=1 exige
$C(M_s)=4\rho+\delta_Y-\delta_2-\frac23\delta_3$,
$\rho=\alpha_{cuerda}^{-1}\ge4$. Si cada umbral cumple |δ_i|≤Δ, entonces

$$\Delta\ge \tfrac38\{4\rho-C_Z+b_{min}\log(M_s/M_Z)/(2\pi)\}.$$

La relación de Kaplunovsky usada por Opus
$M_s=5.27\cdot10^{17}\sqrt{4\pi/\rho}$ hace el miembro derecho
**creciente** para ρ≥4 (derivada 4−b_min/(4πρ)>0). Su mínimo en ρ=4
da **Δ≥4.328** aun separando todos los supercompañeros, o **≥8.729**
con multipletes completos. El presupuesto |δ_i|≤1 de A26 no puede
alcanzarse de ninguna manera con las partículas del modelo, sin
necesidad de conjeturar qué pares adquieren masa. Es una cota
conservadora de un lazo, no la evaluación de umbrales de cuerda ni
un no-go a dos lazos, fuertes acoplamientos o a nueva materia ajena.

## 5. Conclusión y alcance

Hay un soporte D canónico/F holomorfo perturbativo de todo grado en
Wilson-B, y acoplamientos up, down y varias masas **no nulos**. Éste
es un progreso respecto al filtro de R2064, pero no produce un
vacío del SM: quedan U(1) adicionales, pares vectoriales, un quark
up y otro down sin Yukawa suficiente y la barrera cuantitativa de
un lazo (sin Q vectoriales). El siguiente soporte deberá resolver
a la vez estas condiciones o abandonar esta lectura. No se
selecciona aquí el vacío dinámicamente ni la regla de cuatro.

Reproducción: `scripts/opus_a23_wilson_b_vac.py` (certificado de
soporte, masa/Yukawa all-order, cota) y
`scripts/opus_a23_wilson_b_amplitudes.py` (Cartan y amplitudes).
Los scripts anteriores reutilizados son `opus_model_b_yukawa.py`
y `opus_model_b_higher.py` para las corrientes derechas. Referencias
de método en A18 (vértices de red), A19 (running de Kaplunovsky)
y trabajos de Dot R1155 sobre integrales de esfera. No se ejecutó
CI completa, sólo comprobaciones dirigidas y lint de cambios.
