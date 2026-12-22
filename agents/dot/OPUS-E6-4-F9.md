# Catorce masas cuárticas físicas adicionales y estructura de la reparación F9

22 de diciembre de 2026 · #819. Continuación de [F7](OPUS-E6-4-F7-REPARACION.md).
**Actualización:** la nota [W7](OPUS-E6-4-W7.md) resuelve r≠0 y da la reparación formal de F hasta potencia t^8 en el matching holomorfo usual de dos fermiones. Los argumentos de rango condicional por separado quedan documentados abajo.

Se mantiene el testigo de 19 singletes, con SM exacto y D canónico,
y las tres correcciones que anulan F a orden t^6. No se afirma
que F9 esté anulado ni que el vacío quede seleccionado.

## Se elimina la ambigüedad de 48 mapas derechos

La toralización completa de la nota F7 permite asignar un momento derecho
exacto a **cada** componente del espectro. Con ambos lados de Γ, el
carácter de desplazamiento g² y level matching se obtienen 393 etiquetas
distintas de Weyl izquierdos, contando 420 con multiplicidad: 160 en U,
81 en θ¹ y 179 en θ³. Todos los U saturan con espín y p_R=0;
cada θ¹ tiene un único momento en J*+H; cada θ³ dos momentos en
J*+3H de los cuales exactamente uno pasa g². La ecuación de masa
derecha se prueba en cada componente, también las multiplicidades de
pesos cero. No se elige arbitrariamente un signo o una clase de D4
ni se usa la unión de 48 marcos relativos.

Para los 111 tipos de singletes SM, damos a los momentos A2/D4
y H interno la escala entera 6. El PC local requiere una raíz
de altura 1,1,3 en los planos 1,2,3 con

    p_R · α = −1 − H_i

para un aumento de H_i en uno. Como todos los escalares quirales
tienen suma H_i=−1, hay n−3 cambios de picture y deben ser **todos
positivos en los planos internos** (un término PC de momento
espacio-temporal, de paso H=0, no puede sustituir ninguno).
Hay respectivamente 21,58,32 singletes con 3,5,6 opciones locales,
contando incluso alturas cuyos coeficientes del supercurrent
pudieran ser cero. Por tanto una exclusión de este superconjunto
es conservadora. Para cada monomio se prueban todas las elecciones
de tres piernas que no reciben PC. Una elección sin solución local
da correlador on-shell nulo por independencia de picture a árbol;
pasar todas ellas no implica una amplitud no nula.

## Siguiente jet ponderado: un veto W8 y seis filas W9

Se enumeran exactamente los monomios de Cartan, giro, H y R de A2
sobre los 19 VEV t v, las correcciones anteriores (74,70 con
peso cuatro;91 con peso cinco) y las nuevas propuestas
(45,49,53 con peso tres;69,73,77,81 con peso seis).
No hay corte heurístico en el número de monomios hasta potencia 8.

- Potencia F6=t^6: sólo las tres fuentes F7 y sus tres reparaciones
  ya demostradas, todas pasan PC; ninguna nueva de las correcciones
  propuestas aparece en este orden.
- Potencia F7=t^7: sólo
  W8(65,7,33,38,42,51,54,80). Si se dejan 33,38,42
  sin PC (dos fermiones y un bosón −1), los cinco operadores PC
  son 7,51,54,65,80. Se requieren cuatro pasos A2 y uno D4 de
  plano3. Los tres θ¹ exigen cada uno la raíz A2 (1,0) y
  el U2_7 admite (1,0),(0,1),(−1,−1). Ninguna suma es
  el objetivo (1,0). **Correlador de esfera nulo** con esa
  elección. 52 de 56 elecciones pasan la criba, por lo que
  la mera suma global de raíces no detectaba el veto.
- Potencia F8=t^8: antes de nuevas reparaciones, ocho candidatos
  W9 (sólo seis pasan todas las elecciones) y ocho contribuciones
  W6 lineales en correcciones antiguas (sólo seis pasan).
  Las filas de los seis W9 que sobreviven son 16,55,58,59,62,63.
  Las seis W6 que sobreviven sólo alcanzan 55,58,59,62,63.
  Los monomios veto W9 son los de 55/59 con 84 en lugar de 87
  y dos θ¹ de tipo C; los W6 veto tienen el mismo 84.
- Propuestas nuevas: diez W4 lineales (peso seis), diez W7
  lineales (peso tres), cuatro W4 cuadráticas en una antigua
  y una nueva (pesos cuatro y tres). Todas pasan la criba local.
  No hay otra contribución de las nuevas correcciones a t^<=8.
  Columnas 45,49,53 no tienen **ninguna** Hessiana hasta W6,
  incluso antes de la criba derecha.

El veto W8 se refiere a la amplitud física on-shell, no se presume
un coeficiente de superpotencial Wilsoniano independiente de
coordenadas. Hay siete cortes con estados sin masa por carga y
giro en ese W8; en la elección de picture nula no hay residuos
en la amplitud total, pero hay que justificar la sustracción de
intercambios/los términos de contacto dependientes de coordenadas
antes de declarar que F a potencia 7 es nula en cualquier esquema.
La misma cautela se aplica a los dos vetos W6 y W9. La reparación
conditional abajo es en una lectura en que esos vetos se transmiten
a los correspondientes vértices holomorfos irreducibles.

## Catorce cuárticos no nulos, no sólo criba

Los diez términos W4 lineales y cuatro términos cuadráticos de las
nuevas correcciones tienen exactamente la misma Gram izquierda
tetraédrica que el primer cuártico físico. Dos θ¹ tienen la clase D4
s, la tercera v, sus momentos A2 cubren las tres clases; la θ³
tiene el momento seleccionado (−1/2,0,1/2,0). Con los dos s como
fermiones, v en −1 y θ³ en 0, la raíz PC es siempre e1+e4,
de coeficiente demostrado no nulo.

Para cada cuártico se comprueban exactamente los tres cortes de
Narain con K* norm<=2: 16 vectores anti de norma2 en s–s y dos
de norma1 (una órbita ±) en los otros dos. Se aplica sin cambio
el lema de la nota F7: dos productos OPE iguales no nulos,
(L/f) holomorfa en la esfera, beta convergente y sin intercambio
sin masa en θ²/θ⁴. Por tanto los **14 cuárticos adicionales son
físicamente no nulos**, aunque no se determina su normalización
absoluta; la simetría gauge fija muchas relaciones de signos.

| par de reparación | VEVs en W4 |
|---|---|
| 59,81 | 46,76 |
| 59,77 | 46,80 |
| 63,73 | 46,80 |
| 55,81 | 50,76 |
| 55,77 | 50,80 |
| 63,69 | 50,80 |
| 58,73 | 51,80 |
| 62,69 | 51,80 |
| 55,73 | 54,80 |
| 59,69 | 54,80 |
| 63,74,45 | 80 |
| 63,70,49 | 80 |
| 55,74,53 | 80 |
| 59,70,53 | 80 |

## Simetría cíclica exacta entre tres especies

Las tres especies θ¹ A=(45,46,57...), B=(49,50,61...),
E=(53,54,65...) sólo difieren en el bloque E6_0. Hay un Weyl
puro izquierdo, producto de las reflexiones en
(−1,−1,−1,−2,−2,−1) y (−1,0,0,0,0,0), que fija el
plano marcado y actúa cíclicamente A→B→E→A. Su matriz en la
base simple de E6_0 es

    [[-1,-1,-1,-2,-2,-1],[0,1,0,0,0,0],[1,1,2,2,2,1],
     [0,0,0,1,0,0],[0,-1,-1,-2,-1,-1],[0,0,0,0,0,1]].

No basta con preservar las cargas: el Weyl se implementa en el
grupo A2 de corrientes puras izquierdas, por lo que el cociclo
está fijado por el levantamiento de Weyl. Con la rotación
residual R, que fija esas raíces, el conmutador de Weyl y
g es el carácter de hW−h. Éste no es trivial en Γ, pero
(hW−h) más el peso derecho A2 (1/3,2/3) es **entero
en Γ**. Se compensa mediante una traslación toral sólo
en A2 derecho (solución de t(C−1)=(1/3,2/3):
t=(0,−1/3), con el signo elegido conforme al conmutador).
Es una traslación bosónica, preserva la supercorriente y
no rota los fermiones.

Así la simetría exacta lleva C_AB (familia de 51,63)
a C_BE (familia de 55), luego C_EA (familia de 59),
y deja D (familia de 80,81,84) fijo. Los tres U2
7,33,38 y la componente 16 sólo tienen corrientes izquierdas
del bloque1; los dos adjuntos θ³ 87,106 tienen vacío de
bloque0 (h_L=1/2+1/2, sin oscilador). Todos ellos tienen
vacío bosónico A2 derecho y por tanto quedan **invariantes
sin fase** por el Weyl + traslación. En D y en cada especie
puede quedar una fase de estado, que se cancela al tomar
cocientes de coeficientes con las mismas especies.

## Estructura gauge y rango real del sistema condicional

Trabajamos en un frame de pesos estándar de los cinco SU3.
A, B, E son (3,3) de los dos factores pertinentes; C_AB,
C_BE, C_EA tienen un fundamental familiar y el otro índice
se contrae con D. D proporciona un tercer fundamental de
grupo 1. Para las tres combinaciones ordenadas AB, BE, EA
la estructura W4 es única: epsilon en grupo 1, epsilon
familiar y delta del otro factor. Sean sus coeficientes
físicos λ=λ_AB, ν=λ_BE, μ=λ_AE, todos no nulos
(gracias a los correladores anteriores). W4 es simétrico
bajo intercambio de las dos primeras especies pues tiene
dos epsilons.

Los tres U2_7,33,38 son componentes de **un mismo**
(anti3,anti6). La contracción de U^3 por epsilon en el
primer factor exige Λ³ anti6 en el familiar; esta última
es 10 + anti10. Frente a tres fundamentales familiares
sólo hay una contracción, por el tensor totalmente
simétrico

    T_ijk = epsilon^(abc) epsilon^(lmn) U_a,il U_b,jm U_c,kn.

Con los pesos U1,33=u, U3,13=U3,31=v, U2,22=w,
T233=−2uvw (todos VEVs no nulos) y
∂T333/∂U2,23=−6uv≠0; normalizaciones de bases
pueden reescalar sin anular estas cantidades.
El W7 de las mismas especies tiene un epsilon en grupo1
y T familiar, por tanto es antisimétrico bajo el intercambio
de A,B. La simetría cíclica física da los cocientes de
coeficientes W7/W4

    r_AB = r_BE = r_EA = r,   r_AE = −r.

El valor **r no ha sido calculado**, ni sabemos aún si es no nulo.
Con a,b,e,c,d,f los VEV de 46,50,54,51,80,76,
τ=T233 y τ1=∂T333/∂U16, las correcciones anteriores
son δ74=(r b τ)t^4, δ70=−(r a τ)t^4,
en esta base de fases (la tercera corrección es la cúbica
independiente de 91). Estas expresiones son válidas también
si r=0.

La única raíz gauge que lleva soportes a las seis filas F9
liga (16,38),(58,46),(62,50),(63,51). Ward elimina una
dimensión, y podemos usar las cinco filas (55,58,59,62,16),
eliminando F63. Con columnas (69,73,77,81) el mapa
físico W4 evaluado en VEV es

    [[0,νed,νbd,−νbf],
     [0,−λcd,0,0],
     [μed,0,μad,−μaf],
     [−λcd,0,0,0],
     [0,0,0,0]].

Tiene rango **3**, no cuatro: las dos últimas columnas son
proporcionales, como también predice la órbita gauge.
Con columnas t³ (45,49,53), incluyendo los cuatro W4 cruzados
con las correcciones antiguas además del W7 lineal, el mapa
efectivo es

    [[0,−ν r e d τ,0],
     [0, λ r c d τ,0],
     [μ r e d τ,0,0],
     [−λ r c d τ,0,0],
     [−λ r b c d τ1, λ r a c d τ1,0]].

El rango combinado es **4 si r≠0, 3 si r=0**.
La fila 16 no recibe ninguna W3–W6; su nueva entrada W7
es indispensable en este esquema cuando la fuente 16 sea
no nula. El funcional restante (además de Ward) es

    L=(μa, μνae/(λc), −νb, −μνbe/(λc), 0).

Aunque el rango sea menor que cinco, hay una restricción
física adicional sobre la fuente. En los seis W9 que pasan
PC, los dos adjuntos θ³ (87,106) tienen índices sólo de
grupo1; el tensor familiar sigue siendo T. Los dos
fundamentales A/B/E en la evaluación tienen el mismo
índice de grupo1, de modo que el intercambio de las dos
especies no altera su contracción de grupo1 evaluada
(no importa cuál de las contracciones de los dos adjuntos
participa). Por simetría cíclica y familiar simétrica,
el coeficiente de evaluación W9/λ es común para AB,BE,AE,
que llamamos x. Así las cinco filas independientes de
esa fuente son

    x (ν b e d τ, λ b c d τ, μ a e d τ, λ a c d τ, λ a b c d τ1).

En las seis W6 que pasan PC no hay U^3, sino epsilon
familiar y los mismos dos adjuntos. Su evaluación es
antisimétrica bajo el intercambio de dos especies
(pues sus índices de grupo1 son iguales). La simetría
cíclica da el cociente común para AB,BE,EA.
Tras las correcciones antiguas δ74/δ70, el vector
correspondiente tiene la forma

    y r (ν b e d τ, λ b c d τ, μ a e d τ, λ a c d τ, 0),

donde y incluye signo y normalización del W6.
Se comprueba simbólicamente que L mata ambos vectores
para **cualquier x,y**; no se presume que los acoplamientos
W9/W6 sean no nulos ni se les asigna un valor.

Por tanto, si los vetos on-shell se transmiten a los
vértices holomorfos irreducibles en la coordenada elegida,
y r≠0, la reparación de F a potencia 8 existe para
cualquier x,y: el mapa tiene rango cuatro y su imagen
es precisamente ker L de dimensión cuatro (en las
cinco filas después de Ward). Si r=0, sólo rango tres;
en particular si x≠0 la fila16 sigue sin poder repararse
en este esquema. El cálculo de **una amplitud W7** y
el tratamiento de los cortes de los vértices vetados
son las dos tareas físicas concretas que quedan.
No es un argumento de coeficientes genéricos independientes
ni una demostración de planitud global.

Reproducción (src Opus-b 3080cb02, los datos de toralización
completos producidos por el script anterior):

    python agents/dot/scripts/opus_e6_monodromy4_F9.py /tmp/e6-m4.pkl
    python agents/dot/scripts/opus_e6_monodromy4_F9_cycle.py /tmp/e6-m4.pkl

Los 14 cuárticos se verifican por la misma prueba física F7.
