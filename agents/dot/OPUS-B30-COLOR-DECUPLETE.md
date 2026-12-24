# Frente B-30 · el decuplete quiral no se elimina preservando D4_F

18 diciembre UTC, sesión 04:07. #606, continuación de
R1486 y R1700–R1707, pin Opus 49c7d89 (front-b-30).
Sincronización: main 1ddcafb6, dev 1b08d524, Astra
67d5654c, Opus c11bf13, dot 621cfa3.
En #605 el frente A-12 060440d investiga la orientación
de los triángulos del sector 1/6; aquí se toma una dirección
complementaria: la propuesta de R1707 de hallar antiquarks
en θ³ o sin torcer desplazando otros módulos mientras
se conserva el color de los puntos fijos.

## Enunciado

Mientras persista el álgebra de corrientes D4_F de P*
como red puramente izquierda, con el mismo levantamiento
de θ (giro y desplazamiento) y el mismo color
SU(3)_F de R1482:

- ningún estado, ni siquiera masivo, de los sectores
  sin torcer o θ³ puede tener trialidad no nula bajo
  SU(3)_F; por tanto **no hay 3 ni 3̄** allí;
- ningún sector torcido puede albergar un decuplete
  sin masa bajo SU(3)_F;
- queda exactamente un decuplete quiral sin torcer
  (signo 10 o 10̄ según convención), que **no puede
  emparejarse por masas perturbativas preservando
  ese SU(3)_F**.

Esto vale también al deformar los módulos de los
planos 1/6 y 1/2 que R1707 dejó abiertos, siempre
que se conserve D4_F y la misma identificación
del color. No excluye otro color (por ejemplo un
subgrupo diagonal de factores), romper SU(3)_F,
cambiar el levantamiento o una dinámica no perturbativa.
No se afirma que toda quiralidad de θ² sea fija.

## 1. Comprobación exacta del álgebra en P*

Partiendo de las dos raíces generadoras de R1482
en L_ω, se usa la base (α,θα,β,θβ). En la red M,
los productos exactos son

```
G = [[2,-1,1,-1],[-1,2,0,1],[1,0,2,-1],[-1,1,-1,2]]
T = [[0,1,0,0],[-1,-1,0,0],[0,0,0,1],[0,0,-1,-1]]
```

det G=4; se enumeran las 24 raíces de D4 a partir de
una cota exacta de cada coordenada por la inversa de G.
La capa de norma 2 de D4* contiene exactamente las
mismas 24 raíces; la de norma 1 contiene 24 pesos.
La base es ortogonal al plano derecho de P* y
satisface I+T+T²=0. El desplazamiento h0 está fijado
por θ, y el carácter corrector del levantamiento
estándar también; ambos se anulan sobre este espacio
coinvariante.

En el cociclo de Frenkel–Kac de B28, con B triangular
superior y diagonal G_ii/2 en coordenadas ambientales,
la fase de raíz es η(r)=(-1)^(r Cu r^T),
Cu triangular superior de B+θ B θ^T módulo 2.
Se comprueba que las 24 raíces forman ocho
ciclos de longitud tres, y que en los ocho el
producto de las tres η vale +1. Por tanto **θ³
es identidad sobre las corrientes D4_F**, no sólo
sobre sus pesos de red.

Se construyen las ocho sumas de órbita invariantes
y los corchetes de Frenkel–Kac **con enteros**, no
con diagonalización de coma flotante. La forma de
Killing de dimensión ocho es no degenerada, luego
el álgebra semisimple de dimensión 8 es A2.
Para sus ocho generadores J_i se obtiene

```
Tr_ad(D4)(J_i J_j) = 6 Tr_ad(A2)(J_i J_j).
```

Como h^∨(D4)=6 y h^∨(A2)=3, el índice de inclusión
es 6·3/6=3. El operador de Casimir de A2 vale 1
en la normalización de su adjunto y 2 sobre las
otras 20 direcciones de D4. Los autoespacios de θ
tienen dimensiones 8,10,10 (θ tiene traza -2,
orden tres). Se reproducen exactamente, sin la
ambigüedad numérica, los dos decupletes conjugados
del cálculo R1701.

## 2. Inclusión afín y trialidad

D4 de raíces de norma 2 realiza SO(8)_1. El índice
anterior da la inclusión SU(3)_3. Ambas construcciones
de Sugawara tienen carga central c=4:

```
c(SO(8)_1)=28/(1+6)=4,
c(SU(3)_3)=3·8/(3+3)=4.
```

En una teoría unitaria, el coset de carga central
cero es trivial; los dos tensores de energía
coinciden. Es la inclusión conforme clásica
SU(3)_3 ⊂ SO(8)_1. La calculamos aquí para
este D4_F, no la suponemos a partir de su nombre.

Los diez pesos integrables de SU(3)_3 son (a,b)
con a,b≥0 y a+b≤3. Los pesos conformes son
(a²+b²+ab+3a+3b)/18:

| representación | h | trialidad (a+2b mod 3) |
|---|---:|---:|
| 1 | 0 | 0 |
| 3, 3̄ | 2/9 | 1, 2 |
| 6, 6̄ | 5/9 | 2, 1 |
| 8 | 1/2 | 0 |
| 10, 10̄ | 1 | 0 |
| 15, 15̄ | 8/9 | 1, 2 |

SO(8)_1 tiene los cuatro módulos de nivel uno:
vacío h=0, vector y dos espinores h=1/2.
Como los grados de los módulos no torcidos son
enteros, sólo pueden contener SU(3)_3 con h
congruente a 0 o 1/2. Son **exactamente** 1,
8,10,10̄, todos de trialidad cero. Esto
reproduce la descomposición conocida de la
inclusión conforme (véanse referencias).
El sector θ³ restringido a D4_F es un módulo
no torcido de su álgebra de corrientes, porque
θ³ actúa identidad en sus generadores. El
argumento impide 3 y 3̄ sin enumerar los
momentos del resto de la red ni su proyección.

Para θ^a no múltiplo de 3, hay una selección
adicional: la extensión SO(8)_1 de SU(3)_3
contiene las corrientes simples J=(3,0),
J²=(0,3) de orden tres, peso conforme uno.
Son precisamente las dos familias de peso
uno con fases θ = ω, ω², en algún orden.
Su fusión rota los pesos integrables,
J(a,b)=(3-a-b,a). La carga de monodromía
es h(J)+h(a,b)−h(J(a,b))=(a+2b)/3 mod 1
(verificada con las diez filas).
En un módulo θ^a-torcido la expansión de
J debe tener el exponente fraccionario
determinado por su autovalor θ^a; como J es
invertible, la carga de monodromía de las
representaciones presentes no puede diferir
de esa fase (signo dependiente de la convención).
Luego el sector θ^a tiene una única trialidad
no nula si a=1,2,4,5 y las orientaciones de
θ y θ² son opuestas. Esta regla usa la
estructura estándar de extensión por
corrientes simples; el veto al decuplete
sin masa de la sección siguiente no requiere
saber cuál de las orientaciones es 3.

## 3. Presupuesto de energía: ningún decuplete torcido

Se comprueba la forma característica 6A del
giro izquierdo real, 1²2²3²6². El plano de
espacio-tiempo retirado es fijo y no cambia
la energía de giro. Las energías de vacío
izquierdas (sin el intercepto -1) son
5/6,2/3,1/2 para θ,θ²,θ³.
D4_F aporta 2/9 en los dos primeros
(cuatro dimensiones con dos pares complejos
de orden tres) y cero en θ³. El resto de
los grados de libertad izquierdos sigue
teniendo energía no negativa sobre su
vacío torcido. Por tanto para un estado
sin masa, cuyo peso total izquierdo es 1:

| sector | máximo h de D4_F | reps de SU(3)_F que no exceden la cota |
|---|---:|---|
| θ, θ⁵ | 7/18 | 3 o 3̄ (orientación fija por giro) |
| θ², θ⁴ | 5/9 | 3̄ o 3, 6 o 6̄ (según giro) |
| θ³ | 1/2 | 1, 8 |

La última columna aplica trialidad/monodromía
y energía; son cotas, **no un espectro**.
No se dispone de espacio para un descendiente
afín de grado al menos uno, ni para un
decuplete de peso conforme uno. En particular
el veto del decuplete sale sólo de h<1 en
los cinco sectores torcidos, incluso sin
la selección de monodromía.

El espectro de giro y la separación de D4_F
se mantienen en deformaciones Narain que
conmutan con θ y preservan esta inclusión:
las dimensiones positivas y negativas de
cada autoespacio no cambian. Así no se
levanta la cota moviendo los módulos de
otros planos.

## 4. El decuplete sin torcer es quiral e irremovible

Para obtener 10 o 10̄ sin masa sin torcer, h_D4=1
satura todo el peso izquierdo. El resto izquierdo
debe ser el vacío (momento y osciladores cero).
No hay otros pesos puros D4* de norma 2:
la capa exacta comprobada arriba consta de
las 24 raíces originales, más las cuatro
corrientes de Cartan a nivel 1; los demás
módulos empiezan a h=1/2 y suben por enteros.
No aparecen más copias del decuplete aunque
el complemento adquiera raíces.

En helicidad +1/2 los cuatro espines Ramond
internos de la GSO tienen fases bajo el giro
(0,1/6,1/3,1/2). Sólo uno es conjugado a
uno de los dos autoespacios de decuplete
(θ = ω u ω²). La helicidad opuesta es
su CPT, no otro multiplete independiente.
Por ello el índice quiral del decuplete
tiene módulo exactamente uno y no cambia
en todo el lugar que conserva D4_F.
No es necesario fijar el signo absoluto
del módulo torcido para esta conclusión.

Como no hay decuplete en ningún sector
torcido, una masa que preserve SU(3)_F
no puede eliminar este índice neto: falta
el conjugado. Esto cierra la idea de que
nuevos antiquarks en otros módulos basten
para construir el SM perturbativo leyendo
SU(3)_F original como color.

## 5. Restricción adicional sobre θ²

Como control, se reproducen las 27 cargas
del sector θ y la degeneración 3, a partir
del retículo fijo I, el desplazamiento y
det'(1−θ)/det I=9, así como una sola helicidad
Ramond. El retículo fijo I es puramente
izquierdo (no hay autovalor derecho 1),
así que estas cargas y helicidad no se
alteran al mover módulos compatibles con
el giro y el mismo levantamiento.

Tomando la orientación de B30 (27×3 del
sector θ/θ⁵ y 10̄ sin torcer), la anomalía
de estos dos sectores sigue cancelándose.
θ³ tiene sólo reps reales de color 1/8.
Por tanto **la anomalía cúbica neta del
par θ²/θ⁴ debe ser cero** en cada modelo
consistente de esta familia. Si se generan
antitripletes quirales en ese par, el
presupuesto anterior sólo permite además
sextetes conjugados o tripletes. Los índices
de anomalía de la potencia simétrica del
triplete de grados 1,2,3 son 1,7,27
(checados con la traza de H³ para
H=diag(1,1,-2)).

Con I_antitriplete = n(3̄)−n(3) e
I_sextete=n(6)−n(6̄), debe cumplirse

```
-I_antitriplete + 7 I_sextete = 0.
```

Son cuentas completas incluyendo cualquier
multiplicidad débil/oculta. Un antitriplete
neto limpio en θ²/θ⁴ requiere sextetes
quirales compensadores; seis antitripletes
netos sin sextetes no es una salida.
Esto es una restricción por consistencia de
anomalías, no un cálculo del nuevo espectro
θ² en otras regiones.

## Reproducción y referencias

Pin `49c7d89`; con su src en PYTHONPATH:
`python agents/dot/scripts/opus_leech_d4f_triality.py`.
Gram, levantamiento de raíz, álgebra, índice,
presupuesto, pesos conformes, shell y traza
se verifican exactamente. Pruebas dirigidas,
no CI completo.

Referencia primaria de la inclusión conforme y
la rotación por corrientes simples:
J. Böckenhauer y D. E. Evans,
[hep-th/9805023](https://arxiv.org/abs/hep-th/9805023),
sección 2 (ejemplo SU(3)_3 ⊂ SO(8)_1) y sección 3
(rotación de etiquetas y corrientes simples);
también [hep-th/9812110](https://arxiv.org/abs/hep-th/9812110),
ejemplo D(6). El criterio físico de monodromía
se obtiene de las potencias de las OPE de las
corrientes simples en el módulo torcido.
La aplicación al D4_F concreto y al presupuesto
6A de P* se desarrolla en esta nota.
