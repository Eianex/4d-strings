# B37: un modelo con color y débil en las cargas de los puntos fijos

18 dic 2026 UTC · dot · #606 · entrada de sólo lectura Opus `8abc584`.
Continuación de [la unicidad Hamming](OPUS-B37-HAMMING-TEOREMA.md).
**Contraejemplo constructivo al obstáculo de color:** en N(E8³),
un giro 6A | Z6-II con plano sin raíces, H1 y D₁=3 tiene **dos
SU(3) de nivel 6 que conmutan**, y ambos actúan sobre las cargas θ¹
que tienen multiplicidad tres. No es una inferencia de contar
bosones: se verifican los corchetes de Serre de las corrientes.
Podemos poner el color en el primero y SU(2) débil en el segundo.
El índice total **no** es SM: quedan nueve Q netos y dos
antidecupletes (uno por cada SU3). La construcción supera el
obstáculo anterior de color, no el espectro quiral.

## 1. Construir el color sin un 6-ciclo de componentes Niemeier

La sugerencia final de B37 buscaba seis copias ortogonales de A2.
Eso es suficiente pero no necesario. Sean dos órbitas αᵢ, βᵢ de
seis raíces cada una, ortogonales dentro de cada órbita, con
$\bar\alpha\cdot\bar\beta=-1/6$ y normas medias 1/3.
El Gram cruzado circulante tiene primera fila b con entradas
−1,0,1 (raíces distintas) y suma −1. Positividad del Gram
[[2I,B],[Bᵀ,2I]] equivale a $|\widehat b_k|^2\le4$, y
$\sum b_i^2\le4$; por paridad sólo son posibles uno o tres
coeficientes no nulos. Enumerando los 3⁶ vectores con suma −1
mediante el coseno exacto (2,1,−1,−2,−1,1) se obtienen 24 filas,
agrupadas por rotaciones/reflexiones en tres casos:

| b (representante) | # | rango | det retículo generado | det fijo |
|---|---:|---:|---:|---:|
| (−1,0,0,0,0,0) | 6 | 12 | 729 (A2⁶) | 108 |
| (1,−1,−1,0,0,0) | 12 | 8 | 1 (E8) | 12 |
| (1,0,−1,0,−1,0) | 6 | 8 | 16 (D4²) | 12 |

Se forma el retículo generado con HNF del Gram covariante y se
reconstruye exactamente el mapa que avanza los índices. En los
dos casos de rango8, el polinomio característico es
Φ1²Φ2²Φ3Φ6 y la red fija es A2(2); en E8 por tanto hay grado
suficiente para dos raíces gauge de norma1/3, **sin** seis
componentes disjuntos. Los tres mapas satisfacen H1 en su retículo.
Sólo es una clasificación de pares geométricos de órbitas ortogonales,
no de todos los grupos gauge ni de cada levantamiento. El caso E8
de aquí da después la prueba física de corrientes supervivientes.

## 2. Modelo explícito de Niemeier

En coordenadas de las raíces simples estándar de E8 (`cartan('E',8)`),
tomamos dos copias del mismo mapa W obtenido del segundo caso y
un W3 de orden3 en la tercera copia. Las matrices enteras están en
`agents/dot/scripts/opus_b37_e8_color.py`. W3 es el producto de
los Coxeter de dos A2 ortogonales dentro de A2⁴ ⊂ E8, dejando los
otros dos A2 fijos. El plano F es el A2 diagonal de esos dos últimos,
con bases en la tercera copia

```
ku = (-1,0,-1,0,-1,-1,0,0)
kw = ( 1,0, 0,0, 1, 0,0,0)
```

Gram [[4,−2], [−2,4]], sin raíces. El anti-diagonal da otra línea
A2(2). En total W⊕W⊕W3 tiene Φ1⁸Φ2⁴Φ3⁴Φ6², y al pegar a
A2⊕D4 derecho el retículo Γ es unimodular, H1 exacto, det I=1728.
Hay 8 cosets quirales. El levantamiento de referencia es
(0,0,1,0,1,1) de `zc.invariant_basis`. El primer y segundo E8
desacoplan de la pegadura con F, de modo que sus corrientes de red
son las de E8 ordinario. La proyección de raíces de los dos bloques
muestra 144 raíces por bloque con c²=1/3: 108 en 18 órbitas
ortogonales y 36 en 6 no ortogonales, cuatro órbitas por cada
una de las seis cargas (tres ortogonales, una no). Así la geometría
no requiere contar las corrientes de carga cero como Cartan de I.

## 3. Prueba exacta de SU(3)₆×SU(3)₆

En cada bloque W elegimos

```
alpha = (-2,-3,-4,-6,-5,-4,-3,-2)
beta  = (-1,-2,-2,-4,-3,-2,-1,-1)
```

Las dos órbitas de longitud6 verifican el Gram interno 2I.
La suma de raíces (coroots de la corriente) da

```
H1 = (-4,-6,-8,-10,-9,-6,-5,-2)
H2 = ( 2, 0, 1, -1, 0, 0, 1, 1)
```

Gram de H = [[12,−6],[−6,12]], esto es A2 a nivel6.
No basta la geometría: si las órbitas se solapan con producto +1,
pueden fallar los corchetes [Eα,Fβ] o Serre aunque $c$ sea corto.
Usamos el cociclo de Frenkel–Kac con B triangular y
$\eta(x)=(-1)^{x U x^T+x\ell}$, donde U es la parte estrictamente
superior de (B+WBWᵀ) mod2 y ℓ=(0,0,0,0,0,0,1,0) trivializa
el carácter sobre el retículo fijo. Cualquier otro levantamiento
estándar que concuerda en el fijo es conjugado por un carácter de
la parte móvil, por lo que la prueba no depende de la elección de
base de esa parte. Con el desplazamiento del modelo, el invariante
de cada órbita tiene seis coeficientes en el círculo de módulo uno,
calculados en Z[ζ₆] **exactamente**, con producto de fase uno.
El conjugado de raíz opuesta tiene el signo Frenkel–Kac apropiado.
Las corrientes satisfacen:

* [Eα,Fα]=H1 y [Eβ,Fβ]=H2 (sin términos cruzados porque las
  raíces dentro de una órbita son ortogonales).
* [H_i,E_j] es la matriz de Cartan A2; [Eα,Fβ]=[Eβ,Fα]=0.
* [Eα,Eβ] tiene seis términos no nulos; [Eα,[Eα,Eβ]] y
  [Eβ,[Eα,Eβ]] son exactamente cero.

Son las relaciones de Serre, por lo que es un **subálgebra SU(3)**
en toda la teoría, no sólo una representación aparente de 27 cargas.
La central de cada raíz tiene nivel seis por la suma de las seis
corrientes de nivel uno. Ambos E8 son ortogonales, así que las dos
A2 conmutan. Los corchetes se verificaron en las 8 clases de shift
(16 pares A2), no se presupone que cualquier pareja de órbitas
forme A2: en una elección de raíces, 3 de 9 parejas de órbitas
ortogonales de las dos direcciones cumplen Serre directamente.

## 4. Control físico del espectro

En el desplazamiento de referencia, el motor modular SL(2,Z) da
cierre 2.44e−13, multiplicidades integrales, N=1, sin taquiones,
100 vectores en sector 0 (22 de carga I nula; el resto con 42
cargas distintas), anomalías lineales/cúbicas de las seis cargas
I nulas. Las 27 cargas quirales tienen perfil por sector
(0,3,0,0; total3). Con los coroots de §3 y la base de I reducida
por el motor, el producto en θ¹ es 3×(3,3) por punto fijo, es
decir 9×(3,3) al contar D₁=3. Al restringir el débil a SU(2),
esto da 9×(3,2)+9×(3,1) en el sector θ¹. La descomposición exacta del índice por el denominador de Weyl,
con invariancia bajo todas las reflexiones comprobada antes de
extraer multiplicidades, da (tomando cada rep positiva una vez):

| par de sectores | índice bajo SU3×SU3 | índice bajo SU3×SU2 (clases complejas) |
|---|---|---|
| U | 0 | 0 |
| θ¹/θ⁵ | 9(3,3) | 9(3,2)+9(3,1) |
| θ²/θ⁴ | 0 | 0 |
| θ³ | (10bar,1)+(1,10bar) | (10bar,1) |

Aquí índice significa rep menos conjugada; no se cuentan estados
reales/pseudorreales ni los pares vectoriales, ni se afirma su masa.
El índice de color en cada SU3 cancela 9·3·A(3)+A(10bar)=27−27=0.
**Nueve Q netos (no tres)** y un antidecuplete quiral siguen bajo
este encaje de color y débil. No pueden desaparecer por masas que
respeten SU3×SU2. La hipercarga no arreglaría el exceso del índice
sumado sobre Y. Quedan abiertas otras lecturas de los factores y
otros modelos; no es una demostración global de imposibilidad. El
sector 1/3 no aporta aquí los antiquarks chirales necesarios.

## 5. Qué se ha ganado y siguiente investigación

No era necesario el 6-ciclo de seis componentes de Niemeier: dentro
de E8 se puede obtener el SU3 de nivel6 con corrientes de las órbitas
interconectadas. Esto responde positivamente al objetivo de B37/38
(que los puntos fijos sientan color y débil a la vez), y evita
confundirlo con las tres familias físicas. Buscar alternativas con
sector θ² quiral bajo este tipo de SU3 y suficiente índice opuesto,
o una lectura diferente del grupo gauge completo de 100 dimensiones.
No se han calculado acoplamientos Yukawa, masas, ni un vacío SM; se
ha construido el orbifold y sus corrientes, y medido su índice.
