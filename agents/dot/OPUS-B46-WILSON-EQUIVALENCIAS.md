# B46: reducir la búsqueda por isometrías y trazas cíclicas (#654)

**18 diciembre 2026, 17:07 UTC.** Pin `c61a430`.
Continuación del [inventario de orden dos](OPUS-B46-WILSON-INVENTARIO.md).
El objetivo es no tratar como modelos independientes las 576
etiquetas de dos rebanadas (1152 con la fase de θ).

## 1. Los doce planos son la misma geometría Narain

En N(D4^6) el elemento w es trialidad en cada D4 y
las transposiciones (2 3)(4 5). El plano F=A2(2)
está en los bloques fijos 0,1. El centralizador
de la trialidad en W(D4) tiene orden 12.
Para cada uno de los doce planos, existe exactamente
un elemento de ese centralizador en cada bloque 0,1
que lleva **la base ordenada** de F0 a la de F.
La extensión por identidad en los otros cuatro
bloques es un automorfismo de Niemeier (Weyl
actúa trivialmente sobre el pegamento) y conmuta con w.

Se construye explícitamente su matriz R de rango 28
en las bases de los dos retículos de Narain pegados,
sin transformar la parte derecha. Para los doce casos
se comprueba R integral de determinante ±1, que preserva
las formas izquierda y derecha separadamente y entrelaza
θ y k. Por tanto **no son doce geometrías**.

Esto no permite sustituir sin más cada uno de los
ocho h elegidos por el código en un plano por los del
otro. El código escoge representante de una clase modulo I*,
pero el plegado Γ_A puede distinguir esas elecciones.

## 2. Clave de equivalencia de un par de desplazamientos

Sea A=B/2, B en I, y R una de las isometrías.
B se transforma y se reduce módulo 2I. Cambiar A por
A+λ con λ∈Γ no cambia el retículo plegado:
en la fórmula para λ'+m A basta sustituir
λ' por λ'−mλ; la condición de integralidad sólo
cambia en un entero porque Γ es par e integral.
Se usa una base canónica de Γ_A.

Sean T,K las matrices de θ,k en Γ_A y d_t,d_k
los dos desplazamientos (incluidas las fases cuánticas
de la línea). Una conjugación por una traslación toral
r cambia el par por `r M`, con
`M=[1−T | 1−K]`.
El núcleo entero primitivo N (columnas) de M tiene
una base extraída mediante reducción integral unimodular.
Dos pares son equivalentes por traslación si y sólo si
`(d_t,d_k) N mod 1` coincide:
la primitividad de N permite completar sus columnas a
una base unimodular, restar un vector entero y entonces
resolver la ecuación lineal en el espacio fila de M.
Esto es exacto para los desplazamientos afines.

Hay una segunda clave, menos fuerte pero suficiente
para la **búsqueda por trazas modulares**. Para cada
g=(j,e)≠(0,0), se calcula la restricción de
`j d_t+e d_k` a una base de Γ_A^g por el producto
escalar, módulo 1. Si coinciden las once restricciones,
los Z(0,g) del lift estándar coinciden, por lo que todas
las trazas cíclicas, por S,T, coinciden. En la semilla
no cíclica, el cambio de la inserción por un dual integral
sólo recanonicaliza las fases de las características;
las restricciones de soporte en los duales espaciales
desplazados son las mismas. **Si el núcleo de semillas
tiene dimensión 1 como en los ejemplos**, el conjunto
de posibles trazas no cíclicas normalizadas también
coincide. Esto no es una equivalencia probada de álgebras
de operadores o vacíos.

Cuidado adicional: las 22 diferencias binarias entre
lifts de Frenkel–Kac compatibles, triviales en todos los
retículos fijos, **no son todas conjugaciones por torus**.
La imagen de sus caracteres en (d_t,d_k)N mod1 tiene
rango 4 sobre F2 para cada uno de los 18 B aquí
implicados. No se puede afirmar que el lift sea único.
Las trazas cíclicas no ven estas diferencias; la
proyección de semillas y normalizaciones es la que
proporciona un test necesario común.

## 3. Simetrías internas

Se comprueban matrices integrales de Γ, que preservan
ambas Grams y entrelazan θ y k:

* 12 acciones de Weyl en cada una de las parejas
  transpuestas (2,3) y (4,5), iguales en sus dos bloques.
* Seis acciones simultáneas sobre F, compensadas por una
  isometría **propia** de A2+D4 que conmuta con la rotación
  derecha (orientación de cada plano complejo preservada,
  por tanto también el lift espinorial). Otras seis tienen
  sólo prolongación impropia, no se usan en la reducción.
  Se verifica explícitamente el pegamento.
* 24 automorfismos de diagramas/hexacódigo que conmutan
  con w, sobre ocho permutaciones de bloques. Se utiliza
  un representante por permutación y se compensa el
  movimiento de F con Weyl en 0,1.

Para clasificar etiquetas se transporta también la
recta de color; las raíces débiles heredadas restantes
son una pareja, pues la línea débil está cortada.
Las dos claves dan 240 valores distintos para las
1152 etiquetas muestreadas de la sesión anterior.
Las primeras simetrías de Weyl solas dan veinte
componentes (16 de tamaño 48 y 4 de tamaño 96).
Con las simetrías adicionales se reducen a **dos**
componentes de tamaño 576 cada uno, con representantes
en plano0/coset0:
`A=(b3+b5)/2, t_k=1, t_θ=0,1`.
No es un conteo de teorías CFT inequivalentes; son
dos clases suficientes para estos datos de trazas.

## 4. Todos los h admisibles, no sólo los ocho representantes

La equivalencia geométrica permite tomar sólo F0 si
se recorre **todo** h=a·I/6, a módulo 6. El filtro
de niveles de Opus da 15552 desplazamientos en nueve
clases modulo I*, de los cuales ocho clases son quirales.
Son 13824 h (1728 en cada clase).
Para cada B compatible con conservar una recta de color
(37 clases, incluyendo B=0) se agrupan los h por sus
once restricciones cíclicas antes de añadir la torsión.
Hay 28 B con 32 firmas y nueve B con 64 firmas,
de multiplicidades 432 o 216 respectivamente.
Cada firma está dentro de un único coset quiral modulo I*.
El retículo fijo y la fase cuántica determinan el filtro
de momento I por completo; se cuentan las multiplicidades
exactas, no se muestrea.

| número de rebanadas de antitripletes en θ²k | etiquetas (antes de tθ) |
|---|---:|
| 0 | 435456 |
| 1 | 684288 |
| 2 | 124416 |

En θ² no hay rebanada completa **con momento en I**
en ninguna de las 1244160 etiquetas. Al añadir la fase
independiente de θ, las 248832 etiquetas de dos rebanadas
forman 288 claves cíclicas de peso 864. Las isometrías
anteriores y la inversión global reducen de nuevo a dos
componentes, 144 claves cada uno, 124416 etiquetas por
componente. Sus representantes son exactamente los
dos de la sección 3, con el h del coset0 de Opus
`a=(0,0,1,0,0,1)` en su base original.
Las demás etiquetas (incluidas las rebanadas cero/una
y B=0) dan en total 1792 claves cíclicas, agrupadas
junto con las de dos rebanadas en **18 componentes**.
Al contar etiquetas, las tres posibles raíces débiles
de una recta SU(3) no cortada se cuentan separadamente
aunque están relacionadas por Weyl. No se cuenta una
misma configuración como una CFT diferente.

## 5. Proyección completa de los dos representantes

El primer representante (tθ=0) ya se estudió.
Reproducimos el segundo (tθ=1):
lift compatible (216 restricciones binarias, rango34);
los padres cíclicos cierran; las dos semillas tienen
rangos SVD 431/432, 255/256 y soporte 216/128.
Las 54 trazas no cíclicas cierran <9e-14 y pasan
la prueba exacta de soporte. Sólo dos normalizaciones
pasan los doce caracteres sin masa; CPT y GS pasan.

| tθ | opción | componentes | raíces | índice neto |
|---:|---|---:|---:|---|
| 0 | A | 864 | 10 | quiral, tres antitripletes con T=-36u |
| 0 | B | 864 | 10 | quiral, tres antitripletes con T=-36u |
| 1 | A | 864 | 10 | quiral, tres antitripletes con T=-36u |
| 1 | B | 576 | 14 | todos los pesos vectorlike |

En las tres opciones quirales, u es la única carga
del antitriplete fuera de color, y la traza lineal
de los fermiones es T=-36u. Toda hipercarga no anómala
que conmute con color les da Y=0, incluso cambiando
el débil. En la otra opción los dos antitripletes de
θ²k están presentes con la misma helicidad, pero el
espectro completo no tiene índice quiral.
Así se **cierra la vía de dos rebanadas en θ²k**
para todos los h admisibles y una línea de orden dos
con color y débil heredados, dentro del modelo de
trazas probado. No se ha descartado otra geometría,
varias líneas, realces con otro color, ni la contribución
quiral de momentos transversales de θ² en las dieciséis
clases restantes.

## 5b. La dimensión uno es exacta, no sólo SVD

Para los tres representantes que necesitan proyección no
cíclica (clases 7,8,11), se da también un certificado
sin rango numérico. Las matrices finitas S y ST son
unitarias; cada entrada tiene módulo 1/√det L y una
fase exp(2πi E/M) con E entero, M=2D², donde D es
el denominador de las características. Se forman los
exponentes de S/ST por las fórmulas exactas de sus
características afines.

Sobre el conjunto permitido de filas, se agrupan las
columnas que difieren sólo por una fase, restando a
cada columna su exponente en la primera fila permitida.
Por la inversa unitaria, los coeficientes f de la
semilla deben tener dentro de cada grupo las razones
de fase conjugadas. Hay exactamente tantas clases de
columnas como filas permitidas, por lo que este sistema
de razones es **suficiente** además de necesario para
que la transformada tenga aquel soporte. Se combinan
las dos familias de razones como un grafo de aristas
etiquetadas en Z/M. Una vuelta con fase distinta de
cero obliga a anular toda su componente conexa;
una componente consistente aporta exactamente un
parámetro complejo.

Para a=1 aparecen dos componentes de 216 etiquetas
cada una, para a=3 dos de 128, y en los seis
certificados (tres fondos por dos semillas) exactamente
una componente es consistente. Ésta demuestra la
dimensión uno, y sus fases producen una semilla
que pasa el control numérico S/ST. Los módulos son
93312 y 10368; los soportes Fourier (8,54) y (128,2),
respectivamente. Así la reducción por restricciones
cíclicas no presume una solución adicional invisible
al SVD. La normalización física sigue imponiéndose
por caracteres, CPT y anomalías en masa cero.

## 6. Corrección: θ² puede aportar quiralidad transversal

La ausencia del filtro de momentos en I no implica por sí sola
ausencia de quiralidad neta en θ² después de la proyección por k.
En efecto, θ³k deja la parte izquierda invariante, pero distingue
las helicidades por su giro derecho; un momento que no esté fijo
bajo θ puede contribuir. El argumento anterior de cancelación
de órbitas de longitud dos no cubría esa inserción. Esto corrige
la extrapolación impar de la nota anterior, **no** su identidad
exacta de paridad de la ventana fija.

La prueba directa aquí es sencilla porque todos los pares
(θ²,h), h∈G, son cíclicos (G/C3 es C2×C2). Basta promediar
las doce trazas de los tres padres de orden seis, sin semillas
no cíclicas. Equivale a media suma de las tres proyecciones
cíclicas menos media proyección del C3 común. Se usa **todo**
el espectro sin masa, incluidos los momentos transversales
(pL no en I), y se extraen caracteres por el peso exterior del
sexteto y los pesos de SU(2). Se computan por separado las dos
helicidades y se restan, de modo que se incluye el conjugado CPT
en θ⁴ y no se confunde número bruto con índice neto.

En las 18 clases de datos cíclicos, sólo cuatro tienen índice
de antitriplete no nulo en θ². En el orden del script
`REPRESENTATIVES` (índices desde cero):

| clase | índice de (3bar,1) | carga fuera de color u |
|---:|---:|---|
| 7 | -3 | (1/3,0,1/3,-2/3,0,-2/3) |
| 8 | +3 | (1/3,0,1/3,-2/3,0,-2/3) |
| 11 | +3 | (-2/3,0,1/3,-2/3,0,1/3) |
| 12 | -3 | (-2/3,0,1/3,-2/3,0,1/3) |

No aparecen otros índices de antitriplete (tampoco
en dimensiones débiles mayores) en los otros catorce
representantes. Las clases 7/8 son justo las dos de
dos rebanadas estudiadas en §5. Para la clase 11,
`A=(b0+b3)/2, t_k=t_θ=0`, se resuelven también
las 54 trazas no cíclicas: lift compatible, rangos
431/432,255/256, cierre <8e-14, soporte exacto.
Sólo dos normalizaciones pasan los doce caracteres,
CPT y las 216 identidades cúbicas GS. Una tiene
864 componentes, diez raíces, veinte pesos con
índice y tres antitripletes en una única carga
u=(-2/3,0,1/3,-2/3,0,1/3); otra vez T=-36u.
La otra tiene 576 componentes, 14 raíces y
ningún índice quiral de Cartan. En los seis espectros
de los tres representantes, hay exactamente seis
vectores Cartan neutros y las raíces cargadas tienen
multiplicidad uno, sin Cartan oculto adicional. No resuelve el
problema el antitriplete transversal.

## 7. Alcance exacto del cierre

El candado de color se verifica también tras el
plegado: I⊂Γ_A porque A=B/2, B∈I y la Gram de I
es par (todas sus entradas son pares). Así todo
momento en el sector (j,e) tiene cargas de color
módulo Z² dadas por j h·I_c: 3h·I_c es integral,
la fase cuántica τ es un vector de Γ que empareja
integralmente con I_c, y la raíz de la recta de
color no cambia de clase. El centro de SU(3)
distingue el triplete y su conjugado por estas
tres clases. La helicidad del sector j=5 es la
opuesta a j=1, por el twist derecho, y j=0,3
tienen clase trivial. Por tanto los antitripletes
netos sólo pueden venir de j=2 y su CPT conjugado.
Para θ²k la parte izquierda fija es I y el
Ramond derecho sin masa ya satura su energía.

Si θ² aporta índice no positivo, sólo las dos
rebanadas de θ²k podrían proporcionar dos
hipercargas netas distintas, y ambas clases están
cerradas por §5. Si θ² aporta índice positivo,
sólo las clases 8 y 11 pueden hacerlo, y sus
proyecciones completas también fallan.
**Así se cierra la búsqueda de dos tipos netos
de antiquark con una sola línea de Wilson de
orden dos, para los h admisibles del patrón
quiral de B46, k=θ³_L, el color y el débil
heredados y las trazas de lift estándar.**
No es un no-go para más de una línea, para
otra geometría o un realce que cambie el color,
para otros lifts espinoriales, ni para toda
la vía moonshine. No se obtienen masas físicas
ni se deduce D=4.

## Reproducción

```sh
export OPENBLAS_NUM_THREADS=1
export PYTHONPATH=<pin>/src:<pin>/tests:agents/dot/scripts
python agents/dot/scripts/opus_b46_even_equivalence.py
python agents/dot/scripts/opus_b46_even_full_inventory.py --all
python agents/dot/scripts/opus_b46_even_representatives.py
python agents/dot/scripts/opus_b46_even_exact_seed.py
python agents/dot/scripts/opus_b46_even_theta2.py
```
